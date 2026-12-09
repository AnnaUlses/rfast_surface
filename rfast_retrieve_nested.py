# rfast_retrieve_nested.py
#
# Nested-sampling (dynesty) version of rfast_retrieve_pp.py

# import statements
import os
import sys
import time
import shutil
import pickle
import h5py
import numpy             as np
import matplotlib.pyplot as plt
import pandas             as pd
import dynesty
from multiprocessing      import Pool
from astropy.io           import ascii
from rfast_routines        import spectral_grid
from rfast_routines        import gen_spec
from rfast_routines        import kernel_convol
from rfast_routines        import gen_spec_grid
from rfast_routines        import inputs
from rfast_routines        import init
from rfast_routines        import init_3d
from rfast_routines        import readdat
from rfast_atm_routines    import set_gas_info
from rfast_atm_routines    import setup_atm
from rfast_atm_routines    import mmr2vmr
from rfast_atm_routines    import vmr2mmr
from rfast_opac_routines   import opacities_info
from rfast_user_models     import surfalb
from rfast_user_models     import cloud_optprops
from rfast_user_models     import cloud_struct
from rfast_user_models     import surfalb_fast
from rfast_user_models     import cloud_optprops_fast

# recommended to prevent interference with multiprocessing/BLAS parallelization
os.environ["OMP_NUM_THREADS"] = "1"


class Tee: #for saving in terminal output
    def __init__(self, *streams):
        self.streams = streams

    def write(self, data):
        for s in self.streams:
            s.write(data)
            s.flush()

    def flush(self):
        for s in self.streams:
            s.flush()


# get input script filename
if len(sys.argv) >= 2:
    filename_scr = sys.argv[1]
else:
    filename_scr = input("rfast inputs script filename: ")

# obtain input parameters from script (identical to rfast_retrieve_pp.py)
fnr,fnn,fns,dirout,Nlev,pmin,pmax,bg,\
species_r,f0,rdgas,fnatm,skpatm,colr,colpr,psclr,mmri,\
tpars,rdtmp,fntmp,skptmp,colt,colpt,psclt,\
species_l,species_c,\
lams,laml,res,regrid,smpl,opdir,\
Rp,Mp,gp,a,Apars,em,\
cld,phfc,opars,cpars,lamc0,fc,\
ray,ref,sct,fixp,pf,fixt,tf,p10,fp10,\
src,\
alpha,ntg,\
Ts,Rs,\
ntype,snr0,lam0,rnd,\
clr,fmin,mmrr,nwalkers,nstep,nburn,thin,restart,progress = inputs(filename_scr)

#setting live points
nlive       = nwalkers if nwalkers >= 1000 else 1000 
dlogz_init  = 0.05 #stopping criterion, static run
checkpoint_every = 50 #save state every N batches/iters

# load surface/cloud reference files once at start (unchanged)
liq_cloud_data = readdat(opdir+'strato_cum.mie',19)
ice_cloud_data = readdat(opdir+'baum_cirrus_de100.mie',1)

# unpackage parameters from user-defined routines
tiso = tpars[0]
A0,A1,A2,A3,A4,A5,A6,A7 = Apars[0:8]

# no parameters for cloud optical properties model
pt,dpc,tauc0 = cpars

# input data filename (from rfast_noise.py)
fn_dat = fnn + '.dat'

# set info for all radiatively active gases
Ngas,gasid,mmw0,ray0,nu0,mb,rayb = set_gas_info(bg)

# get initial gas mixing ratios / atmosphere
p,t,t0,z,grav,f,fb,m,nu = setup_atm(Nlev,Ngas,gasid,mmw0,pmin,pmax,
                                     tpars,rdtmp,fntmp,skptmp,colt,colpt,psclt,
                                     species_r,f0,rdgas,fnatm,skpatm,colr,colpr,psclr,
                                     mmri,mb,Mp,Rp,p10,fp10,src,ref,nu0)

# read input data
data   = ascii.read(dirout+fn_dat,data_start=1,delimiter='|')
lam    = data['col2'][:]
dlam   = data['col3'][:]
albedo = data['col4'][:]
dat    = data['col6'][:]
err    = data['col7'][:]

# save input radius for thermal emission case
Rpi = Rp

# generate wavelength grids
Nres = 3
if regrid:
    lam_hr,dlam_hr = gen_spec_grid(lams,laml,np.float_(res)*smpl,Nres=np.rint(Nres*smpl))
else:
    x_low = min(0.01,min(lam)-dlam[0]*Nres)
    x_hgh = max(lam)+dlam[-1]*Nres
    lam_hr,dlam_hr = spectral_grid(x_low,x_hgh,res=lam/dlam*smpl,lamr=lam)

mode      = np.copy(lam_hr)
mode[:]   = 1

threeD    = init_3d(src,ntg)

sigma_interp,cia_interp,ncia,ciaid,kern = init(lam,dlam,lam_hr,species_l,species_c,opdir,pf,tf,mode=mode)

As = surfalb(Apars,lam_hr)
gc,wc,Qc = cloud_optprops(opars,cld,opdir,lam_hr)
dtauc0,atm = cloud_struct(cpars,cld,p,t,z,grav,f,fb,m)
p,t,z,grav,f,fb,m = atm

if clr:
    n     = len(f0) + 1
    ximin = (n-1.)/n*(np.log(fmin) - np.log((1.-fmin)/(n-1.)))
    ximax = (n-1)/n*(np.log(1-n*fmin) - np.log(fmin))

# surface albedo parametrization parameters (described in associated publication)

#v0  = albedo at the blue edge of the band (lam = LAM_MIN)
#v1L = albedo at lam1, approached from the blue side (end of segment 1)
#v1R = albedo at lam1, approached from the red side  (start of segment 2)
#v2L = albedo at lam2, approached from the blue side (end of segment 2)
#v2R = albedo at lam2, approached from the red side  (start of segment 3)
#v3  = albedo at the red edge of the band (lam = LAM_MAX)

LAM_MIN = float(lam_hr[0])
LAM_MAX = float(lam_hr[-1])


def _segment_slope_intercept(x_left, v_left, x_right, v_right):
    a = (v_right - v_left) / (x_right - x_left)
    b = v_left - a * x_left
    return a, b


def knots_to_slopeint(v0, v1L, v1R, v2L, v2R, v3, lam1, lam2): #convert back to slope-intercept combos
    a1, b1 = _segment_slope_intercept(LAM_MIN, v0,  lam1,    v1L)
    a2, b2 = _segment_slope_intercept(lam1,    v1R, lam2,    v2L)
    a3, b3 = _segment_slope_intercept(lam2,    v2R, LAM_MAX, v3)
    return a1, b1, a2, b2, a3, b3


def slopeint_to_knots(a1, b1, a2, b2, a3, b3, lam1, lam2): #inverse
    v0  = np.clip(a1 * LAM_MIN + b1, 0., 1.)
    v1L = np.clip(a1 * lam1    + b1, 0., 1.)
    v1R = np.clip(a2 * lam1    + b2, 0., 1.)
    v2L = np.clip(a2 * lam2    + b2, 0., 1.)
    v2R = np.clip(a3 * lam2    + b3, 0., 1.)
    v3  = np.clip(a3 * LAM_MAX + b3, 0., 1.)
    return v0, v1L, v1R, v2L, v2R, v3


# prior bounds
gaslower,   gasupper   = 10**(-2.0), 10**(7.0)
pmaxlower,  pmaxupper  = 1.,         1.e7

# surface albedo knot-value bounds (representing physical albedo now)
Vlower,     Vupper     = 0., 1.

# breakpoint (lam1, lam2) bounds
BPlower,    BPupper    = np.max([lams[0], 0.5]), laml[2]
BREAKPOINT_MIN_SEP      = 0.01 #minimum separation between breakpoints

Rplower,    Rpupper    = 10**(-0.5), 10**(0.5)
Mplower,    Mpupper    = 0.1,        10.
dpclower,   dpcupper   = 1.,         1.e7
ptlower,    ptupper    = 1.,         1.e7
tauc0lower, tauc0upper = 0.001,      1000.
fclower,    fcupper    = 0.001,      1.

lgaslower,   lgasupper   = np.log10(gaslower),   np.log10(gasupper)
lRplower,    lRpupper    = np.log10(Rplower),    np.log10(Rpupper)
lMplower,    lMpupper    = np.log10(Mplower),    np.log10(Mpupper)
ldpclower,   ldpcupper   = np.log10(dpclower),   np.log10(dpcupper)
lptlower,    lptupper    = np.log10(ptlower),    np.log10(ptupper)
ltauc0lower, ltauc0upper = np.log10(tauc0lower), np.log10(tauc0upper)
lfclower,    lfcupper    = np.log10(fclower),    np.log10(fcupper)

# parameter order, fixed throughout
PARAM_NAMES = ['lpN2','lpO2','lpH2O','lpO3','lpCO2','lpCO','lpCH4','v0','v1L','v1R','v2L','v2R','v3','lam1','lam2','lRp','lMp','ldpc','lpt','ltauc0','lfc']
ndim = len(PARAM_NAMES)

IDX_LAM1 = PARAM_NAMES.index('lam1')
IDX_LAM2 = PARAM_NAMES.index('lam2')

BOUNDS = [
    (lgaslower, lgasupper),  # lpN2
    (lgaslower, lgasupper),  # lpO2
    (lgaslower, lgasupper),  # lpH2O
    (lgaslower, lgasupper),  # lpO3
    (lgaslower, lgasupper),  # lpCO2
    (lgaslower, lgasupper),  # lpCO
    (lgaslower, lgasupper),  # lpCH4
    (Vlower, Vupper),   # v0
    (Vlower, Vupper),   # v1L
    (Vlower, Vupper),   # v1R
    (Vlower, Vupper),   # v2L
    (Vlower, Vupper),   # v2R
    (Vlower, Vupper),   # v3
    (BPlower, BPupper), # lam1
    (BPlower, BPupper), # lam2
    (lRplower, lRpupper),
    (lMplower, lMpupper),
    (ldpclower, ldpcupper),
    (lptlower, lptupper),
    (ltauc0lower, ltauc0upper),
    (lfclower, lfcupper),
]
BOUNDS = np.array(BOUNDS)
_LO    = BOUNDS[:,0]
_RANGE = BOUNDS[:,1] - BOUNDS[:,0]


def prior_transform(u):
    """Map unit cube -> physical parameter space"""
    x = _LO + u * _RANGE

    lo, hi = BPlower, BPupper
    lam1 = lo + u[IDX_LAM1] * ((hi - BREAKPOINT_MIN_SEP) - lo)
    lam2 = (lam1 + BREAKPOINT_MIN_SEP) + u[IDX_LAM2] * (hi - (lam1 + BREAKPOINT_MIN_SEP))
    x[IDX_LAM1] = lam1
    x[IDX_LAM2] = lam2

    return x


def _loglike_core(x):
    """Log-likelihood"""

    lpN2,lpO2,lpH2O,lpO3,lpCO2,lpCO,lpCH4,v0,v1L,v1R,v2L,v2R,v3,lam1,lam2,\
        lRp,lMp,ldpc,lpt,ltauc0,lfc = x

    pmax  = 10**lpN2+10**lpO2+10**lpH2O+10**lpO3+10**lpCO2+10**lpCO+10**lpCH4
    lpmax = np.log10(pmax)
    lfN2  = np.log10(10**lpN2 /pmax)
    lfO2  = np.log10(10**lpO2 /pmax)
    lfH2O = np.log10(10**lpH2O/pmax)
    lfO3  = np.log10(10**lpO3 /pmax)
    lfCO2 = np.log10(10**lpCO2/pmax)
    lfCO  = np.log10(10**lpCO /pmax)
    lfCH4 = np.log10(10**lpCH4/pmax)

    fN2,fO2,fH2O,fO3,fCO2,fCO,fCH4,pmax,Rp,Mp,fc,dpc,pt,tauc0 = \
        10**lfN2,10**lfO2,10**lfH2O,10**lfO3,10**lfCO2,10**lfCO,10**lfCH4,\
        10**lpmax,10**lRp,10**lMp,10**lfc,10**ldpc,10**lpt,10**ltauc0

    f0[species_r=='n2'] , f0[species_r=='o2'] , f0[species_r=='h2o'] = fN2, fO2, fH2O
    f0[species_r=='o3'] , f0[species_r=='co2'], f0[species_r=='co']  = fO3, fCO2, fCO
    f0[species_r=='ch4'] = fCH4

    violation = 0.0
    violation += max(0.0, (pt + dpc - pmax) / max(pmax, 1e-30))  # pressure ordering, normalized; epsilon guards against pmax underflow
    violation += max(0.0, np.sum(f0) - 1.0) # gas fraction sum

    a1,b1,a2,b2,a3,b3 = knots_to_slopeint(v0,v1L,v1R,v2L,v2R,v3,lam1,lam2)

    MAX_UV_SWING = 0.3   # max allowed change in albedo across the UV band
    if lam1 > 0.4:
        v_at_04  = v0 + (v1L - v0) * (0.4 - LAM_MIN) / (lam1 - LAM_MIN)
        uv_swing = abs(v_at_04 - v0)
        violation += max(0.0, uv_swing - MAX_UV_SWING)
    MAX_SEG3_SWING = 0.3   # max allowed change in albedo across segment 3
    seg3_swing = abs(v3 - v2R)
    violation += max(0.0, seg3_swing - MAX_SEG3_SWING)

    if violation > 0.0:
        return -1e6 - 1e5*violation
    # --------------------------------------------------------------------

    # package parameters for the forward model call
    Apars_ = a1,b1,a2,b2,a3,b3,lam1,lam2
    cpars_ = pt,dpc,tauc0
    gp_    = -1  # reverts to using Mp if gp is not retrieved

    x0 = f0,pmax,Rp,Mp,gp_,Apars_,tiso,opars,cpars_,fc,a,alpha,mb,rayb
    y  = lam_hr,pmin,Ngas,mmw0,nu0,em,Ts,Rs,ray0,gasid,ncia,ciaid,species_l,species_c,\
         Rpi,sigma_interp,cia_interp,kern,ray,ref,cld,sct,phfc,fixp,pf,fixt,tf,mmrr,\
         p10,fp10,src,threeD,fntmp,skptmp,colt,colpt,psclt,species_r,fnatm,skpatm,\
         colr,colpr,psclr,Nlev

    model = Fx(x0, y)
    chisq_term = -0.5*np.sum((albedo - model)**2 / err**2)

    if not np.isfinite(chisq_term):
        return -1e6

    return chisq_term


def loglike(x):
    """Thin wrapper around _loglike_core() that catches ANY exception, basically a safety net"""
    try:
        result = _loglike_core(x)
    except Exception:
        import traceback
        msg = ('\n----- loglike() exception (caught, run continuing) -----\n'
               'params: ' + np.array2string(np.asarray(x), precision=6) + '\n'
               + traceback.format_exc() +
               '----------------------------------------------------------\n')
        sys.stderr.write(msg)
        sys.stderr.flush()
        return -1e6  # same moderate-magnitude floor as the graded penalties above

    if not np.isfinite(result):
        sys.stderr.write(
            '\n----- loglike() returned non-finite result (sanitized) -----\n'
            'params: ' + np.array2string(np.asarray(x), precision=6) + '\n'
            'raw result: ' + repr(result) + '\n'
            '--------------------------------------------------------------\n')
        sys.stderr.flush()
        return -1e6

    return result


def Fx(x,y):
    """Forward model. UNCHANGED from rfast_retrieve_pp.py."""
    f0,pmax,Rp,Mp,gp,Apars,tpars,opars,cpars,fc,a,alpha,mb,rayb = x
    lam,pmin,Ngas,mmw0,nu0,em,Ts,Rs,ray0,gasid,ncia,ciaid,species_l,species_c,\
    Rpi,sigma_interp,cia_interp,kern,ray,ref,cld,sct,phfc,fixp,pf,fixt,tf,mmrr,\
    p10,fp10,src,threeD,fntmp,skptmp,colt,colpt,psclt,species_r,fnatm,skpatm,\
    colr,colpr,psclr,Nlev = y

    rdtmp = False
    rdgas = False

    p,t,t0,z,grav,f,fb,m,nu = setup_atm(Nlev,Ngas,gasid,mmw0,pmin,pmax,
                                         tpars,rdtmp,fntmp,skptmp,colt,colpt,psclt,
                                         species_r,f0,rdgas,fnatm,skpatm,colr,colpr,psclr,
                                         mmrr,mb,Mp,Rp,p10,fp10,src,ref,nu0,gp=gp)

    As = surfalb(Apars,lam_hr)
    gc,wc,Qc = cloud_optprops_fast(opars,cld,opdir,lam,liq_cloud_data,ice_cloud_data)
    dtauc0,atm = cloud_struct(cpars,cld,p,t,z,grav,f,fb,m)
    p,t,z,grav,f,fb,m = atm

    F1,F2 = gen_spec(Nlev,Rp,a,As,em,p,t,t0,m,z,grav,Ts,Rs,ray,ray0,rayb,f,fb,
                      mb,mmw0,mmrr,ref,nu,alpha,threeD,
                      gasid,ncia,ciaid,species_l,species_c,
                      cld,sct,phfc,fc,gc,wc,Qc,dtauc0,lamc0,
                      src,sigma_interp,cia_interp,lam,pf=pf,tf=tf)

    F_out = kernel_convol(kern,F1)
    if (src == 'thrm'):
        F_out = F_out*(Rp/Rpi)**2

    return F_out

if __name__ == '__main__':

    # mirror everything printed to the terminal into a log file for debugging purposes
    _log_path = dirout+fnr+'_terminal.log'
    _logfile  = open(_log_path, 'a')
    _logfile.write('\n' + '='*70 + '\n')
    _logfile.write('rfast_retrieve_nested.py run started: ' + time.ctime() + '\n')
    _logfile.write('='*70 + '\n')
    _logfile.flush()
    sys.stdout = Tee(sys.stdout, _logfile)
    sys.stderr = Tee(sys.stderr, _logfile)   # dynesty's progress bar writes here

    # inform user of key opacities information
    opacities_info(opdir)

    # quick sanity check of the forward model
    lfN2,lfO2,lfH2O,lfO3,lfCO2,lfCO,lfCH4 = (
        np.log10(f0[species_r=='n2'])[0],  np.log10(f0[species_r=='o2'])[0],
        np.log10(f0[species_r=='h2o'])[0], np.log10(f0[species_r=='o3'])[0],
        np.log10(f0[species_r=='co2'])[0], np.log10(f0[species_r=='co'])[0],
        np.log10(f0[species_r=='ch4'])[0])
    lpN2,lpO2,lpH2O,lpO3,lpCO2,lpCO,lpCH4 = (
        np.log10((10**lfN2)*pmax),  np.log10((10**lfO2)*pmax),
        np.log10((10**lfH2O)*pmax), np.log10((10**lfO3)*pmax),
        np.log10((10**lfCO2)*pmax), np.log10((10**lfCO)*pmax),
        np.log10((10**lfCH4)*pmax))
    v0_g,v1L_g,v1R_g,v2L_g,v2R_g,v3_g = slopeint_to_knots(A0,A1,A2,A3,A4,A5,A6,A7)
    guess = np.array([lpN2,lpO2,lpH2O,lpO3,lpCO2,lpCO,lpCH4,
                       v0_g,v1L_g,v1R_g,v2L_g,v2R_g,v3_g,A6,A7,
                       np.log10(Rp),np.log10(Mp),np.log10(dpc),
                       np.log10(pt),np.log10(tauc0),np.log10(fc)])

    test_ll = loglike(guess)
    print('log-likelihood at nominal input parameters:', test_ll)
    if test_ll <= -1e5:
        print('rfast warning | major | nominal input parameters fail a hard '
              'constraint in loglike(); check A6/A7 spacing, pt+dpc<pmax, etc.')

    # document parameters to file
    shutil.copy(filename_scr,dirout+fnr+'.log')

    checkpoint_file = dirout+fnr+'_dynesty.save'

    tstart = time.time()

    with Pool() as pool:

        if restart:
            if not os.path.isfile(checkpoint_file):
                print('rfast warning | major | restart requested but no '
                      'checkpoint file found for resume')
                quit()
            print('rfast | resuming nested sampling run from checkpoint')
            sampler = dynesty.NestedSampler.restore(checkpoint_file, pool=pool)
        else:
            if os.path.isfile(checkpoint_file):
                print('rfast warning | major | checkpoint file already exists')
                quit()
            sampler = dynesty.NestedSampler(
                loglike, prior_transform, ndim,
                pool=pool, queue_size=pool._processes,
                nlive=nlive,
                bound='multi',      # multi-ellipsoidal decomposition; handles the
                                     # multimodality expected from the albedo
                                     # breakpoint / region degeneracies
                sample='rslice',    # random slice sampling; robust at ndim~20
            )

        sampler.run_nested(
            dlogz=dlogz_init,
            print_progress=progress,
            checkpoint_file=checkpoint_file,
            checkpoint_every=checkpoint_every,   # seconds between checkpoint writes
            resume=restart,
        )

        tend = time.time()
        print('Retrieval timing (s): ', tend-tstart)
        results = sampler.results

        with open(dirout+fnr+'_results.pkl','wb') as fpkl:
            pickle.dump(results, fpkl)

        # save final results (weighted posterior samples + evidence) as an h5 file for downstream analysis / plotting
        with h5py.File(dirout+fnr+'_nested_results.h5','w') as hf:
            hf.create_dataset('samples',        data=results.samples)
            hf.create_dataset('logwt',          data=results.logwt)
            hf.create_dataset('logl',           data=results.logl)
            hf.create_dataset('logz',           data=results.logz)
            hf.create_dataset('logzerr',        data=results.logzerr)
            hf.attrs['param_names'] = PARAM_NAMES
            hf.attrs['logz_final']    = results.logz[-1]
            hf.attrs['logzerr_final'] = results.logzerr[-1]

        print('Final ln(Z) = {:.3f} +/- {:.3f}'.format(results.logz[-1], results.logzerr[-1]))
        print('(Use this ln(Z) for Bayes-factor model comparison against other '
              'gas/surface model variants -- rerun with a gas fixed at a floor '
              'value or removed from the retrieved vector to test its detection '
              'significance.)')

    sys.stdout, sys.stderr = sys.stdout.streams[0], sys.stderr.streams[0]
    _logfile.close()
