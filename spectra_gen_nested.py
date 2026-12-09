# spectra_gen_nested.py
#
# Nested-sampling analogue of spectra_gen_pp.py

numSamples = 1000 #number of samples to draw

import os
import sys
import h5py
import dynesty
import numpy             as np
import matplotlib.pyplot as plt
from astropy.io          import ascii
from astropy.table       import Table
from rfast_routines      import spectral_grid
from rfast_routines      import gen_spec_grid
from rfast_routines      import inputs
from rfast_routines      import init
from rfast_routines      import init_3d
from rfast_atm_routines  import set_gas_info
from rfast_atm_routines  import setup_atm
from rfast_opac_routines import opacities_info
from rfast_user_models   import surfalb
from rfast_user_models   import cloud_optprops
from rfast_user_models   import cloud_struct

os.makedirs('spectra', exist_ok=True)

# get input script filename
if len(sys.argv) >= 2:
    filename_scr = sys.argv[1]
else:
    filename_scr = input("rfast inputs script filename: ")
    sys.argv.append(filename_scr)  # kept for consistency with the Fx import below

# obtain input parameters from script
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

# input data filename
fn_dat = fnn + '.dat'

Ngas,gasid,mmw0,ray0,nu0,mb,rayb = set_gas_info(bg)

p,t,t0,z,grav,f,fb,m,nu = setup_atm(Nlev,Ngas,gasid,mmw0,pmin,pmax,
                                     tpars,rdtmp,fntmp,skptmp,colt,colpt,psclt,
                                     species_r,f0,rdgas,fnatm,skpatm,colr,colpr,psclr,
                                     mmri,mb,Mp,Rp,p10,fp10,src,ref,nu0)

data   = ascii.read(dirout+fn_dat,data_start=1,delimiter='|')
lam    = data['col2'][:]
dlam   = data['col3'][:]
albedo = data['col4'][:]
err    = data['col7'][:]

Rpi = Rp

Nres = 3
if regrid:
    lam_hr,dlam_hr = gen_spec_grid(lams,laml,np.float_(res)*smpl,Nres=np.rint(Nres*smpl))
else:
    x_low = min(0.01,min(lam)-dlam[0]*Nres)
    x_hgh = max(lam)+dlam[-1]*Nres
    lam_hr,dlam_hr = spectral_grid(x_low,x_hgh,res=lam/dlam*smpl,lamr=lam)

mode    = np.copy(lam_hr)
mode[:] = 1

opacities_info(opdir)
sigma_interp,cia_interp,ncia,ciaid,kern = init(lam,dlam,lam_hr,species_l,species_c,opdir,pf,tf,mode=mode)

gc,wc,Qc = cloud_optprops(opars,cld,opdir,lam_hr)
dtauc0,atm = cloud_struct(cpars,cld,p,t,z,grav,f,fb,m)
p,t,z,grav,f,fb,m = atm

threeD = init_3d(src,ntg)

tiso = tpars[0]

LAM_MIN = float(lam_hr[0])
LAM_MAX = float(lam_hr[-1])

def _segment_slope_intercept(x_left, v_left, x_right, v_right):
    a = (v_right - v_left) / (x_right - x_left)
    b = v_left - a * x_left
    return a, b

def knots_to_slopeint(v0, v1L, v1R, v2L, v2R, v3, lam1, lam2):
    a1, b1 = _segment_slope_intercept(LAM_MIN, v0,  lam1,    v1L)
    a2, b2 = _segment_slope_intercept(lam1,    v1R, lam2,    v2L)
    a3, b3 = _segment_slope_intercept(lam2,    v2R, LAM_MAX, v3)
    return a1, b1, a2, b2, a3, b3

PARAM_NAMES = ['lpN2','lpO2','lpH2O','lpO3','lpCO2','lpCO','lpCH4',
               'v0','v1L','v1R','v2L','v2R','v3','lam1','lam2',
               'lRp','lMp','ldpc','lpt','ltauc0','lfc']

# load dynesty results and resample
with h5py.File(dirout+fnr+'_nested_results.h5','r') as hf:
    raw_samples  = hf['samples'][:]
    logwt        = hf['logwt'][:]
    logz         = hf['logz'][:]
    stored_names = [n.decode() if isinstance(n, bytes) else str(n) for n in hf.attrs['param_names']]

if stored_names != PARAM_NAMES:
    raise RuntimeError(
        "PARAM_NAMES in this script doesn't match the run's stored param_names -- "
        "this script is out of sync with rfast_retrieve_nested.py. stored=" + str(stored_names))

weights  = np.exp(logwt - logz[-1])
weights /= weights.sum()
samples  = dynesty.utils.resample_equal(raw_samples, weights)

numSamples_use = min(numSamples, samples.shape[0])
sub_idx = np.random.choice(samples.shape[0], size=numSamples_use, replace=False)

from rfast_retrieve_nested import Fx

sample_surfAlb = np.zeros((numSamples_use, len(lam_hr)))
F1_array       = np.zeros((numSamples_use, len(lam)))

for i, row in enumerate(samples[sub_idx]):
    print('Sample', i+1, '/', numSamples_use)

    lpN2,lpO2,lpH2O,lpO3,lpCO2,lpCO,lpCH4,\
        v0,v1L,v1R,v2L,v2R,v3,lam1,lam2,\
        lRp,lMp,ldpc,lpt,ltauc0,lfc = row

    pmax_i = 10**lpN2+10**lpO2+10**lpH2O+10**lpO3+10**lpCO2+10**lpCO+10**lpCH4
    fN2,fO2,fH2O,fO3,fCO2,fCO,fCH4 = (10**lpN2/pmax_i,10**lpO2/pmax_i,10**lpH2O/pmax_i,
                                       10**lpO3/pmax_i,10**lpCO2/pmax_i,10**lpCO/pmax_i,10**lpCH4/pmax_i)

    f0[species_r=='n2'], f0[species_r=='o2'], f0[species_r=='h2o'] = fN2, fO2, fH2O
    f0[species_r=='o3'], f0[species_r=='co2'],f0[species_r=='co']  = fO3, fCO2, fCO
    f0[species_r=='ch4'] = fCH4

    a1,b1,a2,b2,a3,b3 = knots_to_slopeint(v0,v1L,v1R,v2L,v2R,v3,lam1,lam2)
    Apars_i = a1,b1,a2,b2,a3,b3,lam1,lam2
    cpars_i = 10**lpt, 10**ldpc, 10**ltauc0

    sample_surfAlb[i,:] = surfalb(list(Apars_i), lam_hr)

    x0 = f0,pmax_i,10**lRp,10**lMp,-1,Apars_i,tiso,opars,cpars_i,10**lfc,a,alpha,mb,rayb
    y  = lam_hr,pmin,Ngas,mmw0,nu0,em,Ts,Rs,ray0,gasid,ncia,ciaid,species_l,species_c,\
         Rpi,sigma_interp,cia_interp,kern,ray,ref,cld,sct,phfc,fixp,pf,fixt,tf,mmrr,\
         p10,fp10,src,threeD,fntmp,skptmp,colt,colpt,psclt,species_r,fnatm,skpatm,\
         colr,colpr,psclr,Nlev

    F1_array[i,:] = Fx(x0, y)

# 2.5 / 50 / 97.5 percentile confidence intervals
ci_lower,     ci_mid,     ci_upper     = np.percentile(F1_array,       [2.5, 50, 97.5], axis=0)
ci_lower_ALB, ci_mid_ALB, ci_upper_ALB = np.percentile(sample_surfAlb, [2.5, 50, 97.5], axis=0)

# save CI data
ascii.write(Table([lam_hr,ci_mid_ALB,ci_upper_ALB,ci_lower_ALB], names=['lam','ci_mid','ci_upper','ci_lower']),
            'spectra/surface_ci.csv', format='fixed_width', overwrite=True)
ascii.write(Table([lam,ci_mid,ci_upper,ci_lower], names=['lam','ci_mid','ci_upper','ci_lower']),
            'spectra/spectrum_ci.csv', format='fixed_width', overwrite=True)

if (src == 'diff' or src == 'scnd' or src == 'cmbn' or src == 'phas'):
    ylab = 'Albedo'
if (src == 'thrm'):
    ylab = r'Specific flux (W/m$^2$/${\rm \mu}$m)'
if (src == 'trns'):
    ylab = r'Transit depth'

#plot 1: retrieved spectrum posterior CI vs. true spectrum CI
true_err_upper = albedo + 2*err
true_err_lower = albedo - 2*err

ax = plt.subplot(1,1,1)
ax.plot(lam, albedo, color='mediumvioletred', label='True spectrum')
ax.fill_between(lam, true_err_upper, true_err_lower, color='crimson', alpha=0.5, label='True 95% CI')
ax.plot(lam, ci_mid, color='navy', label='Retrieved spectrum (median)')
ax.fill_between(lam, ci_upper, ci_lower, color='blue', alpha=0.33, label='Retrieved 95% CI')
plt.legend(ncol=2, loc='lower center')  # 'ncol', not 'ncols' -- the latter needs matplotlib>=3.6

plt.ylabel(ylab)
plt.xlabel(r'Wavelength ($\mu$m)')
plt.grid(alpha=0.5)
plt.savefig('spectra/spectra_gen.png', dpi=300, bbox_inches='tight')
plt.close()

#plot 2: retrieved surface albedo, also with confidence intervals
ax = plt.subplot(1,1,1)
ax.plot(lam_hr, ci_mid_ALB, color='black', label='Retrieved surface albedo (median)')
ax.fill_between(lam_hr, ci_upper_ALB, ci_lower_ALB, color='palevioletred', alpha=0.33, label='95% CI')
plt.ylabel('Albedo')
plt.xlabel(r'Wavelength ($\mu$m)')
plt.legend()
plt.grid(alpha=0.5)
plt.savefig('spectra/surface_albedo.png', dpi=300, bbox_inches='tight')
plt.close()
