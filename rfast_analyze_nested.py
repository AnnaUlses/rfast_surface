# rfast_analyze_nested.py
#
# Nested-sampling (dynesty) version of rfast_analyze_pp.py.

import os
import sys
import h5py
import pickle
import corner
import dynesty
import pandas as pd
import numpy             as np
import matplotlib.pyplot as plt
from astropy.table       import Table
from astropy.io          import ascii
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

os.makedirs('corner_plots', exist_ok=True)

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
dat    = data['col6'][:]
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

As = surfalb(Apars,lam_hr)
gc,wc,Qc = cloud_optprops(opars,cld,opdir,lam_hr)
dtauc0,atm = cloud_struct(cpars,cld,p,t,z,grav,f,fb,m)
p,t,z,grav,f,fb,m = atm

threeD = init_3d(src,ntg)

# package parameters for user-defined routines / truths vector
tiso = tpars[0]
A0,A1,A2,A3,A4,A5,A6,A7 = Apars[0:8]
pt,dpc,tauc0 = cpars

lfN2,lfO2,lfH2O,lfO3,lfCO2,lfCO,lfCH4 = (
    np.log10(f0[species_r=='n2'])[0],  np.log10(f0[species_r=='o2'])[0],
    np.log10(f0[species_r=='h2o'])[0], np.log10(f0[species_r=='o3'])[0],
    np.log10(f0[species_r=='co2'])[0], np.log10(f0[species_r=='co'])[0],
    np.log10(f0[species_r=='ch4'])[0])

lpN2  = np.log10((10**lfN2)*pmax)
lpO2  = np.log10((10**lfO2)*pmax)
lpH2O = np.log10((10**lfH2O)*pmax)
lpO3  = np.log10((10**lfO3)*pmax)
lpCO2 = np.log10((10**lfCO2)*pmax)
lpCO  = np.log10((10**lfCO)*pmax)
lpCH4 = np.log10((10**lfCH4)*pmax)

lRp,lMp,lfc,ldpc,lpt,ltauc0 = (
    np.log10(Rp), np.log10(Mp), np.log10(fc),
    np.log10(dpc), np.log10(pt), np.log10(tauc0))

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

def slopeint_to_knots(a1, b1, a2, b2, a3, b3, lam1, lam2):
    v0  = np.clip(a1 * LAM_MIN + b1, 0., 1.)
    v1L = np.clip(a1 * lam1    + b1, 0., 1.)
    v1R = np.clip(a2 * lam1    + b2, 0., 1.)
    v2L = np.clip(a2 * lam2    + b2, 0., 1.)
    v2R = np.clip(a3 * lam2    + b3, 0., 1.)
    v3  = np.clip(a3 * LAM_MAX + b3, 0., 1.)
    return v0, v1L, v1R, v2L, v2R, v3

v0_t, v1L_t, v1R_t, v2L_t, v2R_t, v3_t = slopeint_to_knots(A0,A1,A2,A3,A4,A5,A6,A7)

pp_names = [r"$\log\,$"+r"$p_{\rm N2}$",r"$\log\,$"+r"$p_{\rm O2}$",r"$\log\,$"+r"$p_{\rm H2O}$",
            r"$\log\,$"+r"$p_{\rm O3}$",r"$\log\,$"+r"$p_{\rm CO2}$",r"$\log\,$"+r"$p_{\rm CO}$",
            r"$\log\,$"+r"$p_{\rm CH4}$",
            r"$A(\lambda_{\rm min})$",r"$A(\lambda_1^-)$",r"$A(\lambda_1^+)$",
            r"$A(\lambda_2^-)$",r"$A(\lambda_2^+)$",r"$A(\lambda_{\rm max})$",  # knot albedo values
            r"$\lambda_1$",r"$\lambda_2$",                                     # breakpoints
            r"$\log\,$"+r"$R_{\rm p}$",
            r"$\log\,$"+r"$M_{\rm p}$",r"$\log\,$"+r"$\Delta p_{\rm c}$",r"$\log\,$"+r"$p_{\rm t}$",
            r"$\log\,$"+r"$\tau_{\rm c}$",r"$\log\,$"+r"$f_{\rm c}$"]

pp_truths = [lpN2,lpO2,lpH2O,lpO3,lpCO2,lpCO,lpCH4,
             v0_t,v1L_t,v1R_t,v2L_t,v2R_t,v3_t,A6,A7,
             lRp,lMp,ldpc,lpt,ltauc0,lfc]

ndim = len(pp_names)

# load dynesty results (written by rfast_retrieve_nested.py)
with h5py.File(dirout+fnr+'_nested_results.h5','r') as hf:
    raw_samples = hf['samples'][:]
    logwt       = hf['logwt'][:]
    logl        = hf['logl'][:]
    logz        = hf['logz'][:]
    logzerr     = hf['logzerr'][:]

weights   = np.exp(logwt - logz[-1])
weights  /= np.sum(weights)
samples   = dynesty.utils.resample_equal(raw_samples, weights)  # equally-weighted posterior

print('Final ln(Z) = {:.3f} +/- {:.3f}'.format(logz[-1], logzerr[-1]))

import dynesty.plotting as dyplot

with open(dirout+fnr+'_results.pkl','rb') as fpkl:
    dynesty_results = pickle.load(fpkl)

fig, axes = dyplot.runplot(dynesty_results)
fig.savefig('corner_plots/convergence_runplot.png', format='png', bbox_inches='tight', dpi=150)
plt.close(fig)

# reduced chi-squared at the maximum-likelihood dead point
logl_max = np.amax(logl)
pos_max  = np.argmax(logl)
print("Reduced chi-squared: ", -2*logl_max/(albedo.shape[0]-ndim))

# if doing center-log ratio, transform back to mixing ratio
if clr:
    gind = []
    xi   = samples[:,gind]
    clrs = np.sum(np.exp(xi),axis=1) + np.exp(-np.sum(xi,axis=1))
    clrs = np.repeat(clrs[:,np.newaxis], len(gind), axis=1)
    samples[:,gind] = np.log10(np.divide(np.exp(samples[:,gind]),clrs))

# corner plot
fig = corner.corner(samples, quantiles=[0.16, 0.5, 0.84], show_titles=True,
                     color='black', labels=pp_names, truths=pp_truths)
fig.savefig('corner_plots/corner_pp.png', format='png', bbox_inches='tight')
plt.close(fig)

os.makedirs('albedo_parameters', exist_ok=True)
os.makedirs('spectra', exist_ok=True)

albedo_param_idx   = [7, 8, 9, 10, 11, 12, 13, 14]   # v0..v3,lam1,lam2 columns in `samples`
albedo_param_names = ['v0', 'v1L', 'v1R', 'v2L', 'v2R', 'v3', 'lam1', 'lam2']
albedo_param_truths = [v0_t, v1L_t, v1R_t, v2L_t, v2R_t, v3_t, A6, A7]

numSamples_alb = min(1000, samples.shape[0])
sub_idx = np.random.choice(samples.shape[0], size=numSamples_alb, replace=False)

sample_surfAlb = np.zeros((numSamples_alb, len(lam_hr)))
for i, row in enumerate(samples[sub_idx][:, albedo_param_idx]):
    v0_i,v1L_i,v1R_i,v2L_i,v2R_i,v3_i,lam1_i,lam2_i = row
    a1_i,b1_i,a2_i,b2_i,a3_i,b3_i = knots_to_slopeint(v0_i,v1L_i,v1R_i,v2L_i,v2R_i,v3_i,lam1_i,lam2_i)
    sample_surfAlb[i, :] = surfalb([a1_i,b1_i,a2_i,b2_i,a3_i,b3_i,lam1_i,lam2_i], lam_hr)

# 95% CI band

#import true surface 

true_surface = pd.read_csv('surface_par.csv', delim_whitespace = True)
ci_lower_alb, ci_mid_alb, ci_upper_alb = np.percentile(sample_surfAlb, [2.5, 50, 97.5], axis=0)

fig, ax = plt.subplots()
ax.fill_between(lam_hr, ci_upper_alb, ci_lower_alb, alpha=0.6, label='95% CI')
ax.plot(lam_hr, ci_mid_alb, color='blue', label='Median')
ax.plot(true_surface.col0, true_surface.col1, color = 'palevioletred', label = '15% veg surface')
ax.set_ylabel('Albedo')
ax.set_xlabel(r'Wavelength ($\mu$m)')
ax.grid(alpha=0.5)
ax.legend()
fig.savefig('albedo_parameters/surface_albedo_ci.png', format='png', bbox_inches='tight', dpi=300)
plt.close(fig)

ascii.write(Table([lam_hr, ci_mid_alb, ci_upper_alb, ci_lower_alb],
                   names=['lam', 'ci_mid', 'ci_upper', 'ci_lower']),
            'spectra/linear_surface.csv', format='fixed_width', overwrite=True)

# one corner plot per individual albedo parameter
for name, idx, truth in zip(albedo_param_names, albedo_param_idx, albedo_param_truths):
    fig = corner.corner(samples[:, idx].reshape(-1, 1), quantiles=[0.16, 0.5, 0.84],
                         show_titles=True, color='black', labels=[name], truths=[truth])
    fig.savefig(f'albedo_parameters/{name}.png', format='png', bbox_inches='tight', dpi=300)
    plt.close(fig)

# posterior on the discontinuity (jump) at each breakpoint
v0_all, v1L_all, v1R_all, v2L_all, v2R_all, v3_all, lam1_all, lam2_all = \
    [samples[:, i] for i in albedo_param_idx]

disc_lam1 = v1R_all - v1L_all  # jump at segment 1->2
disc_lam2 = v2R_all - v2L_all  # jump at segment 2->3

for disc, tag in [(disc_lam1, 'lam1'), (disc_lam2, 'lam2')]:
    plt.figure()
    plt.hist(disc, bins=100, histtype='step', color='black', density=True)
    plt.xlabel(f'Discontinuity at {tag}')
    plt.ylabel('Density')
    plt.savefig(f'albedo_parameters/discontinuity_{tag}.png', format='png', bbox_inches='tight', dpi=300)
    plt.close()
    ascii.write(Table([disc], names=[f'disc_{tag}']),
                f'albedo_parameters/disc_{tag}.csv', format='fixed_width', overwrite=True)

ascii.write(Table([lam1_all], names = ['edge_lam']), 'albedo_parameters/lam1.csv', format = 'fixed_width', overwrite = True)
ascii.write(Table([lam2_all], names = ['edge_lam']), 'albedo_parameters/lam2.csv', format = 'fixed_width', overwrite = True)

# best-fit model and residuals

gp = -1  # reverts to using Mp if gp not retrieved

lfN2,lfO2,lfH2O,lfO3,lfCO2,lfCO,lfCH4,v0_bf,v1L_bf,v1R_bf,v2L_bf,v2R_bf,v3_bf,lam1_bf,lam2_bf,\
    lRp,lMp,ldpc,lpt,ltauc0,lfc = raw_samples[pos_max]

pmax_bf = 10**lfN2+10**lfO2+10**lfH2O+10**lfO3+10**lfCO2+10**lfCO+10**lfCH4
fN2,fO2,fH2O,fO3,fCO2,fCO,fCH4 = (10**lfN2/pmax_bf,10**lfO2/pmax_bf,10**lfH2O/pmax_bf,
                                   10**lfO3/pmax_bf,10**lfCO2/pmax_bf,10**lfCO/pmax_bf,10**lfCH4/pmax_bf)
Rp,Mp,fc,dpc,pt,tauc0 = 10**lRp,10**lMp,10**lfc,10**ldpc,10**lpt,10**ltauc0

f0[species_r=='n2'], f0[species_r=='o2'], f0[species_r=='h2o'] = fN2, fO2, fH2O
f0[species_r=='o3'], f0[species_r=='co2'],f0[species_r=='co']  = fO3, fCO2, fCO
f0[species_r=='ch4'] = fCH4

tpars_bf = tiso
A0,A1,A2,A3,A4,A5 = knots_to_slopeint(v0_bf,v1L_bf,v1R_bf,v2L_bf,v2R_bf,v3_bf,lam1_bf,lam2_bf)
A6,A7 = lam1_bf,lam2_bf
Apars_bf = A0,A1,A2,A3,A4,A5,A6,A7
cpars_bf = pt,dpc,tauc0

x0 = f0,pmax_bf,Rp,Mp,gp,Apars_bf,tpars_bf,opars,cpars_bf,fc,a,alpha,mb,rayb
y  = lam_hr,pmin,Ngas,mmw0,nu0,em,Ts,Rs,ray0,gasid,ncia,ciaid,species_l,species_c,\
     Rpi,sigma_interp,cia_interp,kern,ray,ref,cld,sct,phfc,fixp,pf,fixt,tf,mmrr,\
     p10,fp10,src,threeD,fntmp,skptmp,colt,colpt,psclt,species_r,fnatm,skpatm,\
     colr,colpr,psclr,Nlev

if (src == 'diff' or src == 'scnd' or src == 'cmbn' or src == 'phas'):
    ylab = 'Albedo'
if (src == 'thrm'):
    ylab = r'Specific flux (W/m$^2$/${\rm \mu}$m)'
if (src == 'trns'):
    ylab = r'Transit depth'

from rfast_retrieve_nested import Fx

plt.scatter(lam, albedo, s=12, c='palevioletred')
plt.errorbar(lam, albedo, yerr=err, fmt='.k')
plt.plot(lam, Fx(x0,y), color='black')
plt.ylabel(ylab)
plt.xlabel(r'Wavelength (' + u'\u03bc' + 'm)')
plt.savefig(dirout+fnr+'_bestfit.png',format='png',bbox_inches='tight')
plt.close()

plt.errorbar(lam, albedo-Fx(x0,y), yerr=err, fmt=".k")
plt.ylabel(ylab)
plt.xlabel(r'Wavelength (' + u'\u03bc' + 'm)')
plt.savefig(dirout+fnr+'_residuals.png',format='png',bbox_inches='tight')
plt.close()

# parameter summary table
mean = np.zeros(len(pp_names))
std  = np.zeros([2,len(pp_names)])
for i in range(len(pp_names)):
    prcnt    = np.percentile(samples[:,i], [16, 50, 84])
    mean[i]  = prcnt[1]
    std[0,i] = np.diff(prcnt)[0]
    std[1,i] = np.diff(prcnt)[1]

colnames = ['Parameter','Input','Mean','- sig','+ sig']
data_out = Table([pp_names,pp_truths,mean,std[0,:],std[1,:]],names=colnames)
ascii.write(data_out,dirout+fnr+'.tab',format='fixed_width',overwrite=True)

with open(dirout+fnr+'_evidence.txt','w') as fev:
    fev.write('logz    = {:.6f}\n'.format(logz[-1]))
    fev.write('logzerr = {:.6f}\n'.format(logzerr[-1]))

print('Apars = ', Apars)
print('nlive (from retrieval config) = ', nwalkers)
