import matplotlib.pyplot as plt
import numpy as np
import math
import pandas as pd

from astropy.io import fits
import astropy.units as u
from specutils import Spectrum1D, SpectralRegion
from specutils.fitting import fit_generic_continuum, fit_lines
from astropy.cosmology import FlatLambdaCDM
import sys, os, math
from astropy.io import ascii
from scipy.optimize import curve_fit
import seaborn as sns
sns.set(style="ticks")
sns.set_palette("Dark2")
sns.set_context("paper")
import warnings
import traceback
warnings.filterwarnings("ignore")
font = {'weight': 'normal',
        'pad': 5,
        'size': 10}

"""
df = pd.read_csv("final_emission_lines_flux.csv")

spog_flux, S02_flux, spog_flux_err, S02_flux_err = [], [], [], []
name = ['1-0 S(1)', '2-1 S(1)', '1-0 S(2)', '1-0 S(0)', '1-0 S(3)', '1-0 Q(3)', 'Br_gamma', 'Fe_II', 'Pa_beta', 'P_II']
names_err = ['1-0 S(1)_err', '2-1 S(1)_err', '1-0 S(2)_err', '1-0 S(0)_err', '1-0 S(3)_err', '1-0 Q(3)_err', 'Br_gamma_err', 'Fe_II_err', 'Pa_beta_err', 'P_II_err']

for i in name:
	spog_flux.append(float(df[df['name'] == 'spog33337'][i]))

for i in name:
	S02_flux.append(float(df[df['name'] == 'S02'][i]))

for i in names_err:
	spog_flux_err.append(df[df['name'] == 'spog33337'][i].values[0])

for i in names_err:
	S02_flux_err.append(df[df['name'] == 'S02'][i].values[0])

print("Emission Line, S02, S02_err, spog33337, spog33337_err")
for i in range(len(name)):
	if S02_flux_err[i] != 'upp' and spog_flux_err[i] != 'upp':
		print("{0:}, {1:.2e}, {2:.2e}, {3:.2e}, {4:.2e}".format(name[i], float(S02_flux[i]), float(S02_flux_err[i]), float(spog_flux[i]), float(spog_flux_err[i])))
	elif S02_flux_err[i] == 'upp' and spog_flux_err[i] != 'upp':
		print("{0:}, {1:.2e}, {2}, {3:.2e}, {4:.2e}".format(name[i], float(S02_flux[i]), S02_flux_err[i], float(spog_flux[i]), float(spog_flux_err[i])))
	elif S02_flux_err[i] !='upp' and spog_flux_err[i] == 'upp':
		print("{0:}, {1:.2e}, {2:.2e}, {3:.2e}, {4}".format(name[i], float(S02_flux[i]), float(S02_flux_err[i]), float(spog_flux[i]), spog_flux_err[i]))
	else:
		print("{0:}, {1:.2e}, {2}, {3:.2e}, {4}".format(name[i], float(S02_flux[i]), S02_flux_err[i], float(spog_flux[i]), spog_flux_err[i]))

print("Emission Line, Spog3337 Error, S02 Error")
for i in range(len(spog_flux)):
	if (not np.isnan(spog_flux[i])) and (not np.isnan(S02_flux[i])):
		if ((spog_flux_err[i] == 'upp') and (S02_flux_err[i] != 'upp')):
			plt.errorbar(spog_flux[i], S02_flux[i], yerr=float(S02_flux_err[i]), label=name[i], xuplims=True)
		elif (spog_flux_err[i] != 'upp') and (S02_flux_err[i] == 'upp'):
			plt.errorbar(spog_flux[i], S02_flux[i], xerr=float(spog_flux_err[i]), label=name[i], uplims=True)
		elif (spog_flux_err[i] != 'upp') and (S02_flux_err[i] != 'upp'):
			plt.errorbar(spog_flux[i], S02_flux[i], yerr=float(S02_flux_err[i]), xerr=float(spog_flux_err[i]), label=name[i])
		else:
			plt.errorbar(spog_flux[i], S02_flux[i], xuplims=True, uplims=True, label=name[i])

plt.xlabel("spog3337 flux")
plt.ylabel("S02 flux")
plt.legend()
plt.xscale('log')
plt.yscale('log')
plt.show()
"""

datadir = '/home/akshat/Research/FIRE_PSB_Data/ETGs/data/heating/'
z = 0.0231
zp1 = z+1
spog_spec = fits.open(datadir+'spog33337_F.fits')
spog_E_spec = fits.open(datadir+'spog33337_E.fits')
S02_spec = fits.open(datadir+'S02_F.fits')
S02_E_spec = fits.open(datadir+'S02_E.fits')

wave_spog = 10**(np.arange(spog_spec[0].header['NAXIS1'])*spog_spec[0].header['CDELT1']+spog_spec[0].header['CRVAL1'])
wave_spog_E = 10**(np.arange(spog_E_spec[0].header['NAXIS1'])*spog_E_spec[0].header['CDELT1']+spog_E_spec[0].header['CRVAL1'])
wave_S02 = 10**(np.arange(S02_spec[0].header['NAXIS1'])*S02_spec[0].header['CDELT1']+S02_spec[0].header['CRVAL1'])
wave_S02_E = 10**(np.arange(S02_E_spec[0].header['NAXIS1'])*S02_E_spec[0].header['CDELT1']+S02_E_spec[0].header['CRVAL1'])

wave_spog = wave_spog/zp1
wave_spog_E = wave_spog_E/zp1
wave_S02 = wave_S02/zp1
wave_S02_E = wave_S02_E/zp1

flux_spog = spog_spec[0].data
flux_spog_E = spog_E_spec[0].data
flux_S02 = S02_spec[0].data
flux_S02_E = S02_E_spec[0].data

plt.plot(wave_spog, flux_spog, label="Spog33337")
plt.plot(wave_S02, flux_S02, label="S02")
plt.plot(wave_spog, (flux_spog/flux_spog_E**2) + (flux_S02/flux_S02**2), label="S02+Spog33337")
plt.xlabel("Wavelength (in Angstrom)")
plt.ylabel("Flux (in erg/s/cm^2)")
plt.legend()
plt.show()