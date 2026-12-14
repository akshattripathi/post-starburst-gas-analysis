import numpy as np
from astropy.io import fits
import astropy.units as u
from specutils import Spectrum1D, SpectralRegion
from specutils.fitting import fit_generic_continuum, fit_lines
from astropy.cosmology import FlatLambdaCDM
from matplotlib import pyplot as plt
import seaborn as sns
import pandas as pd
import sys, os, math
from astropy.io import ascii
from scipy.optimize import curve_fit
sns.set(style="ticks")
sns.set_palette("Dark2")
sns.set_context("paper")
import warnings
import traceback
warnings.filterwarnings("ignore")
font = {'weight': 'normal',
        'pad': 5,
        'size': 20}

h2_lines_best = np.array([1.005, 1.094, 1.2570, 1.2818, 1.87561,
    1.8861, 1.944, 1.9576, 2.0338, 2.1218, 2.1654, 2.2235,
    2.4237, 2.2477])*1e4
h2_names_best = np.array(['Pa_delta', 'Pa_gamma', 'Fe_II', 'Pa_beta', 'Pa_alpha',
    'P_II', 'Br_delta', '1-0 S(3)', '1-0 S(2)', '1-0 S(1)', 'Br_gamma', '1-0 S(0)',
    '1-0 Q(3)', '2-1 S(1)'])

spec_file = 'R02_F.fits'
datadir = '/home/akshat/Research/FIRE_PSB_Data/ETGs/data/heating/'
spec = fits.open(datadir+spec_file)
zz = 0.036
zp1 = zz+1
flux = spec[0].data
wave = 10**(np.arange(spec[0].header['NAXIS1'])*spec[0].header['CDELT1']+spec[0].header['CRVAL1'])/zp1

# display the *main* NIR emission lines
one_wav = wave[np.where((wave >= 10000) & (wave <= 15000))]
one_flux = flux[np.where((wave >= 10000) & (wave <= 15000))]
two_wav = wave[np.where((wave >= 19000) & (wave <= 24000))]
two_flux = flux[np.where((wave >= 19000) & (wave <= 24000))]

plt.plot(one_wav, one_flux)
plt.axvline(x=h2_lines_best[2])
plt.axvline(x=h2_lines_best[3])
plt.show()

plt.plot(two_wav, two_flux)
plt.axvline(x=h2_lines_best[7])
plt.axvline(x=h2_lines_best[8])
plt.axvline(x=h2_lines_best[9])
plt.axvline(x=h2_lines_best[10])
plt.axvline(x=h2_lines_best[11])
plt.axvline(x=h2_lines_best[12])
plt.axvline(x=h2_lines_best[13])
plt.show()