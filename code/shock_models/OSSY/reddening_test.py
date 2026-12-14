import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from astropy.io import fits
from extinction import calzetti00, remove, odonnell94, fitzpatrick99, fm07, ccm89

# https://arxiv.org/pdf/1206.1867.pdf
# L_int = Lobs * 10**(0.4 * A_lambda)

par = fits.open('OSSY_SDSS_parameters.fits')
par = par[1].data
obs = fits.open('OSSY_emission_observed_flux.fits')
obs = obs[1].data
intr = fits.open('OSSY_emission_flux_errors.fits')
intr = intr[1].data

keySDSS = pd.read_csv('../../../../../SDSS_data/sdss_key.txt')
SDSSIDs = []

for name in keySDSS['SDSS_Name']:
	plate_id, mjd, fiber_id = name.split('-')
	SDSSIDs.append(par[(par['PLATE']==plate_id) & (par['MJD']==mjd) & (par['FIBERID']==fiber_id)]['SDSS_ID'])


for ID in SDSSIDs:
	if ID.size > 0:
		obs_gal = obs[obs['SDSS_ID'] == ID]
		intr_gal = intr[intr['SDSS_ID'] == ID]
		E_B_V = intr_gal['EBV_GAS']
		A_V = 4.05 * E_B_V
		print(remove(ccm89(np.array([5007.]), A_V, 3.1), obs_gal['OBS_OIII_5006']),
			intr_gal['OIII_5006'])