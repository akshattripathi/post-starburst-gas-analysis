from astropy.table import Table
from astropy.io import fits
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib
import os
import warnings
warnings.filterwarnings("ignore")
params = {'mathtext.default': 'sf', 'font.size':18}
matplotlib.rcParams.update(params)

def get_flux(flux, err):
	flux = float(flux)
	err = float(err)
	if flux < 0 or err < 0 or flux==0:
		return [float("nan"), float("nan")]
	elif np.abs(flux)/np.abs(err) < 3:
		return [3*err, -1]
	else:
		return [flux, err]

def get_fits_name(plateid, mjd, fiberid):
	plateid_f = '0'*(4 - len(str(plateid))) + str(plateid)
	mjd_f = '0'*(5 - len(str(mjd))) + str(mjd)
	fiberid_f = '0'*(4 - len(str(fiberid))) + str(fiberid)
	return "spec-{0}-{1}-{2}.fits".format(plateid_f, mjd_f, fiberid_f)

sdss_dir = '/home/akshat/Research/SDSS_data/'
dr17_dir = sdss_dir + 'sdss_fits/'

ossy = fits.open("OSSY/OSSY_emission_observed_flux.fits")
ossy_par = fits.open("OSSY/OSSY_SDSS_parameters.fits")
ossy = ossy[1].data
ossy_par = ossy_par[1].data

sdss_key = pd.read_csv(sdss_dir + 'sdss_key.txt')
objs = sdss_key['SDSS_Name']
com_name = sdss_key['Name']
common_name = []

OIII_5007, OIII_4363 = [], []
SII_6730, SII_6716 = [], []

OIII_5006_OSSY, OIII_4363_OSSY = [], []
SII_6730_OSSY, SII_6716_OSSY = [], []

for index, obj in enumerate(objs):
	common_name.append(com_name[index])
	plate_id = obj.split('-')[0]
	mjd = obj.split('-')[1]
	fiber_id = obj.split('-')[2]

	# DR17
	dr17_data = fits.open(dr17_dir+get_fits_name(plate_id, mjd, fiber_id))
	dr17_data = dr17_data[3].data

	OIII_5007.append([dr17_data[dr17_data['LINENAME'] == '[O_III] 5007']['LINEAREA'][0], dr17_data[dr17_data['LINENAME'] == '[O_III] 5007']['LINEAREA_ERR'][0]])
	OIII_4363.append([dr17_data[dr17_data['LINENAME'] == '[O_III] 4363']['LINEAREA'][0], dr17_data[dr17_data['LINENAME'] == '[O_III] 4363']['LINEAREA_ERR'][0]])
	SII_6730.append([dr17_data[dr17_data['LINENAME'] == '[S_II] 6730']['LINEAREA'][0], dr17_data[dr17_data['LINENAME'] == '[S_II] 6730']['LINEAREA_ERR'][0]])
	SII_6716.append([dr17_data[dr17_data['LINENAME'] == '[S_II] 6716']['LINEAREA'][0], dr17_data[dr17_data['LINENAME'] == '[S_II] 6716']['LINEAREA_ERR'][0]])

	# OSSY
	try:
		SDSS_ID = ossy_par[(ossy_par['PLATE']==plate_id) & (ossy_par['MJD']==mjd) & (ossy_par['FIBERID']==fiber_id)]['SDSS_ID'][0]
	except:
		if plate_id=='480' and mjd=='51989' and fiber_id=='580':
			plate_id, mjd, fiber_id = '481', '51908', '324'
		elif plate_id=='413' and mjd=='51821' and fiber_id=='231':
			plate_id, mjd, fiber_id = '413', '51929', '238'
		elif plate_id=='413' and mjd=='51821' and fiber_id=='102':
			plate_id, mjd, fiber_id = '413', '51929', '105'
		elif plate_id=='2951' and mjd=='54592' and fiber_id=='447':
			plate_id, mjd, fiber_id = '1822', '53172', '171'
		SDSS_ID = ossy_par[(ossy_par['PLATE']==plate_id) & (ossy_par['MJD']==mjd) & (ossy_par['FIBERID']==fiber_id)]['SDSS_ID'][0]
	ossy_gal = ossy[ossy['SDSS_ID'] == SDSS_ID]
	
	OIII_5006_OSSY.append([ossy_gal['OBS_OIII_5006'][0], ossy_gal['AON_OIII_5006'][0]])
	OIII_4363_OSSY.append([ossy_gal['OBS_OIII_4363'][0], ossy_gal['AON_OIII_4363'][0]])
	SII_6730_OSSY.append([ossy_gal['OBS_SII_6730'][0], ossy_gal['AON_SII_6730'][0]])
	SII_6716_OSSY.append([ossy_gal['OBS_SII_6716'][0], ossy_gal['AON_SII_6716'][0]])

fig = plt.figure(figsize=(12,12))
ax = fig.add_subplot(111)
for i in range(len(OIII_4363)):
	if OIII_4363_OSSY[i][0] < 0 or OIII_4363_OSSY[i][1] < 0 or OIII_4363[i][0] < 0 or OIII_4363[i][1] < 0:
		continue
	else:
		SNR_DR17 = (OIII_4363[i][0]/OIII_4363[i][1])
		SNR_OSSY = (OIII_4363_OSSY[i][0]/OIII_4363_OSSY[i][1])
		FLUX_DR17 = OIII_4363[i][0]
		FLUX_OSSY = OIII_4363_OSSY[i][0]
		if (SNR_DR17 > 3) and (SNR_OSSY > 3):
			ax.scatter(FLUX_DR17, FLUX_OSSY, c='b')
		elif (SNR_DR17 < 3) and (SNR_OSSY < 3):
			ax.errorbar(FLUX_DR17, FLUX_OSSY, fmt='.', c='b', yerr=0.1*FLUX_OSSY, uplims=True, xuplims=True)
	"""
	OIII_5007_SNR_DR17 = OIII_5007[i][0]/OIII_5007[i][1]
	OIII_5007_SNR = OIII_5006_OSSY[i][0]/OIII_5006_OSSY[i][1]
	if (OIII_5007_SNR_DR17 > 3) and (OIII_5007_SNR > 3):
		ax.scatter(i, OIII_5007_SNR_DR17-OIII_5007_SNR, c='r', label='[OIII] 5007')
	elif (OIII_5007_SNR_DR17 < 3) and (OIII_5007_SNR < 3):
		ax.errorbar(i, OIII_5007_SNR_DR17, fmt='.', c='r', yerr=0.1*OIII_5007_SNR_DR17, label='DR17', uplims=True)
		ax.errorbar(i+0.2, OIII_5007_SNR, fmt='D', c='r', yerr=0.1*OIII_5007_SNR, label='OSSY', uplims=True)
	elif (OIII_5007_SNR_DR17 > 3) and (OIII_5007_SNR < 3):
		print("[OIII]5007 DR17 Detected! "+common_name[i])
	elif (OIII_5007_SNR_DR17 < 3) and (OIII_5007_SNR > 3):
		print("[OIII]5007 OSSY Detected! "+common_name[i])
	
	OIII_4363_SNR_DR17 = (OIII_4363[i][0]/OIII_4363[i][1])
	OIII_4363_SNR = (OIII_4363_OSSY[i][0]/OIII_4363_OSSY[i][1])
	if (OIII_4363_SNR_DR17 > 3) and (OIII_4363_SNR > 3):
		ax.scatter(i, OIII_4363_SNR_DR17-OIII_4363_SNR, c='b', label='[OIII] 4363')
	elif (OIII_4363_SNR_DR17 < 3) and (OIII_4363_SNR < 3):
		ax.errorbar(i, OIII_4363_SNR_DR17, fmt='.', c='b', yerr=0.1*OIII_4363_SNR_DR17, label='DR17', uplims=True)
		ax.errorbar(i+0.2, OIII_4363_SNR, fmt='D', c='b', yerr=0.1*OIII_4363_SNR, label='OSSY', uplims=True)
	elif (OIII_4363_SNR_DR17 > 3) and (OIII_4363_SNR < 3):
		print("[OIII]4363 DR17 Detected! "+common_name[i])
	elif (OIII_4363_SNR_DR17 < 3) and (OIII_4363_SNR > 3):
		print("[OIII]4363 OSSY Detected! "+common_name[i])

	SII_6730_SNR_DR17 = SII_6730[i][0]/SII_6730[i][1]
	SII_6731_SNR = SII_6730_OSSY[i][0]/SII_6730_OSSY[i][1]
	if (SII_6730_SNR_DR17 > 3) and (SII_6731_SNR > 3):
		ax.scatter(i, (SII_6730_SNR_DR17)-(SII_6731_SNR), c='g', label='[SII] 6730')
	elif (SII_6730_SNR_DR17 < 3) and (SII_6731_SNR < 3):
		ax.errorbar(i, SII_6730_SNR_DR17, fmt='.', c='g', yerr=0.1*SII_6730_SNR_DR17, label='DR17', uplims=True)
		ax.errorbar(i+0.2, SII_6731_SNR, fmt='D', c='g', yerr=0.1*SII_6731_SNR, label='OSSY', uplims=True)
	elif (SII_6730_SNR_DR17 > 3) and (SII_6731_SNR < 3):
		print("[SII]6730 DR17 Detected! "+common_name[i])
	elif (SII_6730_SNR_DR17 < 3) and (SII_6731_SNR > 3):
		print("[SII]6731 OSSY Detected! "+common_name[i])

	SII_6716_SNR_DR17 = (SII_6716[i][0]/SII_6716[i][1])
	SII_6717_SNR = SII_6716_OSSY[i][0]/SII_6716_OSSY[i][1]
	if (SII_6716_SNR_DR17 > 3) and (SII_6717_SNR > 3):
		ax.scatter(i, SII_6716_SNR_DR17-SII_6717_SNR, c='purple', label='[SII] 6717')
	elif (SII_6716_SNR_DR17 < 3) and (SII_6717_SNR < 3):
		ax.errorbar(i, SII_6716_SNR_DR17, fmt='.', c='purple', yerr=0.1*SII_6716_SNR_DR17, label='DR17', uplims=True)
		ax.errorbar(i+0.2, SII_6717_SNR, fmt='D', c='purple', yerr=0.1*SII_6717_SNR, label='DR8', uplims=True)
	elif (SII_6716_SNR_DR17 > 3) and (SII_6731_SNR < 3):
		print("[SII]6717 DR17 Detected! "+common_name[i])
	elif (SII_6730_SNR_DR17 < 3) and (SII_6731_SNR > 3):
		print("[SII]6716 OSSY Detected! "+common_name[i])
	"""

#### FIX LEGEND ####
hand, labl = ax.get_legend_handles_labels()
handout = []
lablout = []
for h,l in zip(hand, labl):
    if l not in lablout:
        lablout.append(l)
        handout.append(h)
fig.legend(handout, lablout, bbox_to_anchor=[0.9, 0.87])
####################
ax.plot(np.arange(min(np.array(SII_6716)[:,0]), max(np.array(SII_6716)[:,0])), np.arange(min(np.array(SII_6716)[:,0]), max(np.array(SII_6716)[:,0])))
ax.set_xlabel('DR17 Flux')
ax.set_ylabel('OSSY Flux')
ax.set_title('[OIII] 4363 DR17 vs. OSSY Flux Comparison')
plt.show()