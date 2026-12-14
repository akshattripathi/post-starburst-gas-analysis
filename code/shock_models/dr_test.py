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

# DR8
sdss_dir = '/home/akshat/Research/SDSS_data/'
data_line = Table.read(sdss_dir + 'galSpecLine-dr8.fits')
data_line = data_line.to_pandas()
data_info = Table.read(sdss_dir + 'galSpecInfo-dr8.fits')
data_info.remove_columns(['PHOTOID', 'PLUG_MAG', 'SPECTRO_MAG', 'KCOR_MAG', 'KCOR_MODEL_MAG'])
data_info = data_info.to_pandas()


# DR17
dr17_dir = sdss_dir + 'sdss_fits/'

sdss_key = pd.read_csv(sdss_dir + 'sdss_key.txt')
objs = sdss_key['SDSS_Name']
com_name = sdss_key['Name']
common_name = []


OIII_5007, OIII_4363 = [], []
SII_6731, SII_6717 = [], []

OIII_5007_DR17, OIII_4363_DR17 = [], []
SII_6730_DR17, SII_6716_DR17 = [], []

for index, obj in enumerate(objs):
	common_name.append(com_name[index])
	plate_id = obj.split('-')[0]
	mjd = obj.split('-')[1]
	fiber_id = obj.split('-')[2]
	# DR8
	data = data_line[(data_line['PLATEID']==int(plate_id)) & (data_line['MJD'] == int(mjd)) & (data_line['FIBERID'] == int(fiber_id))]
	meta_data = data_info[(data_line['PLATEID']==int(plate_id)) & (data_line['MJD'] == int(mjd)) & (data_line['FIBERID'] == int(fiber_id))]
	# Uncomment to check if all flux values are reliable
	#reliable_check = data_info[(data_line['PLATEID']==int(plate_id)) & (data_line['MJD'] == int(mjd)) & (data_line['FIBERID'] == int(fiber_id))]
	#print(int(reliable_check['RELIABLE']))
	OIII_5007.append([data['OIII_5007_FLUX'], data['OIII_5007_FLUX_ERR']])
	OIII_4363.append([data['OIII_4363_FLUX'], data['OIII_4363_FLUX_ERR']])
	SII_6731.append([data['SII_6731_FLUX'], data['SII_6731_FLUX_ERR']])
	SII_6717.append([data['SII_6717_FLUX'], data['SII_6717_FLUX_ERR']])
	# DR17
	dr17_data = fits.open(dr17_dir+get_fits_name(plate_id, mjd, fiber_id))
	dataInfo = dr17_data[0].header
	z = dr17_data[2].data['Z'][0]
	print("{0} & {1:.5f} & {2:.5f} & {3} & {4} & {5} & {6:.5f} \\nisht".format(com_name[index], 
		float(meta_data['RA']), float(meta_data['DEC']), plate_id, mjd, fiber_id, float(meta_data['Z'])))
	dr17_data = dr17_data[3].data
	OIII_5007_DR17.append([dr17_data[dr17_data['LINENAME'] == '[O_III] 5007']['LINEAREA'][0], dr17_data[dr17_data['LINENAME'] == '[O_III] 5007']['LINEAREA_ERR'][0]])
	OIII_4363_DR17.append([dr17_data[dr17_data['LINENAME'] == '[O_III] 4363']['LINEAREA'][0], dr17_data[dr17_data['LINENAME'] == '[O_III] 4363']['LINEAREA_ERR'][0]])
	SII_6730_DR17.append([dr17_data[dr17_data['LINENAME'] == '[S_II] 6730']['LINEAREA'][0], dr17_data[dr17_data['LINENAME'] == '[S_II] 6730']['LINEAREA_ERR'][0]])
	SII_6716_DR17.append([dr17_data[dr17_data['LINENAME'] == '[S_II] 6716']['LINEAREA'][0], dr17_data[dr17_data['LINENAME'] == '[S_II] 6716']['LINEAREA_ERR'][0]])

fig = plt.figure(figsize=(12,12))
ax = fig.add_subplot(111)

#DR17, DR8 = 0, 0
for i in range(len(OIII_5007)):
	"""
	dr8_lead, dr17_lead = 0, 0
	if SII_6716_DR17[i][0]<=0 or SII_6716_DR17[i][1]<=0:
		dr17_lead = 0
	else:
		dr17_lead = 1
	if SII_6717[i][0].values[0]<=0 or SII_6717[i][1].values[0]<=0:
		dr8_lead = 0
	else:
		if dr17_lead == 0:
			dr8_lead = 1
		dr17_lead = 0

	DR17 += dr17_lead
	DR8 += dr8_lead
	"""
	if SII_6716_DR17[i][0] < 0 or SII_6716_DR17[i][1] < 0 or SII_6717[i][0].values[0] < 0 or SII_6717[i][1].values[0] < 0:
		continue
	else:
		SII_6716_SNR_DR17 = (SII_6716_DR17[i][0]/SII_6716_DR17[i][1])
		SII_6717_SNR = (SII_6717[i][0].values[0]/SII_6717[i][1].values[0])
		SII_6717_FLUX = SII_6717[i][0].values[0]
		SII_6716_FLUX_DR17 = SII_6716_DR17[i][0]
		if (SII_6716_SNR_DR17 > 3) and (SII_6717_SNR > 3):
			ax.scatter(SII_6716_FLUX_DR17, SII_6717_FLUX, c='b')
		elif (SII_6716_SNR_DR17 < 3) and (SII_6717_SNR < 3):
			ax.errorbar(SII_6716_FLUX_DR17, SII_6717_FLUX, fmt='.', c='b', yerr=0.1*SII_6717_FLUX, uplims=True, xuplims=True)

	"""
	OIII_5007_SNR_DR17 = OIII_5007_DR17[i][0]/OIII_5007_DR17[i][1]
	OIII_5007_SNR = OIII_5007[i][0].values[0]/OIII_5007[i][1].values[0]
	if (OIII_5007_SNR_DR17 > 3) and (OIII_5007_SNR > 3):
		ax.scatter(i, OIII_5007_SNR_DR17-OIII_5007_SNR, c='r', label='[OIII] 5007')
	elif (OIII_5007_SNR_DR17 < 3) and (OIII_5007_SNR < 3):
		ax.errorbar(i, OIII_5007_SNR_DR17, fmt='.', c='r', yerr=0.1*OIII_5007_SNR_DR17, label='DR17', uplims=True)
		ax.errorbar(i+0.2, OIII_5007_SNR, fmt='D', c='r', yerr=0.1*OIII_5007_SNR, label='DR8', uplims=True)
	#elif (OIII_5007_DR17[i][1] != -1) and (OIII_5007[i][1] == -1):
	#	print("[OIII]5007 DR17 Detected! "+common_name[i])
	#elif (OIII_5007_DR17[i][1] == -1) and (OIII_5007[i][1] != -1):
	#	print("[OIII]5007 DR8 Detected! "+common_name[i])
	
	OIII_4363_SNR_DR17 = (OIII_4363_DR17[i][0]/OIII_4363_DR17[i][1])
	OIII_4363_SNR = (OIII_4363[i][0].values[0]/OIII_4363[i][1].values[0])
	if (OIII_4363_SNR_DR17 > 3) and (OIII_4363_SNR > 3):
		ax.scatter(i, OIII_4363_SNR_DR17-OIII_4363_SNR, c='b', label='[OIII] 4363')
	elif (OIII_4363_SNR_DR17 < 3) and (OIII_4363_SNR < 3):
		ax.errorbar(i, OIII_4363_SNR_DR17, fmt='.', c='b', yerr=0.1*OIII_4363_SNR_DR17, label='DR17', uplims=True)
		ax.errorbar(i+0.2, OIII_4363_SNR, fmt='D', c='b', yerr=0.1*OIII_4363_SNR, label='DR8', uplims=True)
	#elif (OIII_4363_DR17[i][1] != -1) and (OIII_4363[i][1] == -1):
	#	print("[OIII]4363 DR17 Detected! "+common_name[i])
	#elif (OIII_4363_DR17[i][1] == -1) and (OIII_4363[i][1] != -1):
	#	print("[OIII]4363 DR8 Detected! "+common_name[i])
	#	print(OIII_4363[i][1]/OIII_4363[i][0])

	SII_6730_SNR_DR17 = SII_6730_DR17[i][0]/SII_6730_DR17[i][1]
	SII_6731_SNR = SII_6731[i][0].values[0]/SII_6731[i][1].values[0]
	if (SII_6730_SNR_DR17 > 3) and (SII_6731_SNR > 3):
		ax.scatter(i, (SII_6730_SNR_DR17)-(SII_6731_SNR), c='g', label='[SII] 6730')
	elif (SII_6730_SNR_DR17 < 3) and (SII_6731_SNR < 3):
		ax.errorbar(i, SII_6730_SNR_DR17, fmt='.', c='g', yerr=0.1*SII_6730_SNR_DR17, label='DR17', uplims=True)
		ax.errorbar(i+0.2, SII_6731_SNR, fmt='D', c='g', yerr=0.1*SII_6731_SNR, label='DR8', uplims=True)
	#elif (SII_6730_DR17[i][1] != -1) and (SII_6731[i][1] == -1):
	#	print("[SII]6730 DR17 Detected! "+common_name[i])
	#elif (SII_6730_DR17[i][1] == -1) and (SII_6731[i][1] != -1):
	#	print("[SII]6730 DR8 Detected! "+common_name[i])

	SII_6716_SNR_DR17 = (SII_6716_DR17[i][0]/SII_6716_DR17[i][1])
	SII_6717_SNR = SII_6717[i][0].values[0]/SII_6717[i][1].values[0]
	if (SII_6716_SNR_DR17 > 3) and (SII_6717_SNR > 3):
		ax.scatter(i, SII_6716_SNR_DR17-SII_6717_SNR, c='purple', label='[SII] 6717')
	elif (SII_6716_SNR_DR17 < 3) and (SII_6717_SNR < 3):
		ax.errorbar(i, SII_6716_SNR_DR17, fmt='.', c='purple', yerr=0.1*SII_6716_SNR_DR17, label='DR17', uplims=True)
		ax.errorbar(i+0.2, SII_6717_SNR, fmt='D', c='purple', yerr=0.1*SII_6717_SNR, label='DR8', uplims=True)
	#elif (SII_6730_DR17[i][1] != -1) and (SII_6731[i][1] == -1):
	#	print("[SII]6716 DR17 Detected! "+common_name[i])
	#lif (SII_6730_DR17[i][1] == -1) and (SII_6731[i][1] != -1):
	#	print("[SII]6716 DR8 Detected! "+common_name[i])

#print(DR17, DR8)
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
"""
#ax.set_ylabel('Flux')
#ax.set_xlabel('Index')
ax.plot(np.arange(min(np.array(SII_6716_DR17)[:,0]), max(np.array(SII_6716_DR17)[:,0])), np.arange(min(np.array(SII_6716_DR17)[:,0]), max(np.array(SII_6716_DR17)[:,0])))
ax.set_xlabel('DR17')
ax.set_ylabel('DR8')
ax.set_title('DR17 vs. DR8 Values Comparison')
plt.show()