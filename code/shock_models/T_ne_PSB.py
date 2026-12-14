from astropy.table import Table
from astropy.io import fits
from scipy.optimize import root_scalar
import pandas as pd
import numpy as np
import pyneb as pn
import matplotlib.pyplot as plt
import matplotlib
import warnings
warnings.filterwarnings("ignore")

params = {'mathtext.default': 'sf', 'font.size':25}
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

sdss_dir = '/home/akshat/Research/SDSS_data/'
data_line = Table.read(sdss_dir + 'galSpecLine-dr8.fits')
data_line = data_line.to_pandas()
data_info = Table.read(sdss_dir + 'galSpecInfo-dr8.fits')
data_info.remove_columns(['PHOTOID', 'PLUG_MAG', 'SPECTRO_MAG', 'KCOR_MAG', 'KCOR_MODEL_MAG'])
data_info = data_info.to_pandas()

sdss_key = pd.read_csv(sdss_dir + 'sdss_key.txt')
objs = sdss_key['SDSS_Name']
com_name = sdss_key['Name']
common_name = []

OIII_5007, OIII_4363 = [], []
SII_6731, SII_6717 = [], []

for index, obj in enumerate(objs):
	common_name.append(com_name[index])
	plate_id = obj.split('-')[0]
	mjd = obj.split('-')[1]
	fiber_id = obj.split('-')[2]
	data = data_line[(data_line['PLATEID']==int(plate_id)) & (data_line['MJD'] == int(mjd)) & (data_line['FIBERID'] == int(fiber_id))]
	# Uncomment to check if all flux values are reliable
	#reliable_check = data_info[(data_line['PLATEID']==int(plate_id)) & (data_line['MJD'] == int(mjd)) & (data_line['FIBERID'] == int(fiber_id))]
	#print(int(reliable_check['RELIABLE']))
	OIII_5007.append(get_flux(data['OIII_5007_FLUX'], data['OIII_5007_FLUX_ERR']))
	OIII_4363.append(get_flux(data['OIII_4363_FLUX'], data['OIII_4363_FLUX_ERR']))
	SII_6731.append(get_flux(data['SII_6731_FLUX'], data['SII_6731_FLUX_ERR']))
	SII_6717.append(get_flux(data['SII_6717_FLUX'], data['SII_6717_FLUX_ERR']))

"""
# Temperature vs. [OIII]5007/[OIII]4363 Ratio
def get_r(r, n_e, T):
    return ((7.9 * np.exp((3.29 * 10**4)/T))/(1 + ((4.5 * 10**(-4) * n_e)/(T**(1/2))))) - r

def get_T(T, n_e, r):
    return ((7.9 * np.exp((3.29 * 10**4)/T))/(1 + ((4.5 * 10**(-4) * n_e)/(T**(1/2))))) - r

T_OIII, r_T =  range(5000, 20000), {}

for n_e in [10**x for x in range(0, 7)]:
	R = []
	for T in T_OIII:
		try:
			R.append(root_scalar(get_r, args=(n_e, T), method='ridder', bracket=[-0.1, 10**8], maxiter=100000).root)
		except:
			R.append(root_scalar(get_r, args=(n_e, T), method='ridder', bracket=[1, 10**8], maxiter=100000).root)
	r_T[n_e] = R

for n_e in list(r_T.keys()):
	plt.plot(T_OIII, r_T[n_e], label='density={0:.2e}'.format(n_e))
plt.legend()
plt.title("[OIII] 5007/[OIII] 4363 vs T for Various Densities")
plt.xlabel("Temperature (in K)")
plt.ylabel("ratio")
plt.show()


# Density vs. [SII]6717/[SII]6731 Ratio
r_ne = {}
R = np.array(range(20, 150))/100

T_OIII = [10**x for x in range(0, 6)]

SII = pn.Atom('S', 2)
for T in T_OIII:
	n_e = []
	for r in R:
		n_e.append(SII.getTemDen(int_ratio=r, tem=T, to_eval='L(6716)/L(6731)'))
	r_ne[T] = n_e

for T in list(r_ne.keys()):
	plt.plot(r_ne[T], R, label='Temperature={0:.2e}'.format(T))

plt.legend()
plt.title("[SII] 6716/[SII] 6731 vs n_e for Various Temperatures")
plt.xlabel("Density (in cm-3)")
plt.ylabel("ratio")
plt.xscale('log')
plt.xlim([10**0, 10**5])
plt.show()
"""

# OSSY analysis
ossy_obs = fits.open("OSSY/OSSY_emission_observed_flux.fits")
ossy = fits.open("OSSY/OSSY_SDSS_parameters.fits")
sdss_key = pd.read_csv("../../../../SDSS_data/sdss_key.txt")

ossy_obs = ossy_obs[1].data
ossy = ossy[1].data

AON = []
for gal in sdss_key['Name']:
	mygal = sdss_key[sdss_key['Name'] == gal]
	PLATE = mygal['SDSS_Name'].values[0].split('-')[0]
	MJD = mygal['SDSS_Name'].values[0].split('-')[1]
	FIBERID = mygal['SDSS_Name'].values[0].split('-')[2]
	print(PLATE,MJD,FIBERID)
	try:
		SDSS_ID = ossy[(ossy['PLATE'] == PLATE) & (ossy['MJD'] == MJD) & (ossy['FIBERID'] == FIBERID)]['SDSS_ID'][0]
	except:
		continue
	mygal_obs = ossy_obs[ossy_obs['SDSS_ID'] == SDSS_ID]
	AON.append(mygal_obs['AON_OI_6363'][0])

#plt.title('6363 A/N')
#plt.hist(AON, bins=20)
#plt.show()
