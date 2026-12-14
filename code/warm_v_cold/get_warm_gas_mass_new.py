import astropy.units as u
import pandas as pd
from astropy.io import fits
from astropy.cosmology import FlatLambdaCDM

df = pd.read_csv('../emission_lines_FIRE_new.csv')
cosmo = FlatLambdaCDM(H0=70 * u.km / u.s / u.Mpc, Tcmb0=2.725 * u.K, Om0=0.3)

sdss_dir = '/home/akshat/Research/SDSS_data/'
sdss_key = pd.read_csv(sdss_dir + 'sdss_key.txt')
objs = sdss_key['SDSS_Name']
com_name = sdss_key['Name']
common_name = []

dr = fits.open(sdss_dir+'galSpecLine-dr8.fits')[1].data
drInfo = fits.open(sdss_dir+'galSpecInfo-dr8.fits')[1].data
my_gals = list(com_name)

zz = []
for index, obj in enumerate(objs):
	if com_name[index] in my_gals:
		common_name.append(com_name[index])
		plate_id = int(obj.split('-')[0])
		mjd = int(obj.split('-')[1])
		fiber_id = int(obj.split('-')[2])
		gal = dr[(dr['PLATEID']==plate_id) & (dr['MJD']==mjd) & (dr['FIBERID']==fiber_id)]
		galInfo = drInfo[(drInfo['PLATEID']==plate_id) & (drInfo['MJD']==mjd) & (drInfo['FIBERID']==fiber_id)]
		zz.append(float(galInfo['z']))


for index, name in enumerate(common_name):
	try:
		my_gal = df[df['name'] == name]
		flux = float(my_gal['1-0 S(1)'])
		d = cosmo.luminosity_distance(zz[index]).value
	except:
		print("Error in: " + name)
		continue
	try:
		flux_err = float(my_gal['1-0 S(1)_err'])
	except:
		print("{0},{1},{2},{3}".format(index, name, 5.0776 * 10**13 * flux * d**2, 'upp'))
	else:
		print("{0},{1},{2},{3}".format(index, name, 5.0776 * 10**13 * flux * d**2, 5.0776 * 10**13 * flux_err * d**2))
