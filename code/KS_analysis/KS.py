import matplotlib.pyplot as plt
import astropy.units as u
import pandas as pd
import numpy as np
import matplotlib
import warnings
import math
from dust_extinction.parameter_averages import *
from astropy.cosmology import FlatLambdaCDM
from astropy.table import Table, join
from astropy.io import fits, ascii

warnings.filterwarnings("ignore")
params = {'mathtext.default': 'sf', 'font.size':12}
matplotlib.rcParams.update(params)

# Wavelengths of the specified transition (in um)
Hbeta_lam, V_lam, Halpha_lam = 0.486, 0.551, 0.656

def get_flux(flux, err):
	flux = float(flux)
	err = float(err)
	if np.abs(flux)/np.abs(err) < 3:
		return [3*err, -1]
	else:
		return [flux, err]

def k(lam, Rv, my_model):
	# lam should be in um
	# None==Calzetti+2000
	if my_model==None:
		if (lam>=0.63) and (lam<=2.2):
			return 2.659 * (-1.857 + (1.040/lam)) + Rv
		elif (lam>=0.12) and (lam<=0.63):
			return 2.659 * (-2.156 + (1.509/lam) - (0.198/lam**2) + (0.011/lam**3)) + Rv
		else:
			raise Exception("Wavelength provided not within model's range")

	else:
		x = 1/lam
		return float(my_model(x))*Rv

def get_EBV(h_a_b, h_a_b_intr, my_model, Rv):
	return (2.5/(k(Hbeta_lam, Rv, my_model) - k(Halpha_lam, Rv, my_model))) * np.log10((h_a_b)/(h_a_b_intr))

def get_SFR(plate_id, mjd, fiber_id, IMF, my_model=None, A_V=None):
	# IMF==1.26 for the Salpeter IMF-- used in French et al. 2015
	gal = dr[(dr['PLATEID']==plate_id) & (dr['MJD']==mjd) & (dr['FIBERID']==fiber_id)]
	galInfo = drInfo[(drInfo['PLATEID']==plate_id) & (drInfo['MJD']==mjd) & (drInfo['FIBERID']==fiber_id)]
	f_ha, f_ha_err = get_flux(float(10**(-17)*gal['H_ALPHA_FLUX']), float(10**(-17)*gal['H_ALPHA_FLUX_ERR']))
	f_hb, f_hb_err = get_flux(float(10**(-17)*gal['H_BETA_FLUX']), float(10**(-17)*gal['H_BETA_FLUX_ERR']))
	f_ha, f_ha_err = f_ha*(u.erg)/(u.s * u.cm**2), f_ha_err*(u.erg)/(u.s * u.cm**2)
	f_hb, f_hb_err = f_hb*(u.erg)/(u.s * u.cm**2), f_hb_err*(u.erg)/(u.s * u.cm**2)
	z = float(galInfo['z'])
	cosmo = FlatLambdaCDM(H0=70, Om0=0.3, Tcmb0=2.725)
	d = cosmo.luminosity_distance(z).to(u.cm)
	L_ha_41_obs = (f_ha * 4 * math.pi * d**2)/10**41
	E_B_V = get_EBV(f_ha/f_hb, 2.86, my_model, R_V)
	k_V = k(V_lam, R_V, my_model)
	if A_V==None:
		A_V = k_V * E_B_V
	else:
		A_V = A_V
	L_ha_41_int = L_ha_41_obs * 10**(0.4 * A_V)
	SFR = (L_ha_41_int/IMF).value
	return SFR, A_V
	# Don't forget to calculate the error in the SFR

sdss_dir = '/home/akshat/Research/SDSS_data/'
sdss_key = pd.read_csv(sdss_dir + 'sdss_key.txt')
objs = sdss_key['SDSS_Name']

cold_gas = pd.read_csv('cold_gas_mass.csv')
my_gals = list(cold_gas['name'])
# removing galaxies with negative Hbeta flux values
my_gals.remove('H07')
my_gals.remove('S14')
my_gals.remove('S15')

dr = fits.open(sdss_dir+'galSpecLine-dr8.fits')[1].data
drInfo = fits.open(sdss_dir+'galSpecInfo-dr8.fits')[1].data

Av, color, R_V, IMF = [], [], 3.1, 1.26
SFR = []
final_name, final_SFR, final_cold, final_Av, final_color = [], [], [], [], []

for my_gal in range(len(my_gals)):
	PLATEID = float(list(sdss_key[sdss_key['Name'] == my_gals[my_gal]]['SDSS_Name'])[0].split('-')[0])
	MJD = float(list(sdss_key[sdss_key['Name'] == my_gals[my_gal]]['SDSS_Name'])[0].split('-')[1])
	FIBERID = float(list(sdss_key[sdss_key['Name'] == my_gals[my_gal]]['SDSS_Name'])[0].split('-')[2])
	gal = dr[(dr['PLATEID']==PLATEID) & (dr['MJD']==MJD) & (dr['FIBERID']==FIBERID)]
	f_ha, f_ha_err = get_flux(float(10**(-17)*gal['H_ALPHA_FLUX']), float(10**(-17)*gal['H_ALPHA_FLUX_ERR']))
	f_hb, f_hb_err = get_flux(float(10**(-17)*gal['H_BETA_FLUX']), float(10**(-17)*gal['H_BETA_FLUX_ERR']))
	if f_hb_err!=-1:
		c = 'g'
		color.append('g')
		sfr = float(get_SFR(PLATEID, MJD, FIBERID, IMF, my_model=None, A_V=None)[0])
		AV = float(get_SFR(PLATEID, MJD, FIBERID, IMF, my_model=None, A_V=None)[1])
		SFR.append(sfr)
		Av.append(AV)
	else:
		c = 'r'
		sfr = float(get_SFR(PLATEID, MJD, FIBERID, IMF, my_model=None, A_V=0.92)[0])
		color.append('r')
		SFR.append(sfr)

	cold = eval(cold_gas[cold_gas['name'] == my_gals[my_gal]]['cold_gas_mass'].values[0])
	final_color.append(c)
	final_cold.append(cold)
	final_SFR.append(sfr)
	final_name.append(my_gals[my_gal])
	final_Av.append(float(get_SFR(PLATEID, MJD, FIBERID, IMF, my_model=None, A_V=None)[1]))


############### Comparison Sample ###############

#################################################

plt.scatter(final_cold, final_SFR, c=final_color)
plt.xlabel('Cold Gas Mass (in Msun)')
plt.ylabel('SFR (in Msun/yr)')
plt.xscale('log')
plt.yscale('log')
plt.show()