import matplotlib.pyplot as plt
import astropy.units as u
import pandas as pd
import numpy as np
import matplotlib
import warnings
import math
from dust_extinction.parameter_averages import *
from astropy.cosmology import FlatLambdaCDM
from astropy.table import Table
from astropy.table import join
from astropy.io import fits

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

def get_Reddy_SFR(plate_id, mjd, fiber_id, my_model=None, A_V=None):
	# uses the SFR equation from https://arxiv.org/pdf/2301.07249.pdf
	# assumes a Chabrier +03 IMF
	gal = dr[(dr['PLATEID']==plate_id) & (dr['MJD']==mjd) & (dr['FIBERID']==fiber_id)]
	galInfo = drInfo[(drInfo['PLATEID']==plate_id) & (drInfo['MJD']==mjd) & (drInfo['FIBERID']==fiber_id)]
	f_ha, f_ha_err = get_flux(float(10**(-17)*gal['H_ALPHA_FLUX']), float(10**(-17)*gal['H_ALPHA_FLUX_ERR']))
	f_hb, f_hb_err = get_flux(float(10**(-17)*gal['H_BETA_FLUX']), float(10**(-17)*gal['H_BETA_FLUX_ERR']))
	f_ha, f_ha_err = f_ha*(u.erg)/(u.s * u.cm**2), f_ha_err*(u.erg)/(u.s * u.cm**2)
	f_hb, f_hb_err = f_hb*(u.erg)/(u.s * u.cm**2), f_hb_err*(u.erg)/(u.s * u.cm**2)
	z = float(galInfo['z'])
	cosmo = FlatLambdaCDM(H0=70, Om0=0.3, Tcmb0=2.725)
	d = cosmo.luminosity_distance(z).to(u.cm)
	L_ha_obs = (f_ha * 4 * math.pi * d**2)
	E_B_V = get_EBV(f_ha/f_hb, 2.86, my_model, R_V)
	k_V = k(V_lam, R_V, my_model)
	if A_V==None:
		A_V = k_V * E_B_V
	else:
		A_V = A_V
	L_ha_int = L_ha_obs * 10**(0.4 * A_V)
	SFR = 4.27 * 10**(-42) * L_ha_int.value
	return SFR, A_V


sdss_dir = '/home/akshat/Research/SDSS_data/'
sdss_key = pd.read_csv(sdss_dir + 'sdss_key.txt')
objs = sdss_key['SDSS_Name']
com_name = sdss_key['Name']
common_name = []

dr = fits.open(sdss_dir+'galSpecLine-dr8.fits')[1].data
drInfo = fits.open(sdss_dir+'galSpecInfo-dr8.fits')[1].data


SFR_Donnell = []
PLATEID = [2276, 2360, 2777, 986, 2001, 755, 1604, 480, 1352, 2376, 1003, 2750, 2365, 598, 1001, 870, 336, 656, 413, 756, 1927, 570, 962, 951, 1616, 1279, 1039, 1170, 623, 815, 637, 379]
MJD = [53712, 53728, 54554, 52443, 53493, 52235, 53078, 51989, 52819, 53770, 52641, 54242, 53739, 52316, 52670, 52325, 51999, 52148, 51929, 52577, 53321, 52266, 52620, 52398, 53169, 52736, 52707, 52756, 52051, 52374, 52174, 51789]
FIBERID = [444, 167, 258, 468, 473, 42, 161, 580, 610, 454, 87, 18, 624, 170, 48, 208, 469, 404, 238, 424, 584, 537, 212, 128, 71, 362, 42, 189, 209, 586, 584, 579]

SFR_paper = [0.0586, 0.0256, 0.0196, 0.0674, 0.0625, 0.3737, 0.2206, 0.0407, 0.0572, 0.0419, 0.1690, 0.1834, 0.6212, 0.1005, 0.0596, 0.5076, 0.0479, 0.0130, 0.0253, 0.1710, 0.0140, 0.1078, 0.0575, 0.0447, 0.0550, 0.0432, 0.0189, 0.0765, 0.0314, 0.0860, 0.4120, 0.1697]

Av, color, R_V = [], [], 3.1
for i in range(len(PLATEID)):
	IMF = 1.26
	gal = dr[(dr['PLATEID']==PLATEID[i]) & (dr['MJD']==MJD[i]) & (dr['FIBERID']==FIBERID[i])]
	f_hb, f_hb_err = get_flux(float(10**(-17)*gal['H_BETA_FLUX']), float(10**(-17)*gal['H_BETA_FLUX_ERR']))
	if f_hb_err!=-1:
		color.append('g')
		SFR_Donnell.append(float(get_SFR(PLATEID[i], MJD[i], FIBERID[i], IMF, my_model=O94(R_V), A_V=None)[0]))
		Av.append(float(get_SFR(PLATEID[i], MJD[i], FIBERID[i], IMF, my_model=O94(R_V), A_V=None)[1]))
	else:
		color.append('r')
		SFR_Donnell.append(float(get_SFR(PLATEID[i], MJD[i], FIBERID[i], IMF, my_model=O94(R_V), A_V=0.92)[0]))
print(np.nanmean(np.array(SFR_paper)- np.array(SFR_Donnell)))
plt.ylabel(r"SFR(H$\alpha$), French et al. 2015 (O' Donnell 1994) - SFR(H$\alpha$) (this)")
plt.scatter(np.arange(len(SFR_paper)), np.array(SFR_paper)- np.array(SFR_Donnell), c=color)
plt.title('SFR Difference')
plt.show()

SFR_Donnell, SFR_Reddy = [], []
Av, color, R_V = [], [], 3.1
for i in range(len(PLATEID)):
	IMF = 1.26
	gal = dr[(dr['PLATEID']==PLATEID[i]) & (dr['MJD']==MJD[i]) & (dr['FIBERID']==FIBERID[i])]
	f_hb, f_hb_err = get_flux(float(10**(-17)*gal['H_BETA_FLUX']), float(10**(-17)*gal['H_BETA_FLUX_ERR']))
	if f_hb_err!=-1:
		color.append('g')
		SFR_Donnell.append(float(get_SFR(PLATEID[i], MJD[i], FIBERID[i], IMF, my_model=O94(R_V), A_V=None)[0]))
		Av.append(float(get_SFR(PLATEID[i], MJD[i], FIBERID[i], IMF, my_model=O94(R_V), A_V=None)[1]))
		SFR_Reddy.append(float(get_Reddy_SFR(PLATEID[i], MJD[i], FIBERID[i], my_model=O94(R_V), A_V=None)[0]))
	else:
		color.append('r')
		SFR_Donnell.append(float(get_SFR(PLATEID[i], MJD[i], FIBERID[i], IMF, my_model=O94(R_V), A_V=0.92)[0]))
		SFR_Reddy.append(float(get_Reddy_SFR(PLATEID[i], MJD[i], FIBERID[i], my_model=O94(R_V), A_V=0.92)[0]))

print(np.nanmean(np.array(SFR_Donnell)- np.array(SFR_Reddy)))
plt.ylabel(r"SFR(H$\alpha$), French et al. 2015 (O' Donnell 1994) - SFR(H$\alpha$) (Reddy+23)")
plt.scatter(np.arange(len(SFR_Donnell)), np.array(SFR_Reddy)- np.array(SFR_Donnell), c=color)
plt.title('SFR Difference')
plt.show()
"""
my_gals = ['H17', 'S02', 'R02', 'R05', 'R07', 'spog31389']
for index, obj in enumerate(objs):
	if com_name[index] in my_gals:
		common_name.append(com_name[index])
		plate_id = int(obj.split('-')[0])
		mjd = int(obj.split('-')[1])
		fiber_id = int(obj.split('-')[2])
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
		E_B_V = get_EBV(f_ha/f_hb, 2.86, None, R_V)
		k_V = k(V_lam, R_V, my_model)
		print(com_name[index],  k_V * E_B_V)
"""