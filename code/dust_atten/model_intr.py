import matplotlib.pyplot as plt
import astropy.units as u
import pandas as pd
import numpy as np
import matplotlib
import warnings
import math
from dust_extinction.parameter_averages import *
from astropy.table import Table
from astropy.table import join
from astropy.io import fits

warnings.filterwarnings("ignore")
params = {'mathtext.default': 'sf', 'font.size':18}
matplotlib.rcParams.update(params)

sdss_dir = '/home/akshat/Research/SDSS_data/'
data_line = Table.read(sdss_dir + 'galSpecLine-dr8.fits')
data_line = data_line.to_pandas()

sdss_key = pd.read_csv(sdss_dir + 'sdss_key.txt')
objs = sdss_key['SDSS_Name']
com_name = sdss_key['Name']
common_name = []
fire_em = pd.read_csv("../emission_lines_FIRE.csv")

Hbeta_lam, V_lam, Halpha_lam = 0.486, 0.551, 0.656
Padelta_lam, Pagamma_lam, Pabeta_lam, Paalpha_lam, Brdelta_lam, Brgamma_lam = 1.005, 1.094, 1.2818, 1.87561, 1.944, 2.1654


def get_flux(flux, err):
	flux = float(flux)
	err = float(err)
	if flux < 0 or err < 0 or flux==0:
		return [float("nan"), float("nan")]
	elif np.abs(flux)/np.abs(err) < 3:
		return [3*err*10**(-17), -1]
	else:
		return [flux*10**(-17), err*10**(-17)]

def k(lam, Rv, my_model):
	# lam should be in um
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

def get_y_ratio(EBV, num_lam, den_lam, y_inv_intr, my_model, Rv):
	return (10**((EBV) * (((k(den_lam, Rv, my_model)) - (k(num_lam, Rv, my_model)))/(2.5))))/(y_inv_intr)

RV = [2.0, 3.0, 4.0, 5.0, 6.0]
f_A = [0.0, 0.2, 0.5, 0.8, 1.0]
hap_intr_arr = []
H_a_b = np.arange(1, 100)/10

colors = [['#003380', '#004ec2', '#0f6fff', '#579aff', '#94bfff'], 
['#990000', '#d60000', '#ff1f1f', '#ff7070', '#ffa8a8'],
['#99008a', '#f000d8', '#ff42ec', '#ff6bf0', '#ffa8f6'],
['#009e05', '#00d107', '#0fff17', '#5cff61', '#99ff9c'],
['#756a00', '#756a00', '#f5dc00', '#ffeb38', '#fff38a']]

hab_intr = 2.86
hap_intr_arr = [15.625, 16.313, 17.391, 18.904, 19.048]
for index_Rv, Rv in enumerate(RV):
	for index_intr, hap_intr in enumerate(hap_intr_arr):
		C00_val = []
		for r in H_a_b:
			EBV = get_EBV(r, hab_intr, None, Rv)
			C00_val.append(get_y_ratio(EBV, Pabeta_lam, Halpha_lam, hap_intr, None, Rv))
		plt.plot(H_a_b, C00_val, label='COO; Rv={0}'.format(Rv), linestyle='--', color=colors[index_intr][index_Rv])
	"""
	for index_f, f in enumerate(f_A):
		G16_val = []
		for r in H_a_b:	
			EBV_G16 = get_EBV(r, hab_intr, G16(RvA=Rv, fA=f), Rv)
			G16_val.append(get_y_ratio(EBV_G16, Pabeta_lam, Halpha_lam, hap_intr, G16(RvA=Rv, fA=f), Rv))
		plt.plot(H_a_b, G16_val, label='G16;fA={0}; Rv={1}'.format(f, Rv), color=colors[index_Rv][index_f])
	"""

plt.xlabel(r"$\frac{H\alpha}{H\beta}$")
plt.ylabel(r"$\frac{P\beta}{H\alpha}$")
plt.show()
