import matplotlib.pyplot as plt
import astropy.units as u
import pandas as pd
import numpy as np
import matplotlib
import warnings
import heapq
import math
from dust_extinction.parameter_averages import *
from astropy.table import Table
from astropy.table import join
from astropy.io import fits

warnings.filterwarnings("ignore")
params = {'mathtext.default': 'sf', 'font.size':12}
matplotlib.rcParams.update(params)

# Carefully picking galaxies such that there's no NaNs or negative values;
# Not including 1e-17 factor since it's divided out in all instances used below
def get_flux(flux, err):
	flux = float(flux)
	err = float(err)
	if np.abs(flux)/np.abs(err) < 3:
		return [3*err, -1]
	else:
		return [flux, err]

sdss_dir = '/home/akshat/Research/SDSS_data/'
sdss_key = pd.read_csv(sdss_dir + 'sdss_key.txt')
objs = sdss_key['SDSS_Name']
com_name = sdss_key['Name']

dr9 = fits.open(sdss_dir+'galSpecLine-dr9.fits')[1].data
fire_SNR = pd.read_csv("../emission_lines_FIRE_new_SNR.csv")

optical_r, NIR_r, gal_pos = {}, {}, {}
# removed H07 has its optical flux values are negative
my_gals = ['H03', 'H08', 'H11', 'H17', 'S02','R02', 'R05', 'R07', 'spog116424', 
'spog126938', 'spog13479', 'spog140750', 'spog17423','spog27090', 'spog31389', 
'spog3216', 'spog32775', 'spog3338', 'spog53375', 'spog62524']
hblim_gals = ['H03', 'H08', 'spog116424'] # Hbeta is an upper limit
uplim_gals = ['spog116424', 'spog126938', 'spog13479', 'spog17423', 'spog27090',
'spog32775', 'spog3338']
lowlim_gals = ['H08', 'H11', 'H17', 'S02', 'spog3216', 'spog53375', 'spog62524']

em_wav = [1.005, 1.094, 1.2818, 1.87561, 1.944, 2.1654]
em_lines = ['Pa_delta', 'Pa_gamma', 'Pa_beta', 'Pa_alpha', 'Br_delta', 'Br_gamma']
em_lines_snr = ['Pa_delta_snr', 'Pa_gamma_snr', 'Pa_beta_snr', 'Pa_alpha_snr', 'Br_delta_snr', 'Br_gamma_snr']

model_lines = {}
for my_gal in my_gals:
	my_gal = fire_SNR[fire_SNR['name'] == my_gal]
	gal_SNR = []
	for i in my_gal.columns[my_gal.columns.isin(em_lines_snr)]:
		if my_gal[i].values[0]:
			gal_SNR.append(float(my_gal[i]))
		else:
			gal_SNR.append(-1)
	wav_is = sorted(heapq.nlargest(2, range(len(gal_SNR)), key=gal_SNR.__getitem__))
	model_lines[my_gal['name'].values[0]]  = [em_lines[wav_is[1]], em_lines[wav_is[0]]]

gal_index = {('Br_delta', 'Pa_alpha'): [0, 0], ('Br_delta', 'Pa_delta'): [0, 1],
('Br_gamma', 'Pa_gamma'): [1, 0], ('Br_gamma', 'Pa_beta'): [1, 1],
('Pa_alpha', 'Pa_beta'): [2, 0], ('Br_gamma', 'Pa_alpha'): [2, 1],
('Pa_alpha', 'Pa_gamma'): [3, 0], ('Pa_alpha', 'Pa_delta'): [3, 1]}

gal_index_rev = {(0, 0): ['Br_delta', 'Pa_alpha'], (0, 1): ['Br_delta', 'Pa_delta'],
(1, 0): ['Br_gamma', 'Pa_gamma'], (1, 1): ['Br_gamma', 'Pa_beta'],
(2, 0): ['Pa_alpha', 'Pa_beta'], (2, 1): ['Br_gamma', 'Pa_alpha'],
(3, 0): ['Pa_alpha', 'Pa_gamma'], (3, 1): ['Pa_alpha', 'Pa_delta']}

common_name = []
for index, obj in enumerate(objs):
	if com_name[index] in my_gals:
		common_name.append(com_name[index])
		plate_id = int(obj.split('-')[0])
		mjd = int(obj.split('-')[1])
		fiber_id = int(obj.split('-')[2])

		gal = dr9[(dr9['PLATEID']==plate_id) & (dr9['MJD']==mjd) & (dr9['FIBERID']==fiber_id)]
		halpha, halpha_err = get_flux(float(gal['H_ALPHA_FLUX']), float(gal['H_ALPHA_FLUX_ERR']))
		hbeta, hbeta_err = get_flux(float(gal['H_BETA_FLUX']), float(gal['H_BETA_FLUX_ERR']))
		opt_r = halpha/hbeta
		opt_r_err = opt_r * np.sqrt((halpha_err/halpha)**2 + (hbeta_err/hbeta)**2)
		optical_r[com_name[index]] = [opt_r, opt_r_err]
		# 0th index here is row; 1st index here is col
		the_pos = tuple(gal_index[tuple(model_lines[com_name[index]])])
		try:
			gal_pos[the_pos]
		except:
			gal_pos[the_pos] = [com_name[index]]
		else:
			gal_pos[the_pos].append(com_name[index])

		my_gal = fire_SNR[fire_SNR['name']==com_name[index]]
		NIR_num = float(my_gal[model_lines[com_name[index]][0]])
		NIR_num_err = float(my_gal[model_lines[com_name[index]][0]+'_err'])
		NIR_den = float(my_gal[model_lines[com_name[index]][1]])
		NIR_den_err = float(my_gal[model_lines[com_name[index]][1]+'_err'])
		NIRr = NIR_num/NIR_den
		NIRr_err = NIRr * np.sqrt((NIR_num_err/NIR_num)**2 + (NIR_den_err/NIR_den)**2)
		NIR_r[com_name[index]] = [NIRr, NIRr_err]

fig = plt.figure()
gs = fig.add_gridspec(4, 2, hspace=0)
ax = gs.subplots(sharex=True, sharey=False)

my_labels = {'Pa_delta': "{Pa\\delta}", 'Pa_gamma': "{Pa\\gamma}", 'Pa_beta': "{Pa\\beta}", 
'Pa_alpha': "{Pa\\alpha}", 'Br_delta': "{Br\\delta}", 'Br_gamma':"{Br\\gamma}"}

for col in [0, 1]:
	for row in [0, 1, 2, 3]:
		if col==0:
			index_r = row+col
		else:
			index_r = row+4
		
		try:
			gal_pos[(row, col)]
		except:
			pass
		else:
			for gal in gal_pos[(row, col)]:
				if "R" in gal:
					spog_color = '#91bfdb'
				elif "S" in gal or "H" in gal:
					spog_color = '#fc8d59'
				elif "spog" in gal:
					spog_color = '#7fbf7b'

				if gal in hblim_gals:
					ax[row][col].errorbar(optical_r[gal][0], NIR_r[gal][0], yerr=0, xerr=0, marker='$\\searrow$', color='#fc8d59', capsize=5, markersize=15)
				elif gal in uplim_gals:
					ax[row][col].errorbar(optical_r[gal][0], NIR_r[gal][0], yerr=NIR_r[gal][1], xerr=optical_r[gal][1], marker='$\\downarrow$', color=spog_color, capsize=5, markersize=20)
				elif gal in lowlim_gals:
					ax[row][col].errorbar(optical_r[gal][0], NIR_r[gal][0], yerr=NIR_r[gal][1], xerr=optical_r[gal][1], marker='$\\uparrow$', color=spog_color, capsize=5, markersize=20)
				else:
					ax[row][col].errorbar(optical_r[gal][0], NIR_r[gal][0], yerr=NIR_r[gal][1], xerr=optical_r[gal][1], fmt='o', color=spog_color, capsize=5, markersize=10)
				ax[row][col].annotate(gal, (optical_r[gal][0], NIR_r[gal][0]), size=15)
		ax[row][col].set_ylabel("${0}/{1}$".format(my_labels[gal_index_rev[(row, col)][0]], my_labels[gal_index_rev[(row, col)][1]]), fontsize=18)

fig.suptitle('Excess Dust Extinction Analysis')
ax[3][0].set_xlabel(r"$H\alpha/H\beta$", fontsize=18)
ax[3][1].set_xlabel(r"$H\alpha/H\beta$", fontsize=18)
plt.show()