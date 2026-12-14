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
params = {'mathtext.default': 'sf', 'font.size':12}
matplotlib.rcParams.update(params)

# Pa_delta; Pa_gamma; Pa_beta; Pa_alpha; Br_delta; Br_gamma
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
common_name = []

dr9 = fits.open(sdss_dir+'galSpecLine-dr9.fits')[1].data
fire_em = pd.read_csv("../emission_lines_FIRE.csv")

optical_r, NIR_r, gal_pos = {}, {}, {}
nolim_gals = ['H03', 'R02', 'R05', 'R07', 'spog126938', 'spog140750', 'spog27090',
'spog31389', 'spog32775']
# there are more galaxies that should be added to hblim_gals
hblim_gals = ['H08', 'spog116424']
denlim_gals = ['H07', 'H08', 'H11', 'H17', 'S02', 'spog116424', 'spog13479', 
'spog150201', 'spog16618', 'spog17423', 'spog21781', 'spog3216', 'spog3338', 'spog53375', 
'spog62524'] # S14 and S15 not included as the Balmer decrement has a negative value
uplim_gals = ['S08']

model_lines = {'H03': ['Br_delta', 'Pa_alpha'], 'H07': ['Pa_gamma', 'Pa_delta'],
'H08': ['Pa_alpha', 'Pa_delta'], 'H11': ['Pa_alpha', 'Pa_delta'],
'H17': ['Pa_alpha', 'Pa_delta'], 'S02': ['Br_delta', 'Pa_delta'],
'S08': ['Br_gamma', 'Pa_delta'], 'S14': ['Pa_alpha', 'Pa_delta'],
'S15': ['Br_gamma', 'Pa_delta'], 'R02': ['Br_gamma', 'Pa_delta'],
'R05': ['Br_gamma', 'Pa_delta'], 'R07': ['Pa_alpha', 'Pa_delta'],
'spog116424': ['Pa_alpha', 'Pa_delta'], 'spog126938': ['Br_gamma', 'Pa_alpha'],
'spog13479': ['Pa_alpha', 'Pa_delta'], 'spog140750': ['Br_gamma', 'Pa_delta'],
'spog150201': ['Pa_gamma', 'Pa_delta'], 'spog16618': ['Pa_alpha', 'Pa_delta'],
'spog17423': ['Pa_alpha', 'Pa_delta'], 'spog21781': ['Br_gamma', 'Pa_delta'],
'spog27090': ['Pa_alpha', 'Pa_gamma'], 'spog31389': ['Br_delta', 'Pa_beta'],
'spog3216': ['Pa_alpha', 'Pa_gamma'], 'spog32775': ['Pa_alpha', 'Pa_gamma'], 
'spog3338': ['Pa_alpha', 'Pa_delta'], 'spog53375': ['Pa_alpha', 'Pa_delta'],
'spog62524': ['Pa_alpha', 'Pa_delta']}

gal_index = {('Br_delta', 'Pa_alpha'): [0, 0], ('Br_gamma', 'Pa_delta'): [0, 1],
('Br_delta', 'Pa_beta'): [1, 0], ('Pa_alpha', 'Pa_delta'): [1, 1],
('Br_delta', 'Pa_delta'): [2, 0], ('Pa_alpha', 'Pa_gamma'): [2, 1],
('Br_gamma', 'Pa_alpha'): [3, 0], ('Pa_gamma', 'Pa_delta'): [3, 1]}

for index, obj in enumerate(objs):
	if com_name[index] in nolim_gals  or com_name[index] in denlim_gals or com_name[index] in uplim_gals:
		common_name.append(com_name[index])
		plate_id = int(obj.split('-')[0])
		mjd = int(obj.split('-')[1])
		fiber_id = int(obj.split('-')[2])

		gal = dr9[(dr9['PLATEID']==plate_id) & (dr9['MJD']==mjd) & (dr9['FIBERID']==fiber_id)]
		halpha, halpha_err = get_flux(float(gal['H_ALPHA_FLUX']), float(gal['H_ALPHA_FLUX_ERR']))
		hbeta, hbeta_err = get_flux(float(gal['H_BETA_FLUX']), float(gal['H_BETA_FLUX_ERR']))
		print(com_name[index], halpha_err, hbeta_err)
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

		my_gal = fire_em[fire_em['name']==com_name[index]]
		NIR_num = float(my_gal[model_lines[com_name[index]][0]])
		try:
			NIR_num_err = float(my_gal[model_lines[com_name[index]][0]+'_err'])
		except:
			NIR_num_err = -1*10**(int(str(NIR_num).split('e')[1]))
		NIR_den = float(my_gal[model_lines[com_name[index]][1]])
		try:
			NIR_den_err = float(my_gal[model_lines[com_name[index]][1]+'_err'])
		except:
			# doesn't exactly matter what the value here is since it will be shown as a 
			# limit, BUT want to make sure it's at least within an order of mag of the
			# value itself to make the plot appear sensible
			NIR_den_err = -1*10**(int(str(NIR_den).split('e')[1]))
		NIRr = NIR_num/NIR_den
		NIRr_err = NIRr * np.sqrt((NIR_num_err/NIR_num)**2 + (NIR_den_err/NIR_den)**2)
		NIR_r[com_name[index]] = [NIRr, NIRr_err]

fig = plt.figure()
gs = fig.add_gridspec(4, 2, hspace=0)
ax = gs.subplots(sharex=True, sharey=False)

r_line = np.unique(np.array(list(model_lines.values())), axis=0)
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
					ax[row][col].errorbar(optical_r[gal][0], NIR_r[gal][0], yerr=0, xerr=0, marker='$\\nearrow$', color='#fc8d59', capsize=5, markersize=15)
				elif gal in denlim_gals:
					ax[row][col].errorbar(optical_r[gal][0], NIR_r[gal][0], yerr=0, xerr=optical_r[gal][1], marker='$\\uparrow$', color=spog_color, capsize=5, markersize=15)
				elif gal in uplim_gals:
					ax[row][col].errorbar(optical_r[gal][0], NIR_r[gal][0], yerr=0, xerr=optical_r[gal][1], marker='$\\downarrow$', color=spog_color, capsize=5, markersize=15)					
				else:
					ax[row][col].errorbar(optical_r[gal][0], NIR_r[gal][0], yerr=NIR_r[gal][1], xerr=optical_r[gal][1], fmt='o', color=spog_color, capsize=5, markersize=10)
				ax[row][col].annotate(gal, (optical_r[gal][0], NIR_r[gal][0]))
		ax[row][col].set_ylabel("${0}{1}{2}$".format("\\frac", my_labels[r_line[index_r][0]], my_labels[r_line[index_r][1]]))

fig.suptitle('Excess Dust Extinction Analysis')
ax[3][0].set_xlabel(r"$\frac{H\alpha}{H\beta}$")
ax[3][1].set_xlabel(r"$\frac{H\alpha}{H\beta}$")
plt.show()
