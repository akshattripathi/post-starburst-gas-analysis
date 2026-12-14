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

# Wavelengths of the specified transition (in um)
Hbeta_lam, V_lam, Halpha_lam = 0.486, 0.551, 0.656
Pa_delta_lam, Pa_gamma_lam, Pa_beta_lam, Pa_alpha_lam, Br_delta_lam, Br_gamma_lam = 1.005, 1.094, 1.2818, 1.87561, 1.944, 2.1654

# Intrinsic value of the emission line/Hbeta 
Pa_delta_intr = [0.0508, 0.0511, 0.0550, 0.0555, 0.0591, 0.0596]
Pa_gamma_intr = [0.0816, 0.0823, 0.0888, 0.0904, 0.0961, 0.0988]
Pa_beta_intr = [0.143, 0.145, 0.158, 0.163, 0.174, 0.184]
Pa_alpha_intr = [0.275, 0.284, 0.317, 0.339, 0.365, 0.411]
Br_delta_intr = [0.0152, 0.0156, 0.0176, 0.0183, 0.0201, 0.0213]
Br_gamma_intr = [0.0228, 0.0234, 0.0265, 0.0278, 0.0305, 0.0330]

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

def get_y_ratio(EBV, num_lam, den_lam, y_inv_intr, my_model, Rv):
	return (10**((EBV) * (((k(den_lam, Rv, my_model)) - (k(num_lam, Rv, my_model)))/(2.5))))/(y_inv_intr)

colors = [['#003380', '#004ec2', '#0f6fff', '#579aff', '#94bfff'], 
['#990000', '#d60000', '#ff1f1f', '#ff7070', '#ffa8a8'],
['#99008a', '#f000d8', '#ff42ec', '#ff6bf0', '#ffa8f6'],
['#009e05', '#00d107', '#0fff17', '#5cff61', '#99ff9c'],
['#756a00', '#756a00', '#f5dc00', '#ffeb38', '#fff38a']]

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

my_labels = {'Pa_delta': "{Pa\\delta}", 'Pa_gamma': "{Pa\\gamma}", 'Pa_beta': "{Pa\\beta}", 
'Pa_alpha': "{Pa\\alpha}", 'Br_delta': "{Br\\delta}", 'Br_gamma':"{Br\\gamma}"}

r_line = np.unique(np.array(list(model_lines.values())), axis=0)
RV = [2.0, 3.0, 4.0, 5.0, 6.0]
f_A = [0.0, 0.2, 0.5, 0.8, 1.0]
H_a_b = np.arange(1, 100)/10
X_intr = [2.725, 2.747, 2.806, 2.863, 2.918, 3.041]
X_intr_c = ["#000000", "#1c1c1c", "#474747", "#696969", "#8c8c8c"]

fig = plt.figure()
gs = fig.add_gridspec(4, 2, hspace=0)
ax = gs.subplots(sharex=True, sharey=False)

for col in [0, 1]:
	for row in [0, 1, 2, 3]:
		if col==0:
			index_r = row+col
		else:
			index_r = row+4

		num_lam = eval(r_line[index_r][0]+'_lam')
		den_lam = eval(r_line[index_r][1]+'_lam')
		
		# C00 Model
		C00_vals = []
		for index, x_intr in enumerate(X_intr):
			# this line below contains an error
			# the indices 1 and 0 should be interchanged
			y_intr = eval(r_line[index_r][1]+'_intr['+str(index)+']')/eval(r_line[index_r][0]+'_intr['+str(index)+']')
			print(r_line[index_r][0], r_line[index_r][1])
			print(eval(r_line[index_r][0]+'_intr['+str(index)+']'), eval(r_line[index_r][1]+'_intr['+str(index)+']'))
			print(y_intr)
			C00_val = []
			for r in H_a_b:
				Rv = 3.1
				EBV = get_EBV(r, x_intr, None, Rv)
				C00_val.append(get_y_ratio(EBV, num_lam, den_lam, y_intr, None, Rv))
			C00_vals.append(C00_val)
			if index==0:
				continue
			else:
				ax[row][col].fill_between(H_a_b, C00_vals[index], C00_vals[index-1], color=X_intr_c[index-1], alpha=0.8, linestyle='--')

		#G16 Model
		for index_Rv, Rv in enumerate(RV):
			for index_f, f in enumerate(f_A):
				G16_val = []
				for r in H_a_b:	
					EBV_G16 = get_EBV(r, x_intr, G16(RvA=Rv, fA=f), Rv)
					G16_val.append(get_y_ratio(EBV_G16, num_lam, den_lam, y_intr, G16(RvA=Rv, fA=f), Rv))
				ax[row][col].plot(H_a_b, G16_val, label='G16;fA={0}; Rv={1}'.format(f, Rv), color=colors[index_Rv][index_f], linewidth=3)
		ax[row][col].set_ylabel("${0}{1}{2}$".format("\\frac", my_labels[r_line[index_r][0]], my_labels[r_line[index_r][1]]))
fig.suptitle('Excess Dust Extinction Analysis')
ax[3][0].set_xlabel(r"$\frac{H\alpha}{H\beta}$")
ax[3][1].set_xlabel(r"$\frac{H\alpha}{H\beta}$")
plt.show()
