import numpy as np
import math, warnings, matplotlib
import matplotlib.pyplot as plt
import pandas as pd
from astropy.cosmology import FlatLambdaCDM
import astropy.units as u
from numpy.random import rand
from numpy.random import seed
from scipy.stats import spearmanr as spr
from scipy.optimize import curve_fit

params = {'mathtext.default': 'sf', 'font.size':17}
matplotlib.rcParams.update(params)

warnings.filterwarnings("ignore")
font = {'weight': 'normal',
        'pad': 5,
        'size': 10}

em_lines = pd.read_csv("final_emission_lines_flux.csv")
psb_age = pd.read_csv("PSB_age.csv")
cold_gas = pd.read_csv("cold_gas_mass.csv", header=1)

z = []
flux = []
flux_err = []
CO_mass = []
CO_mass_err = []
age_post_burst = []
age_since_burst = []
M_star = []
labels = []
colors = []
Av = []

for name in psb_age['name']:
	# when getting just H2 mass, remove the second condition; and name in list(cold_gas['name'])
	if name in list(em_lines['name']) and name in list(cold_gas['name']):
		em_row = em_lines[em_lines['name'] == name]
		cold_row = cold_gas[cold_gas['name'] == name]
		flux.append(float(em_row['1-0 S(1)']))
		CO_mass.append(float(cold_row['cold_gas_mass'])) # comment to get only H2 v time
		try:
			flux_err.append(float(em_row['1-0 S(1)_err']))
		except:
			flux_err.append('upp')
		# comment the next 4 lines to get only H2 v time
		try:
			CO_mass_err.append(float(cold_row['cold_gas_mass_error']))
		except:
			CO_mass_err.append('upp')
		age_row = psb_age[psb_age['name'] == name]
		z.append(float(age_row['z']))
		age_post_burst.append(float(age_row['age_post_burst']))
		age_since_burst.append(float(age_row['age_since_burst']))
		M_star.append(10**float(age_row['m_star']))
		Av.append(float(age_row['Av']))
		if "spog" in name:
			labels.append("SPOG")
			colors.append("#7fbf7b")
		elif "R" in name:
			labels.append("PCA")
			colors.append("#91bfdb")
		else:
			labels.append("E+A")
			colors.append("#fc8d59")

h2_mass = []
h2_mass_err = []

def get_H2_mass(flux, error, zz, Av, dust_correct):
	cosmology = FlatLambdaCDM(H0=70* u.km/u.s/u.Mpc, Tcmb0=2.725*u.K, Om0=0.3)
	d = cosmology.luminosity_distance(zz)
	if dust_correct:
		A_2_2 = Av/10
	else:
		A_2_2 = 1
	if error == 'upp':
		return (5.077 * 10**13) * flux * (d/u.Mpc)**2 * 10**(0.4*A_2_2), 'upp'
	else:
		return (5.077 * 10**13) * flux * (d/u.Mpc)**2 * 10**(0.4*A_2_2), (5.077 * 10**13) * error * (d/u.Mpc)**2 * 10**(0.4*A_2_2)

def lin_func(x, m, b):
	return m*x + b

def exp_func(x, a, b, c):
	return a*np.exp(-b*x) + c

for i in range(len(flux)):
	h2, h2_err = get_H2_mass(flux[i], flux_err[i], z[i], Av[i], True)
	h2_mass.append(h2)
	h2_mass_err.append(h2_err)

coef1, p1 = spr(np.array(age_post_burst), np.log10(np.array(h2_mass)/np.array(CO_mass)))
coef2, p2 = spr(np.array(age_since_burst), np.log10(np.array(h2_mass)/np.array(CO_mass)))
coef3, p3 = spr(np.array(age_post_burst), np.log10((np.array(h2_mass)/np.array(CO_mass))/np.array(M_star)))
coef4, p4 = spr(np.array(age_since_burst), np.log10((np.array(h2_mass)/np.array(CO_mass))/np.array(M_star)))

lin_popt1, lin_pcov1 = curve_fit(lin_func, np.array(age_post_burst), np.log10(np.array(h2_mass)/np.array(CO_mass)))
lin_popt2, lin_pcov2 = curve_fit(lin_func, np.array(age_since_burst), np.log10(np.array(h2_mass)/np.array(CO_mass)))
lin_popt3, lin_pcov3 = curve_fit(lin_func, np.array(age_post_burst), np.log10((np.array(h2_mass)/np.array(CO_mass))/np.array(M_star)))
lin_popt4, lin_pcov4 = curve_fit(lin_func, np.array(age_since_burst), np.log10((np.array(h2_mass)/np.array(CO_mass))/np.array(M_star)))

exp_popt1, exp_pcov1 = curve_fit(exp_func, np.array(age_post_burst), np.log10(np.array(h2_mass)/np.array(CO_mass)))
exp_popt2, exp_pcov2 = curve_fit(exp_func, np.array(age_since_burst), np.log10(np.array(h2_mass)/np.array(CO_mass)))
exp_popt3, exp_pcov3 = curve_fit(exp_func, np.array(age_post_burst), np.log10((np.array(h2_mass)/np.array(CO_mass))/np.array(M_star)))
exp_popt4, exp_pcov4 = curve_fit(exp_func, np.array(age_since_burst), np.log10((np.array(h2_mass)/np.array(CO_mass))/np.array(M_star)))

### H2/CO v time
fig = plt.figure(figsize=(8, 6))
ax = fig.add_subplot(111)
for i in range(len(h2_mass)):
	ax.scatter(age_post_burst[i], np.log10(float(h2_mass[i])/float(CO_mass[i])), label=labels[i], c=colors[i])
ax.plot(np.array(age_post_burst), lin_func(np.array(age_post_burst), *lin_popt1), 'r-', label='linear fit: m={0:.3f}, b={1:.3f} 1simga_m={2:.3f} 1simga_b={3:.3f}'.format(lin_popt1[0], lin_popt1[1], np.sqrt(np.diag(lin_pcov1))[0], np.sqrt(np.diag(lin_pcov1))[1]))
ax.plot(np.array(age_post_burst), exp_func(np.array(age_post_burst), *exp_popt1), 'b-', label='exponential fit: a={0:.3f}, b={1:.3f} c={2:.3f} 1simga_a={3:.3f} 1simga_b={4:.3f} 1sigma_c={5:0.3f}'.format(exp_popt1[0], exp_popt1[1], exp_popt1[2], np.sqrt(np.diag(exp_pcov1))[0], np.sqrt(np.diag(exp_pcov1))[1], np.sqrt(np.diag(exp_pcov1))[2]))
ax.set_xlabel("Age_Post_Burst (in Myr)")
ax.set_ylabel("log(Warm H2 Gas Mass / Cold Gas Mass)")
#ax.set_yscale('log')
ax.set_title("Warm H2 Gass Mass Fraction Post Burst; Spearman r={0:.3f}, log(p)={1:.3f}".format(coef1, p1))
#### FIX LEGEND ####
hand, labl = ax.get_legend_handles_labels()
handout = []
lablout = []
for h,l in zip(hand, labl):
	if l not in lablout:
		lablout.append(l)
		handout.append(h)
fig.legend(handout, lablout, bbox_to_anchor=(0.9, 0.85))
plt.tight_layout()
plt.show()

fig = plt.figure(figsize=(8, 6))
ax = fig.add_subplot(111)
for i in range(len(h2_mass)):
	ax.scatter(age_since_burst[i], np.log10(float(h2_mass[i])/float(CO_mass[i])), label=labels[i], c=colors[i])
ax.plot(np.array(age_post_burst), lin_func(np.array(age_post_burst), *lin_popt1), 'r-', label='linear fit: m={0:.3f}, b={1:.3f} 1simga_m={2:.3f} 1simga_b={3:.3f}'.format(lin_popt1[0], lin_popt1[1], np.sqrt(np.diag(lin_pcov1))[0], np.sqrt(np.diag(lin_pcov1))[1]))
ax.plot(np.array(age_post_burst), exp_func(np.array(age_post_burst), *exp_popt1), 'b-', label='exponential fit: a={0:.3f}, b={1:.3f} c={2:.3f} 1simga_a={3:.3f} 1simga_b={4:.3f} 1sigma_c={5:0.3f}'.format(exp_popt1[0], exp_popt1[1], exp_popt1[2], np.sqrt(np.diag(exp_pcov1))[0], np.sqrt(np.diag(exp_pcov1))[1], np.sqrt(np.diag(exp_pcov1))[2]))
ax.set_xlabel("Age_Since_Burst (in Myr)")
ax.set_ylabel("log(Warm H2 Gas Mass / Cold Gas Mass)")
#ax.set_yscale('log')
ax.set_title("Warm H2 Gass Mass Fraction Since Burst; Spearman r={0:.3f}, log(p)={1:.3f}".format(coef2, p2))
#### FIX LEGEND ####
hand, labl = ax.get_legend_handles_labels()
handout = []
lablout = []
for h,l in zip(hand, labl):
	if l not in lablout:
		lablout.append(l)
		handout.append(h)
fig.legend(handout, lablout, bbox_to_anchor=(0.9, 0.85))
plt.tight_layout()
plt.show()

fig = plt.figure(figsize=(8, 6))
ax = fig.add_subplot(111)
for i in range(len(h2_mass)):
	ax.scatter(age_post_burst[i], np.log10((float(h2_mass[i])/float(CO_mass[i]))/float(M_star[i])), label=labels[i], c=colors[i])
ax.plot(np.array(age_post_burst), lin_func(np.array(age_post_burst), *lin_popt1), 'r-', label='linear fit: m={0:.3f}, b={1:.3f} 1simga_m={2:.3f} 1simga_b={3:.3f}'.format(lin_popt1[0], lin_popt1[1], np.sqrt(np.diag(lin_pcov1))[0], np.sqrt(np.diag(lin_pcov1))[1]))
ax.plot(np.array(age_post_burst), exp_func(np.array(age_post_burst), *exp_popt1), 'b-', label='exponential fit: a={0:.3f}, b={1:.3f} c={2:.3f} 1simga_a={3:.3f} 1simga_b={4:.3f} 1sigma_c={5:0.3f}'.format(exp_popt1[0], exp_popt1[1], exp_popt1[2], np.sqrt(np.diag(exp_pcov1))[0], np.sqrt(np.diag(exp_pcov1))[1], np.sqrt(np.diag(exp_pcov1))[2]))
ax.set_xlabel("Age_Post_Burst (in Myr)")
ax.set_ylabel("log((Warm H2 Gas Mass / Cold Gas Mass)/M_star); Spearman r={0:.3f}, log(p)={1:.3f}".format(coef3, p3))
#ax.set_yscale('log')
ax.set_title("Warm H2 Gass Mass Fraction Post Burst")
#### FIX LEGEND ####
hand, labl = ax.get_legend_handles_labels()
handout = []
lablout = []
for h,l in zip(hand, labl):
	if l not in lablout:
		lablout.append(l)
		handout.append(h)
fig.legend(handout, lablout, bbox_to_anchor=(0.9, 0.85))
plt.tight_layout()
plt.show()

fig = plt.figure(figsize=(8, 6))
ax = fig.add_subplot(111)
for i in range(len(h2_mass)):
	ax.scatter(age_since_burst[i], np.log10((float(h2_mass[i])/float(CO_mass[i]))/float(M_star[i])), label=labels[i], c=colors[i])
ax.plot(np.array(age_post_burst), lin_func(np.array(age_post_burst), *lin_popt1), 'r-', label='linear fit: m={0:.3f}, b={1:.3f} 1simga_m={2:.3f} 1simga_b={3:.3f}'.format(lin_popt1[0], lin_popt1[1], np.sqrt(np.diag(lin_pcov1))[0], np.sqrt(np.diag(lin_pcov1))[1]))
ax.plot(np.array(age_post_burst), exp_func(np.array(age_post_burst), *exp_popt1), 'b-', label='exponential fit: a={0:.3f}, b={1:.3f} c={2:.3f} 1simga_a={3:.3f} 1simga_b={4:.3f} 1sigma_c={5:0.3f}'.format(exp_popt1[0], exp_popt1[1], exp_popt1[2], np.sqrt(np.diag(exp_pcov1))[0], np.sqrt(np.diag(exp_pcov1))[1], np.sqrt(np.diag(exp_pcov1))[2]))
ax.set_xlabel("Age_Since_Burst (in Myr)")
ax.set_ylabel("log((Warm H2 Gas Mass / Cold Gas Mass)/M_star); Spearman r={0:.3f}, log(p)={1:.3f}".format(coef4, p4))
#ax.set_yscale('log')
ax.set_title("Warm H2 Gass Mass Fraction Since Burst")
#### FIX LEGEND ####
hand, labl = ax.get_legend_handles_labels()
handout = []
lablout = []
for h,l in zip(hand, labl):
	if l not in lablout:
		lablout.append(l)
		handout.append(h)
fig.legend(handout, lablout, bbox_to_anchor=(0.9, 0.85))
plt.tight_layout()
plt.show()

"""
for name in names:
	key_row = name_df[name_df['elg'] == float(name)]
	age_row = age_df[round(age_df['RA'], 3) == float(round(key_row['RA'], 3))]
	try:
		print(float(age_row['RA']), float(age_row['Dec']), float(age_row['z']), float(age_row['post_burst_age_50']), float(age_row['age_since_burst_50']), float(age_row['Av']), float(key_row['Redshift']))
	except:
		print("RA: {0}; Dec: {1} NOT FOUND".format(float(key_row['RA']), float(key_row['Dec'])))

RA: 123.552; Dec: 10.629 NOT FOUND
RA: 246.2085; Dec: 9.6071 NOT FOUND
RA: 243.2515; Dec: 9.7663 NOT FOUND
RA: 131.3401; Dec: 11.4318 NOT FOUND
134.23922 10.904455 0.0909 92.0 149.0 0.4 0.091
RA: 127.8263; Dec: 10.2227 NOT FOUND
RA: 240.7545; Dec: 19.7705 NOT FOUND
147.9806 3.483436 0.0601 276.0 416.0 1.4 0.0602
RA: 50.1402; Dec: -0.3392 NOT FOUND
RA: 40.4189; Dec: 1.0459 NOT FOUND
RA: 329.8845; Dec: -7.8237 NOT FOUND
RA: 136.4982; Dec: 9.9052 NOT FOUND
212.4689 10.279693 0.0962 197.0 437.0 1.0 0.0962
238.72192 5.816241 0.1033 208.0 266.0 0.8 0.1034
229.77976 7.471946 0.076 294.0 834.0 1.0 0.0761
RA: 4.3214; Dec: 14.0113 NOT FOUND
348.28074 15.481363 0.1097 241.0 1281.0 1.4 0.1098
RA: 23.7307; Dec: -8.7108 NOT FOUND
149.45645 -0.210932 0.0329 381.0 1421.0 1.0 0.033
203.22958 -3.472143 0.0665 364.0 421.0 0.8 0.0667
RA: 341.3865; Dec: 12.5434 NOT FOUND
RA: 355.4955; Dec: 14.9084 NOT FOUND
2.938423 -0.908529 0.0476 692.0 749.0 1.2 0.0479
RA: 336.3778; Dec: -0.0679 NOT FOUND
15.663103 -0.878753 0.0505 179.0 237.0 1.0 0.0505
RA: 49.2288; Dec: -0.042 NOT FOUND
196.46432 -1.317817 0.096 30.0 170.0 1.6 0.096
160.26562 11.096191 0.0529 153.0 211.0 1.0 0.053
RA: 236.8672; Dec: 6.2758 NOT FOUND
207.62819 1.467977 0.0726 314.0 654.0 0.4 0.0728
183.72659 1.916195 0.0987 208.0 266.0 0.6 0.0988

49.228809 -0.041979 0.0231 522.0 1562.0 1.1 0.0232 # from E+A data
"""