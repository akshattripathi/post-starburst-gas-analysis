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
	if name in list(em_lines['name']):
		em_row = em_lines[em_lines['name'] == name]
		cold_row = cold_gas[cold_gas['name'] == name]
		flux.append(float(em_row['1-0 S(1)']))
		#CO_mass.append(float(cold_row['cold_gas_mass'])) # comment to get only H2 v time
		try:
			flux_err.append(float(em_row['1-0 S(1)_err']))
		except:
			flux_err.append('upp')
		# comment the next 4 lines to get only H2 v time
		#try:
		#	CO_mass_err.append(float(cold_row['cold_gas_mass_error']))
		#except:
		#	CO_mass_err.append('upp')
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

def exp_func(x, a, b):
	return a*x**(-b)

for i in range(len(flux)):
	h2, h2_err = get_H2_mass(flux[i], flux_err[i], z[i], Av[i], True)
	h2_mass.append(h2)
	h2_mass_err.append(h2_err)

coef1, p1 = spr(np.array(age_post_burst), np.log10(h2_mass))
coef2, p2 = spr(np.array(age_since_burst), np.log10(h2_mass))
coef3, p3 = spr(np.array(age_post_burst), np.log10(np.array(h2_mass)/np.array(M_star)))
coef4, p4 = spr(np.array(age_since_burst), np.log10(np.array(h2_mass)/np.array(M_star)))

lin_popt1, lin_pcov1 = curve_fit(lin_func, np.array(age_post_burst), np.log10(h2_mass))
lin_popt2, lin_pcov2 = curve_fit(lin_func, np.array(age_since_burst), np.log10(h2_mass))
lin_popt3, lin_pcov3 = curve_fit(lin_func, np.array(age_post_burst), np.log10(np.array(h2_mass)/np.array(M_star)))
lin_popt4, lin_pcov4 = curve_fit(lin_func, np.array(age_since_burst), np.log10(np.array(h2_mass)/np.array(M_star)))

exp_popt1, exp_pcov1 = curve_fit(exp_func, np.array(age_post_burst), np.log10(h2_mass), maxfev=100000)
exp_popt2, exp_pcov2 = curve_fit(exp_func, np.array(age_since_burst), np.log10(h2_mass), maxfev=100000)
exp_popt3, exp_pcov3 = curve_fit(exp_func, np.array(age_post_burst), np.log10(np.array(h2_mass)/np.array(M_star)))
exp_popt4, exp_pcov4 = curve_fit(exp_func, np.array(age_since_burst), np.log10(np.array(h2_mass)/np.array(M_star)))

### ONLY H2 MASS v TIME
fig = plt.figure(figsize=(8, 6))
ax = fig.add_subplot(111)
for i in range(len(h2_mass)):
	ax.scatter(age_post_burst[i], np.log10(h2_mass[i]), label=labels[i], c=colors[i])

x = np.arange(min(age_post_burst), max(age_post_burst))
ax.plot(x, lin_func(x, *lin_popt1), 'r-', label='linear fit: m={0:.3f}, b={1:.3f} 1simga_m={2:.3f} 1simga_b={3:.3f}'.format(lin_popt1[0], lin_popt1[1], np.sqrt(np.diag(lin_pcov1))[0], np.sqrt(np.diag(lin_pcov1))[1]))
ax.plot(x, exp_func(x, *exp_popt1), 'b-', label='exponential fit: a={0:.3f}, b={1:.3f} 1simga_a={2:.3f} 1simga_b={3:.3f}'.format(exp_popt1[0], exp_popt1[1], np.sqrt(np.diag(exp_pcov1))[0], np.sqrt(np.diag(exp_pcov1))[1]))
ax.set_xlabel("Age_Post_Burst (in Myr)")
ax.set_ylabel("log(Warm H2 Gas Mass (in M_sol))")
#ax.set_yscale('log')
ax.set_title("Warm H2 Gass Mass Post Burst; Spearman r={0:.3f}, log(p)={1:.3f}".format(coef1, np.log10(p1)))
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
	ax.scatter(age_since_burst[i], np.log10(h2_mass[i]), label=labels[i], c=colors[i])
x = np.arange(min(age_since_burst), max(age_since_burst))
ax.plot(x, lin_func(x, *lin_popt2), 'r-', label='linear fit: m={0:.3f}, b={1:.3f} 1simga_m={2:.3f} 1simga_b={3:.3f}'.format(lin_popt2[0], lin_popt2[1], np.sqrt(np.diag(lin_pcov2))[0], np.sqrt(np.diag(lin_pcov2))[1]))
ax.plot(x, exp_func(x, *exp_popt2), 'b-', label='exponential fit: a={0:.3f}, b={1:.3f} 1simga_a={2:.3f} 1simga_b={3:.3f}'.format(exp_popt2[0], exp_popt2[1], np.sqrt(np.diag(exp_pcov2))[0], np.sqrt(np.diag(exp_pcov2))[1]))
ax.set_xlabel("Age_Since_Burst (in Myr)")
ax.set_ylabel("log(Warm H2 Gas Mass (in M_sol))")
#ax.set_yscale('log')
ax.set_title("Warm H2 Gass Mass Since Burst; Spearman r={0:.3f}, log(p)={1:.3f}".format(coef2, np.log10(p2)))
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
fig = plt.figure(figsize=(8, 6))
ax = fig.add_subplot(111)
for i in range(len(h2_mass)):
	ax.scatter(age_post_burst[i], np.log10(float(h2_mass[i])/float(M_star[i])), label=labels[i], c=colors[i])
x = np.arange(min(age_post_burst), max(age_post_burst))
ax.plot(x, lin_func(x, *lin_popt3), 'r-', label='linear fit: m={0:.3f}, b={1:.3f} 1simga_m={2:.3f} 1simga_b={3:.3f}'.format(lin_popt3[0], lin_popt3[1], np.sqrt(np.diag(lin_pcov3))[0], np.sqrt(np.diag(lin_pcov3))[1]))
ax.plot(x, exp_func(x, *exp_popt3), 'b-', label='exponential fit: a={0:.3f}, b={1:.3f} c={2:.3f} 1simga_a={3:.3f} 1simga_b={4:.3f} 1sigma_c={5:0.3f}'.format(exp_popt3[0], exp_popt3[1], exp_popt3[2], np.sqrt(np.diag(exp_pcov3))[0], np.sqrt(np.diag(exp_pcov3))[1], np.sqrt(np.diag(exp_pcov3))[2]))
ax.set_xlabel("Age_Post_Burst (in Myr)")
ax.set_ylabel("log(Warm H2 Gas Mass/M_star)")
#ax.set_yscale('log')
ax.set_title("Warm H2 Gass Mass Post Burst; Spearman r={0:.3f}, log(p)={1:.3f}".format(coef3, np.log10(p3)))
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
	ax.scatter(age_since_burst[i], np.log10(float(h2_mass[i])/float(M_star[i])), label=labels[i], c=colors[i])
x = np.arange(min(age_since_burst), max(age_since_burst))
ax.plot(x, lin_func(x, *lin_popt4), 'r-', label='linear fit: m={0:.3f}, b={1:.3f} 1simga_m={2:.3f} 1simga_b={3:.3f}'.format(lin_popt4[0], lin_popt4[1], np.sqrt(np.diag(lin_pcov4))[0], np.sqrt(np.diag(lin_pcov4))[1]))
ax.plot(x, exp_func(x, *exp_popt4), 'b-', label='exponential fit: a={0:.3f}, b={1:.3f} c={2:.3f} 1simga_a={3:.3f} 1simga_b={4:.3f} 1sigma_c={5:0.3f}'.format(exp_popt4[0], exp_popt4[1], exp_popt4[2], np.sqrt(np.diag(exp_pcov4))[0], np.sqrt(np.diag(exp_pcov4))[1], np.sqrt(np.diag(exp_pcov4))[2]))
ax.set_xlabel("Age_Since_Burst (in Myr)")
ax.set_ylabel("log(Warm H2 Gas Mass/M_star)")
#ax.set_yscale('log')
ax.set_title("Warm H2 Gass Mass Since Burst; Spearman r={0:.3f}, log(p)={1:.3f}".format(coef4, np.log10(p4)))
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