import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import math
import matplotlib

df = pd.read_csv("../emission_lines_FIRE.csv")
"""
Eliminating the following:
FeII/Pa_beta: if either is nan AND either H2/Br_gamma is nan: None
FeII/Pa_beta: if either is nan AND both H2/Br_gamma are upper limits: H12, spog121136, spog121948, spog123195, spog133821, spog16618, spog29822, spog31671, spog3338, spog9026, spog9119
H2/Br_gamma: if either is nan AND both FeII/Pa_beta are upper limits: spog116424
FeII/Pa_beta: both are upper limits AND both H2/Br_gamma are upper limits: H07, H15, S01, S08, spog105087, spog122231, spog132985, spog154633
"""

un = ['H12', 'spog121136', 'spog121948', 'spog123195', 'spog133821', 'spog16618', 'spog29822', 
'spog31671', 'spog3338', 'spog9026', 'spog9119', 'spog116424', 'H07', 'H15', 'S01', 'S08', 
'spog105087', 'spog122231', 'spog132985', 'spog154633']
df = df[-df['name'].isin(un)]

# Either FeII or Pa_beta are NaN AND (neither H2 nor Br_gamma are NaN) nor are they both upper limits
# For the other way around, found only spog11624, which was earlier eliminated
# one is constrained only by Br_gamma and H2
one = ['S14', 'spog126938', 'spog13479', 'spog140431', 'spog140750', 'spog149975', 
'spog150201', 'spog17423', 'spog27090', 'spog29280', 'spog62524']
df_one = df[df['name'].isin(one)]
# For df_one:
# No object for which both 1-0 S(1) & Br_gamma are upper limits
# Neither upper limits: spog140750
# H2 an upper limit, but not Br_gamma: spog126938
# Br_gamma an upper limit, but not H2: S14, spog13479, spog140431, spog149975, spog150201, spog17423, spog27090, spog29280, spog62524
for name in df_one['name']:
	val = df_one[df_one['name'] == name]
	H2_flux, H2_err = float(val['1-0 S(1)']), val['1-0 S(1)_err']
	Br_flux, Br_err = float(val['Br_gamma']), val['Br_gamma_err']
	if name == 'spog140750':
		H2_err, Br_err = float(H2_err), float(Br_err)
		ratio_err = (H2_flux/Br_flux) * np.sqrt((H2_err/H2_flux)**2 + (Br_err/Br_flux)**2)
		print("{0}: H2/Br_gamma= {1} \u00B1 {2}".format(name, H2_flux/Br_flux, ratio_err))
	elif name == 'spog126938':
		print("{0}: H2/Br_gamma < {1}".format(name, H2_flux/Br_flux))
	else:
		print("{0}: H2/Br_gamma > {1}".format(name, H2_flux/Br_flux))

df = df[-df['name'].isin(one)]
x_upp_lim = {}
x_low_lim = {}
y_upp_lim = {}
y_low_lim = {}

for name in df['name']:
	obj = df[df['name'] == name]
	if (obj['1-0 S(1)_err'] == 'upp').values[0]:
		x_upp_lim[name] = True
	else:
		x_upp_lim[name] = False
	if (obj['Br_gamma_err'] == 'upp').values[0]:
		x_low_lim[name] = True
	else:
		x_low_lim[name] = False
	if (obj['Fe_II_err'] == 'upp').values[0]:
		y_upp_lim[name] = True
	else:
		y_upp_lim[name] = False
	if (obj['Pa_beta_err'] == 'upp').values[0]:
		y_low_lim[name] = True
	else:
		y_low_lim[name] = False

params = {'mathtext.default': 'sf', 'font.size': 14}
matplotlib.rcParams.update(params)
fig = plt.figure(figsize=(12,12))
ax = fig.add_subplot(111)

# Dictionary with manually entered values for the error
y_err_dict = {'H03': 5, 'H08': 0.0045, 'H11': 2.5, 'H17': 7, 'S02': 0.5, 'S04': 0.5, 'S05': 5, 'S15': 0.3, 'spog115597': 0.3, 'spog21781': 3.5, 'spog32775': 0.65, 'spog33337': 3.8, 'spog53375': 3.8}
x_err_dict = {'H03': 30, 'H08': 5, 'H11': 0.2, 'H17': 0.2, 'S02': 16, 'S04': 3.5, 'S05': 3.8, 'S15': 0.06, 'R07': 4, 'spog115597': 4, 'spog31389': 25, 'spog32775': 0.2, 'spog33337': 3.8, 'spog53375': 3.8}

print("\n\n")
for index, name in enumerate(df['name']):
	if name=='spog117488' or name=='spog3216':
		continue
	if "spog" in name:
		my_color = "#7fbf7b"
		my_label = "SPOG"
	elif "R" in name:
		my_color = "#91bfdb"
		my_label = "PCA"
	else:
		my_color = "#fc8d59"
		my_label ="E+A"
	obj = df[df['name'] == name]
	y_num, y_den = float(obj['Fe_II']), float(obj['Pa_beta'])
	y_num_err, y_den_err = obj['Fe_II_err'], obj['Pa_beta_err']
	x_num, x_den = float(obj['1-0 S(1)']), float(obj['Br_gamma'])
	x_num_err, x_den_err = obj['1-0 S(1)_err'], obj['Br_gamma_err']
	try:
		y_err = (y_num/y_den) * np.sqrt((float(y_num_err)/y_num)**2 + (float(y_den_err)/y_den)**2)
	except:
		y_err = y_err_dict[name]
	try:
		x_err = (x_num/x_den) * np.sqrt((float(x_num_err)/x_num)**2 + (float(x_den_err)/x_den)**2)
	except:
		x_err = x_err_dict[name]
	troublesome_x = ['H17', 'H11', 'spog32775']
	troublesome_y = ['S15', 'S04', 'spog115597', 'S02']
	if name in troublesome_x:
		ax.errorbar(float(obj['1-0 S(1)'])/float(obj['Br_gamma']), float(obj['Fe_II'])/float(obj['Pa_beta']), y_err, x_err, xlolims=True, lolims=y_low_lim[name], uplims=y_upp_lim[name], capsize=5, fmt='o', color=my_color, label=my_label)
		ax.errorbar(float(obj['1-0 S(1)'])/float(obj['Br_gamma']), float(obj['Fe_II'])/float(obj['Pa_beta']), y_err, x_err, xuplims=True, lolims=y_low_lim[name], uplims=y_upp_lim[name], capsize=5, fmt='o', color=my_color, label=my_label)
		#continue
	elif name in troublesome_y:
		ax.errorbar(float(obj['1-0 S(1)'])/float(obj['Br_gamma']), float(obj['Fe_II'])/float(obj['Pa_beta']), y_err, x_err, lolims=True, xlolims=x_low_lim[name], xuplims=x_upp_lim[name], capsize=5, fmt='o', color=my_color, label=my_label)
		ax.errorbar(float(obj['1-0 S(1)'])/float(obj['Br_gamma']), float(obj['Fe_II'])/float(obj['Pa_beta']), y_err, x_err, uplims=True, xlolims=x_low_lim[name], xuplims=x_upp_lim[name], capsize=5, fmt='o', color=my_color, label=my_label)
		#continue
	else:
		ax.errorbar(float(obj['1-0 S(1)'])/float(obj['Br_gamma']), float(obj['Fe_II'])/float(obj['Pa_beta']), y_err, x_err, lolims=y_low_lim[name], uplims=y_upp_lim[name], xuplims=x_upp_lim[name], xlolims=x_low_lim[name], capsize=5, marker='o', color=my_color, label=my_label)
	ax.annotate(name, (float(obj['1-0 S(1)'])/float(obj['Br_gamma']), float(obj['Fe_II'])/float(obj['Pa_beta'])))
	print("{0}: H2/Br_gamma={1:.3f} FeII/Pa_beta={2:.3f}".format(name, float(obj['1-0 S(1)'])/float(obj['Br_gamma']), float(obj['Fe_II'])/float(obj['Pa_beta'])))


plt.gca().add_patch(plt.Rectangle((0.001,0.001), 0.4, 0.6, edgecolor=None, facecolor="#FFB2B2"))
plt.gca().add_patch(plt.Rectangle((0, 0.6), 6, 2-0.6, edgecolor=None, facecolor="#B2D8B2"))
plt.gca().add_patch(plt.Rectangle((0.4, 0.001), 6-0.4, 0.6, edgecolor=None, facecolor="#B2D8B2"))
plt.gca().add_patch(plt.Rectangle((6, 0), 200-6, 20, edgecolor=None, facecolor="#FFFFB2"))
plt.gca().add_patch(plt.Rectangle((0.001, 2), 200-0.001, 20-2, edgecolor=None, facecolor="#FFFFB2"))
plt.hlines(0.6, 0, 0.4, linestyles='solid', color="black")
plt.vlines(0.4, 0, 0.6, linestyles='solid', color="black")
plt.hlines(2, 0, 6, linestyles='dashed', color='black')
plt.vlines(6, 0, 2, linestyles='dashed', color='black')
plt.xlim([0.001, 100])
plt.ylim([0.001, 20])
plt.title(r"NIR Diagnostic Diagram", size=24)
plt.xlabel(r"$H_{2} (21218 {\AA})/Br\gamma$")
plt.ylabel(r"$[Fe II] (12570 {\AA})/Pa\beta$")
plt.text(0.02, 0.02, s="SFGs", size=20, weight='bold')
plt.text(1, 0.1, s="AGNs", size=20, weight='bold')
plt.text(10, 1.0, s="LINERs", size=20, weight='bold')
plt.xscale('log', base=10)
plt.yscale('log', base=10)
#### FIX LEGEND ####
hand, labl = ax.get_legend_handles_labels()
handout = []
lablout = []
for h,l in zip(hand, labl):
    if l not in lablout:
        lablout.append(l)
        handout.append(h)
fig.legend(handout, lablout, bbox_to_anchor=(0.25, 0.86))
####################
axes = plt.gca()
axes.xaxis.label.set_size(24)
axes.yaxis.label.set_size(24)
plt.show()
