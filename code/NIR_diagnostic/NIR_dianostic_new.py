import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import math
import matplotlib
from matplotlib import container

################################# Adding PSBs #######################################################
df = pd.read_csv("../emission_lines_FIRE_new.csv")
"""
Eliminating the following:
Cond 1: FeII/Pa_beta: if either is nan AND either H2/Br_gamma is nan: None
Cond 2: FeII/Pa_beta: if either is nan AND both H2/Br_gamma are upper limits
Cond 3: H2/Br_gamma: if either is nan AND both FeII/Pa_beta are upper limits
Cond 4: FeII/Pa_beta: both are upper limits AND both H2/Br_gamma are upper limits
"""

cond_two = df[(np.isnan(df['Fe_II']) | np.isnan(df['Pa_beta'])) & (df['1-0 S(1)_err']=='upp') & (df['Br_gamma_err']=='upp')]
cond_two = list(cond_two['name'])
cond_three = df[(np.isnan(df['1-0 S(1)']) | np.isnan(df['Br_gamma'])) & (df['Fe_II_err']=='upp') & (df['Pa_beta_err']=='upp')]
cond_three = list(cond_three['name'])
cond_four = df[((df['1-0 S(1)_err']=='upp') & (df['Br_gamma_err']=='upp')) & ((df['Fe_II_err']=='upp') & (df['Pa_beta_err']=='upp'))]
cond_four = list(cond_four['name'])
un = list(np.unique(cond_two+cond_three+cond_four))
df = df[-df['name'].isin(un)]

"""
The following can be constrained using only one axis:
Cond 1: Either Fe_II or Pa_beta are NaN OR both FeII and Pa_beta are upper limits AND REMOVE
galaxies in which both H2 and Br_gamma are also upper limits OR either H2 or Br_gamma are NaN
Cond 2: Either H2 or Br_gamma are NaN OR both H2 and Br_gamma are upper limits AND REMOVE
galaxies in which both Fe_II and Pa_beta are also upper limits OR either Fe_II or Pa_beta are NaN
"""

cond_H2 = df[(np.isnan(df['Fe_II']) | np.isnan(df['Pa_beta'])) | ((df['Fe_II_err']=='upp') & (df['Pa_beta_err']=='upp'))]
for gal in cond_H2['name']:
	my_gal = cond_H2[cond_H2['name'] == gal]
	H2, H2_err = my_gal['1-0 S(1)'].values[0], my_gal['1-0 S(1)_err'].values[0]
	Brg, Brg_err = my_gal['Br_gamma'].values[0], my_gal['Br_gamma_err'].values[0]
	val = float(H2)/float(Brg)
	if H2_err == 'upp':
		print("{0}: H2/Br_gamma < {1:.2f}".format(my_gal['name'].values[0], val))
	elif Brg_err == 'upp':
		print("{0}: H2/Br_gamma > {1:.2f}".format(my_gal['name'].values[0], val))
	else:
		val_err = val * np.sqrt((float(H2_err)/float(H2))**2 + (float(Brg_err)/float(Brg))**2)
		print("{0}: H2/Br_gamma = {1:.2f}\u00B1{2:.2f}".format(my_gal['name'].values[0], val, val_err))

cond_FeII = df[(np.isnan(df['1-0 S(1)']) | np.isnan(df['Br_gamma'])) | ((df['1-0 S(1)_err']=='upp') & (df['Br_gamma_err']=='upp'))]
for gal in cond_FeII['name']:
	my_gal = cond_FeII[cond_FeII['name'] == gal]
	FeII, FeII_err = my_gal['Fe_II'].values[0], my_gal['Fe_II_err'].values[0]
	Pab, Pab_err = my_gal['Pa_beta'].values[0], my_gal['Pa_beta_err'].values[0]
	val = float(FeII)/float(Pab)
	if FeII_err == 'upp':
		print("{0}: FeII/Pa_beta < {1:.2f}".format(my_gal['name'].values[0], val))
	elif Pab_err == 'upp':
		print("{0}: FeII/Pa_beta > {1:.2f}".format(my_gal['name'].values[0], val))
	else:
		val_err = val * np.sqrt((float(FeII_err)/float(FeII))**2 + (float(Pab_err)/float(Pab))**2)
		print("{0}: FeII/Pa_beta = {1:.2f}\u00B1{2:.2f}".format(my_gal['name'].values[0], val, val_err))


df = df[-df['name'].isin(list(cond_H2['name']))]
df = df[-df['name'].isin(list(cond_FeII['name']))]

params = {'mathtext.default': 'sf', 'font.size': 14}
matplotlib.rcParams.update(params)
fig = plt.figure(figsize=(14,12))
ax = fig.add_subplot(111)

# Dictionary with manually entered values for the error
y_err_dict = {'H03': 5, 'S05': 5, 'spog21781': 3.5, 'spog53375': 3.8}
x_err_dict = {'H03': 30, 'S05': 3.8, 'spog21781': 3.5, 'R07': 4, 'spog31389': 25, 'spog53375': 3.8}
marker_dict = {'H03': '$\\nearrow$', 'S05': '$\\nearrow$', 'R02': 'o', 'R05': 'o', 'R07': '$\\rightarrow$',
'spog21781': '$\\nearrow$', 'spog31389': '$\\rightarrow$', 'spog53375': '$\\nearrow$'}
capsize_dict = {'H03': 0, 'S05': 0, 'R02': 4, 'R05': 4, 'R07': 5, 'spog21781': 0, 'spog31389': 5, 'spog53375': 0}
marker_size = {'H03': 25, 'S05': 25, 'R02': 8, 'R05': 8, 'R07': 25, 'spog21781': 25, 'spog31389': 25, 'spog53375': 25}

for index, name in enumerate(df['name']):
	if "spog" in name:
		my_color = "#2ecc71"
		my_label = "SPOG"
	elif "R" in name:
		my_color = "#3498db"
		my_label = "PCA"
	else:
		my_color = "#e74c3c"
		my_label ="E+A"
	obj = df[df['name'] == name]
	y_num, y_den = float(obj['Fe_II']), float(obj['Pa_beta'])
	y_num_err, y_den_err = obj['Fe_II_err'], obj['Pa_beta_err']
	x_num, x_den = float(obj['1-0 S(1)']), float(obj['Br_gamma'])
	x_num_err, x_den_err = obj['1-0 S(1)_err'], obj['Br_gamma_err']
	try:
		y_err = (y_num/y_den) * np.sqrt((float(y_num_err)/y_num)**2 + (float(y_den_err)/y_den)**2)
	except:
		#y_err = y_err_dict[name]
		y_err = 0
	try:
		x_err = (x_num/x_den) * np.sqrt((float(x_num_err)/x_num)**2 + (float(x_den_err)/x_den)**2)
	except:
		#x_err = x_err_dict[name]
		x_err = 0
	#ax.annotate(name, (float(obj['1-0 S(1)'])/float(obj['Br_gamma']), float(obj['Fe_II'])/float(obj['Pa_beta'])))
	ax.errorbar(float(obj['1-0 S(1)'])/float(obj['Br_gamma']), float(obj['Fe_II'])/float(obj['Pa_beta']), y_err, x_err,  
		capsize=capsize_dict[name], markersize=marker_size[name], marker=marker_dict[name], color=my_color)
########################## End of Adding PSBs #######################################################


########################## Adding Comparison Sample #################################################
########################## Starbursts
df = pd.read_csv('starbursts.csv')
# The values for starbursts from Veilleux+97 are not accurate since I used the ratios directly from Table 6 of the paper
# Instead, the value of H2 is just the value of H2/Br_gamma and Br_gamma's value of flux is 1
# The erorr for both emission lines is set to be 0
refs = {'Riffel et al. 2006 (SB)': '*', 'Martins et al. 2013': 's', 'Martins et al. 2013_nuc': '+', 
'Dale et al. 2004': 'o', 'Riffel et al. 2013a (SFG)': 'h', 'Izotov & Thuan 2011 (BCGs)': 'p'}
for ref in refs.keys():
	mySam = df[df['ref'] == ref]
	mySam_x = mySam['H2']/mySam['Brg']
	mySam_x_err = mySam_x * np.sqrt((mySam['H2_err']/mySam['H2'])**2 + (mySam['Brg_err']/mySam['Brg'])**2)
	mySam_y = mySam['FeII']/mySam['Pab']
	mySam_y_err = mySam_y * np.sqrt((mySam['FeII_err']/mySam['FeII'])**2 + (mySam['Pab_err']/mySam['Pab'])**2)
	for x, y, x_err, y_err in zip(mySam_x, mySam_y, mySam_x_err, mySam_y_err):
		x_err, y_err = 0, 0 # To make the display cleaner
		ax.errorbar(x, y, y_err, x_err, color='#85c1e9', marker=refs[ref],
		capsize=0, markersize=10, markerfacecolor='None')
	g = ax.scatter(0,0, c='#85c1e9', marker=refs[ref], s=150, label=ref)
	g.set_facecolor('none')
	g.set_edgecolor('#85c1e9')

df = pd.read_csv('seyferts.csv')
refs = {'Riffel et al. 2006 (Sy)': '+', 'Veilleux et al. 1997 (Sy)': '^'}
for ref in refs.keys():
	mySam = df[df['ref'] == ref]
	mySam_x = mySam['H2']/mySam['Brg']
	mySam_x_err = mySam_x * np.sqrt((mySam['H2_err']/mySam['H2'])**2 + (mySam['Brg_err']/mySam['Brg'])**2)
	mySam_y = mySam['FeII']/mySam['Pab']
	mySam_y_err = mySam_y * np.sqrt((mySam['FeII_err']/mySam['FeII'])**2 + (mySam['Pab_err']/mySam['Pab'])**2)
	for x, y, x_err, y_err in zip(mySam_x, mySam_y, mySam_x_err, mySam_y_err):
		x_err, y_err = 0, 0 # To make the display cleaner
		ax.errorbar(x, y, y_err, x_err, color='#f1948A', marker=refs[ref],
		capsize=0, markersize=10, markerfacecolor='None')
	g = ax.scatter(0,0, c='#f1948A', marker=refs[ref], s=150, label=ref)
	g.set_facecolor('none')
	g.set_edgecolor('#f1948A')

df = pd.read_csv('LINERs.csv')
# What was done for Veilleux+97 starbursts in the table is also true for Larkin+98 LINERs
refs = {'Larkin et al. 1998 (LINER)': 'D', 'Riffel et al. 2013a (LINER)': 'd'}
for ref in refs.keys():
	mySam = df[df['ref'] == ref]
	mySam_x = mySam['H2']/mySam['Brg']
	mySam_x_err = mySam_x * np.sqrt((mySam['H2_err']/mySam['H2'])**2 + (mySam['Brg_err']/mySam['Brg'])**2)
	mySam_y = mySam['FeII']/mySam['Pab']
	mySam_y_err = mySam_y * np.sqrt((mySam['FeII_err']/mySam['FeII'])**2 + (mySam['Pab_err']/mySam['Pab'])**2)
	for x, y, x_err, y_err in zip(mySam_x, mySam_y, mySam_x_err, mySam_y_err):
		x_err, y_err = 0, 0 # To make the display cleaner
		ax.errorbar(x, y, y_err, x_err, color='#b682df', marker=refs[ref],
		capsize=0, markersize=10, markerfacecolor='None')
	g = ax.scatter(0,0, c='#f1948A', marker=refs[ref], s=150, label=ref)
	g.set_facecolor('none')
	g.set_edgecolor('#b682df')

# From Larkin et al. 1998
ax.errorbar(2, 0.6, 0, 0.5, c='#b682df', marker='D', capsize=0, markersize=10, markerfacecolor='None',
	xuplims=True)
ax.errorbar(2, 0.6, 0, 0.6, c='#b682df', marker='D', capsize=0, markersize=10, markerfacecolor='None',
	xuplims=True)
ax.errorbar(20, 5.3, 0, 7, c='#b682df', marker='D', capsize=0, markersize=10, markerfacecolor='None',
	xuplims=True)
ax.errorbar(1, 0.7, 0, 0.4, c='#b682df', marker='D', capsize=0, markersize=10, markerfacecolor='None',
	xuplims=True)
ax.errorbar(11, 0.5, 0.2, 0, c='#b682df', marker='D', capsize=0, markersize=10, markerfacecolor='None',
	uplims=True)

########################## End of Adding PSBs #######################################################

plt.gca().add_patch(plt.Rectangle((0.001,0.001), 0.4, 0.6, edgecolor="#000000", facecolor="#FFFFFF"))
plt.gca().add_patch(plt.Rectangle((0, 0.6), 6, 2-0.6, edgecolor="#FFFFFF", facecolor="#FFFFFF"))
plt.gca().add_patch(plt.Rectangle((0.4, 0.001), 6-0.4, 0.6, edgecolor="#FFFFFF", facecolor="#FFFFFF"))
plt.gca().add_patch(plt.Rectangle((6, 0), 200-6, 20, edgecolor="#000000", facecolor="#ffffff"))
plt.gca().add_patch(plt.Rectangle((0.001, 2), 200-0.001, 20-2, edgecolor="#FFFFFF", facecolor="#FFFFFF"))
plt.hlines(0.6, 0, 0.4, linestyles='solid', color="black")
plt.vlines(0.4, 0, 0.6, linestyles='solid', color="black")
plt.hlines(2, 0, 6, linestyles='solid', color='black')
plt.vlines(6, 0, 2, linestyles='solid', color='black')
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
ax.errorbar(0,0,0,0,capsize=0,markersize=5,marker='o',label='E+A',color='#e74c3c')
ax.errorbar(0,0,0,0,capsize=0,markersize=5,marker='o',label='SPOG',color='#2ecc71')
ax.errorbar(0,0,0,0,capsize=0,markersize=5,marker='o',label='PCA',color='#3498db')
hand, labl = ax.get_legend_handles_labels()
handout = []
lablout = []
for h,l in zip(hand, labl):
    if l not in lablout:
        lablout.append(l)
        handout.append(h)
fig.legend(handout, lablout, bbox_to_anchor=(0.43, 0.89), fontsize=18)
####################
axes = plt.gca()
axes.xaxis.label.set_size(24)
axes.yaxis.label.set_size(24)
plt.show()
