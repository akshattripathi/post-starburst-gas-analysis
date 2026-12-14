import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import matplotlib

params = {'mathtext.default': 'sf', 'font.size':22}
matplotlib.rcParams.update(params)
cold_df = pd.read_csv("cold_gas_mass.csv", skiprows=[0])
warm_df = pd.read_csv("warm_gas_mass_new.csv")
s1 = pd.merge(cold_df, warm_df, how='inner', on=['name'])
fig = plt.figure(figsize=(12, 12))
ax = fig.add_subplot(111)
# because of the difference in the range of x & y values, need different scaling to make
# the error arrows appear the same size in the plot
# CAUTION: ALL SUBJECTIVE AND BASED ON THE DATA
arrow_size_x = 0.07
arrow_size_y = 0.2
for i in s1['name']:
    row = s1[s1['name']==i]
    if 'spog' in i:
        p_marker='o'
        p_color='#7fbf7b'
        p_label='SPOG'
        x, y = 10**float(row['cold_gas_mass']), float(row['warm_gas_mass'])
        x_err, y_err = row['cold_gas_mass_error'], row['warm_gas_mass_err']
        x_err, y_err = x_err.values[0], y_err.values[0]
        if x_err!='upp':
            x_err = 10**float(row['cold_gas_mass_error'])
        if y_err != 'upp':
            y_err = float(row['warm_gas_mass_err'])
    elif "R" in i:
        p_marker = 'o'
        p_color = '#91bfdb'
        p_label = 'PCA'
        x, y = float(row['cold_gas_mass'])*10**7, float(row['warm_gas_mass'])
        x_err, y_err = row['cold_gas_mass_error'], row['warm_gas_mass_err']
        x_err, y_err = x_err.values[0], y_err.values[0]
        if x_err!='upp':
            x_err = 10**7*float(row['cold_gas_mass_error'])
        if y_err != 'upp':
            y_err = float(row['warm_gas_mass_err'])
    else:
        p_marker='o'
        p_color='#fc8d59'
        p_label='E+A'
        x, y = float(row['cold_gas_mass'])*10**7, float(row['warm_gas_mass'])
        x_err, y_err = row['cold_gas_mass_error'], row['warm_gas_mass_err']
        x_err, y_err = x_err.values[0], y_err.values[0]
        if x_err!='upp':
            x_err = 10**7*float(row['cold_gas_mass_error'])
        if y_err != 'upp':
            y_err= float(row['warm_gas_mass_err'])

    if x_err!='upp' and y_err!='upp':
        ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0.434*x_err/x, capsize=5, fmt='o', marker=p_marker, color=p_color, label=p_label)
    elif x_err=='upp' and y_err!='upp':
        ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, arrow_size_x, capsize=5, fmt='o', xuplims=True, marker=p_marker, color=p_color, label=p_label)
    elif x_err!='upp' and y_err=='upp':
        ax.errorbar(np.log10(x), np.log10(y), arrow_size_y, 0.434*x_err/x, capsize=5, fmt='o', uplims=True, marker=p_marker, color=p_color, label=p_label)
    else:
        ax.errorbar(np.log10(x), np.log10(y), arrow_size_y, arrow_size_x, capsize=5, fmt='o', xuplims=True, uplims=True, marker=p_marker, color=p_color, label=p_label)

# values for the x_axis chosen after making the plot with data points
x = np.arange(7647, 10180, 500)/1000
ax.plot(x, x-5, label=r'$Warm:Cold= 10^{-5}$', linestyle='solid', c='black')
ax.plot(x, x-6, label=r'$Warm:Cold= 10^{-6}$', linestyle='dashed', c='black')
ax.plot(x, x-7, label=r'$Warm:Cold= 10^{-7}$', linestyle='dotted', c='black')
ax.plot(x, x-8, label=r'$Warm:Cold= 10^{-8}$', linestyle='dashdot', c='black')
ax.set_xlabel(r"Cold Gas Mass (in $log(\frac{M}{M_\odot}))$")
ax.set_ylabel(r"Warm Gas Mass (in $log(\frac{M}{M_\odot}))$")
ax.set_title(r'Warm Gas Mass vs. Cold Gas Mass', size=24)
#### FIX LEGEND ####
hand, labl = ax.get_legend_handles_labels()
handout = []
lablout = []
for h,l in zip(hand, labl):
    if l not in lablout:
        lablout.append(l)
        handout.append(h)
fig.legend(handout, lablout, bbox_to_anchor=(0.35, 0.89))
####################
axes = plt.gca()
axes.xaxis.label.set_size(24)
axes.yaxis.label.set_size(24)
plt.show()
