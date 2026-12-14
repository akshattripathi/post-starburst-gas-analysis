import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

labels = ['1e-4 uG', '0.5 uG', '1.0 uG', '2.0 uG', '3.23 uG', '4.0 uG', '5.0 uG', '10.0 uG']
models = ['M_n1_b0_sp_lines.txt', 'M_n1_b0_5_sp_lines.txt', 'M_n1_b1_sp_lines.txt',
'M_n1_b2_sp_lines.txt', 'M_n1_be_sp_lines.txt', 'M_n1_b4_sp_lines.txt', 'M_n1_b5_sp_lines.txt',
'M_n1_b10_sp_lines.txt']

fig = plt.figure(figsize=(12,12))
ax = fig.add_subplot(111)

for index, model in enumerate(models):
	df = pd.read_csv("emission_line_ratios/" + model, delim_whitespace=True, header=10)
	Halpha = df[df['ID'] == '1434']
	OI = df[df['ID'] == '1422']
	OIII = df[df['ID'] == '1400']
	Hbeta = df[df['ID'] == '1393']

	velocities = OIII.keys()[4:]
	OIII_values, OI_values, Halpha_values = [], [], []
	for v in velocities:
		OIII_values.append(float(OIII[v]))
		OI_values.append(float(OI[v]))
		Halpha_values.append(float(Halpha[v]))

	x, y= [], []
	for i in range(len(OIII_values)):
		y.append(OIII_values[i])
		x.append(OI_values[i]/Halpha_values[i])

	ax.plot(np.log10(x), np.log10(y), c='red', label='Solar Abundance, n=1.0')

models = ['R_n1_b0_sp_lines.txt', 'R_n1_b0_5_sp_lines.txt', 'R_n1_b1_sp_lines.txt',
'R_n1_b2_sp_lines.txt', 'R_n1_be_sp_lines.txt', 'R_n1_b4_sp_lines.txt', 'R_n1_b5_sp_lines.txt',
'R_n1_b10_sp_lines.txt']
for index, model in enumerate(models):
	df = pd.read_csv("emission_line_ratios/" + model, delim_whitespace=True, header=10)
	Halpha = df[df['ID'] == '1434']
	OI = df[df['ID'] == '1422']
	OIII = df[df['ID'] == '1400']
	Hbeta = df[df['ID'] == '1393']

	velocities = OIII.keys()[4:]
	OIII_values, OI_values, Halpha_values = [], [], []
	for v in velocities:
		OIII_values.append(float(OIII[v]))
		OI_values.append(float(OI[v]))
		Halpha_values.append(float(Halpha[v]))

	x, y= [], []
	for i in range(len(OIII_values)):
		y.append(OIII_values[i])
		x.append(OI_values[i]/Halpha_values[i])
	ax.plot(np.log10(x), np.log10(y), c='orange', label='Solar x2 Abundance, n=1.0')

models = ['J_n1_b0_sp_lines.txt', 'J_n1_b0_5_sp_lines.txt', 'J_n1_b1_sp_lines.txt',
'J_n1_b2_sp_lines.txt', 'J_n1_be_sp_lines.txt', 'J_n1_b4_sp_lines.txt', 'J_n1_b5_sp_lines.txt',
'J_n1_b10_sp_lines.txt']
for index, model in enumerate(models):
	df = pd.read_csv("emission_line_ratios/" + model, delim_whitespace=True, header=10)
	Halpha = df[df['ID'] == '1434']
	OI = df[df['ID'] == '1422']
	OIII = df[df['ID'] == '1400']
	Hbeta = df[df['ID'] == '1393']

	velocities = OIII.keys()[4:]
	OIII_values, OI_values, Halpha_values = [], [], []
	for v in velocities:
		OIII_values.append(float(OIII[v]))
		OI_values.append(float(OI[v]))
		Halpha_values.append(float(Halpha[v]))

	x, y= [], []
	for i in range(len(OIII_values)):
		y.append(OIII_values[i])
		x.append(OI_values[i]/Halpha_values[i])
	ax.plot(np.log10(x), np.log10(y), c='yellow', label='Dopita 2005 Abundance, n=1.0')

models = ['V_n10_b0_001_sp_lines.txt', 'V_n10_b0_01_sp_lines.txt', 'V_n10_b0_1_sp_lines.txt',
'V_n10_b1_sp_lines.txt', 'V_n10_b1_58_sp_lines.txt', 'V_n10_b3_16_sp_lines.txt', 'V_n10_b5_sp_lines.txt',
'V_n10_b6_32_sp_lines.txt', 'V_n10_b10_sp_lines.txt', 'V_n10_b10_2_sp_lines.txt', 'V_n10_b12_65_sp_lines.txt',
'V_n10_b15_8_sp_lines.txt', 'V_n10_b20_sp_lines.txt', 'V_n10_b30_sp_lines.txt', 'V_n10_b40_sp_lines.txt',
'V_n10_b50_sp_lines.txt', 'V_n10_b100_sp_lines.txt']
for index, model in enumerate(models):
	df = pd.read_csv("emission_line_ratios/" + model, delim_whitespace=True, header=10)
	Halpha = df[df['ID'] == '1434']
	OI = df[df['ID'] == '1422']
	OIII = df[df['ID'] == '1400']
	Hbeta = df[df['ID'] == '1393']

	velocities = OIII.keys()[4:]
	OIII_values, OI_values, Halpha_values = [], [], []
	for v in velocities:
		OIII_values.append(float(OIII[v]))
		OI_values.append(float(OI[v]))
		Halpha_values.append(float(Halpha[v]))

	x, y= [], []
	for i in range(len(OIII_values)):
		y.append(OIII_values[i])
		x.append(OI_values[i]/Halpha_values[i])
	ax.plot(np.log10(x), np.log10(y), c='darkgreen', label='Solar Abundance, n=10.0')

models = ['L_n100_b0_001_sp_lines.txt', 'L_n100_b0_01_sp_lines.txt', 'L_n100_b0_1_sp_lines.txt',
'L_n100_b1_sp_lines.txt', 'L_n100_be_sp_lines.txt', 'L_n100_b5_sp_lines.txt', 'L_n100_b10_sp_lines.txt',
'L_n100_b20_sp_lines.txt', 'L_n100_b40_sp_lines.txt', 'L_n100_b50_sp_lines.txt', 'L_n100_b100_sp_lines.txt']
for index, model in enumerate(models):
	df = pd.read_csv("emission_line_ratios/" + model, delim_whitespace=True, header=10)
	Halpha = df[df['ID'] == '1434']
	OI = df[df['ID'] == '1422']
	OIII = df[df['ID'] == '1400']
	Hbeta = df[df['ID'] == '1393']

	velocities = OIII.keys()[4:]
	OIII_values, OI_values, Halpha_values = [], [], []
	for v in velocities:
		OIII_values.append(float(OIII[v]))
		OI_values.append(float(OI[v]))
		Halpha_values.append(float(Halpha[v]))

	x, y= [], []
	for i in range(len(OIII_values)):
		y.append(OIII_values[i])
		x.append(OI_values[i]/Halpha_values[i])
	ax.plot(np.log10(x), np.log10(y), c='green', label='Solar Abundance, n=100.0')

ax.set_xlabel('log10(OI/Halpha)')
ax.set_ylabel('log10(OIII/Hbeta)')
#### FIX LEGEND ####
hand, labl = ax.get_legend_handles_labels()
handout = []
lablout = []
for h,l in zip(hand, labl):
    if l not in lablout:
        lablout.append(l)
        handout.append(h)
fig.legend(handout, lablout, bbox_to_anchor=(0.36, 0.87))
####################
plt.show()
