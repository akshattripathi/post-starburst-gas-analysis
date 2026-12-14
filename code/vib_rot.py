import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

df = pd.read_csv("h2_emission_lines.csv")
names = df['name']
S_1_0_1, S_1_0_1_err = df["1-0 S(1)"], df["1-0 S(1)_err"]
S_2_1_1, S_2_1_1_err = df["2-1 S(1)"], df["2-1 S(1)_err"]
S_1_0_2, S_1_0_2_err = df["1-0 S(2)"], df["1-0 S(2)_err"]
S_1_0_0, S_1_0_0_err = df["1-0 S(0)"], df["1-0 S(0)_err"]

def prep_data(x, y, x_err, y_err):
	ratio, T_err = [], []
	for i in range(len(x)):
		ratio.append(x[i]/y[i])
		if x_err[i] != 'upp' and y_err[i] != 'upp':
			# Even though the variable is T_err, the value added to it here is the
			# error in ratio of x/y;  not error in the temperature itself
			T_err.append((x[i]/y[i]) * np.sqrt((float(x_err[i])/(x[i]))**2 + (float(y_err[i])/(y[i]))**2))
		elif x_err[i] == 'upp' and y_err[i] != 'upp':
			T_err.append('low')
		elif x_err[i] != 'upp' and y_err[i] == 'upp':
			T_err.append('upp')
		else:
			T_err.append('err')
	return ratio, T_err

def calc_T_vib(emiss_ratio, emiss_ratio_err):
	T_vib = 5600/np.log(1.355 * np.array(emiss_ratio))
	for i in range(len(emiss_ratio_err)):
		if emiss_ratio_err[i] != 'upp' and emiss_ratio_err[i] != 'err' and emiss_ratio_err[i] != 'low':
			emiss_ratio_err[i] = emiss_ratio_err[i] * 1.355
			emiss_ratio_err[i] = emiss_ratio_err[i]/(emiss_ratio[i] * 1.355)
			emiss_ratio_err[i] = T_vib[i] * emiss_ratio_err[i]/emiss_ratio[i]
	return T_vib, emiss_ratio_err

def calc_T_rot(emiss_ratio, emiss_ratio_err):
	T_rot = -1113/np.log(0.323 * np.array(emiss_ratio))
	for i in range(len(emiss_ratio_err)):
		if emiss_ratio_err[i] != 'upp' and emiss_ratio_err[i] != 'err' and emiss_ratio_err[i] != 'low':
			emiss_ratio_err[i] = emiss_ratio_err[i] * 0.323
			emiss_ratio_err[i] = emiss_ratio_err[i]/(emiss_ratio[i] * 0.323)
			emiss_ratio_err[i] = T_rot[i] * emiss_ratio_err[i]/emiss_ratio[i]
	return T_rot, emiss_ratio_err

ratio, error = prep_data(S_1_0_1, S_2_1_1, S_1_0_1_err, S_2_1_1_err)
T_vib, T_vib_err = calc_T_vib(ratio, error)
ratio, error = prep_data(S_1_0_2, S_1_0_0, S_1_0_2_err, S_1_0_0_err)
T_rot, T_rot_err = calc_T_rot(ratio, error)

for i in range(len(T_vib)):
	if not np.isnan(T_vib[i]) and not np.isnan(T_rot[i]) and T_vib[i] >=0 and T_rot[i] >= 0 and T_vib_err[i] != 'err' and T_rot_err[i] != 'err':
		print(names[i], T_vib[i], T_vib_err[i], T_rot[i], T_rot_err[i])