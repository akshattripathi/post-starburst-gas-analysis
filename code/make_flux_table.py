import numpy as np
import pandas as pd

df = pd.read_csv('emission_lines_FIRE_new.csv')

my_gals = list(df['name'])

atomic_emiss_lines = ['Pa_delta', 'Pa_gamma', 'Fe_II', 'Pa_beta', 'Pa_alpha', 'Br_delta', 'Br_gamma']
molec_emiss_lines = ['1-0 S(3)', '1-0 S(2)', '1-0 S(1)', '1-0 S(0)', '1-0 Q(3)', '2-1 S(1)']

"""
for the_gal in my_gals:
	my_gal = df[df['name']==the_gal]
	atomic_emiss_lines_val = []
	
	for emiss_line in atomic_emiss_lines:
		try:
			float(my_gal[emiss_line+'_err'])
		except:
			atomic_emiss_lines_val.append("$<${0:.3f}".format(float(my_gal[emiss_line])/(1e-15)))
		else:
			if np.isnan(float(my_gal[emiss_line])/(1e-15)):
				atomic_emiss_lines_val.append("--")
			else:
				atomic_emiss_lines_val.append("{0:.3f}$\pm${1:.3f}".format(float(my_gal[emiss_line])/(1e-15),
				float(my_gal[emiss_line + '_err'])/(1e-15)))

	print("{0} & {1} & {2} & {3} & {4} & {5} & {6} & {7} {8}{9}".format(the_gal, atomic_emiss_lines_val[0],
		atomic_emiss_lines_val[1], atomic_emiss_lines_val[2], atomic_emiss_lines_val[3],
		atomic_emiss_lines_val[4], atomic_emiss_lines_val[5], atomic_emiss_lines_val[6], '\\', '\\'))
"""

for the_gal in my_gals:
	my_gal = df[df['name']==the_gal]
	molec_emiss_lines_val = []
	
	for emiss_line in molec_emiss_lines:
		try:
			float(my_gal[emiss_line+'_err'])
		except:
			molec_emiss_lines_val.append("$<${0:.3f}".format(float(my_gal[emiss_line])/(1e-15)))
		else:
			if np.isnan(float(my_gal[emiss_line])/(1e-15)):
				molec_emiss_lines_val.append("--")
			else:
				molec_emiss_lines_val.append("{0:.3f}$\pm${1:.3f}".format(float(my_gal[emiss_line])/(1e-15),
				float(my_gal[emiss_line + '_err'])/(1e-15)))

	print("{0} & {1} & {2} & {3} & {4} & {5} & {6} {7}{8}".format(the_gal, molec_emiss_lines_val[0],
		molec_emiss_lines_val[1], molec_emiss_lines_val[2], molec_emiss_lines_val[3],
		molec_emiss_lines_val[4], molec_emiss_lines_val[5], '\\', '\\'))