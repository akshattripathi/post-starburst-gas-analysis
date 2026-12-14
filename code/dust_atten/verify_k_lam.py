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
params = {'mathtext.default': 'sf', 'font.size':16}
matplotlib.rcParams.update(params)

# CCM
def a(x):
	res = []
	for i in x:
		if i>=0.3 and i<=1.1:
			res.append(0.574*i**(1.61))
		elif i>=1.1 and i<=3.3:
			y = (i-1.82)
			res.append(1 + 0.17699*y - 0.50447*y**2 - 0.02427*y**3 + 0.72085*y**4 + 0.01979*y**5 - 0.77530*y**6 + 0.32999*y**7)
		elif i>=3.3 and i<=8:
			if i<5.9:
				F_a = 0
			elif i>=5.9 and i<=8:
				F_a = -0.04473*(i-5.9)**2 - 0.009779*(i-5.9)**3
			else:
				raise Exception("Value of x outside the range of the model")
			res.append(1.752 - 0.316*i - 0.104/((i-4.67)**2 + 0.31) + F_a)
	return np.array(res)

def b(x):
	res = []
	for i in x:
		if i>=0.3 and i<=1.1:
			res.append(-0.527*i**(1.61))
		elif i>=1.1 and i<=3.3:
			y = (i-1.82)
			res.append(1.41338*y + 2.28305*y**2 + 1.07233*y**3 - 5.38434*y**4 - 0.62251*y**5 + 5.30260*y**6 - 2.09002*y**7)
		elif i>=3.3 and i<=8:
			if i<5.9:
				F_b = 0
			elif i>=5.9 and i<=8:
				F_b = 0.2130*(i-5.9)**2 + 0.1207*(i-5.9)**3
			else:
				raise Exception("Value of x outside the range of the model")
			res.append(-3.090 + 1.825*i + 1.206/((i-4.62)**2 + 0.263) + F_b)
	return np.array(res)

fig = plt.figure(figsize=(12,12))
ax = fig.add_subplot(111)
# k(x) from astropy
RV = [3.1, 3.8, 4.5, 5.1]
colors = ['red', 'orange', 'yellow', 'green']
for index, Rv in enumerate(RV):
	x = np.arange(0.3, 8.0, 0.001)
	ext = CCM89(Rv)
	k_py = ext(x)*Rv
	# k(x) from paper
	k_paper = a(x)*Rv + b(x)

	ax.plot(x, k_py, c=colors[index], linestyle='--', label='k(x)_Astropy:Rv='+str(Rv))
	ax.plot(x, k_paper, c=colors[index], linestyle='-.', label='k(x)_Paper:Rv='+str(Rv))
ax.set_xlabel("x (1/micron)")
ax.set_ylabel("k(x)")
plt.legend()
plt.show()
