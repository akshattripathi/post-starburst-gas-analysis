import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyneb as pn
from scipy.optimize import root_scalar
import warnings
warnings.filterwarnings("ignore")

RV  = 3.1
# optical 
def a(x):
    y = x - 1.82
    return 1 + 0.17699*y - 0.50447*y**2 - 0.02427*y**3 + 0.72085*y**4 + 0.01979 * y**5 - 0.77530 * y**6 + 0.32999*y**7

def b(x):
	y = x - 1.82
	return 1.41338*y + 2.28305*y**2 + 1.07233*y**3 - 5.38434*y**4 - 0.62251*y**5 + 5.30260*y**6 - 2.09002*y**7
OII_3727_inv = 1/0.3727

# UV attenuation correction
def a_UV(x):
    return 1.752 - 0.316*x - 0.104/((x-4.67)**2 + 0.341)

def b_UV(x):
    return -3.090 + 1.825 * x + 1.206/((x-4.62)**2 + 0.263)
OII_2470_inv = 1/0.2470

def get_T(T, n_e, r):
    return ((7.9 * np.exp((3.29 * 10**4)/T))/(1 + ((4.5 * 10**(-4) * n_e)/(T**(1/2))))) - r

final_T, final_D, density = [], [], []
data = pd.read_csv("high_density_test.csv")
A_V = data['AV']
D = data['d']
R = data['OIII_5007']/data['OIII_4363']
OII_2470, OII_3727 = data['OII_2470'], data['OII_3727']
SII_4069, SII_6716 = data['SII_4069'], data['SII_6716']+data['SII_6731']
for index,r in enumerate(R):
    if not np.isnan(r):
        try:
            res = root_scalar(get_T, args=(1, r), method='ridder', bracket=[1, 10**8], maxiter=1000000)
        except ValueError:
            res = root_scalar(get_T, args=(1, r), method='ridder', bracket=[-0.1, 10**8], maxiter=1000000)
        if res.flag == 'converged':
            A_3727 = (a(OII_3727_inv) + b(OII_3727_inv)/RV) * A_V[index]
            A_2470 = (a_UV(OII_2470_inv) + b_UV(OII_2470_inv)/RV) * A_V[index]
            OII = pn.Atom('O', 2)
            SII = pn.Atom('S', 2)
            den_r = (OII_2470[index]*10**(0.4*A_2470))/(OII_3727[index]*10**(0.4*A_3727))
            den = OII.getTemDen(int_ratio=den_r, tem=res.root, to_eval='L(2470)/L(3727)')
            final_D.append(D[index])
            final_T.append(res.root)
            print("d={0}, T={1:.2f}, OII_dens={2:.2f}".format(D[index], res.root, den))