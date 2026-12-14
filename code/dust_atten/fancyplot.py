import numpy as np
import matplotlib.pyplot as plt
import math
from math import sqrt

blue_x = np.linspace(0, 3.5, 100)*10 + 20; blue_y = np.linspace(0, 3.5, 100)*10*1.428 + 20
E_BV = np.linspace(0, int(1e6), int(1e6))/1000+1e-3
N=6
kwh1=[2.53511, .488,  .678];kwh2=[3.60890, .500, .620];kwh3=[.839744, .466,  .754]
coeff12=3.1/0.4/(kwh2[0]-kwh1[0]);coeff13=3.1/0.4/(kwh1[0]-kwh3[0])
mod_1_x, mod_1_y = 3.1*E_BV*10 + 20, 3.1*E_BV*10+20

E_BV = np.linspace(0, 1000, 1000)/1000 + 1e-3
mod_2_x, mod_2_y = 6*(-np.exp(-0.9211*3.60890*E_BV) + np.exp(-0.921*2.53511*E_BV))*coeff12*10+20, 6*(np.exp(-0.921*0.839744*E_BV)-np.exp(-0.921*2.53511*E_BV))*coeff13*10+20

E_BV = np.linspace(0, 4000, 1000)/1000 + 1e-3
mod_3_x, mod_3_y = (0.6284*0.921*3.60890-0.6500*0.921*2.53511)*E_BV*coeff12*10+20, (0.6500*0.921*2.53511-0.6824*0.921*0.839744)*E_BV*coeff13*10+20

t_sc1=(kwh1[2]*sqrt(1-kwh1[1])+(1-kwh1[2])*(1-kwh1[1]))*0.921*kwh1[0]*E_BV
t_sc1=(kwh1[2]*np.sqrt(1-kwh1[1])+(1-kwh1[2])*(1-kwh1[1]))*0.921*kwh1[0]*E_BV
t_sc2=(kwh2[2]*np.sqrt(1-kwh2[1])+(1-kwh2[2])*(1-kwh2[1]))*0.921*kwh2[0]*E_BV
t_sc3=(kwh3[2]*np.sqrt(1-kwh3[1])+(1-kwh3[2])*(1-kwh3[1]))*0.921*kwh3[0]*E_BV
mod_4_x, mod_4_y = 6*(np.exp(-t_sc1/6)-np.exp(-t_sc2/6))*coeff12*10+20, 6*(np.exp(-t_sc3/6)-np.exp(-t_sc1/N))*coeff13*10+20

plt.plot(blue_x, blue_y)
plt.plot(mod_1_x, mod_1_y, label="model 1")
plt.plot(mod_2_x, mod_2_y, label="model 2")
plt.plot(mod_3_x, mod_3_y, label="model 3")
plt.plot(mod_4_x, mod_4_y, label="model 4")
plt.legend()
plt.show()
