from astropy.io import fits
import numpy as np
import matplotlib.pyplot as plt
import warnings
warnings.filterwarnings("ignore")

wv = fits.open('wv.fits')[0].data
skysub = fits.open('skysub.fits')[0].data

lam, flux = [], []
step = 1
#for wav in range(8300, 25300, step):
#	lam.append(wav)
#	flux.append(np.mean(skysub[np.where((wv >= wav) & (wv < wav+step))]))

zp1 = 0.033775+1
#plt.plot(np.array(lam)/zp1, flux)
#plt.xlim([21182, 21300])
#plt.show()

wv = wv/zp1
l, r = 21223, 21240
l_s, r_s = 21251, 21251 + (21240 - 21223)

skysub[np.where((wv > r) | (wv < l))]=0
wv[np.where((wv > r) | (wv < l))]=0

h2_emis = skysub[825:1000, 1700:1875]
h2_emis_wv = wv[825:1000, 1700:1875]

plt.title('Wavelength Map of H2S(1) (1-0)')
plt.imshow(h2_emis_wv, origin='lower')
plt.show()

x = np.arange(0, 175)
m = 18.1111

new_h2_emis_wv = []
row_t, col_t = h2_emis_wv.shape[0], h2_emis_wv.shape[1]
for row in range(row_t):
	new_h2_emis_wv.append([row]*col_t)
new_h2_emis_wv = np.array(new_h2_emis_wv)

h2_counts = []
step = -4
for b in range(-1387, -2324, step):
	y = m*x + b
	y_1 = m*x + b + step

	for col in range(col_t):
		my_y = m*col + b
		my_y_1 = m*col + (b + step)
		new_h2_emis_wv[:,col][(new_h2_emis_wv[:,col] <= my_y) & (new_h2_emis_wv[:,col] >= my_y_1)] = row_t+col_t

	#plt.imshow(new_h2_emis_wv)
	#plt.title('Pixel Map of Emission Line+Stellar Continuum')
	#plt.xlim([0, 175])
	#plt.ylim([0, 175])
	#plt.plot(x, y, c='r', label='Constraint 1')
	#plt.plot(x, y_1, c='b', label='Constraint 2')
	#plt.legend()
	#plt.show()

	#plt.imshow(h2_emis_wv, alpha=0.3)
	h2_emis_wv[np.where(new_h2_emis_wv==row_t+col_t)]=row_t+col_t
	#plt.imshow(h2_emis_wv, alpha=0.7)
	#plt.title('Wavelength Map of Emission Line+Stellar Continuum')
	#plt.xlim([0, 175])
	#plt.ylim([0, 175])
	#plt.plot(x, y, c='r', label='Constraint 1')
	#plt.plot(x, y_1, c='b', label='Constraint 2')
	#plt.legend()
	#plt.show()

	#plt.imshow(np.sqrt(h2_emis), alpha=0.3)
	h2_counts.append(np.sum(h2_emis[np.where(new_h2_emis_wv==row_t+col_t)]))
	h2_emis[np.where(new_h2_emis_wv==row_t+col_t)]=0
	#plt.imshow(np.sqrt(h2_emis), alpha=0.7)
	#plt.title('Flux Map of Emission Line+Stellar Continuum')
	#plt.xlim([0, 175])
	#plt.ylim([0, 175])
	#plt.plot(x, y, c='r', label='Constraint 1')
	#plt.plot(x, y_1, c='b', label='Constraint 2')
	#plt.show()
h2_counts = np.array(h2_counts)
h2_counts[h2_counts>2000]=0
plt.ylabel('Counts')
plt.xlabel('Spatial Direction of The Slit')
plt.title('Flux Count of Emission Line + Stellar Continuum')
plt.scatter(np.arange(len(h2_counts)), h2_counts)
plt.show()


wv = fits.open('wv.fits')[0].data
skysub = fits.open('skysub.fits')[0].data

skysub[np.where((wv > r_s) | (wv < l_s))]=0
wv[np.where((wv > r_s) | (wv < l_s))]=0

h2_emis = skysub[1940:2040, 1500:1750]
h2_emis_wv = wv[1940:2040, 1500:1750]

plt.title('Wavelength Map of Stellar Continuum')
plt.imshow(h2_emis_wv, origin='lower')
plt.show()

x = np.arange(0, 250)
m = -4.6666667

new_h2_emis_wv = []
row_t, col_t = h2_emis_wv.shape[0], h2_emis_wv.shape[1]
for row in range(row_t):
	new_h2_emis_wv.append([row]*col_t)
new_h2_emis_wv = np.array(new_h2_emis_wv)

h2_counts_s = []
step = 1
for b in range(555, 804, step):
	y = m*x + b
	y_1 = m*x + b + step

	for col in range(col_t):
		my_y = m*col + b
		my_y_1 = m*col + (b + step)
		new_h2_emis_wv[:,col][(new_h2_emis_wv[:,col] >= my_y) & (new_h2_emis_wv[:,col] <= my_y_1)] = row_t+col_t

	#plt.imshow(new_h2_emis_wv)
	#plt.title('Pixel Map of Stellar Continuum')
	#plt.xlim([0, 250])
	#plt.ylim([0, 100])
	#plt.plot(x, y, c='r', label='Constraint 1')
	#plt.plot(x, y_1, c='b', label='Constraint 2')
	#plt.legend()
	#plt.show()

	#plt.imshow(h2_emis_wv, alpha=0.3)
	h2_emis_wv[np.where(new_h2_emis_wv==row_t+col_t)]=row_t+col_t
	#plt.imshow(h2_emis_wv, alpha=0.7)
	#plt.title('Wavelength Map of Stellar Continuum')
	#plt.xlim([0, 250])
	#plt.ylim([0, 100])
	#plt.plot(x, y, c='r', label='Constraint 1')
	#plt.plot(x, y_1, c='b', label='Constraint 1')
	#plt.legend()
	#plt.show()

	#plt.imshow(np.sqrt(h2_emis), alpha=0.3)
	h2_counts_s.append(np.sum(h2_emis[np.where(new_h2_emis_wv==row_t+col_t)]))
	#print(np.sum(h2_emis[np.where(new_h2_emis_wv==row_t+col_t)]))
	h2_emis[np.where(new_h2_emis_wv==row_t+col_t)]=0
	#plt.imshow(np.sqrt(h2_emis), alpha=0.7)
	#plt.title('Flux Map of Stellar Continuum')
	#plt.xlim([0, 250])
	#plt.ylim([0, 100])
	#plt.plot(x, y, c='r', label='Constraint 1')
	#plt.plot(x, y_1, c='b', label='Constraint 1')
	#plt.legend()
	#plt.show()

h2_counts_s = np.array(h2_counts_s)
plt.ylabel('Counts')
plt.xlabel('Spatial Direction of The Slit')
plt.scatter(np.arange(len(h2_counts_s)), h2_counts_s)
plt.title('Flux Count of Stellar Continuum')
plt.show()

h2_counts_s = np.delete(h2_counts_s, -1)
h2_counts_s = np.delete(h2_counts_s, -1)
h2_counts_s = np.delete(h2_counts_s, -1)
h2_counts_s = np.delete(h2_counts_s, -1)
h2_counts_s = np.delete(h2_counts_s, -1)
h2_counts_s = np.delete(h2_counts_s, -1)
h2_counts_s = np.delete(h2_counts_s, -1)
h2_counts_s = np.delete(h2_counts_s, -1)
h2_counts_s = np.delete(h2_counts_s, -1)
h2_counts_s = np.delete(h2_counts_s, -1)
h2_counts_s = np.delete(h2_counts_s, -1)
h2_counts_s = np.delete(h2_counts_s, -1)
h2_counts_s = np.delete(h2_counts_s, -1)
h2_counts_s = np.delete(h2_counts_s, -1)

plt.ylabel('Counts')
plt.xlabel('Spatial Direction of The Slit')
plt.plot(h2_counts, c='r', label='Emission Line + Stellar Continuum (Total Flux)')
plt.plot(h2_counts_s, c='b', label='Stellar Continuum')
plt.plot(h2_counts - h2_counts_s, c='g', label='Total Flux - Stellar Continuum')
plt.show()

plt.plot(h2_counts - h2_counts_s)
plt.show()
