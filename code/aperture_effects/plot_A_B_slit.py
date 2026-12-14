################################################################
# This script is different from the original 'plot_A_B_slit.py
# because it loads the data file using astropy.io.fits as opposed to 
# using SpectralCube leading to units that seem to match with
# what Adam is using. In addition, it estimates the flux threshold
# by drawing an annular region around the central region and taking
# the distribution's standard dev.
################################################################
from spectral_cube import SpectralCube
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.wcs import WCS
from astropy.io import fits
from matplotlib.patches import Rectangle, Polygon, Circle
from matplotlib.transforms import Affine2D
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import warnings
warnings.filterwarnings("ignore")
sns.set(style="ticks")
sns.set_context("paper", font_scale=0.8)
plt.rcParams["figure.dpi"] = 300

sigma_cut = 7
#################################################################
# S15
#################################################################
print("S15")
almacube = SpectralCube.read('0379_579_51789_CO_v_0_2_1.mom0.fits')
w=WCS(almacube[0].header)
RA, Dec = 343.778320*u.degree, 0.977756*u.degree

RA_s = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
Dec_s = (Dec.to(u.arcsec) - 3*u.arcsec).to(u.degree)
RA_e = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
Dec_e = (Dec.to(u.arcsec) + 3*u.arcsec).to(u.degree)

x1 = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
y1 = (Dec.to(u.arcsec) - 3*u.arcsec).to(u.degree)
x2 = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
y2 = (Dec.to(u.arcsec) + 3*u.arcsec).to(u.degree)

x_c, y_c = w.world_to_pixel(SkyCoord(ra=RA, dec=Dec))
x_s,y_s = w.world_to_pixel(SkyCoord(ra=RA_s, dec=Dec_s))
x1, y1 = w.world_to_pixel(SkyCoord(ra=x1, dec=y1))
x2, y2 = w.world_to_pixel(SkyCoord(ra=x2, dec=y2))
x_e,y_e = w.world_to_pixel(SkyCoord(ra=RA_e, dec=Dec_e))

mom0 = fits.open('0379_579_51789_CO_v_0_2_1.mom0.fits')
mom0 = mom0[0].data[0][0]

ann_flux = []
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if ((y - y_c)**2 + (x - x_c)**2 >=  ((y_s - y2)/2)**2) & ((y - y_c)**2 + (x - x_c)**2 <=  ((y_s - y2)*2)**2):
			if np.isnan(mom0[y][x]):
				pass
			else:
				ann_flux.append(float(mom0[y][x]))
plt.hist(ann_flux, bins=200)
plt.show()

fig = plt.figure()
ax = fig.add_subplot(111)
ax.add_patch(Rectangle((x_s,y_s), (x_e - x_s), (y_e - y_s), facecolor='none', edgecolor='r', linewidth=0.5))
ax.add_patch(Circle((x_c, y_c), (y_s - y2)/2, facecolor='none', edgecolor='blue', linewidth=0.5))
ax.add_patch(Circle((x_c, y_c), (y_s - y2)*2, facecolor='none', edgecolor='blue', linewidth=0.5))
ax.set_xlim([-50,300])
ax.set_ylim([-150,300])

flux_thres = sigma_cut*np.std(ann_flux)
mom0[np.where(mom0 < flux_thres)]=np.nan

flux_tot = np.nansum(mom0)
flux_FIRE_high = 0
x_range = [min([x_s, x1, x2, x_e]), max([x_s, x1, x2, x_e])]
y_range = [min([y_s, y1, y2, y_e]), max([y_s, y1, y2, y_e])]
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if (y>=y_range[0] and y<=y_range[1]) and (x>=x_range[0] and x<=x_range[1]):
			if np.isnan(mom0[y][x]):
				pass
			else:
				flux_FIRE_high += mom0[y][x]

flux_FIRE_low = 0
RA_s = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
Dec_s = (Dec.to(u.arcsec) - 2*u.arcsec).to(u.degree)
RA_e = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
Dec_e = (Dec.to(u.arcsec) + 2*u.arcsec).to(u.degree)

x1 = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
y1 = (Dec.to(u.arcsec) - 2*u.arcsec).to(u.degree)
x2 = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
y2 = (Dec.to(u.arcsec) + 2*u.arcsec).to(u.degree)

x_s,y_s = w.world_to_pixel(SkyCoord(ra=RA_s, dec=Dec_s))
x1, y1 = w.world_to_pixel(SkyCoord(ra=x1, dec=y1))
x2, y2 = w.world_to_pixel(SkyCoord(ra=x2, dec=y2))
x_e,y_e = w.world_to_pixel(SkyCoord(ra=RA_e, dec=Dec_e))
ax.add_patch(Rectangle((x_s,y_s), (x_e - x_s), (y_e - y_s), facecolor='none', edgecolor='r', linewidth=0.5))
x_range = [min([x_s, x1, x2, x_e]), max([x_s, x1, x2, x_e])]
y_range = [min([y_s, y1, y2, y_e]), max([y_s, y1, y2, y_e])]
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if (y>=y_range[0] and y<=y_range[1]) and (x>=x_range[0] and x<=x_range[1]):
			if np.isnan(mom0[y][x]):
				pass
			else:
				flux_FIRE_low += mom0[y][x]

ax.imshow(mom0, cmap='jet')
print("CO within FIRE slit: {0:.3f}% to {1:.3f}%".format((flux_FIRE_low/flux_tot)*100, (flux_FIRE_high/flux_tot)*100))
print("---------------------------------------------------------------------------")
plt.show()
#################################################################
# S14
#################################################################
print("S14")
almacube = SpectralCube.read('0637_584_52174_CO_v_0_2_1.mom0.fits')
w=WCS(almacube[0].header)
RA, Dec = 316.286133*u.degree, -5.399832*u.degree

RA_s = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
Dec_s = (Dec.to(u.arcsec) - 3*u.arcsec).to(u.degree)
RA_e = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
Dec_e = (Dec.to(u.arcsec) + 3*u.arcsec).to(u.degree)

x1 = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
y1 = (Dec.to(u.arcsec) - 3*u.arcsec).to(u.degree)
x2 = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
y2 = (Dec.to(u.arcsec) + 3*u.arcsec).to(u.degree)

x_c, y_c = w.world_to_pixel(SkyCoord(ra=RA, dec=Dec))
x_s,y_s = w.world_to_pixel(SkyCoord(ra=RA_s, dec=Dec_s))
x1, y1 = w.world_to_pixel(SkyCoord(ra=x1, dec=y1))
x2, y2 = w.world_to_pixel(SkyCoord(ra=x2, dec=y2))
x_e,y_e = w.world_to_pixel(SkyCoord(ra=RA_e, dec=Dec_e))

mom0 = fits.open('0637_584_52174_CO_v_0_2_1.mom0.fits')
mom0 = mom0[0].data[0][0]

ann_flux = []
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if ((y - y_c)**2 + (x - x_c)**2 >=  (y_s - y2)**2) & ((y - y_c)**2 + (x - x_c)**2 <=  ((y_s - y2)*4)**2):
			if np.isnan(mom0[y][x]):
				pass
			else:
				ann_flux.append(float(mom0[y][x]))
plt.hist(ann_flux, bins=200)
plt.show()

fig = plt.figure()
ax = fig.add_subplot(111)
ax.add_patch(Rectangle((x_s,y_s), (x_e - x_s), (y_e - y_s), facecolor='none', edgecolor='r', linewidth=0.5))
ax.add_patch(Circle((x_c, y_c), (y_s - y2), facecolor='none', edgecolor='blue', linewidth=0.5))
ax.add_patch(Circle((x_c, y_c), (y_s - y2)*4, facecolor='none', edgecolor='blue', linewidth=0.5))

flux_thres = sigma_cut*np.std(ann_flux)
mom0[np.where(mom0 < flux_thres)]=np.nan

flux_tot = np.nansum(mom0)
flux_FIRE_high = 0
x_range = [min([x_s, x1, x2, x_e]), max([x_s, x1, x2, x_e])]
y_range = [min([y_s, y1, y2, y_e]), max([y_s, y1, y2, y_e])]
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if (y>=y_range[0] and y<=y_range[1]) and (x>=x_range[0] and x<=x_range[1]):
			if np.isnan(mom0[y][x]):
				pass
			else:
				flux_FIRE_high += mom0[y][x]

flux_FIRE_low = 0
RA_s = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
Dec_s = (Dec.to(u.arcsec) - 2*u.arcsec).to(u.degree)
RA_e = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
Dec_e = (Dec.to(u.arcsec) + 2*u.arcsec).to(u.degree)

x1 = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
y1 = (Dec.to(u.arcsec) - 2*u.arcsec).to(u.degree)
x2 = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
y2 = (Dec.to(u.arcsec) + 2*u.arcsec).to(u.degree)

x_s,y_s = w.world_to_pixel(SkyCoord(ra=RA_s, dec=Dec_s))
x1, y1 = w.world_to_pixel(SkyCoord(ra=x1, dec=y1))
x2, y2 = w.world_to_pixel(SkyCoord(ra=x2, dec=y2))
x_e,y_e = w.world_to_pixel(SkyCoord(ra=RA_e, dec=Dec_e))
ax.add_patch(Rectangle((x_s,y_s), (x_e - x_s), (y_e - y_s), facecolor='none', edgecolor='r', linewidth=0.5))
x_range = [min([x_s, x1, x2, x_e]), max([x_s, x1, x2, x_e])]
y_range = [min([y_s, y1, y2, y_e]), max([y_s, y1, y2, y_e])]
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if (y>=y_range[0] and y<=y_range[1]) and (x>=x_range[0] and x<=x_range[1]):
			if np.isnan(mom0[y][x]):
				pass
			else:
				flux_FIRE_low += mom0[y][x]

ax.imshow(mom0, cmap='jet')
print("CO within FIRE slit: {0:.3f}% to {1:.3f}%".format((flux_FIRE_low/flux_tot)*100, (flux_FIRE_high/flux_tot)*100))
print("---------------------------------------------------------------------------")
plt.show()
#################################################################
# H03
#################################################################
print("H03")
almacube = SpectralCube.read('2777_258_54554_CO_v_0_2_1.mom0.fits')
w=WCS(almacube[0].header)
RA, Dec = 222.066864*u.degree, 17.551651*u.degree

RA_s = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
Dec_s = (Dec.to(u.arcsec) - 3*u.arcsec).to(u.degree)
RA_e = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
Dec_e = (Dec.to(u.arcsec) + 3*u.arcsec).to(u.degree)

x1 = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
y1 = (Dec.to(u.arcsec) - 3*u.arcsec).to(u.degree)
x2 = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
y2 = (Dec.to(u.arcsec) + 3*u.arcsec).to(u.degree)

x_c, y_c = w.world_to_pixel(SkyCoord(ra=RA, dec=Dec))
x_s,y_s = w.world_to_pixel(SkyCoord(ra=RA_s, dec=Dec_s))
x1, y1 = w.world_to_pixel(SkyCoord(ra=x1, dec=y1))
x2, y2 = w.world_to_pixel(SkyCoord(ra=x2, dec=y2))
x_e,y_e = w.world_to_pixel(SkyCoord(ra=RA_e, dec=Dec_e))

mom0 = fits.open('2777_258_54554_CO_v_0_2_1.mom0.fits')
mom0 = mom0[0].data[0][0]

ann_flux = []
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if ((y - y_c)**2 + (x - x_c)**2 >=  (y_s - y2)**2) & ((y - y_c)**2 + (x - x_c)**2 <=  ((y_s - y2)*3)**2):
			if np.isnan(mom0[y][x]):
				pass
			else:
				ann_flux.append(float(mom0[y][x]))
plt.hist(ann_flux, bins=200)
plt.show()

fig = plt.figure()
ax = fig.add_subplot(111)
ax.add_patch(Rectangle((x_s,y_s), (x_e - x_s), (y_e - y_s), facecolor='none', edgecolor='r', linewidth=0.5,
	transform=Affine2D().rotate_deg_around(*(x_c, y_c), 60)+ax.transData))
ax.add_patch(Circle((x_c, y_c), (y_s - y2), facecolor='none', edgecolor='blue', linewidth=0.5))
ax.add_patch(Circle((x_c, y_c), (y_s - y2)*3, facecolor='none', edgecolor='blue', linewidth=0.5))
ax.set_xlim([-120,380])
ax.set_ylim([-120,380])

flux_thres = sigma_cut*np.std(ann_flux)
mom0[np.where(mom0 < flux_thres)]=np.nan

flux_tot = np.nansum(mom0)
flux_FIRE_high = 0
x_range = [min([x_s, x1, x2, x_e]), max([x_s, x1, x2, x_e])]
y_range = [min([y_s, y1, y2, y_e]), max([y_s, y1, y2, y_e])]
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if (y>=y_range[0] and y<=y_range[1]) and (x>=x_range[0] and x<=x_range[1]):
			if np.isnan(mom0[y][x]):
				pass
			else:
				flux_FIRE_high += mom0[y][x]

flux_FIRE_low = 0
RA_s = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
Dec_s = (Dec.to(u.arcsec) - 2*u.arcsec).to(u.degree)
RA_e = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
Dec_e = (Dec.to(u.arcsec) + 2*u.arcsec).to(u.degree)

x1 = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
y1 = (Dec.to(u.arcsec) - 2*u.arcsec).to(u.degree)
x2 = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
y2 = (Dec.to(u.arcsec) + 2*u.arcsec).to(u.degree)

x_s,y_s = w.world_to_pixel(SkyCoord(ra=RA_s, dec=Dec_s))
x1, y1 = w.world_to_pixel(SkyCoord(ra=x1, dec=y1))
x2, y2 = w.world_to_pixel(SkyCoord(ra=x2, dec=y2))
x_e,y_e = w.world_to_pixel(SkyCoord(ra=RA_e, dec=Dec_e))
ax.add_patch(Rectangle((x_s,y_s), (x_e - x_s), (y_e - y_s), facecolor='none', edgecolor='r', linewidth=0.5,
	transform=Affine2D().rotate_deg_around(*(x_c, y_c), 60)+ax.transData))
x_range = [min([x_s, x1, x2, x_e]), max([x_s, x1, x2, x_e])]
y_range = [min([y_s, y1, y2, y_e]), max([y_s, y1, y2, y_e])]
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if (y>=y_range[0] and y<=y_range[1]) and (x>=x_range[0] and x<=x_range[1]):
			if np.isnan(mom0[y][x]):
				pass
			else:
				flux_FIRE_low += mom0[y][x]
ax.imshow(mom0, cmap='jet')
print("CO within FIRE slit: {0:.3f}% to {1:.3f}%".format((flux_FIRE_low/flux_tot)*100, (flux_FIRE_high/flux_tot)*100))
print("---------------------------------------------------------------------------")
plt.show()
#################################################################
# S05
#################################################################
print("S05")
almacube = SpectralCube.read('0570_537_52266_CO_v_0_2_1.mom0.fits')
w=WCS(almacube[0].header)
RA, Dec = 146.112335*u.degree, 4.499120*u.degree

RA_s = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
Dec_s = (Dec.to(u.arcsec) - 3*u.arcsec).to(u.degree)
RA_e = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
Dec_e = (Dec.to(u.arcsec) + 3*u.arcsec).to(u.degree)

x1 = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
y1 = (Dec.to(u.arcsec) - 3*u.arcsec).to(u.degree)
x2 = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
y2 = (Dec.to(u.arcsec) + 3*u.arcsec).to(u.degree)

x_c, y_c = w.world_to_pixel(SkyCoord(ra=RA, dec=Dec))
x_s,y_s = w.world_to_pixel(SkyCoord(ra=RA_s, dec=Dec_s))
x1, y1 = w.world_to_pixel(SkyCoord(ra=x1, dec=y1))
x2, y2 = w.world_to_pixel(SkyCoord(ra=x2, dec=y2))
x_e,y_e = w.world_to_pixel(SkyCoord(ra=RA_e, dec=Dec_e))

mom0 = fits.open('0570_537_52266_CO_v_0_2_1.mom0.fits')
mom0 = mom0[0].data[0][0]

ann_flux = []
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if ((y - y_c)**2 + (x - x_c)**2 >=  (y_s - y2)**2) & ((y - y_c)**2 + (x - x_c)**2 <=  ((y_s - y2)*4)**2):
			if np.isnan(mom0[y][x]):
				pass
			else:
				ann_flux.append(float(mom0[y][x]))
plt.hist(ann_flux, bins=200)
plt.show()

fig = plt.figure()
ax = fig.add_subplot(111)
ax.add_patch(Rectangle((x_s,y_s), (x_e - x_s), (y_e - y_s), facecolor='none', edgecolor='r', linewidth=0.5))
ax.add_patch(Circle((x_c, y_c), (y_s - y2), facecolor='none', edgecolor='blue', linewidth=0.5))
ax.add_patch(Circle((x_c, y_c), (y_s - y2)*4, facecolor='none', edgecolor='blue', linewidth=0.5))

flux_thres = sigma_cut*np.std(ann_flux)
mom0[np.array(mom0 < flux_thres)]=np.nan

flux_tot = np.nansum(mom0)
flux_FIRE_high = 0
x_range = [min([x_s, x1, x2, x_e]), max([x_s, x1, x2, x_e])]
y_range = [min([y_s, y1, y2, y_e]), max([y_s, y1, y2, y_e])]
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if (y>=y_range[0] and y<=y_range[1]) and (x>=x_range[0] and x<=x_range[1]):
			if np.isnan(mom0[y][x]):
				pass
			else:
				flux_FIRE_high += mom0[y][x]
flux_FIRE_low = 0
RA_s = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
Dec_s = (Dec.to(u.arcsec) - 2*u.arcsec).to(u.degree)
RA_e = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
Dec_e = (Dec.to(u.arcsec) + 2*u.arcsec).to(u.degree)

x1 = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
y1 = (Dec.to(u.arcsec) - 2*u.arcsec).to(u.degree)
x2 = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
y2 = (Dec.to(u.arcsec) + 2*u.arcsec).to(u.degree)

x_s,y_s = w.world_to_pixel(SkyCoord(ra=RA_s, dec=Dec_s))
x1, y1 = w.world_to_pixel(SkyCoord(ra=x1, dec=y1))
x2, y2 = w.world_to_pixel(SkyCoord(ra=x2, dec=y2))
x_e,y_e = w.world_to_pixel(SkyCoord(ra=RA_e, dec=Dec_e))
ax.add_patch(Rectangle((x_s,y_s), (x_e - x_s), (y_e - y_s), facecolor='none', edgecolor='r', linewidth=0.5))
x_range = [min([x_s, x1, x2, x_e]), max([x_s, x1, x2, x_e])]
y_range = [min([y_s, y1, y2, y_e]), max([y_s, y1, y2, y_e])]
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if (y>=y_range[0] and y<=y_range[1]) and (x>=x_range[0] and x<=x_range[1]):
			if np.isnan(mom0[y][x]):
				pass
			else:
				flux_FIRE_low += mom0[y][x]
ax.imshow(mom0, cmap='jet')
print("CO within FIRE slit: {0:.3f}% to {1:.3f}%".format((flux_FIRE_low/flux_tot)*100, (flux_FIRE_high/flux_tot)*100))
print("---------------------------------------------------------------------------")
plt.show()
#################################################################
# H08
#################################################################
print("H08")
almacube = SpectralCube.read('0480_580_51989_CO_v_0_2_1.mom0.fits')
w=WCS(almacube[0].header)
RA, Dec = 147.077820*u.degree, 2.501155*u.degree

fig = plt.figure()
ax = fig.add_subplot(111)
RA_s = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
Dec_s = (Dec.to(u.arcsec) - 3*u.arcsec).to(u.degree)
RA_e = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
Dec_e = (Dec.to(u.arcsec) + 3*u.arcsec).to(u.degree)

x1 = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
y1 = (Dec.to(u.arcsec) - 3*u.arcsec).to(u.degree)
x2 = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
y2 = (Dec.to(u.arcsec) + 3*u.arcsec).to(u.degree)

x_c, y_c = w.world_to_pixel(SkyCoord(ra=RA, dec=Dec))
x_s,y_s = w.world_to_pixel(SkyCoord(ra=RA_s, dec=Dec_s))
x1, y1 = w.world_to_pixel(SkyCoord(ra=x1, dec=y1))
x2, y2 = w.world_to_pixel(SkyCoord(ra=x2, dec=y2))
x_e,y_e = w.world_to_pixel(SkyCoord(ra=RA_e, dec=Dec_e))

mom0 = fits.open('0480_580_51989_CO_v_0_2_1.mom0.fits')
mom0 = mom0[0].data[0][0]
ax.add_patch(Rectangle((x_s,y_s), (x_e - x_s), (y_e - y_s), facecolor='none', edgecolor='r', linewidth=0.5,
	transform=Affine2D().rotate_deg_around(*(x_c, y_c), 90)+ax.transData))

flux_tot = np.nansum(mom0)
flux_FIRE_high = 0
x_range = [min([x_s, x1, x2, x_e]), max([x_s, x1, x2, x_e])]
y_range = [min([y_s, y1, y2, y_e]), max([y_s, y1, y2, y_e])]
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if (y>=y_range[0] and y<=y_range[1]) and (x>=x_range[0] and x<=x_range[1]):
			if np.isnan(mom0[y][x]):
				pass
			else:
				flux_FIRE_high += mom0[y][x]
flux_FIRE_low = 0
RA_s = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
Dec_s = (Dec.to(u.arcsec) - 2*u.arcsec).to(u.degree)
RA_e = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
Dec_e = (Dec.to(u.arcsec) + 2*u.arcsec).to(u.degree)

x1 = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
y1 = (Dec.to(u.arcsec) - 2*u.arcsec).to(u.degree)
x2 = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
y2 = (Dec.to(u.arcsec) + 2*u.arcsec).to(u.degree)

x_s,y_s = w.world_to_pixel(SkyCoord(ra=RA_s, dec=Dec_s))
x1, y1 = w.world_to_pixel(SkyCoord(ra=x1, dec=y1))
x2, y2 = w.world_to_pixel(SkyCoord(ra=x2, dec=y2))
x_e,y_e = w.world_to_pixel(SkyCoord(ra=RA_e, dec=Dec_e))
ax.add_patch(Rectangle((x_s,y_s), (x_e - x_s), (y_e - y_s), facecolor='none', edgecolor='r', linewidth=0.5,
	transform=Affine2D().rotate_deg_around(*(x_c, y_c), 90)+ax.transData))
x_range = [min([x_s, x1, x2, x_e]), max([x_s, x1, x2, x_e])]
y_range = [min([y_s, y1, y2, y_e]), max([y_s, y1, y2, y_e])]
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if (y>=y_range[0] and y<=y_range[1]) and (x>=x_range[0] and x<=x_range[1]):
			if np.isnan(mom0[y][x]):
				pass
			else:
				flux_FIRE_low += mom0[y][x]
ax.imshow(mom0, cmap='jet')
print("CO within FIRE slit: {0:.3f}% to {1:.3f}%".format((flux_FIRE_low/flux_tot)*100, (flux_FIRE_high/flux_tot)*100))
print("---------------------------------------------------------------------------")
plt.show()
#################################################################