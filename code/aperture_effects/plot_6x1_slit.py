from spectral_cube import SpectralCube
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.wcs import WCS
from matplotlib.patches import Rectangle, Polygon
from matplotlib.transforms import Affine2D
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import warnings
warnings.filterwarnings("ignore")
sns.set(style="ticks")
sns.set_context("paper", font_scale=0.8)
plt.rcParams["figure.dpi"] = 300

#################################################################
# S15
#################################################################
print("S15")
almacube = SpectralCube.read('0379_579_51789_CO_v_0_2_1.mom0.fits')
RA, Dec = 343.778320*u.degree, 0.977756*u.degree

fig = plt.figure()
ax = fig.add_subplot(111)
w=WCS(almacube[0].header)
RA_s = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
Dec_s = (Dec.to(u.arcsec) - 3*u.arcsec).to(u.degree)
RA_e = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
Dec_e = (Dec.to(u.arcsec) + 3*u.arcsec).to(u.degree)

x1 = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
y1 = (Dec.to(u.arcsec) - 3*u.arcsec).to(u.degree)
x2 = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
y2 = (Dec.to(u.arcsec) + 3*u.arcsec).to(u.degree)

x_s,y_s = w.world_to_pixel(SkyCoord(ra=RA_s, dec=Dec_s))
x1, y1 = w.world_to_pixel(SkyCoord(ra=x1, dec=y1))
x2, y2 = w.world_to_pixel(SkyCoord(ra=x2, dec=y2))
x_e,y_e = w.world_to_pixel(SkyCoord(ra=RA_e, dec=Dec_e))

RA_end = 343.780*u.degree
Dec_end = 0.979*u.degree
start_x, start_y = w.world_to_pixel(SkyCoord(RA, Dec))
end_x, end_y = w.world_to_pixel(SkyCoord(RA_end, Dec))
dec_x, dec_y = w.world_to_pixel(SkyCoord(RA, Dec_end))
mom0 = np.array(almacube.moment0())

#ax.scatter(start_x, start_y, c='g')
#ax.scatter(end_x, end_y, c='r')
#ax.scatter(dec_x, dec_y, c='orange')
ax.add_patch(Rectangle((x_s,y_s), (x_e - x_s), (y_e - y_s), facecolor='none', edgecolor='r', linewidth=0.5))

flux_thres = np.nanmax(mom0.reshape(len(mom0)*len(mom0[0])))
mom0[np.where(mom0 < 0.08*flux_thres)]=np.nan

flux_tot = np.nansum(mom0)
flux_FIRE = 0
x_range = [min([x_s, x1, x2, x_e]), max([x_s, x1, x2, x_e])]
y_range = [min([y_s, y1, y2, y_e]), max([y_s, y1, y2, y_e])]
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if (y>=y_range[0] and y<=y_range[1]) and (x>=x_range[0] and x<=x_range[1]):
			if np.isnan(mom0[y][x]):
				pass
			else:
				flux_FIRE += mom0[y][x]

ax.imshow(mom0, cmap='jet')
print("FIRE CO: {0:.3e}; Total CO: {1:.3e}; CO within FIRE slit: {2:.3f}%".format(flux_FIRE, flux_tot, (flux_FIRE/flux_tot)*100))
print("---------------------------------------------------------------------------")
plt.show()
#################################################################
# S14
#################################################################
print("S14")
almacube = SpectralCube.read('0637_584_52174_CO_v_0_2_1.mom0.fits')
RA, Dec = 316.286133*u.degree, -5.399832*u.degree

fig = plt.figure()
ax = fig.add_subplot(111)
w=WCS(almacube[0].header)
RA_s = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
Dec_s = (Dec.to(u.arcsec) - 3*u.arcsec).to(u.degree)
RA_e = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
Dec_e = (Dec.to(u.arcsec) + 3*u.arcsec).to(u.degree)

x1 = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
y1 = (Dec.to(u.arcsec) - 3*u.arcsec).to(u.degree)
x2 = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
y2 = (Dec.to(u.arcsec) + 3*u.arcsec).to(u.degree)

x_s,y_s = w.world_to_pixel(SkyCoord(ra=RA_s, dec=Dec_s))
x1, y1 = w.world_to_pixel(SkyCoord(ra=x1, dec=y1))
x2, y2 = w.world_to_pixel(SkyCoord(ra=x2, dec=y2))
x_e,y_e = w.world_to_pixel(SkyCoord(ra=RA_e, dec=Dec_e))

RA_end = 316.288*u.degree
Dec_end = -5.397*u.degree
start_x, start_y = w.world_to_pixel(SkyCoord(RA, Dec))
end_x, end_y = w.world_to_pixel(SkyCoord(RA_end, Dec))
dec_x, dec_y = w.world_to_pixel(SkyCoord(RA, Dec_end))
mom0 = np.array(almacube.moment0())

#ax.scatter(start_x, start_y, c='g')
#ax.scatter(end_x, end_y, c='r')
#ax.scatter(dec_x, dec_y, c='orange')
ax.add_patch(Rectangle((x_s,y_s), (x_e - x_s), (y_e - y_s), facecolor='none', edgecolor='r', linewidth=0.5))

flux_thres = np.nanmax(mom0.reshape(len(mom0) * len(mom0[0])))
mom0[np.where(mom0 < 0.07*flux_thres)]=np.nan

flux_tot = np.nansum(mom0)
flux_FIRE = 0
x_range = [min([x_s, x1, x2, x_e]), max([x_s, x1, x2, x_e])]
y_range = [min([y_s, y1, y2, y_e]), max([y_s, y1, y2, y_e])]
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if (y>=y_range[0] and y<=y_range[1]) and (x>=x_range[0] and x<=x_range[1]):
			if np.isnan(mom0[y][x]):
				pass
			else:
				flux_FIRE += mom0[y][x]
ax.imshow(mom0, cmap='jet')
print(flux_FIRE, np.nansum(mom0), (flux_FIRE/np.nansum(mom0))*100)
print("FIRE CO: {0:.3e}; Total CO: {1:.3e}; CO within FIRE slit: {2:.3f}%".format(flux_FIRE, flux_tot, (flux_FIRE/flux_tot)*100))
print("---------------------------------------------------------------------------")
plt.show()
#################################################################
# H03
#################################################################
print("H03")
almacube = SpectralCube.read("2777_258_54554_CO_v_0_2_1.mom0.fits")
RA, Dec = 222.066864*u.degree, 17.551651*u.degree

fig = plt.figure()
ax = fig.add_subplot(111)
w=WCS(almacube[0].header)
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

RA_end = 222.068*u.degree
Dec_end = 17.553*u.degree
start_x, start_y = w.world_to_pixel(SkyCoord(RA, Dec))
end_x, end_y = w.world_to_pixel(SkyCoord(RA_end, Dec))
dec_x, dec_y = w.world_to_pixel(SkyCoord(RA, Dec_end))
mom0 = np.array(almacube.moment0())

#ax.scatter(start_x, start_y, c='g')
#ax.scatter(end_x, end_y, c='r')
#ax.scatter(dec_x, dec_y, c='orange')
ax.add_patch(Rectangle((x_s,y_s), (x_e - x_s), (y_e - y_s), facecolor='none', edgecolor='r', linewidth=0.5,
	transform=Affine2D().rotate_deg_around(*(x_c, y_c), 60)+ax.transData))

flux_thres = np.nanmax(mom0.reshape(len(mom0) * len(mom0[0])))
mom0[np.where(mom0 < 0.02*flux_thres)]=np.nan

flux_tot = np.nansum(mom0)
flux_FIRE = 0
x_range = [min([x_s, x1, x2, x_e]), max([x_s, x1, x2, x_e])]
y_range = [min([y_s, y1, y2, y_e]), max([y_s, y1, y2, y_e])]
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if (y>=y_range[0] and y<=y_range[1]) and (x>=x_range[0] and x<=x_range[1]):
			if np.isnan(mom0[y][x]):
				pass
			else:
				flux_FIRE += mom0[y][x]

ax.imshow(mom0, cmap='jet')
print(flux_FIRE, np.nansum(mom0), (flux_FIRE/np.nansum(mom0))*100)
print("FIRE CO: {0:.3e}; Total CO: {1:.3e}; CO within FIRE slit: {2:.3f}%".format(flux_FIRE, flux_tot, (flux_FIRE/flux_tot)*100))
print("---------------------------------------------------------------------------")
plt.show()
#################################################################
# H08
#################################################################
print("H08")
almacube = SpectralCube.read("0480_580_51989_CO_v_0_2_1.mom0.fits")
RA, Dec = 147.077820*u.degree, 2.501155*u.degree

fig = plt.figure()
ax = fig.add_subplot(111)
w=WCS(almacube[0].header)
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

RA_end = 147.079*u.degree
Dec_end = 2.503*u.degree
start_x, start_y = w.world_to_pixel(SkyCoord(RA, Dec))
end_x, end_y = w.world_to_pixel(SkyCoord(RA_end, Dec))
dec_x, dec_y = w.world_to_pixel(SkyCoord(RA, Dec_end))
mom0 = np.array(almacube.moment0())

#ax.scatter(start_x, start_y, c='g')
#ax.scatter(end_x, end_y, c='r')
#ax.scatter(dec_x, dec_y, c='orange')
ax.add_patch(Rectangle((x_s,y_s), (x_e - x_s), (y_e - y_s), facecolor='none', edgecolor='r', linewidth=0.5,
	transform=Affine2D().rotate_deg_around(*(x_c, y_c), 90)+ax.transData))

# Not necessary for H08
#flux_thres = np.nanmax(mom0.reshape(len(mom0) * len(mom0[0])))
#mom0[np.array(mom0 < 0.01*flux_thres)]=np.nan

flux_tot = np.nansum(mom0)
flux_FIRE = 0
x_range = [min([x_s, x1, x2, x_e]), max([x_s, x1, x2, x_e])]
y_range = [min([y_s, y1, y2, y_e]), max([y_s, y1, y2, y_e])]
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if (y>=y_range[0] and y<=y_range[1]) and (x>=x_range[0] and x<=x_range[1]):
			if np.isnan(mom0[y][x]):
				pass
			else:
				flux_FIRE += mom0[y][x]

ax.imshow(mom0, cmap='jet')
print(flux_FIRE, np.nansum(mom0), (flux_FIRE/np.nansum(mom0))*100)
print("FIRE CO: {0:.3e}; Total CO: {1:.3e}; CO within FIRE slit: {2:.3f}%".format(flux_FIRE, flux_tot, (flux_FIRE/flux_tot)*100))
print("---------------------------------------------------------------------------")
plt.show()
#################################################################
# S05
#################################################################
print("S05")
almacube = SpectralCube.read("0570_537_52266_CO_v_0_2_1.mom0.fits")
RA, Dec = 146.112335*u.degree, 4.499120*u.degree

fig = plt.figure()
ax = fig.add_subplot(111)
w=WCS(almacube[0].header)
RA_s = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
Dec_s = (Dec.to(u.arcsec) - 3*u.arcsec).to(u.degree)
RA_e = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
Dec_e = (Dec.to(u.arcsec) + 3*u.arcsec).to(u.degree)

x1 = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
y1 = (Dec.to(u.arcsec) - 3*u.arcsec).to(u.degree)
x2 = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
y2 = (Dec.to(u.arcsec) + 3*u.arcsec).to(u.degree)

x_s,y_s = w.world_to_pixel(SkyCoord(ra=RA_s, dec=Dec_s))
x1, y1 = w.world_to_pixel(SkyCoord(ra=x1, dec=y1))
x2, y2 = w.world_to_pixel(SkyCoord(ra=x2, dec=y2))
x_e,y_e = w.world_to_pixel(SkyCoord(ra=RA_e, dec=Dec_e))

RA_end = 146.113*u.degree
Dec_end = 4.501*u.degree
start_x, start_y = w.world_to_pixel(SkyCoord(RA, Dec))
end_x, end_y = w.world_to_pixel(SkyCoord(RA_end, Dec))
dec_x, dec_y = w.world_to_pixel(SkyCoord(RA, Dec_end))
mom0 = np.array(almacube.moment0())

#ax.scatter(start_x, start_y, c='g')
#ax.scatter(end_x, end_y, c='r')
#ax.scatter(dec_x, dec_y, c='orange')
ax.add_patch(Rectangle((x_s,y_s), (x_e - x_s), (y_e - y_s), facecolor='none', edgecolor='r', linewidth=0.5))

flux_thres = np.nanmax(mom0.reshape(len(mom0) * len(mom0[0])))
mom0[np.array(mom0 < 0.35*flux_thres)]=np.nan

flux_tot = np.nansum(mom0)
flux_FIRE = 0
x_range = [min([x_s, x1, x2, x_e]), max([x_s, x1, x2, x_e])]
y_range = [min([y_s, y1, y2, y_e]), max([y_s, y1, y2, y_e])]
for y in range(len(mom0)):
	for x in range(len(mom0[0])):
		if (y>=y_range[0] and y<=y_range[1]) and (x>=x_range[0] and x<=x_range[1]):
			if np.isnan(mom0[y][x]):
				pass
			else:
				flux_FIRE += mom0[y][x]

ax.imshow(mom0, cmap='jet')
print(flux_FIRE, np.nansum(mom0), (flux_FIRE/np.nansum(mom0))*100)
print("FIRE CO: {0:.3e}; Total CO: {1:.3e}; CO within FIRE slit: {2:.3f}%".format(flux_FIRE, flux_tot, (flux_FIRE/flux_tot)*100))
print("---------------------------------------------------------------------------")
plt.show()
#################################################################