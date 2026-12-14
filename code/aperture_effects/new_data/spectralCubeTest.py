from spectral_cube import SpectralCube
from astropy.coordinates import SkyCoord
from astropy import units as u
from scipy.stats import norm
from astropy.io import fits
from astropy.wcs import WCS
from matplotlib.patches import Rectangle, Polygon, Circle
from matplotlib.transforms import Affine2D
import matplotlib.pyplot as plt
import matplotlib.mlab as mlab
import seaborn as sns
import numpy as np
import warnings
warnings.filterwarnings("ignore")
sns.set(style="ticks")
sns.set_context("paper", font_scale=0.8)
plt.rcParams["figure.dpi"] = 300

def plot_galaxy(gal, fits_file, RA, Dec, z, r_sm, r_la, A, mult, vel_l, vel_r, n):
	print(gal)
	almacube = SpectralCube.read(fits_file)
	w=WCS(almacube[0].header)
	RA, Dec = RA*u.degree, Dec*u.degree
	vel_l, vel_r = vel_l * (u.km/u.s), vel_r * (u.km/u.s)

	RA_s = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
	Dec_s = (Dec.to(u.arcsec) - 4*u.arcsec).to(u.degree)
	RA_e = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
	Dec_e = (Dec.to(u.arcsec) + 4*u.arcsec).to(u.degree)

	x1 = (RA.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
	y1 = (Dec.to(u.arcsec) - 4*u.arcsec).to(u.degree)
	x2 = (RA.to(u.arcsec) - 0.5*u.arcsec).to(u.degree)
	y2 = (Dec.to(u.arcsec) + 4*u.arcsec).to(u.degree)

	x_c, y_c = w.world_to_pixel(SkyCoord(ra=RA, dec=Dec))
	x_s,y_s = w.world_to_pixel(SkyCoord(ra=RA_s, dec=Dec_s))
	x1, y1 = w.world_to_pixel(SkyCoord(ra=x1, dec=y1))
	x2, y2 = w.world_to_pixel(SkyCoord(ra=x2, dec=y2))
	x_e,y_e = w.world_to_pixel(SkyCoord(ra=RA_e, dec=Dec_e))

	if gal=='S04':
		mom0 = fits.open(fits_file)
		mom0 = mom0[0].data[1]
		# removing spurious outer emission
		for y in range(len(mom0)):
			for x in range(len(mom0[0])):
				if ((y - y_c)**2 + (x - x_c)**2 >=  ((y_s - y2)*3.5)**2) & ((y - y_c)**2 + (x - x_c)**2 <=  ((y_s - y2)*7)**2):
					mom0[y][x] = np.nan
				else:
					pass
	else:
		# Making the moment map
		CO_2_1_res = 230.53*u.GHz
		CO_2_1_obs = CO_2_1_res/(1 + z)
		del_vl = abs(vel_l - 0 * (u.km/u.s))
		del_fl = (del_vl/(3 * 10**5 * u.km/u.s)) * CO_2_1_obs
		fl = CO_2_1_obs - del_fl
		del_vr = abs(vel_r - 0 * (u.km/u.s))
		del_fr = (del_vr/(3 * 10**5 * u.km/u.s)) * CO_2_1_obs
		fr = CO_2_1_obs + del_fr
		nu_start = (almacube.header['CRVAL3'] * u.Hz).to(u.MHz)
		del_nu = (almacube.header['CDELT3'] * u.Hz).to(u.MHz)
		nu_arr = np.linspace(nu_start, nu_start + (del_nu * n), n)
		indl = np.where(abs(nu_arr - fl) ==min(abs(nu_arr - fl)))[0][0]
		indr = np.where(abs(nu_arr - fr) ==min(abs(nu_arr - fr)))[0][0]
		ind_l = min(indl, indr)
		ind_r = max(indl, indr)

		mom0 = fits.open(fits_file)
		mom0 = mom0[0].data[0][ind_l:ind_r]
		mom0 = np.sum(mom0, axis=0)

	tot_flux = []
	for y in range(len(mom0)):
		for x in range(len(mom0[0])):
			if ((y - y_c)**2 + (x - x_c)**2 <=  ((y_s - y2)*r_sm)**2):
				if np.isnan(mom0[y][x]):
					pass
				else:
					tot_flux.append(float(mom0[y][x]))

	ann_flux = []
	for y in range(len(mom0)):
		for x in range(len(mom0[0])):
			if ((y - y_c)**2 + (x - x_c)**2 >=  ((y_s - y2)*r_sm)**2) & ((y - y_c)**2 + (x - x_c)**2 <=  ((y_s - y2)*r_la)**2):
				if np.isnan(mom0[y][x]):
					pass
				else:
					ann_flux.append(float(mom0[y][x]))

	fig, ax = plt.subplots(nrows=1, ncols=2)
	ax[0].add_patch(Rectangle((x_s,y_s), (x_e - x_s), (y_e - y_s), facecolor='none', edgecolor='r', linewidth=0.5))
	ax[0].add_patch(Circle((x_c, y_c), (y_s - y2)*r_sm, facecolor='none', edgecolor='red', linewidth=0.5))
	ax[0].add_patch(Circle((x_c, y_c), (y_s - y2)*r_la, facecolor='none', edgecolor='blue', linewidth=0.5))
	im = ax[0].imshow(mom0, cmap='jet')
	fig.colorbar(im)

	(mu, sigma) = norm.fit(ann_flux)
	n, bins, patches = ax[1].hist(ann_flux, bins=200, color='blue', alpha=0.5)
	y = norm.pdf(bins, mu, sigma)
	l = ax[1].plot(bins, A*y, 'r--', linewidth=2)
	ax[1].hist(tot_flux, bins=200, color='red', alpha=0.5)
	plt.show()

	fig = plt.figure()
	ax = fig.add_subplot(111)
	ax.add_patch(Rectangle((x_s,y_s), (x_e - x_s), (y_e - y_s), facecolor='none', edgecolor='r', linewidth=0.5))
	ax.add_patch(Circle((x_c, y_c), (y_s - y2)*r_sm, facecolor='none', edgecolor='blue', linewidth=0.5))
	ax.add_patch(Circle((x_c, y_c), (y_s - y2)*r_la, facecolor='none', edgecolor='blue', linewidth=0.5))

	flux_thres = mu+3*sigma
	print(flux_thres)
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
	flux_FIRE = flux_FIRE_low + (flux_FIRE_high - flux_FIRE_low)/2
	print("CO within FIRE slit: {0:.3f}".format((flux_FIRE/flux_tot) * 100))
	plt.show()

plot_galaxy('S04', 'CO_S04.fits', 126.755857347, 21.70675205348, 0, 1, 4, 1, 0, 0, 0, 0)
plot_galaxy('S15', '0379_579_51789_CO_v_0_2_1.image.fits', 343.778320, 0.977756, 0.053, 0.5, 4, 40, 0, -300, 300, 200)
plot_galaxy('S14', '0637_584_52174_CO_v_0_2_1.image.fits', 316.286133, -5.399832, 0.083,1, 4, 120, 0, -300, 375, 220)
plot_galaxy('H03', '2777_258_54554_CO_v_0_2_1.image.fits', 222.066864, 17.551651, 0.045, 1, 3, 44, 0, -450, 450, 200)
plot_galaxy('S05', '0570_537_52266_CO_v_0_2_1.image.fits', 146.112335, 4.499120, 0.047, 1, 4, 200, 0, -600, 600, 160)
plot_galaxy('H08', '0480_580_51989_CO_v_0_2_1.image.fits', 147.077820, 2.501155, 0.060, 1, 4, 1800, 0, -300, 300, 200)