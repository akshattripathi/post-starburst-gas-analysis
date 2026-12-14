import pandas as pd
from astropy.io import fits
from astropy.table import Table
from astropy.table import join
from matplotlib.colors import Normalize
from scipy.interpolate import interpn
from extinction import calzetti00, remove
import matplotlib.pyplot as plt
import numpy as np
import matplotlib

# All SDSS flux values are in units of 10**-17 erg/s/cm^2, but since we are working with
# ratios of the fluxes, we do not multiply individual flux values by this factor

params = {'mathtext.default': 'sf', 'font.size':16}
matplotlib.rcParams.update(params)
def plot_line(cons_lines, ax_handler, colors):
	for index, cons_line in enumerate(cons_lines):
		x1 = cons_line[0]
		x2 = cons_line[1]
		y1 = cons_line[2]
		y2 = cons_line[3]
		ax_handler.plot(np.linspace(x1, x2, 50), np.linspace(y1, y2, 50), c=colors[index], linewidth=2)

def plot_constraint(cons_f, ax_handler, colors):
	for index, con_f in enumerate(cons_f):
		x1 = con_f[0]
		x2 = con_f[1]
		f = con_f[2]
		try:
			ls = con_f[3]
		except:
			ls = 'solid'
		x = np.linspace(x1, x2, 50)
		ax_handler.plot(x, eval(f), c=colors[index], linestyle=ls, linewidth=2)

def get_flux(flux, err, bkg=False):
	flux = float(flux)
	err = float(err)
	if flux <= 0 or err <= 0:
		return [float("nan"), float("nan")]
	elif np.abs(flux)/np.abs(err) < 3:
		if bkg==True:
			return [float("nan"), float("nan")]
		return [3*err, -1]
	else:
		if bkg==True:
			if np.abs(flux)/np.abs(err) > 3:
				return [flux, err]
			else:
				return [float("nan"), float("nan")]
		return [flux, err]

def add_fluxes(flux1, flux2):
	res_flux = []
	for f1, f2 in zip(flux1, flux2):
		res_f = f1[0] + f2[0]
		if f1[1] == -1 or f2[1] == -1 or f1[0] == -1 or f2[0] == -1:
			res_f_err = -1
		else:
			res_f_err = np.sqrt(f1[1]**2 + f2[1]**2)
		res_flux.append([res_f, res_f_err])
	return res_flux

def density_scatter(x, y, ax=None, sort=True, bins=20, **kwargs):
    """
    Scatter plot colored by 2d histogram
    Borrowed from: https://stackoverflow.com/questions/20105364/how-can-i-make-a-scatter-plot-colored-by-density-in-matplotlib/53865762#53865762
    """
    if ax is None :
        fig , ax = plt.subplots()
    data , x_e, y_e = np.histogram2d(x, y, bins=bins, density=True)
    z = interpn((0.5*(x_e[1:] + x_e[:-1]) , 0.5*(y_e[1:]+y_e[:-1]) ) , data , np.vstack([x,y]).T , method = "splinef2d", bounds_error = False)
    #To be sure to plot all data
    z[np.where(np.isnan(z))] = 0.0
    # Sort the points by density, so that the densest points are plotted last
    if sort :
        idx = z.argsort()
        x, y, z = x[idx], y[idx], z[idx]
    ax.scatter(x, y, c=z, **kwargs)
    norm = Normalize(vmin = np.min(z), vmax = np.max(z))
    #cbar = fig.colorbar(cm.ScalarMappable(norm = norm), ax=ax)
    #cbar.ax.set_ylabel('Density')
    return ax

def plot_background(ax, data, x_label, y_label):
	SII, Halpha, OIII, Hbeta, OII, NII, OI = [], [], [], [], [], [], []
	for f1,e1,f2,e2 in zip(data['SII_6717_FLUX'], data['SII_6717_FLUX_ERR'], data['SII_6731_FLUX'], data['SII_6731_FLUX_ERR']):
		flux, err = get_flux(f1, e1, bkg=True)
		flux1, err1 = get_flux(f2, e2, bkg=True)
		SII.append(flux+flux1)
	for f1,e1 in zip(data['H_ALPHA_FLUX'], data['H_ALPHA_FLUX_ERR']):
		flux, err = get_flux(f1, e1, bkg=True)
		Halpha.append(flux)
	for f1,e1 in zip(data['OIII_5007_FLUX'], data['OIII_5007_FLUX_ERR']):
		flux, err = get_flux(f1, e1, bkg=True)
		OIII.append(flux)
	for f1,e1 in zip(data['H_BETA_FLUX'], data['H_BETA_FLUX_ERR']):
		flux, err = get_flux(f1, e1, bkg=True)
		Hbeta.append(flux)
	for f1,e1,f2,e2 in zip(data['OII_3726_FLUX'], data['OII_3726_FLUX_ERR'], data['OII_3729_FLUX'], data['OII_3729_FLUX_ERR']):
		flux,err = get_flux(f1,e1, bkg=True)
		flux1,err1 = get_flux(f2,e2, bkg=True)
		OII.append(flux+flux1)
	for f1,e1 in zip(data['NII_6584_FLUX'], data['NII_6584_FLUX_ERR']):
		flux,err = get_flux(f1,e1, bkg=True)
		NII.append(flux)
	for f1,e1 in zip(data['OI_6300_FLUX'], data['OI_6300_FLUX_ERR']):
		flux,err = get_flux(f1,e1, bkg=True)
		OI.append(flux)

	x2, x1, y2, y1 = [], [], [], []
	if '[OII]' in y_label:
		x2, x1, y2, y1 = OI, Halpha, OIII, OII
		for index, i in enumerate(x1):
			halpha = x1[index]
			hbeta = Hbeta[index]
			if np.isnan(hbeta):
				OI[index] = float(np.nan)
				continue
			Rv = 3.1
			E_B_V = 1.97 * np.log10((halpha/hbeta)/(2.86))
			A_V = Rv * E_B_V
			if A_V < 0:
				A_V = 1
			OIII_corr = remove(calzetti00(np.array([5007.]), A_V, Rv), y2[index])[0]
			OII_corr = remove(calzetti00(np.array([3728.]), A_V, Rv), y1[index])[0]
			y2[index], y1[index] = OIII_corr, OII_corr
	elif '[SII]' in x_label:
		x2, x1, y2, y1 = SII, Halpha, OIII, Hbeta
	elif '[NII]' in x_label:
		x2, x1, y2, y1 = NII, Halpha, OIII, Hbeta
	elif '[OI]' in x_label:
		x2, x1, y2, y1 = OI, Halpha, OIII, Hbeta
	x1, x2, y1, y2 = np.array(x1), np.array(x2), np.array(y1), np.array(y2)
	x1_nan = np.where(np.isnan(x1))[0]
	x2_nan = np.where(np.isnan(x2))[0]
	y1_nan = np.where(np.isnan(y1))[0]
	y2_nan = np.where(np.isnan(y2))[0]
	remove_i = np.unique(np.append(y2_nan, np.append(y1_nan, np.append(x1_nan, x2_nan))))
	x1 = np.delete(x1, remove_i)
	x2 = np.delete(x2, remove_i)
	y1 = np.delete(y1, remove_i)
	y2 = np.delete(y2, remove_i)
	density_scatter(np.log10(x2/x1), np.log10(y2/y1), ax=ax, bins=50, cmap='cividis', alpha=0.8)

def make_bpt_plot(ax, x1, x2, y1, y2, x_label, y_label, hbeta=None):
	# only checking which source has a nan flux as opposed to both nan flux and nan error
	# since the only way to have the flux be nan is to have both flux and error be nan
	x1_nan = np.where(np.isnan(x1))[0]
	x2_nan = np.where(np.isnan(x2))[0]
	y1_nan = np.where(np.isnan(y1))[0]
	y2_nan = np.where(np.isnan(y2))[0]
	remove_i = np.unique(np.append(y2_nan, np.append(y1_nan, np.append(x1_nan, x2_nan))))
	x1_plot, x2_plot, y1_plot, y2_plot = [], [], [], []
	x1_plot_err, x2_plot_err, y1_plot_err, y2_plot_err = [], [], [], []
	for index, i in enumerate(x1):
		x, y = x2[index][0]/x1[index][0], y2[index][0]/y1[index][0]
		x_err = x*np.sqrt((x2[index][1]/x2[index][0])**2 + (x1[index][1]/x1[index][0])**2) 
		y_err = y*np.sqrt((y2[index][1]/y2[index][0])**2 + (y1[index][1]/y1[index][0])**2)
		if "[OII]" in y_label:
			Halpha = x1[index][0]
			Hbeta = hbeta[index][0]
			Rv = 3.1
			if x1[index][0] < 0 or hbeta[index][0] < 0 or x1[index][1] < 0 or hbeta[index][1] < 0 or np.isnan(x1[index][1]) or np.isnan(hbeta[index][1]) or np.isnan(x1[index][0]) or np.isnan(hbeta[index][0]):
				A_V = 2.1146
			else:
				E_B_V = 1.97 * np.log10((Halpha/Hbeta)/(2.86))
				A_V = 3.1 * E_B_V
				if A_V < 0:
					A_V = 2.1146
			OIII_corr = remove(calzetti00(np.array([5007.]), A_V, Rv), y2[index][0])[0]
			OIII_corr_err = remove(calzetti00(np.array([5007.]), A_V, Rv), y2[index][1])[0]
			OII_corr = remove(calzetti00(np.array([3728.]), A_V, Rv), y1[index][0])[0]
			OII_corr_err = remove(calzetti00(np.array([3728.]), A_V, Rv), y1[index][1])[0]
			y = (OIII_corr)/(OII_corr)
			y_err = y*np.sqrt((OIII_corr_err/OIII_corr)**2 + (OII_corr_err/OII_corr)**2)
		if index in remove_i:
			#print("NaNs: {0}".format(common_name[index]))
			continue
		elif (y1[index][1] == -1 and y2[index][1] == -1) or (x1[index][1] == -1 and x2[index][1] == -1):
			#print("Upper limit: {0}".format(common_name[index]))
			continue
		elif y1[index][1] == -1 or y2[index][1] == -1 or x1[index][1] == -1 or x2[index][1] == -1:
			#print(common_name[index], x1[index][1], x2[index][1], y1[index][1], y2[index][1])
			if "SII" in x_label:
				if "H08" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.03, 0.434*x_err/x, marker='o', color="#e74c3c", lolims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0, 0.434*x_err/x, marker='$\\uparrow$', capsize=5, markersize=25, color='#e74c3c')
				elif "spog116424" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.03, 0.434*x_err/x, marker='o', color="#2ecc71", lolims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0, 0.434*x_err/x, marker='$\\uparrow$', capsize=5, markersize=25, color='#2ecc71')
				elif "H15" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0.03, marker='o', color="#e74c3c", xuplims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0, marker='$\\leftarrow$', capsize=5, markersize=25, color='#e74c3c')
				elif "S01" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0.03, marker='o', color="#e74c3c", xuplims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0, marker='$\\leftarrow$', capsize=5, markersize=25, color='#e74c3c')
			elif "NII" in x_label:
				if "H08" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.03, 0.434*x_err/x, marker='o', color="#e74c3c", lolims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0, 0.434*x_err/x, marker='$\\uparrow$', capsize=5, markersize=25, color='#e74c3c')
				elif "spog116424" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.03, 0.434*x_err/x, marker='o', color="#2ecc71", lolims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0, 0.434*x_err/x, marker='$\\uparrow$', capsize=5, markersize=25, color='#2ecc71')
			elif "[OII]" in y_label:
				A_V_all.append(A_V)
				if "H08" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0.03, marker='o', color="#e74c3c", xuplims=True, lolims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0, 0, marker='$\\nwarrow$', capsize=0, markersize=25, color='#e74c3c')
				elif "H11" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0.03, marker='o', color="#e74c3c", xuplims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0, marker='$\\leftarrow$', capsize=5, markersize=25, color='#e74c3c')
				elif "H15" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0.03, marker='o', color="#e74c3c", xuplims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0, marker='$\\leftarrow$', capsize=5, markersize=25, color='#e74c3c')
				elif "H17" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0.03, marker='o', color="#e74c3c", xuplims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0, marker='$\\leftarrow$', capsize=5, markersize=25, color='#e74c3c')
				elif "S15" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0.03, marker='o', color="#e74c3c", xuplims=True, lolims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0, marker='$\\leftarrow$', capsize=5, markersize=25, color='#e74c3c')
				elif "spog132985" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.03, 0.434*x_err/x, marker='o', color="#2ecc71", lolims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0, 0.434*x_err/x, marker='$\\uparrow$', capsize=5, markersize=25, color='#2ecc71')
				elif "spog17423" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.03, 0.434*x_err/x, marker='o', color="#2ecc71", lolims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0, 0.434*x_err/x, marker='$\\uparrow$', capsize=5, markersize=25, color='#2ecc71')
				elif "spog29280" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.03, 0.434*x_err/x, marker='o', color="#2ecc71", lolims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0, 0.434*x_err/x, marker='$\\uparrow$', capsize=5, markersize=25, color='#2ecc71')
				elif "spog31389" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.03, 0.434*x_err/x, marker='o', color="#2ecc71", lolims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0, 0.434*x_err/x, marker='$\\uparrow$', capsize=5, markersize=25, color='#2ecc71')
				elif "spog31671" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.03, 0.434*x_err/x, marker='o', color="#2ecc71", lolims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0, 0.434*x_err/x, marker='$\\uparrow$', capsize=5, markersize=25, color='#2ecc71')
				elif "spog9026" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0.03, marker='o', color="#2ecc71", xuplims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0, marker='$\\leftarrow$', capsize=5, markersize=25, color='#2ecc71')
			elif "OI" in x_label and 'beta' in y_label:
				if "H08" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.03, 0.03, marker='o', color="#e74c3c", lolims=True, xuplims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0, 0, marker='$\\nwarrow$', capsize=0, markersize=25, color='#e74c3c')
				elif "H11" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0.03, marker='o', color="#e74c3c", xuplims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0, marker='$\\leftarrow$', capsize=5, markersize=25, color='#e74c3c')
				elif "H15" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0.03, marker='o', color="#e74c3c", xuplims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0, marker='$\\leftarrow$', capsize=5, markersize=25, color='#e74c3c')
				elif "H17" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0.03, marker='o', color="#e74c3c", xuplims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0, marker='$\\leftarrow$', capsize=5, markersize=25, color='#e74c3c')
				elif "spog116424" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.03, 0.434*x_err/x, marker='o', color="#2ecc71", lolims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0, 0.434*x_err/x, marker='$\\uparrow$', capsize=5, markersize=25, color='#2ecc71')
				elif "spog9026" == common_name[index]:
					#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
					#ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0.03, marker='o', color="#2ecc71", xuplims=True)
					ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0, marker='$\\leftarrow$', capsize=5, markersize=25, color='#2ecc71')
			#print(r"{0} {1}".format(x_label, y_label))
			#print(common_name[index], y2[index][1], y1[index][1], x2[index][1], x1[index][1])
		else:
			if '[OII]' in y_label:
				A_V_all.append(A_V)
			if "spog" in common_name[index]:
				ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0.434*x_err/x, marker='o', label='SPOG', color='#2ecc71', capsize=4, markersize=8)
			elif "S" in common_name[index] or "H" in common_name[index]:
				ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0.434*x_err/x, marker='o', label='E+A', color='#e74c3c', capsize=4, markersize=8)
			else:
				ax.errorbar(np.log10(x), np.log10(y), 0.434*y_err/y, 0.434*x_err/x, marker='o', label='PCA', color='#3498db', capsize=4, markersize=8)
			if common_name[index] == "spog115597":
				ax.annotate(common_name[index], (np.log10(x), 0.8*np.log10(y)), fontsize=14, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3'))
			elif common_name[index] == "spog21781":
				ax.annotate(common_name[index], (np.log10(x), np.log10(y)), fontsize=14, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3'))
			elif common_name[index] == "spog53375":
				ax.annotate(common_name[index], (np.log10(x), np.log10(y)), fontsize=14, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3'))
			elif common_name[index] == "R02":
				ax.annotate(common_name[index], (np.log10(x), np.log10(y)), fontsize=14, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3'))
			elif common_name[index] == "R05":
				ax.annotate(common_name[index], (np.log10(x), np.log10(y)), fontsize=14, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3'))
			elif common_name[index] == "R07":
				ax.annotate(common_name[index], (np.log10(x), np.log10(y)), fontsize=14, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3'))
			#ax.annotate(common_name[index], (np.log10(x), np.log10(y)))
	#ax.set_title(r"BPT Diagnostic Diagram", size=24)
	ax.set_xlabel(x_label)
	ax.set_ylabel(y_label)
	ax.set_ylim([-1.0, 1.5])
	#### FIX LEGEND ####
	hand, labl = ax.get_legend_handles_labels()
	handout = []
	lablout = []
	for h,l in zip(hand, labl):
		if l not in lablout:
			lablout.append(l)
			handout.append(h)
	fig.legend(handout, lablout, bbox_to_anchor=(0.96, 0.99), prop={'size': 26})
	####################
	axes = plt.gca()
	axes.xaxis.label.set_size(24)
	axes.yaxis.label.set_size(24)
	line_c = 'green'
	shock_c = 'purple'
	if "SII" in x_label:
		sii_lines_color = [shock_c, shock_c, shock_c]
		sii_constraints_color = [shock_c, line_c, line_c]
		plot_line(sii_lines, ax, sii_lines_color)
		plot_constraint(sii_constraints, ax, sii_constraints_color)
		ax.set_xlim([-1.2, 0.7])
		ax.annotate("SF", (-1.0, 0.0), fontsize=20, weight='bold', bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3'))
		ax.annotate("LINER", (0.4, 0), fontsize=20, weight='bold', bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3'))
		ax.annotate("Seyfert", (-0.7, 1.2), fontsize=20, weight='bold', bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3'))
	elif "NII" in x_label:
		nii_lines_color = [shock_c, shock_c, shock_c]
		nii_constraints_color = [shock_c, shock_c, shock_c, line_c, line_c]
		plot_line(nii_lines, ax, nii_lines_color)
		plot_constraint(nii_constraints, ax, nii_constraints_color)
		ax.set_xlim([-2.0, 1.0])
		ax.annotate("SF", (-1.2, 0.0), fontsize=20, weight='bold', bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3'))
		ax.annotate("AGN", (-0.2, 1.0), fontsize=20, weight='bold', bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3'))
		ax.annotate("Composite", (-0.4, -0.8), fontsize=20, weight='bold', bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3'))
	elif "OI" in x_label and 'beta' in y_label:
		oi_lines_color = [shock_c, shock_c, shock_c, shock_c]
		oi_constraints_color = [shock_c, line_c, line_c]
		plot_line(oi_lines, ax, oi_lines_color)
		plot_constraint(oi_constraints, ax, oi_constraints_color)
		ax.set_xlim([-2.5, 1.0])
		ax.annotate("SF", (-2.0, 0.0), fontsize=20, weight='bold', bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3'))
		ax.annotate("LINER", (0.5, 0), fontsize=20, weight='bold', bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3'))
		ax.annotate("Seyfert", (-0.9, 1.0), fontsize=20, weight='bold', bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3'))
	elif '[OII]' in y_label:
		x_syf = np.array(list(range(-106, 0)))/100
		x_SF = np.array(list(range(-190, -40)))/100
		ax.plot(x_SF, -1.701*x_SF-2.163, label='SF/AGN separator', c=line_c)
		ax.plot(x_syf, x_syf+0.7, label='AGN/LINER separator', c=line_c)
		ax.annotate("Composite/SF", (-1.655, -0.124), fontsize=20, weight='bold', bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3'))
		ax.annotate("LINER", (-0.287, -0.179), fontsize=20, weight='bold', bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3'))
		ax.annotate("Seyfert", (-0.9, 1.0), fontsize=20, weight='bold', bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3'))
		ax.set_xlim([-1.9, -0.02])
		ax.set_ylim([-1.2, 1.5])
	plot_background(ax, data_line_bkg, x_label, y_label)
	plt.show()

sdss_dir = '/home/akshat/Research/SDSS_data/'
data_line = Table.read(sdss_dir + 'galSpecLine-dr8.fits')
data_line = data_line.to_pandas()
data_info = Table.read(sdss_dir + 'galSpecInfo-dr8.fits')
data_info.remove_columns(['PHOTOID', 'PLUG_MAG', 'SPECTRO_MAG', 'KCOR_MAG', 'KCOR_MODEL_MAG'])
data_info = data_info.to_pandas()

data1 = data_info[(data_info['Z']>0.01) & (data_info['Z']<0.17)]
data_line_bkg = data_line[data_line['SPECOBJID'].isin(data1['SPECOBJID'])]

sdss_key = pd.read_csv(sdss_dir + 'sdss_key.txt')
objs = sdss_key['SDSS_Name']
com_name = sdss_key['Name']
common_name = []

oiii_flux, h_beta = [], []
oi_flux, h_alpha = [], []
nii_flux, sii_6717_flux, sii_6731_flux = [], [], []
oii_3726_flux, oii_3729_flux = [], []
A_V_all = []

sii_lines = [[-0.81, -0.81, -0.245, 1.03], [0.44, 0.44, -0.915, 1.03], [-0.81, 0.44, 1.03, 1.03]]
sii_constraints = [[-0.81, 0.44, "((1.05)/(x-1)) + ((0.5)*(x)) + (0.74)"], [-1.2, 0.2, "((0.72)/(x-0.32)) + (1.3)"], [-0.315, 0.7, "1.89*x + 0.76"]]

nii_lines = [[-0.0984, 0.42, 1.03, 1.03], [0.42, 0.42, -0.347, 1.03], [-0.81, -0.81, 0.0839, 0.2328]]
nii_constraints = [[-0.350, 0.42, "0.65*x - 0.62"], [-0.81, -0.0984, "1.12*x + 1.14"], [-0.81, -0.350, "((0.4)/(x+0.15)) + (x) + (1.5)"], [-1.3, 0.0, "((0.61)/(x-0.05)) + (1.3)", "dashed"], [-2.0, 0.2, "((0.61)/(x-0.47)) + 1.19"]]

oi_lines = [[-2.06, 0.34, 1.03, 1.03], [0.34, 0.34, -0.81, 1.03], [-0.0756, 0.34, -0.81, -0.81], [-2.06, -2.06, 0.2269, 1.03]]
oi_constraints = [[-2.06, -0.0756, "((1.15)/(x-0.95)) - (0.15 * x) + (0.3)"], [-2.5, -0.8, "((0.73)/(x+0.59)) + 1.33"], [-1.1267, 1.0, "1.18*x + 1.3"]]

for index, obj in enumerate(objs):
	common_name.append(com_name[index])
	plate_id = obj.split('-')[0]
	mjd = obj.split('-')[1]
	fiber_id = obj.split('-')[2]
	data = data_line[(data_line['PLATEID']==int(plate_id)) & (data_line['MJD'] == int(mjd)) & (data_line['FIBERID'] == int(fiber_id))]
	# Uncomment to check if all flux values are reliable
	#reliable_check = data_info[(data_line['PLATEID']==int(plate_id)) & (data_line['MJD'] == int(mjd)) & (data_line['FIBERID'] == int(fiber_id))]
	#print(int(reliable_check['RELIABLE']))
	oiii_flux.append(get_flux(data['OIII_5007_FLUX'], data['OIII_5007_FLUX_ERR']))
	h_beta.append(get_flux(data['H_BETA_FLUX'], data['H_BETA_FLUX_ERR']))

	oi_flux.append(get_flux(data['OI_6300_FLUX'], data['OI_6300_FLUX_ERR']))
	nii_flux.append(get_flux(data['NII_6584_FLUX'], data['NII_6584_FLUX_ERR']))
	sii_6717_flux.append(get_flux(data['SII_6717_FLUX'], data['SII_6717_FLUX_ERR']))
	sii_6731_flux.append(get_flux(data['SII_6731_FLUX'], data['SII_6731_FLUX_ERR']))
	h_alpha.append(get_flux(data['H_ALPHA_FLUX'], data['H_ALPHA_FLUX_ERR']))

	oii_3726_flux.append(get_flux(data['OII_3726_FLUX'], data['OII_3726_FLUX_ERR']))
	oii_3729_flux.append(get_flux(data['OII_3729_FLUX'], data['OII_3729_FLUX_ERR']))

sii_flux = add_fluxes(sii_6717_flux, sii_6731_flux)
oii_flux = add_fluxes(oii_3726_flux, oii_3729_flux)

fig, ax = plt.subplots(1, figsize=(12, 12))
make_bpt_plot(ax, h_alpha, sii_flux, h_beta, oiii_flux, r"log($\frac{[SII]}{H\alpha}$)", r"log($\frac{[OIII]}{H\beta}$)")
"""
fig, ax = plt.subplots(1, figsize=(12, 12))
make_bpt_plot(ax, h_alpha, nii_flux, h_beta, oiii_flux, r"log($\frac{[NII]}{H\alpha}$)", r"log($\frac{OIII}{H\beta}$)")
fig, ax = plt.subplots(1, figsize=(12, 12))
make_bpt_plot(ax, h_alpha, oi_flux, h_beta, oiii_flux, r"log($\frac{[OI]}{H\alpha}$)", r"log($\frac{[OIII]}{H\beta}$)")
fig, ax = plt.subplots(1, figsize=(12, 12))
make_bpt_plot(ax, h_alpha, oi_flux, oii_flux, oiii_flux, r"log($\frac{[OI]}{H\alpha}$)", r"log($\frac{[OIII]}{[OII]}$)", h_beta)
#~plt.show()
"""