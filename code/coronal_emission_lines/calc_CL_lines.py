#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Feb 2021

@author: Akshat Tripathi (borrowed some from kfrench's original code)

emission_lines_FIRE.csv has values with Gaussian fit such that sigma/sigma_err>=5
emission_lines_FIRE_new.csv has values with Gaussian fit such that sigma/sigma_err>=3
and integrated flux SNR>=3
"""

import numpy as np
import astropy.units as u
from specutils import Spectrum1D, SpectralRegion
from specutils.fitting import fit_generic_continuum, fit_lines
from matplotlib import pyplot as plt
from scipy.optimize import curve_fit
from scipy.stats import norm
from astropy.cosmology import FlatLambdaCDM
from astropy.stats import sigma_clip
from astropy.io import ascii
from astropy.io import fits
import seaborn as sns
import pandas as pd
import sys, os, math
sns.set(style="ticks")
sns.set_palette("Dark2")
sns.set_context("paper")
import warnings
import traceback
warnings.filterwarnings("ignore")
font = {'weight': 'normal',
        'pad': 5,
        'size': 20}

# Br_gamma, Fe_II and Pa_beta lines' wavelength taken from J. C. Motter et al. 2021
# Other H2 lines from the table in the folder or from Wikipedia, haha
# Coronal emission lines' wavelength from https://arxiv.org/pdf/1109.0984.pdf

CL_lines_best = np.array([0.9913, 1.0747, 1.252, 1.4301, 1.9196, 
    1.9630, 2.0450, 2.3213])*1e4
CL_names_best = np.array(['[S VIII]', '[Fe XIII]', '[S IX]', '[Si X]', '[S XI]',
    '[Si VI]', '[Al IX]', '[Ca VIII]'])

h2_lines_best = np.array([1.005, 1.094, 1.2570, 1.2818, 1.87561,
    1.8861, 1.944, 1.9576, 2.0338, 2.1218, 2.1654, 2.2235,
    2.4237, 2.2477])*1e4
h2_names_best = np.array(['Pa_delta', 'Pa_gamma', 'Fe_II', 'Pa_beta', 'Pa_alpha',
    'P_II', 'Br_delta', '1-0 S(3)', '1-0 S(2)', '1-0 S(1)', 'Br_gamma', '1-0 S(0)',
    '1-0 Q(3)', '2-1 S(1)'])

datadir = '/home/akshat/Research/FIRE_PSB_Data/ETGs/data/heating/'

def gauss_model(x, a, x0, sigma):
    return a*np.exp(-(x-x0)**2/(2*sigma**2))

def gaussian_fit(xdata, ydata, mean_guess):
    sigma = 8
    popt, pcov = curve_fit(gauss_model, xdata, ydata, p0=[1e-17, mean_guess, sigma], maxfev=900000)
    # If consider 1 STD, we have sigma and sigma_err and  since for a Gaussian, the FWHM is 
    # just 2.355*sigma; the error in *it* is just 2.355*sigma_err
    # Hence, in both the cases, sigma/sigma_err is the same
    perr = np.sqrt(np.diag(pcov))[2]
    return xdata, popt[0]*np.exp(-(xdata - popt[1])**2/(2*popt[2]**2)), popt[0], popt[1], abs(popt[2]), perr

def remove_skylines(spec_file, sky_file, zz, center_wav, spec_l_1, spec_l_2, spec_r_1, spec_r_2):
    ### For plotting, remove commenting from below lines ###
    if "_E" in spec_file:
        num, color = 0, 'r'
    else:
        num = 1
    ########################################################
    spec = fits.open(datadir+spec_file)
    zp1 = zz+1
    flux = spec[0].data
    wave = 10**(np.arange(spec[0].header['NAXIS1'])*spec[0].header['CDELT1']+spec[0].header['CRVAL1'])
    spec_l_ind_1, spec_r_ind_1 = np.argmin(np.abs(np.array(wave/zp1) - spec_l_1)), np.argmin(np.abs(np.array(wave/zp1) - spec_r_1))
    spec_l_ind_2, spec_r_ind_2 = np.argmin(np.abs(np.array(wave/zp1) - spec_l_2)), np.argmin(np.abs(np.array(wave/zp1) - spec_r_2))
    obj_name = spec_file[:spec_file.find('_')]
    sky_lambda = open(sky_file, "r")
    res_wav, res_flux = (wave/zp1)[spec_l_ind_1:spec_r_ind_2], flux[spec_l_ind_1:spec_r_ind_2]
    if "_E" in spec_file:
        ax[0].plot(res_wav, res_flux, c="r")

    for line in sky_lambda.readlines()[1:]:
        if line.split()[0] == obj_name:
            for ind in range(1, len(line.split()[1:])+1):
                wav_l = int(line.split()[ind].split(",")[0])
                wav_r = int(line.split()[ind].split(",")[1])
                ind_l = np.argmin(np.abs(res_wav - wav_l))
                ind_r = np.argmin(np.abs(res_wav - wav_r))
                res_wav = np.concatenate((res_wav[:ind_l], res_wav[ind_r:]))
                res_flux = np.concatenate((res_flux[:ind_l], res_flux[ind_r:]))

    ### Remove comments from below too for plotting ###
    if "_E" in spec_file:
        #ax[0].plot(res_wav, res_flux, c="r")
        spec_l_ind_1, spec_r_ind_1 = np.argmin(np.abs(res_wav - spec_l_1)), np.argmin(np.abs(res_wav - spec_r_1))
        spec_l_ind_2, spec_r_ind_2 = np.argmin(np.abs(res_wav - spec_l_2)), np.argmin(np.abs(res_wav - spec_r_2))
        res_wav = res_wav[spec_l_ind_2:spec_r_ind_1]
        res_flux = res_flux[spec_l_ind_2:spec_r_ind_1]
    ### BELOW LINE USUALLY AX[NUM] AND NO IF STATEMENTS
    ax[num].set_title("{0} {1}".format(spec_file, CL_names_best[np.where(CL_lines_best==center_wav)[0][0]]), fontsize=font['size'], pad=font['pad'])
    ax[num].vlines(spec_l_2, 0, 2*max(res_flux), colors="black", linestyles="dashed")
    ax[num].vlines(spec_r_1, 0, 2*max(res_flux), colors="black", linestyles="dashed")
    ax[num].vlines(center_wav, 0, 2*max(res_flux), colors="green", linestyles="solid")
    ax[num].set_ylabel(r'Flux (in $erg/s/cm^2/Angs)$', fontsize=font['size'])
    ax[num].set_xlabel(r'Wavelength (in ${\AA}$)', fontsize=font['size'])
    if "_F" in spec_file:
        spec_l_ind_1, spec_r_ind_1 = np.argmin(np.abs(np.array(res_wav) - spec_l_1)), np.argmin(np.abs(np.array(res_wav) - spec_r_1))
        spec_l_ind_2, spec_r_ind_2 = np.argmin(np.abs(np.array(res_wav) - spec_l_2)), np.argmin(np.abs(np.array(res_wav) - spec_r_2))
        sys_hist = np.append(res_flux[:spec_l_ind_2], res_flux[spec_r_ind_1:])
        (mu, sys_sig) = norm.fit(sys_hist)
        filtered_hist = sigma_clip(sys_hist, sigma=2, maxiters=1)
        #~sys_hist_plot = ax[1].hist(sys_hist, bins=20, color='g')
        #!filtered_hist_plot = ax[1].hist(filtered_hist, bins=20, color='r')
        filtered_hist=filtered_hist[~filtered_hist.mask].data
        (mu_new, sys_sig_new) = norm.fit(filtered_hist)
        try:
            x = np.array(np.arange(min(sys_hist), max(sys_hist), abs(min(sys_hist))/100))
        except ValueError:
            sys_hist = np.delete(sys_hist, np.where(sys_hist == min(sys_hist)))
            x = np.array(np.arange(min(sys_hist), max(sys_hist), abs(min(sys_hist))/100))
        #~a = max(sys_hist_plot[0])
        #~a_new = max(filtered_hist_plot[0])
        #~ax[1].plot(x, gauss_model(x, a, mu, sys_sig), color='g')
        #~ax[1].plot(x, gauss_model(x, a_new, mu_new, sys_sig_new), color='r')
        #plt.scatter(res_wav[:spec_l_ind_2], res_flux[:spec_l_ind_2], c='r')
        #plt.scatter(res_wav[spec_r_ind_1:], res_flux[spec_r_ind_1:], c='r')
        return res_wav, res_flux, sys_sig, sys_sig_new
    else:
        return res_wav, res_flux

def get_gaussian_fit(spec_file, res_wav, res_flux, center_wav, spec_l_1, spec_l_2, spec_r_1, spec_r_2):
    num = 1 # since the function is called only for skylinesflux, not error
    # doing it again since remove_sky chops off data outside large window
    # so the indices in the data array for the given lambda changes
    spec_l_ind_1_c, spec_r_ind_1_c = np.argmin(np.abs(np.array(res_wav) - spec_l_1)), np.argmin(np.abs(np.array(res_wav) - spec_r_1))
    spec_l_ind_2_c, spec_r_ind_2_c = np.argmin(np.abs(np.array(res_wav) - spec_l_2)), np.argmin(np.abs(np.array(res_wav) - spec_r_2))
    # for the continuum fit
    x_axis = np.append(res_wav[spec_l_ind_1_c:spec_l_ind_2_c], res_wav[spec_r_ind_1_c:spec_r_ind_2_c])
    y_axis = np.append(res_flux[spec_l_ind_1_c:spec_l_ind_2_c], res_flux[spec_r_ind_1_c:spec_r_ind_2_c])
    # get the fit paramters for data outside the delta_lambda and use it to fit in the entire window
    spectrum = Spectrum1D(y_axis*(u.erg/(u.s * u.cm**2)), spectral_axis=x_axis*u.Angstrom)
    g1_fit = fit_generic_continuum(spectrum)
    y_continuum_fitted = g1_fit(res_wav*u.Angstrom).value
    #### continuum fit test ###
    ax[num].plot(res_wav, res_flux, alpha=0.4, marker='.')
    ax[num].plot(res_wav, y_continuum_fitted, c='black')
    ###########################
    ### Remove comments from below as well for plotting ###
    res_flux = res_flux - y_continuum_fitted
    #### BELOW LINES DO NOT EXIST IN THE REGULAR VERSION ###
    if "_F" in spec_file:
        ax[1].plot(res_wav, res_flux, c='g')
        ch_X, ch_Y = [], []
        for k in range(0, int((len(res_wav)-1)/bin_size)):
            ch_x = np.mean([res_wav[k*bin_size:(k+1)*bin_size]])
            ch_y = np.mean([res_flux[k*bin_size:(k+1)*bin_size]])
            ch_X.append(ch_x)
            ch_Y.append(ch_y)
    ########################################################
    # gaussian fitting to get the flux from the data file
    y_cont_fit = y_continuum_fitted[spec_l_ind_2_c:spec_r_ind_1_c]
    x_gauss = res_wav[spec_l_ind_2_c:spec_r_ind_1_c]
    y_gauss = res_flux[spec_l_ind_2_c:spec_r_ind_1_c]
    x_gauss, y_gauss, a, mean, sigma, sigma_err = gaussian_fit(x_gauss, y_gauss, center_wav)
    ### Remove comments from below as well for plotting ###
    # BELOW LINES USUALLY AX[NUM] and set_xlim not present
    #ax[num].set_ylim([-2*max(res_flux[spec_l_ind_2_c:spec_r_ind_1_c]), 2*max(res_flux[spec_l_ind_2_c:spec_r_ind_1_c])])
    #ax[num].set_xlim([spec_l_1, spec_r_2])
    ax[num].vlines(spec_l_2, 0, 2*max(res_flux), colors="black", linestyles="dashed")
    ax[num].vlines(spec_r_1, 0, 2*max(res_flux), colors="black", linestyles="dashed")
    ax[num].vlines(center_wav, 0, 2*max(res_flux), colors="green", linestyles="solid")
    return x_gauss, y_gauss, mean, sigma, sigma_err, res_wav, res_flux

def find_error(x_err, y_err, bin_size):
    # bin_size should be a positive integer so that 1 bin_size = velocity dispersion corresponding
    # delta_lambda = delta_x
    err_sum = []
    for i in range(0, int((len(x_err)-1)/bin_size)):
        delta_x = x_err[(i+1)*bin_size] - x_err[i*bin_size]
        sigma_i = np.mean([y_err[i*bin_size:(i+1)*bin_size]])
        err_sum.append((delta_x * sigma_i)**2)
    return np.sqrt(np.sum(err_sum))

def get_custom_H2_flux(x, y, x_err, y_err, cust_l, cust_r):
    ind_l = np.argmin(np.abs(np.array(x) - (cust_l)))
    ind_r = np.argmin(np.abs(np.array(x) - (cust_r)))
    flux = find_error(x[ind_l:ind_r], y[ind_l:ind_r], bin_size)
    ind_l = np.argmin(np.abs(np.array(x_err) - (cust_l)))
    ind_r = np.argmin(np.abs(np.array(x_err) - (cust_r)))
    ax[0].fill_between(x_err[ind_l:ind_r], y_err[ind_l:ind_r], alpha=0.5)
    error = find_error(x_err[ind_l:ind_r], y_err[ind_l:ind_r], bin_size)
    #ax[num].plot(res_wav, [0]*len(res_wav))
    #ax[num].plot(x[ind_l:ind_r], [1.5*max(y[ind_l:ind_r])]*len(y[ind_l:ind_r]))
    #ax[1].set_ylim([-2*max(y[ind_l:ind_r]), 2*max(y[ind_l:ind_r])])
    #ax[num].plot(res_wav, [0]*len(res_wav), color='black')
    return flux, error

def get_H2_flux(spec_file, x, y, x_err, y_err, mean, sigma, sigma_err, center):
    # pass the flux file with x and y given by get_gaussian_fit and the error file
    # with x and y from remove_skylines
    sigma_width = ((1000)/(3 * 10**5)) * center
    ind_l = np.argmin(np.abs(np.array(x) - (mean-sigma)))
    ind_r = np.argmin(np.abs(np.array(x) - (mean+sigma)))
    flux = np.trapz(y[ind_l:ind_r], x[ind_l:ind_r])
    v = 500
    c = 3*10**5
    delta_lambda = (v/c) * center
    flux_l = center - delta_lambda/2
    flux_r = center + delta_lambda/2
    new=0
    v_disp = 50
    delta_disp = (v_disp/c) * center
    # some fluxes are -ve, seems like due to improper Gaussian fit 
    if flux > 0 and sigma/sigma_err >= 3 and 3*sigma >= delta_disp and 5*sigma < sigma_width and mean>flux_l and mean < flux_r:
        ind_l = np.argmin(np.abs(np.array(x) - (mean-3*sigma)))
        ind_r = np.argmin(np.abs(np.array(x) - (mean+3*sigma)))
        ind_l_err = np.argmin(np.abs(np.array(x_err) - (mean-3*sigma)))
        ind_r_err = np.argmin(np.abs(np.array(x_err) - (mean+3*sigma)))
        ax[1].plot(x, y, c="violet")
        ax[1].fill_between(x[ind_l:ind_r], y[ind_l:ind_r], alpha=0.2)
        #ax[0].fill_between(x_err[ind_l_err:ind_r_err], y_err[ind_l_err:ind_r_err], alpha=0.2)
        flux = np.trapz(y[ind_l:ind_r], x[ind_l:ind_r])
        error = find_error(x_err[ind_l_err:ind_r_err], y_err[ind_l_err:ind_r_err], bin_size)
        if flux/error >= 3:
            print("Criteria 1; f:{0:.4e}, e:{1:.4e}, SNR:{2:.4f}".format(flux, error, flux/error))
            print(sigma/sigma_err)
            if sigma/sigma_err >= 5 and flux/error >= 5:
                print("Criteria 2; f:{0:.4e}, e:{1:.4e}, SNR:{2:.4f}".format(flux, error, flux/error))
            return flux, error, flux/error
        else:
            return None, None, None
    else:
        return None, None, None

    """
    if flux > 0 and sigma/sigma_err >= 5 and 3*sigma >= delta_disp and 5*sigma < sigma_width and mean>flux_l and mean < flux_r:
        ind_l = np.argmin(np.abs(np.array(x) - (mean-3*sigma)))
        ind_r = np.argmin(np.abs(np.array(x) - (mean+3*sigma)))
        # usually ax[1].
        ax[1].plot(x, y, c="violet")
        ax[1].fill_between(x[ind_l:ind_r], y[ind_l:ind_r], alpha=0.2)
        ind_l_err = np.argmin(np.abs(np.array(x_err) - (mean-3*sigma)))
        ind_r_err = np.argmin(np.abs(np.array(x_err) - (mean+3*sigma)))
        #ax[0].fill_between(x_err[ind_l_err:ind_r_err], y_err[ind_l_err:ind_r_err], alpha=0.2)
        flux = np.trapz(y[ind_l:ind_r], x[ind_l:ind_r])
        error = find_error(x_err[ind_l_err:ind_r_err], y_err[ind_l_err:ind_r_err], bin_size)
        if flux/error >= 5:
            print("Criteria 2; f:{0}, e:{1}".format(flux, error))
            new=1
            return flux, error, old, new
        else:
            return None, None, old, new
    else:
        return None, None, old, new
    """

def get_H2_mass(flux, error, zz):
    cosmology = FlatLambdaCDM(H0=70* u.km/u.s/u.Mpc, Tcmb0=2.725*u.K, Om0=0.3)
    d = cosmology.luminosity_distance(zz)
    return (5.077 * 10**13) * flux * (d/u.Mpc)**2, (5.077 * 10**13) * error * (d/u.Mpc)**2

def get_velocity_disp(name, fits_file):
    velocity_disp = {'1-0 S(1)': {'spog121948': 1900, 'spog154633': 3000},
    '2-1 S(1)': {'spog32775':4500, 'spog140431': 4500, 'spog149975': 3000, 'spog121136': 1950, 'spog9119': 1900, 'spog9026': 3000, 'spog121948': 4500, 'spog3338': 3000, 'spog53375': 2700, 'spog140750': 5500, 'spog62524': 1700, 'spog27090': 3000, 'spog123195': 3000, 'spog133821': 3000, 'spog29280': 4500},
    '1-0 S(0)': {'spog27090': 3500, 'spog29280': 3000, 'spog9119': 3000, 'spog121948': 4000, 'spog62524': 4000, 'spog150201': 4500, 'spog149975': 4000, 'spog9026': 3500},
    '1-0 S(3)': {'spog3338': 2400},
    'Br_gamma': {'spog140750': 4500, 'spog3338': 4500, 'spog16618': 3000},
    'Pa_beta': {'spog154633': 3000, 'spog16618': 3600},
    'P_II': {'spog123195': 5000, 'spog149975': 4000, 'spog21781': 4000, 'spog31389': 4000, 'spog62524': 4000},
    '[S VIII]': {'R02': 3000},
    '[Ca VIII]' : {'spog105087': 4000, 'spog126938': 3000, 'spog140431': 2500, 'spog53375': 3000}}
    try:
        return velocity_disp[name][fits_file]
    except:
        return 2000

# pre-coding only the files whose redshift not available in combined_key.txt
fits_files = ['H03.fits', 'H07.fits', 'H08.fits', 'H11.fits', 'H12.fits', 'H15.fits', 'H17.fits', 
'S01.fits', 'S02.fits', 'S04.fits', 'S05.fits', 'S08.fits', 'S14.fits', 'S15.fits', 
'R02.fits', 'R05.fits', 'R07.fits']
redshifts = [0.0449, 0.0380, 0.0604, 0.0542, 0.0826, 0.0411, 0.0481, 
0.0196, 0.0231, 0.0153, 0.0467, 0.0408, 0.0826, 0.0533, 
0.036, 0.034, 0.047]

SPOGs_files = os.listdir(datadir)
SPOGs_files = [my_file[:-7]+".fits" for my_file in SPOGs_files if my_file[:4]=="spog"]
SPOGs_files = list(set(SPOGs_files))
SPOGs_files.sort()

df = pd.read_csv("../../../data/combined_key.txt")

for j in SPOGs_files:
    try:
        # do not change the order here!
        redshifts.append(df[df["elg"] == int(j[4:-5])]["Redshift"].values[0])
        fits_files.append(j)
    except:
        continue

emission_dict = {}
names = []

skyline_files = {'Pa_delta':"sky_lambda_Pa_delta.txt", 'Pa_gamma': "sky_lambda_Pa_gamma.txt",
'Fe_II':"sky_lambda_Fe_II.txt", 'Pa_beta':"sky_lambda_Pa_beta.txt", 'Pa_alpha':"sky_lambda_Pa_alpha.txt",
'P_II':"sky_lambda_P_II.txt", 'Br_delta':"sky_lambda_Br_delta.txt", '1-0 S(3)':"sky_lambda_H_2_S_1_0_3.txt",
'1-0 S(2)':"sky_lambda_H_2_S_1_0_2.txt", '1-0 S(1)':"sky_lambda_H_2_S_1_0_1.txt",
'Br_gamma':"sky_lambda_Br_gamma.txt", '1-0 S(0)':"sky_lambda_H_2_S_1_0_0.txt",
'1-0 Q(3)':"sky_lambda_H_2_Q_1_0_3.txt", '2-1 S(1)':"sky_lambda_H_2_S_2_1_1.txt"}
skyline_files_CL = {'[S VIII]': "sky_lambda_S_VIII.txt", '[Fe XIII]': "sky_lambda_Fe_XIII.txt",
'[S IX]': "sky_lambda_S_IX.txt", '[Si X]': "sky_lambda_Si_X.txt", '[S XI]':"sky_lambda_S_XI.txt",
'[Si VI]': "sky_lambda_Si_VI.txt", '[Al IX]': "sky_lambda_Al_IX.txt", '[Ca VIII]': "sky_lambda_Ca_VIII.txt"}

# Emission lines for which the galaxies have either ringing or flux cut off or no flux
Pa_delta_rm = ['spog3216']
Pa_gamma_rm = []
Fe_II_rm = ['H12', 'S14', 'spog140750', 'spog31671', 'spog149975', 'spog29280', 'spog29822',
'spog9119', 'spog13479', 'spog123195', 'spog121948', 'spog17423', 'spog16618', 'spog3338']
Pa_beta_rm = ['H08', 'H12', 'S14', 'spog27090', 'spog150201', 'spog17423', 'spog140750', 'spog121136',
'spog133821', 'spog140431', 'spog29280', 'spog29822', 'spog121948', 'spog9026', 'spog31671',
'spog3338', 'spog9119', 'spog62524', 'spog13479', 'spog126938']
Pa_alpha_rm = ['S01', 'S02', 'S04', 'spog33337', 'spog140431', 'spog149975', 'spog150201',
'spog31671', 'spog9026', 'spog9119']
P_II_rm = ['spog121136', 'spog121948', 'spog140431', 'spog140750', 'spog27090', 'spog31671',
'spog33338', 'spog9026', 'spog9119', 'S01', 'S02', 'S04', 'spog33337']
Br_delta_rm = ['H07', 'S08', 'spog115597', 'spog126938', 'spog132985', 'spog154633',
'spog21781', 'spog27090', 'spog29280', 'spog33337']
S_3_1_0_rm = ['H11', 'R05', 'spog105087', 'spog21781', 'spog53375', 'spog122231', 'spog32775',
'spog33337', 'spog133821', 'spog115597']
S_2_1_0_rm = ['S01', 'S04']
S_1_1_0_rm = []
Br_gamma_rm = ['spog116424', 'spog3216']
S_0_1_0_rm = ['spog116424', 'spog154633']
Q_3_1_0_rm = ['S01', 'S02', 'S04', 'spog33337']
S_1_2_1_rm = ['spog16618', 'spog116424', 'spog154633']
S_VIII_rm = ['spog154633']
Fe_XIII_rm = ['H07', 'H08', 'S08', 'R07', 'spog121136', 'spog122231', 'spog16618', 'spog27090', 'spog9026']
S_IX_rm = ['H12', 'spog117488', 'spog121136', 'spog121948', 'spog123195', 'spog13479', 'spog140750',
'spog149975', 'spog16618', 'spog17423', 'spog27090', 'spog29280', 'spog29822', 'spog31671', 'spog3338',
'spog9119']
S_IX_rm = ['S14', 'spog117488', 'spog121136', 'spog121948', 'spog123195', 'spog13479', 'spog140750',
'spog149975', 'spog16618', 'spog17423', 'spog27090', 'spog29280', 'spog29822', 'spog31671', 'spog3338',
'spog9119'] # probably add S14
Si_X_rm = ['H07', 'R02', 'spog115597', 'spog132985', 'spog21781', 'spog33337']
S_XI_rm = ['H11', 'H17', 'S15', 'R07', 'spog105087', 'spog122231', 'spog133821', 'spog140431', 'spog150201',
'spog31389', 'spog32775', 'spog33337', 'spog53375', 'spog62524', 'spog9026']
Si_VI_rm = ['H17', 'S02', 'S05', 'S15', 'spog105087', 'spog122231', 'spog32775', 'spog33337', 'spog53375',
]
Al_IX_rm = []
Ca_VIII_rm = ['H07', 'H12', 'S14', 'spog116424', 'spog117488', 'spog121948', 'spog123195', 'spog13479',
'spog140750', 'spog149975', 'spog150201', 'spog154633', 'spog16618', 'spog17423', 'spog29280',
'spog29822', 'spog31671', 'spog3216', 'spog3338', 'spog62524', 'spog9119']

to_remove = {'Pa_delta':Pa_delta_rm, 'Pa_gamma':Pa_gamma_rm, 'Fe_II':Fe_II_rm, 'Pa_beta':Pa_beta_rm,
'Pa_alpha':Pa_alpha_rm,'P_II':P_II_rm, 'Br_delta':Br_delta_rm, '1-0 S(3)':S_3_1_0_rm, 
'1-0 S(2)':S_2_1_0_rm, '1-0 S(1)':S_1_1_0_rm, 'Br_gamma':Br_gamma_rm, '1-0 S(0)':S_0_1_0_rm,
    '1-0 Q(3)':Q_3_1_0_rm, '2-1 S(1)':S_1_2_1_rm, '[S VIII]':S_VIII_rm, '[Fe XIII]':Fe_XIII_rm, 
    '[S IX]':S_IX_rm, '[Si X]':Si_X_rm, '[S XI]':S_XI_rm,'[Si VI]':Si_VI_rm, 
    '[Al IX]':Al_IX_rm, '[Ca VIII]':Ca_VIII_rm}

for ih in range(7, len(CL_names_best)):
    center = CL_lines_best[ih]
    line_emission, line_emission_err, SNR = [], [], []
    print(CL_names_best[ih])
    for ind in range(0, len(fits_files)):
        print(fits_files[ind][:-5])
        # only add the names of the objects *once*
        if ih==0:
            names.append(str(fits_files[ind][:-5]))
        if fits_files[ind][:-5] in to_remove[CL_names_best[ih]]:
            SNR.append(None)
            line_emission.append(None)
            line_emission_err.append(None)
            continue
        fig, ax = plt.subplots(2)
        bin_size = 2
        delta_lambda = ((1000)/(3*10**5)) * center
        center_int_l, center_int_r = center-delta_lambda/2, center+delta_lambda/2
        delta_l = ((get_velocity_disp(CL_names_best[ih], fits_files[ind][:-5]))/(3*10**5)) * center
        window_l, window_r = center-delta_l/2, center+delta_l/2
        try:
            # do not change the order of calling _F and _E
            res_wav_F, res_flux_F, sys_sig, sys_sig_new = remove_skylines(fits_files[ind][:-5] + "_F.fits", "../skylines/"+skyline_files_CL[CL_names_best[ih]], redshifts[ind], center, window_l, center_int_l, center_int_r, window_r)
            res_wav_E, res_flux_E = remove_skylines(fits_files[ind][:-5] + "_E.fits", "../skylines/"+skyline_files_CL[CL_names_best[ih]], redshifts[ind], center, window_l, center_int_l, center_int_r, window_r)
            res_flux_E = np.sqrt(res_flux_E**2 + sys_sig_new**2)
            x, y, mean, sigma, sigma_err, res_wav, res_flux = get_gaussian_fit(fits_files[ind][:-5] + "_F.fits", res_wav_F, res_flux_F, center, window_l, center_int_l, center_int_r, window_r)
            flux, error, snr = get_H2_flux(fits_files[ind][:-5] + "_F.fits", x, y, res_wav_E, res_flux_E, mean, sigma, sigma_err, center)
            if flux==None and error==None:
                delta_lambda = (700)/(3*10**5) * center
                flux, error = get_custom_H2_flux(res_wav, res_flux, res_wav_E, res_flux_E, center-delta_lambda/2, center+delta_lambda/2)
                error = "upp"
                sigma, sigma_err = 3, 1
                print("Limit")
        except Exception as e:
            flux, error = None, None
            traceback.print_exc()
        plt.tight_layout()
        plt.show()
        print("__________________________________________________________")
        if error=='upp':
            SNR.append(3)
        else:
            try:
                SNR.append(flux/error)
            except Exception as e:
                print(e)
                pass
        line_emission.append(flux)
        line_emission_err.append(error)
    if ih==0: emission_dict['name']=names
    emission_dict[CL_names_best[ih]] = line_emission
    emission_dict[CL_names_best[ih]+'_err'] = line_emission_err
    emission_dict[CL_names_best[ih]+'_snr'] = SNR

#df = pd.DataFrame(emission_dict)
#df.to_csv('emission_lines_FIRE_new_SNR.csv')

# new uses the new error measurements (includes sig_sys);
# SNR includes the SNR even when it's < 5

# Plotting for error and flux happens, no matter what
# Even if the first criteria (the one excluding flux/error > 5) is met, the Gaussian is fitted 
# and shown...this still calls custom_H2_flux since the line is not technically detected