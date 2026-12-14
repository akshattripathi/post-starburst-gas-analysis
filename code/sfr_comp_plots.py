#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue May 11 12:56:48 2021

@author: deckerfrench
"""

from astropy.io import ascii
import numpy as np
from matplotlib import pyplot as plt
#from astropy.cosmology import FlatLambdaCDM
#cosmo = FlatLambdaCDM(H0=70, Om0=0.3)

import seaborn as sns
sns.set(style="ticks")
sns.set_palette("Dark2")
sns.set_context("talk")


datadir = './'
tab = ascii.read(datadir+'sfr_table_psbs.csv')


plt.figure()
detn = np.where(tab['l_NII']=='det')
limn = np.where(tab['l_NII']=='lim')
plt.scatter(tab['SFR_ha'][detn],tab['SFR_NII'][detn],color='k')
plt.scatter(tab['SFR_ha'][limn],tab['SFR_NII'][limn],marker=r'$\downarrow$',color='k')

plt.scatter(tab['SFR_ha'][detn][0],tab['SFR_NII'][detn][0],color='C0') #S02
plt.text(tab['SFR_ha'][detn][0],tab['SFR_NII'][detn][0],'S02',fontsize=12,color='C0')
plt.scatter(tab['SFR_ha'][limn][1],tab['SFR_NII'][limn][1],marker=r'$\downarrow$',color='C0') #S05
plt.text(tab['SFR_ha'][limn][1],tab['SFR_NII'][limn][1],'S05',fontsize=12,color='C0')

plt.plot(np.array([0.0001,100]),np.array([0.0001,100]),color='grey')

plt.loglog()
plt.xlim([0.01,10])
plt.ylim([0.01,10])
plt.xlabel(r'SFR H$\alpha$ (M$_\odot$ yr$^{-1}$)')
plt.ylabel(r'SFR NeII+NeIII (M$_\odot$ yr$^{-1}$)')
plt.axes().set_aspect('equal')
plt.show()


plt.figure()

plt.scatter(tab['SFR_ha'],tab['SFR_TIR']/3,color='k')

alma = np.array([0,1,18,21,32,33])
plt.scatter(tab['SFR_ha'][alma],tab['SFR_TIR'][alma]/3,color='C0')
for i in alma: plt.text(tab['SFR_ha'][i],tab['SFR_TIR'][i]/3,tab['ID'][i],fontsize=12,color='C0')

plt.plot(np.array([0.0001,100]),np.array([0.0001,100]),color='grey')

plt.loglog()
plt.xlim([0.01,25])
plt.ylim([0.01,25])
plt.xlabel(r'SFR H$\alpha$ (M$_\odot$ yr$^{-1}$)')
plt.ylabel(r'SFR TIR (M$_\odot$ yr$^{-1}$)')
#plt.axes().set_aspect('equal')
plt.show()


plt.figure()
detn = np.where(tab['l_1p4']=='det')
limn = np.where(tab['l_1p4']=='lim')
plt.scatter(tab['SFR_ha'][detn],tab['SFR_1p4'][detn],color='k')
plt.scatter(tab['SFR_ha'][limn],tab['SFR_1p4'][limn],marker=r'$\downarrow$',color='k')

almadet = np.array([0,5,6]) #H03, R02, R05
almand = np.array([0,14,17]) #H02, S02, S05
plt.scatter(tab['SFR_ha'][detn][almadet],tab['SFR_1p4'][detn][almadet],color='C0') 
for i in almadet: plt.text(tab['SFR_ha'][detn][i],tab['SFR_1p4'][detn][i],tab['ID'][detn][i],fontsize=12,color='C0')
plt.scatter(tab['SFR_ha'][limn][almand],tab['SFR_1p4'][limn][almand],color='C0',marker=r'$\downarrow$') 
for i in almand: plt.text(tab['SFR_ha'][limn][i],tab['SFR_1p4'][limn][i],tab['ID'][limn][i],fontsize=12,color='C0')


plt.plot(np.array([0.0001,100]),np.array([0.0001,100]),color='grey')

plt.loglog()
plt.xlim([0.01,40])
plt.ylim([0.01,40])
plt.xlabel(r'SFR H$\alpha$ (M$_\odot$ yr$^{-1}$)')
plt.ylabel(r'SFR 1.4 GHz (M$_\odot$ yr$^{-1}$)')
#plt.axes().set_aspect('equal')
plt.show()




plt.figure()
detn = np.where(tab['l_brg']=='det')
limn = np.where(tab['l_brg']=='lim')
plt.scatter(tab['SFR_ha'][detn],tab['SFR_brg'][detn],color='C0')
for i in detn[0]: plt.text(tab['SFR_ha'][i],tab['SFR_brg'][i],tab['ID'][i],fontsize=12,color='C0')
plt.scatter(tab['SFR_ha'][limn],tab['SFR_brg'][limn]*3,marker=r'$\downarrow$',color='k')


almand = np.array([0,8]) #H03, S02

plt.scatter(tab['SFR_ha'][limn][almand],tab['SFR_brg'][limn][almand]*3,color='C0',marker=r'$\downarrow$') 
for i in almand: plt.text(tab['SFR_ha'][limn][i],tab['SFR_brg'][limn][i]*3,tab['ID'][limn][i],fontsize=12,color='C0')


plt.plot(np.array([0.0001,100]),np.array([0.0001,100]),color='grey')

plt.loglog()
plt.xlim([0.01,40])
plt.ylim([0.01,40])
plt.xlabel(r'SFR H$\alpha$ (M$_\odot$ yr$^{-1}$)')
plt.ylabel(r'SFR Br$\gamma$ (M$_\odot$ yr$^{-1}$)')
#plt.axes().set_aspect('equal')
plt.show()



plt.figure()

plt.scatter(tab['age'],tab['SFR_TIR']/tab['SFR_ha'])

plt.xlabel('Post-burst age (Myr)')
plt.ylabel('SFR_TIR/SFR_Halpha')
plt.xlim([-100,1000])
plt.semilogy()
plt.show()
