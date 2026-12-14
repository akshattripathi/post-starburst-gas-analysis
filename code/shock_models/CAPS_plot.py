import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib

params = {'mathtext.default': 'sf', 'font.size':22}
matplotlib.rcParams.update(params)

fig, ax = plt.subplots(2, 2, figsize=(14, 14))

SFR_Ha, SFR_Bg, SFR_1p4, SFR_TIR, SFR_NII = [], [], [], [], []
l_Bg, l_1p4, l_NII = [], [], []

df = pd.read_csv('sfr_table_psbs.csv')

for gal in df['ID']:
    myGal = df[df['ID'] == gal]
    SFR_Ha.append(float(myGal['SFR_ha']))
    SFR_TIR.append(float(myGal['SFR_TIR']))
    if myGal['l_brg'].values[0] == 'n':
        SFR_Bg.append(None)
        l_Bg.append(None)
    elif myGal['l_brg'].values[0] == 'det':
        SFR_Bg.append(float(myGal['SFR_brg']))
        l_Bg.append(None)
    else:
        SFR_Bg.append(float(myGal['SFR_brg']))
        l_Bg.append(True)
    if myGal['l_1p4'].values[0] == 'n':
        SFR_1p4.append(None)
        l_1p4.append(None)
    elif myGal['l_1p4'].values[0] == 'det':
        SFR_1p4.append(float(myGal['SFR_1p4']))
        l_1p4.append(None)
    else:
        SFR_1p4.append(float(myGal['SFR_1p4']))
        l_1p4.append(True)
    if myGal['l_NII'].values[0] == 'n':
        SFR_NII.append(None)
        l_NII.append(None)
    elif myGal['l_NII'].values[0] == 'det':
        SFR_NII.append(float(myGal['SFR_NII']))
        l_NII.append(None)
    else:
        SFR_NII.append(float(myGal['SFR_NII']))
        l_NII.append(True)

# SFR_Ha vs. SFR_TIR
for i in range(len(SFR_Ha)):
	ax[0][0].scatter(SFR_Ha[i], SFR_TIR[i], marker='D', s=45, color='#40B0A6')
ax[0][0].plot(range(0, int(max(SFR_Ha))+10), range(0, int(max(SFR_Ha))+10), color='#4B0092')
ax[0][0].set_xlabel(r'SFR (H$\alpha$)')
ax[0][0].set_ylabel('SFR (TIR)')
ax[0][0].set_xscale('log')
ax[0][0].set_yscale('log')
ax[0][0].set_xlim([0.01, 10])
ax[0][0].set_ylim([0.01, 10])

# SFR_Ha vs. SFR_Bg
for i in range(len(SFR_Ha)):
	if SFR_Bg[i] == None:
		pass
	elif l_Bg[i] == None:
		ax[0][1].errorbar(SFR_Ha[i], SFR_Bg[i], fmt='D', ms=8, color='#40B0A6')
	else:
		ax[0][1].errorbar(SFR_Ha[i], SFR_Bg[i], yerr=0.22*SFR_Bg[i], fmt='v', uplims=True, ms=8, color='#40B0A6')
ax[0][1].plot(range(0, int(max(SFR_Ha))+100), range(0, int(max(SFR_Ha))+100), color='#4B0092')
ax[0][1].set_xlabel(r'SFR (H$\alpha$)')
ax[0][1].set_ylabel(r'SFR (Br$\gamma$)')
ax[0][1].set_xscale('log')
ax[0][1].set_yscale('log')
ax[0][1].set_xlim([0.01, 30])
ax[0][1].set_ylim([0.01, 30])

# SFR_Ha vs. SFR_1p4
for i in range(len(SFR_Ha)):
	if SFR_1p4[i] == None:
		pass
	elif l_1p4[i] == None:
		ax[1][0].errorbar(SFR_Ha[i], SFR_1p4[i], fmt='D', ms=8, color='#40B0A6')
	else:
		ax[1][0].errorbar(SFR_Ha[i], SFR_1p4[i], yerr=0.22*SFR_1p4[i], fmt='v', uplims=True, ms=8, color='#40B0A6')
ax[1][0].plot(range(0, int(max(SFR_Ha))+100), range(0, int(max(SFR_Ha)+100)), color='#4B0092')
ax[1][0].set_xlabel(r'SFR (H$\alpha$)')
ax[1][0].set_ylabel('SFR (1.4 GHz)')
ax[1][0].set_xscale('log')
ax[1][0].set_yscale('log')
ax[1][0].set_xlim([0.005, 40])
ax[1][0].set_ylim([0.005, 40])

# SFR_Ha vs. SFR_Ne
for i in range(len(SFR_Ha)):
	if SFR_NII[i] == None:
		pass
	elif l_NII[i] == None:
		ax[1][1].errorbar(SFR_Ha[i], SFR_NII[i], fmt='D', ms=8, color='#40B0A6')
	else:
		ax[1][1].errorbar(SFR_Ha[i], SFR_NII[i], yerr=0.22*SFR_NII[i], fmt='v', uplims=True, ms=8, color='#40B0A6')
ax[1][1].plot(range(0, int(max(SFR_Ha))+100), range(0, int(max(SFR_Ha)+100)), color='#4B0092')
ax[1][1].set_xlabel(r'SFR (H$\alpha$)')
ax[1][1].set_ylabel('SFR ([NeII] + [NeIII])')
ax[1][1].set_xscale('log')
ax[1][1].set_yscale('log')
ax[1][1].set_xlim([0.005, 10])
ax[1][1].set_ylim([0.005, 10])

fig.suptitle('SFR Comparison')
plt.tight_layout()
plt.show()