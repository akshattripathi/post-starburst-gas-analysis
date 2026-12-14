import pandas as pd
from astropy.io import fits
from astropy.table import Table
from astropy.table import join
import matplotlib.pyplot as plt
import numpy as np
import matplotlib

def get_flux(flux, err):
    flux = float(flux)
    err = float(err)
    if flux < 0 or err < 0 or flux==0:
        return [float("nan"), float("nan")]
    elif np.abs(flux)/np.abs(err) < 3:
        return [3*err, -1]
    else:
        return [flux, err]

sdss_dir = '/home/akshat/Research/SDSS_data/'

data_line = Table.read(sdss_dir + 'galSpecLine-dr8.fits')
data_line = data_line.to_pandas()
data_info = Table.read(sdss_dir + 'galSpecInfo-dr8.fits')
data_info.remove_columns(['PHOTOID', 'PLUG_MAG', 'SPECTRO_MAG', 'KCOR_MAG', 'KCOR_MODEL_MAG'])
data_info = data_info.to_pandas()

sdss_key = pd.read_csv(sdss_dir + 'sdss_key.txt')
objs = sdss_key['SDSS_Name']
com_name = sdss_key['Name']
common_name = []

OIII, hbeta, NII, halpha, oii_3726, oii_3729, neiii, sii_6717, sii_6731, oi = [], [], [], [], [], [], [], [], [], []
for index, obj in enumerate(objs):
    common_name.append(com_name[index])
    plate_id = obj.split('-')[0]
    mjd = obj.split('-')[1]
    fiber_id = obj.split('-')[2]
    data = data_line[(data_line['PLATEID']==int(plate_id)) & (data_line['MJD'] == int(mjd)) & (data_line['FIBERID'] == int(fiber_id))]
    # Uncomment to check if all flux values are reliable
    #reliable_check = data_info[(data_line['PLATEID']==int(plate_id)) & (data_line['MJD'] == int(mjd)) & (data_line['FIBERID'] == int(fiber_id))]
    #print(reliable_check['RELIABLE'])
    OIII.append(get_flux(data['OIII_5007_FLUX'], data['OIII_5007_FLUX_ERR'])[1])
    hbeta.append(get_flux(data['H_BETA_FLUX'], data['H_BETA_FLUX_ERR'])[1])
    NII.append(get_flux(data['NII_6584_FLUX'], data['NII_6584_FLUX_ERR'])[1])
    halpha.append(get_flux(data['H_ALPHA_FLUX'], data['H_ALPHA_FLUX_ERR'])[1])
    oii_3726.append(get_flux(data['OII_3726_FLUX'], data['OII_3726_FLUX_ERR'])[1])
    oii_3729.append(get_flux(data['OII_3729_FLUX'], data['OII_3729_FLUX_ERR'])[1])
    neiii.append(get_flux(data['NEIII_3869_FLUX'], data['NEIII_3869_FLUX_ERR'])[1])
    sii_6717.append(get_flux(data['SII_6717_FLUX'], data['SII_6717_FLUX_ERR'])[1])
    sii_6731.append(get_flux(data['SII_6731_FLUX'], data['SII_6731_FLUX_ERR'])[1])
    oi.append(get_flux(data['OI_6300_FLUX'], data['OI_6300_FLUX_ERR'])[1])

print("BPT Diagram: NeIII/OII vs. OI/Halpha")
print(len(OIII))
for i in range(len(OIII)):
    print("{0:.2f}, {1:.2f}, {2:.2f}, {3:.2f}, {4:.2f}".format(neiii[i], oii_3726[i], oii_3729[i], oi[i], halpha[i]))
