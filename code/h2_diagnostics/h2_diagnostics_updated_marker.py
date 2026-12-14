from matplotlib.patches import Ellipse
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import matplotlib
import warnings
warnings.filterwarnings("ignore")


params = {'mathtext.default': 'sf', 'font.size': 20}
matplotlib.rcParams.update(params)
fig = plt.figure(figsize=(12,12))
ax1 = fig.add_subplot(211)
ax2 = fig.add_subplot(212)

ax1.errorbar(-2,0,0,0,capsize=5,markersize=5,marker='o',label='E+A',color='#e74c3c')
ax1.errorbar(-2,0,0,0,capsize=5,markersize=5,marker='o',label='SPOG',color='#2ecc71')
ax1.errorbar(-2,0,0,0,capsize=5,markersize=5,marker='o',label='PCA',color='#3498db')
ax2.errorbar(-2,0,0,0,capsize=5,markersize=5,marker='o',label='E+A',color='#e74c3c')
ax2.errorbar(-2,0,0,0,capsize=5,markersize=5,marker='o',label='SPOG',color='#2ecc71')
ax2.errorbar(-2,0,0,0,capsize=5,markersize=5,marker='o',label='PCA',color='#3498db')

df = pd.read_csv('../emission_lines_FIRE_new.csv')
# Removing the following (may not be exhaustive and only included conditions relevant
# to the FIRE data at hand):
# 1) 1-0 S(1) is NaN
# 2) 2-1 S(1) is NaN
# 3) 1-0 S(1) is an upp & 2-1 S(1) is an upp
# None match the first condition
un = ['spog116424', 'spog154633', 'spog16618'] # meets 2nd condition
df = df[-df['name'].isin(un)]
un = ['H07', 'H11', 'H12', 'H15', 'H17', 'S01', 'S04', 'S08', 'S15', 'spog105087', 'spog117488',
'spog121136', 'spog121948', 'spog122231', 'spog123195', 'spog126938', 'spog132985', 'spog133821',
'spog13479', 'spog140431', 'spog149975', 'spog150201', 'spog29822', 'spog31671',
'spog3216', 'spog32775', 'spog3338', 'spog62524', 'spog9026', 'spog9119'] # meets 3rd condition
df = df[-df['name'].isin(un)]

# TOP PLOT
df_ideal = df[(df['2-1 S(1)_err']!='upp') & (df['1-0 S(1)_err']!='upp') & (df['1-0 S(3)_err']!='upp')]
if df_ideal.empty != True:
    X = df_ideal['2-1 S(1)']/df_ideal['1-0 S(1)']
    Y = df_ideal['1-0 S(3)']/df_ideal['1-0 S(1)']
    X_num, X_num_err = df_ideal['2-1 S(1)'], df_ideal['2-1 S(1)_err']
    X_den, X_den_err = df_ideal['1-0 S(1)'], df_ideal['1-0 S(1)_err']
    Y_num, Y_num_err = df_ideal['1-0 S(3)'], df_ideal['1-0 S(3)_err']
    Y_den, Y_den_err = df_ideal['1-0 S(1)'], df_ideal['1-0 S(1)_err']
    X_err = X * np.sqrt(((np.float64(X_num_err))/(np.float64(X_num)))**2 + ((np.float64(X_den_err))/(np.float64(X_den)))**2)
    Y_err = Y * np.sqrt(((np.float64(Y_num_err))/(np.float64(Y_num)))**2 + ((np.float64(Y_den_err))/(np.float64(Y_den)))**2)
    names = [name for name in df_ideal['name']]
    for x, y, x_err, y_err, name in zip(X, Y, X_err, Y_err, names):
        if "H" in name or "S" in name:
            my_color = "#e74c3c"
            my_label = "E+A"
        elif "R" in name:
            my_color = "#3498db"
            my_label = "PCA"
        else:
            my_color = "#2ecc71"
            my_label = "SPOG"
        df_name = df_ideal[df_ideal['name'] == name]
        #if name=="R02" or name=="R05" or name=="R07" or name=="spog21781" or name=="spog115597" or name=="spog53375":
        #    print("#1")
        #    ax1.annotate(name, (x, y))
        ax1.annotate(name, (x, y))
        ax1.errorbar(x, y, y_err, x_err, marker='o', capsize=4, markersize=8, c=my_color, label=my_label)

df_case_1 = df[(df['2-1 S(1)_err']=='upp') & (df['1-0 S(1)_err']!='upp') & (df['1-0 S(3)_err']=='upp')]
if df_case_1.empty != True:
    X = df_case_1['2-1 S(1)']/df_case_1['1-0 S(1)']
    Y = df_case_1['1-0 S(3)']/df_case_1['1-0 S(1)']
    X_num, X_num_err = df_case_1['2-1 S(1)'], df_case_1['2-1 S(1)_err']
    X_den, X_den_err = df_case_1['1-0 S(1)'], df_case_1['1-0 S(1)_err']
    Y_num, Y_num_err = df_case_1['1-0 S(3)'], df_case_1['1-0 S(3)_err']
    Y_den, Y_den_err = df_case_1['1-0 S(1)'], df_case_1['1-0 S(1)_err']
    X_num_err = np.array([0 for i in X_num_err])
    Y_num_err = np.array([0 for i in Y_num_err])
    X_err = X * np.sqrt(((np.float64(X_num_err))/(np.float64(X_num)))**2 + ((np.float64(X_den_err))/(np.float64(X_den)))**2)
    Y_err = Y * np.sqrt(((np.float64(Y_num_err))/(np.float64(Y_num)))**2 + ((np.float64(Y_den_err))/(np.float64(Y_den)))**2)
    names = [name for name in df_case_1['name']]
    for x, y, x_err, y_err, name in zip(X, Y, X_err, Y_err, names):
        if "H" in name or "S" in name:
            my_color = "#e74c3c"
            my_label = "E+A"
        elif "R" in name:
            my_color = "#3498db"
            my_label = "PCA"
        else:
            my_color = "#2ecc71"
            my_label = "SPOG"
        df_name = df_ideal[df_ideal['name'] == name]
        #if name=="R02" or name=="R05" or name=="R07" or name=="spog21781" or name=="spog115597" or name=="spog53375":
        #    print("#2")
        #    ax1.annotate(name, (x, y))
        ax1.annotate(name, (x, y))
        ax1.errorbar(x,y, 0, 0, marker='$\\swarrow$', capsize=0, markersize=25, c=my_color, label=my_label)

df_case_2 = df[(df['2-1 S(1)_err']=='upp') & (df['1-0 S(1)_err']!='upp') & (df['1-0 S(3)_err']!='upp')]
if df_case_2.empty != True:
    X = df_case_2['2-1 S(1)']/df_case_2['1-0 S(1)']
    Y = df_case_2['1-0 S(3)']/df_case_2['1-0 S(1)']
    X_num, X_num_err = df_case_2['2-1 S(1)'], df_case_2['2-1 S(1)_err']
    X_den, X_den_err = df_case_2['1-0 S(1)'], df_case_2['1-0 S(1)_err']
    Y_num, Y_num_err = df_case_2['1-0 S(3)'], df_case_2['1-0 S(3)_err']
    Y_den, Y_den_err = df_case_2['1-0 S(1)'], df_case_2['1-0 S(1)_err']
    X_num_err = np.array([0 for i in X_num_err])
    X_err = X * np.sqrt(((np.float64(X_num_err))/(np.float64(X_num)))**2 + ((np.float64(X_den_err))/(np.float64(X_den)))**2)
    Y_err = Y * np.sqrt(((np.float64(Y_num_err))/(np.float64(Y_num)))**2 + ((np.float64(Y_den_err))/(np.float64(Y_den)))**2)
    names = [name for name in df_case_2['name']]
    for x, y, x_err, y_err, name in zip(X, Y, X_err, Y_err, names):
        if "H" in name or "S" in name:
            my_color = "#e74c3c"
            my_label = "E+A"
        elif "R" in name:
            my_color = "#3498db"
            my_label = "PCA"
        else:
            my_color = "#2ecc71"
            my_label = "SPOG"
        df_name = df_ideal[df_ideal['name'] == name]
        #if name=="R02" or name=="R05" or name=="R07" or name=="spog21781" or name=="spog115597" or name=="spog53375":
        #    print('#3')
        #    ax1.annotate(name, (x, y))
        ax1.annotate(name, (x, y))
        ax1.errorbar(x,y, y_err, 0, marker='$\\leftarrow$', capsize=5, markersize=25, c=my_color, label=my_label)

df_case_3 = df[(df['2-1 S(1)_err']!='upp') & (df['1-0 S(1)_err']!='upp') & (df['1-0 S(3)_err']=='upp')]
if df_case_3.empty != True:
    X = df_case_3['2-1 S(1)']/df_case_3['1-0 S(1)']
    Y = df_case_3['1-0 S(3)']/df_case_3['1-0 S(1)']
    X_num, X_num_err = df_case_3['2-1 S(1)'], df_case_3['2-1 S(1)_err']
    X_den, X_den_err = df_case_3['1-0 S(1)'], df_case_3['1-0 S(1)_err']
    Y_num, Y_num_err = df_case_3['1-0 S(3)'], df_case_3['1-0 S(3)_err']
    Y_den, Y_den_err = df_case_3['1-0 S(1)'], df_case_3['1-0 S(1)_err']
    Y_num_err = np.array([0 for i in Y_num_err])
    X_err = X * np.sqrt(((np.float64(X_num_err))/(np.float64(X_num)))**2 + ((np.float64(X_den_err))/(np.float64(X_den)))**2)
    Y_err = Y * np.sqrt(((np.float64(Y_num_err))/(np.float64(Y_num)))**2 + ((np.float64(Y_den_err))/(np.float64(Y_den)))**2)
    names = [name for name in df_case_3['name']]
    for x, y, x_err, y_err, name in zip(X, Y, X_err, Y_err, names):
        if "H" in name or "S" in name:
            my_color = "#e74c3c"
            my_label = "E+A"
        elif "R" in name:
            my_color = "#3498db"
            my_label = "PCA"
        else:
            my_color = "#2ecc71"
            my_label = "SPOG"
        df_name = df_ideal[df_ideal['name'] == name]
        #if name=="R02" or name=="R05" or name=="R07" or name=="spog21781" or name=="spog115597" or name=="spog53375":
        #    print("#4")
        #    ax1.annotate(name, (x, y))
        ax1.annotate(name, (x, y))
        ax1.errorbar(x,y, 0, x_err, marker='$\\downarrow$', capsize=5, markersize=25, c=my_color, label=my_label)

df_case_4 = df[(df['2-1 S(1)_err']!='upp') & (df['1-0 S(1)_err']=='upp') & (df['1-0 S(3)_err']!='upp')]
if df_case_4.empty != True:
    X = df_case_4['2-1 S(1)']/df_case_4['1-0 S(1)']
    Y = df_case_4['1-0 S(3)']/df_case_4['1-0 S(1)']
    X_num, X_num_err = df_case_4['2-1 S(1)'], df_case_4['2-1 S(1)_err']
    X_den, X_den_err = df_case_4['1-0 S(1)'], df_case_4['1-0 S(1)_err']
    Y_num, Y_num_err = df_case_4['1-0 S(3)'], df_case_4['1-0 S(3)_err']
    Y_den, Y_den_err = df_case_4['1-0 S(1)'], df_case_4['1-0 S(1)_err']
    X_den_err = np.array([0 for i in X_den_err])
    Y_den_err = np.array([0 for i in Y_den_err])
    X_err = X * np.sqrt(((np.float64(X_num_err))/(np.float64(X_num)))**2 + ((np.float64(X_den_err))/(np.float64(X_den)))**2)
    Y_err = Y * np.sqrt(((np.float64(Y_num_err))/(np.float64(Y_num)))**2 + ((np.float64(Y_den_err))/(np.float64(Y_den)))**2)
    names = [name for name in df_case_4['name']]
    for x, y, x_err, y_err, name in zip(X, Y, X_err, Y_err, names):
        if "H" in name or "S" in name:
            my_color = "#e74c3c"
            my_label = "E+A"
        elif "R" in name:
            my_color = "#3498db"
            my_label = "PCA"
        else:
            my_color = "#2ecc71"
            my_label = "SPOG"
        df_name = df_ideal[df_ideal['name'] == name]
        #if name=="R02" or name=="R05" or name=="R07" or name=="spog21781" or name=="spog115597" or name=="spog53375":
        #    print("#5")
        #    ax1.annotate(name, (x, y))
        ax1.annotate(name, (x, y))
        ax1.errorbar(x,y, 0, 0, marker='$\\nearrow$', capsize=0, markersize=25, c=my_color, label=my_label)

df_case_5 = df[(df['2-1 S(1)_err']!='upp') & (df['1-0 S(1)_err']=='upp') & (df['1-0 S(3)_err']=='upp')]
if df_case_5.empty != True:
    X = df_case_5['2-1 S(1)']/df_case_5['1-0 S(1)']
    Y = df_case_5['1-0 S(3)']/df_case_5['1-0 S(1)']
    X_num, X_num_err = df_case_5['2-1 S(1)'], df_case_5['2-1 S(1)_err']
    X_den, X_den_err = df_case_5['1-0 S(1)'], df_case_5['1-0 S(1)_err']
    Y_num, Y_num_err = df_case_5['1-0 S(3)'], df_case_5['1-0 S(3)_err']
    Y_den, Y_den_err = df_case_5['1-0 S(1)'], df_case_5['1-0 S(1)_err']
    Y_num_err = np.array([0 for i in Y_num_err])
    X_den_err = np.array([0 for i in X_den_err])
    Y_den_err = np.array([0 for i in Y_den_err])
    X_err = X * np.sqrt(((np.float64(X_num_err))/(np.float64(X_num)))**2 + ((np.float64(X_den_err))/(np.float64(X_den)))**2)
    Y_err = Y * np.sqrt(((np.float64(Y_num_err))/(np.float64(Y_num)))**2 + ((np.float64(Y_den_err))/(np.float64(Y_den)))**2)
    names = [name for name in df_case_5['name']]
    for x, y, x_err, y_err, name in zip(X, Y, X_err, Y_err, names):
        if "H" in name or "S" in name:
            my_color = "#e74c3c"
            my_label = "E+A"
        elif "R" in name:
            my_color = "#3498db"
            my_label = "PCA"
        else:
            my_color = "#2ecc71"
            my_label = "SPOG"
        df_name = df_ideal[df_ideal['name'] == name]
        #if name=="R02" or name=="R05" or name=="R07" or name=="spog21781" or name=="spog115597" or name=="spog53375":
        #    print("#6")
        #    ax1.annotate(name, (x, y))
        ax1.annotate(name, (x, y))
        # ignoring the change here as df_case5.empty==True
        ax1.errorbar(x,y, y_err, x_err, c=my_color, label=my_label, capsize=5.0, xlolims=True, lolims=True, uplims=True)

df = pd.read_csv('../emission_lines_FIRE_new.csv')
# Removing the following:
# 1) 2-1 S(1) is NaN OR 1-0 S(1) is NaN
# 2) (1-0 S(2) is NaN OR 1-0 S(0) is NaN) AND (both 2-1 S(1) & 1-0 S(1) are upp)
# 3) 2-1 S(1) & 1-0 S(1) are upp
un = list(df[(np.isnan(df['2-1 S(1)'])) | (np.isnan(df['1-0 S(1)']))]['name']) # meets 1st condition
df = df[-df['name'].isin(un)]
un = list(df[((np.isnan(df['1-0 S(2)'])) | np.isnan((df['1-0 S(0)']))) & ((df['2-1 S(1)_err']=='upp') & (df['1-0 S(1)_err']=='upp'))]['name']) # meets 2nd condition
df = df[-df['name'].isin(un)]
un = list(df[(df['2-1 S(1)_err']=='upp') & (df['1-0 S(1)_err']=='upp')]['name']) # meets 3rd condition
df = df[-df['name'].isin(un)]

# BOTTOM PLOT
df_ideal = df[(df['2-1 S(1)_err']!='upp') & (df['1-0 S(1)_err']!='upp') & (df['1-0 S(2)_err']!='upp') & (df['1-0 S(0)_err']!='upp')]
if df_ideal.empty != True:
    X = df_ideal['2-1 S(1)']/df_ideal['1-0 S(1)']
    Y = df_ideal['1-0 S(2)']/df_ideal['1-0 S(0)']
    X_num, X_num_err = df_ideal['2-1 S(1)'], df_ideal['2-1 S(1)_err']
    X_den, X_den_err = df_ideal['1-0 S(1)'], df_ideal['1-0 S(1)_err']
    Y_num, Y_num_err = df_ideal['1-0 S(2)'], df_ideal['1-0 S(2)_err']
    Y_den, Y_den_err = df_ideal['1-0 S(0)'], df_ideal['1-0 S(0)_err']
    X_err = X * np.sqrt(((float(X_num_err))/(float(X_num)))**2 + ((float(X_den_err))/(float(X_den)))**2)
    Y_err = Y * np.sqrt(((float(Y_num_err))/(float(Y_num)))**2 + ((float(Y_den_err))/(float(Y_den)))**2)
    names = [name for name in df_ideal['name']]
    for x, y, x_err, y_err, name in zip(X, Y, X_err, Y_err, names):
        if "H" in name or "S" in name:
            my_color = "#e74c3c"
            my_label = "E+A"
        elif "R" in name:
            my_color = "#3498db"
            my_label = "PCA"
        else:
            my_color = "#2ecc71"
            my_label = "SPOG"
        df_name = df_ideal[df_ideal['name'] == name]
        #if name=="R02" or name=="R05" or name=="R07" or name=="spog21781" or name=="spog115597" or name=="spog53375":
        #    print("#7")
        #    ax2.annotate(name, (x, y))
        ax2.annotate(name, (x, y))
        ax2.errorbar(x,y, y_err, x_err, marker='o', capsize=4, markersize=8, c=my_color, label=my_label)

df_case_1 = df[(df['2-1 S(1)_err']=='upp') & (df['1-0 S(1)_err']!='upp') & (df['1-0 S(2)_err']!='upp') & (df['1-0 S(0)_err']=='upp')]
if df_case_1.empty != True:
    X = df_case_1['2-1 S(1)']/df_case_1['1-0 S(1)']
    Y = df_case_1['1-0 S(2)']/df_case_1['1-0 S(0)']
    X_num, X_num_err = df_case_1['2-1 S(1)'], df_case_1['2-1 S(1)_err']
    X_den, X_den_err = df_case_1['1-0 S(1)'], df_case_1['1-0 S(1)_err']
    Y_num, Y_num_err = df_case_1['1-0 S(2)'], df_case_1['1-0 S(2)_err']
    Y_den, Y_den_err = df_case_1['1-0 S(0)'], df_case_1['1-0 S(0)_err']
    X_num_err = np.array([0 for i in X_num_err])
    Y_den_err = np.array([0 for i in Y_den_err])
    X_err = X * np.sqrt(((np.float64(X_num_err))/(np.float64(X_num)))**2 + ((np.float64(X_den_err))/(np.float64(X_den)))**2)
    Y_err = Y * np.sqrt(((np.float64(Y_num_err))/(np.float64(Y_num)))**2 + ((np.float64(Y_den_err))/(np.float64(Y_den)))**2)
    names = [name for name in df_case_1['name']]
    for x, y, x_err, y_err, name in zip(X, Y, X_err, Y_err, names):
        if "H" in name or "S" in name:
            my_color = "#e74c3c"
            my_label = "E+A"
        elif "R" in name:
            my_color = "#3498db"
            my_label = "PCA"
        else:
            my_color = "#2ecc71"
            my_label = "SPOG"
        df_name = df_ideal[df_ideal['name'] == name]
        #if name=="R02" or name=="R05" or name=="R07" or name=="spog21781" or name=="spog115597" or name=="spog53375":
        #    print("#8")
        #    ax2.annotate(name, (x, y))
        ax2.annotate(name, (x, y))
        ax2.errorbar(x,y, 0, 0, marker='$\\nwarrow$', capsize=0, markersize=25,  c=my_color, label=my_label)

df_case_2 = df[(df['2-1 S(1)_err']!='upp') & (df['1-0 S(1)_err']=='upp') & (df['1-0 S(2)_err']!='upp') & (df['1-0 S(0)_err']=='upp')]
if df_case_2.empty != True:
    X = df_case_2['2-1 S(1)']/df_case_2['1-0 S(1)']
    Y = df_case_2['1-0 S(2)']/df_case_2['1-0 S(0)']
    X_num, X_num_err = df_case_2['2-1 S(1)'], df_case_2['2-1 S(1)_err']
    X_den, X_den_err = df_case_2['1-0 S(1)'], df_case_2['1-0 S(1)_err']
    Y_num, Y_num_err = df_case_2['1-0 S(2)'], df_case_2['1-0 S(2)_err']
    Y_den, Y_den_err = df_case_2['1-0 S(0)'], df_case_2['1-0 S(0)_err']
    X_den_err = np.array([0 for i in X_den_err])
    Y_den_err = np.array([0 for i in Y_den_err])
    X_err = X * np.sqrt(((np.float64(X_num_err))/(np.float64(X_num)))**2 + ((np.float64(X_den_err))/(np.float64(X_den)))**2)
    Y_err = Y * np.sqrt(((np.float64(Y_num_err))/(np.float64(Y_num)))**2 + ((np.float64(Y_den_err))/(np.float64(Y_den)))**2)
    names = [name for name in df_case_2['name']]
    for x, y, x_err, y_err, name in zip(X, Y, X_err, Y_err, names):
        if "H" in name or "S" in name:
            my_color = "#e74c3c"
            my_label = "E+A"
        elif "R" in name:
            my_color = "#3498db"
            my_label = "PCA"
        else:
            my_color = "#2ecc71"
            my_label = "SPOG"
        df_name = df_ideal[df_ideal['name'] == name]
        #if name=="R02" or name=="R05" or name=="R07" or name=="spog21781" or name=="spog115597" or name=="spog53375":
        #    print("#9")
        #    ax2.annotate(name, (x, y))
        ax2.annotate(name, (x, y))
        ax2.errorbar(x,y, 0, 0, marker='$\\nearrow$', capsize=0, markersize=25, c=my_color, label=my_label)

df_case_3 = df[(df['2-1 S(1)_err']=='upp') & (df['1-0 S(1)_err']!='upp') & (df['1-0 S(2)_err']=='upp') & (df['1-0 S(0)_err']!='upp')] ########## EMPTY
if df_case_3.empty != True:
    X = df_case_3['2-1 S(1)']/df_case_3['1-0 S(1)']
    Y = df_case_3['1-0 S(2)']/df_case_3['1-0 S(0)']
    X_num, X_num_err = df_case_3['2-1 S(1)'], df_case_3['2-1 S(1)_err']
    X_den, X_den_err = df_case_3['1-0 S(1)'], df_case_3['1-0 S(1)_err']
    Y_num, Y_num_err = df_case_3['1-0 S(2)'], df_case_3['1-0 S(2)_err']
    Y_den, Y_den_err = df_case_3['1-0 S(0)'], df_case_3['1-0 S(0)_err']
    X_num_err = np.array([0 for i in X_num_err])
    Y_num_err = np.array([0 for i in Y_num_err])
    X_err = X * np.sqrt(((np.float64(X_num_err))/(np.float64(X_num)))**2 + ((np.float64(X_den_err))/(np.float64(X_den)))**2)
    Y_err = Y * np.sqrt(((np.float64(Y_num_err))/(np.float64(Y_num)))**2 + ((np.float64(Y_den_err))/(np.float64(Y_den)))**2)
    names = [name for name in df_case_3['name']]
    for x, y, x_err, y_err, name in zip(X, Y, X_err, Y_err, names):
        if "H" in name or "S" in name:
            my_color = "#e74c3c"
            my_label = "E+A"
        elif "R" in name:
            my_color = "#3498db"
            my_label = "PCA"
        else:
            my_color = "#2ecc71"
            my_label = "SPOG"
        df_name = df_ideal[df_ideal['name'] == name]
        #if name=="R02" or name=="R05" or name=="R07" or name=="spog21781" or name=="spog115597" or name=="spog53375":
        #    print("#10")
        #    ax2.annotate(name, (x, y))
        ax2.annotate(name, (x, y))
        ax2.errorbar(x,y, 0, 0, marker='$\\swarrow$', capsize=0, markersize=25, c=my_color, label=my_label)

df_case_4 = df[(df['2-1 S(1)_err']!='upp') & (df['1-0 S(1)_err']=='upp') & (df['1-0 S(2)_err']=='upp') & (df['1-0 S(0)_err']!='upp')]
if df_case_4.empty != True:
    X = df_case_4['2-1 S(1)']/df_case_4['1-0 S(1)']
    Y = df_case_4['1-0 S(2)']/df_case_4['1-0 S(0)']
    X_num, X_num_err = df_case_4['2-1 S(1)'], df_case_4['2-1 S(1)_err']
    X_den, X_den_err = df_case_4['1-0 S(1)'], df_case_4['1-0 S(1)_err']
    Y_num, Y_num_err = df_case_4['1-0 S(2)'], df_case_4['1-0 S(2)_err']
    Y_den, Y_den_err = df_case_4['1-0 S(0)'], df_case_4['1-0 S(0)_err']
    X_den_err = np.array([0 for i in X_den_err])
    Y_num_err = np.array([0 for i in Y_num_err])
    X_err = X * np.sqrt(((np.float64(X_num_err))/(np.float64(X_num)))**2 + ((np.float64(X_den_err))/(np.float64(X_den)))**2)
    Y_err = Y * np.sqrt(((np.float64(Y_num_err))/(np.float64(Y_num)))**2 + ((np.float64(Y_den_err))/(np.float64(Y_den)))**2)
    names = [name for name in df_case_4['name']]
    for x, y, x_err, y_err, name in zip(X, Y, X_err, Y_err, names):
        if "H" in name or "S" in name:
            my_color = "#e74c3c"
            my_label = "E+A"
        elif "R" in name:
            my_color = "#3498db"
            my_label = "PCA"
        else:
            my_color = "#2ecc71"
            my_label = "SPOG"
        df_name = df_ideal[df_ideal['name'] == name]
        #if name=="R02" or name=="R05" or name=="R07" or name=="spog21781" or name=="spog115597" or name=="spog53375":
        #    print("#11")
        #    ax2.annotate(name, (x, y))
        ax2.annotate(name, (x, y))
        ax2.errorbar(x,y, 0, 0, marker='$\\searrow$', capsize=0, markersize=25, c=my_color, label=my_label)

df_case_5 = df[(df['2-1 S(1)_err']=='upp') & (df['1-0 S(1)_err']!='upp') & (df['1-0 S(2)_err']!='upp') & (df['1-0 S(0)_err']!='upp')]
if df_case_5.empty != True:
    X = df_case_5['2-1 S(1)']/df_case_5['1-0 S(1)']
    Y = df_case_5['1-0 S(2)']/df_case_5['1-0 S(0)']
    X_num, X_num_err = df_case_5['2-1 S(1)'], df_case_5['2-1 S(1)_err']
    X_den, X_den_err = df_case_5['1-0 S(1)'], df_case_5['1-0 S(1)_err']
    Y_num, Y_num_err = df_case_5['1-0 S(2)'], df_case_5['1-0 S(2)_err']
    Y_den, Y_den_err = df_case_5['1-0 S(0)'], df_case_5['1-0 S(0)_err']
    X_num_err = np.array([0 for i in X_num_err])
    X_err = X * np.sqrt(((np.float64(X_num_err))/(np.float64(X_num)))**2 + ((np.float64(X_den_err))/(np.float64(X_den)))**2)
    Y_err = Y * np.sqrt(((np.float64(Y_num_err))/(np.float64(Y_num)))**2 + ((np.float64(Y_den_err))/(np.float64(Y_den)))**2)
    names = [name for name in df_case_5['name']]
    for x, y, x_err, y_err, name in zip(X, Y, X_err, Y_err, names):
        if "H" in name or "S" in name:
            my_color = "#e74c3c"
            my_label = "E+A"
        elif "R" in name:
            my_color = "#3498db"
            my_label = "PCA"
        else:
            my_color = "#2ecc71"
            my_label = "SPOG"
        df_name = df_ideal[df_ideal['name'] == name]
        #if name=='spog31389' or name=='spog53375' or name=='spog21781':
        #    print("#12")
        #    print(name)
        #    print(x, y)
        #    my_gal = df_case_5[df_case_5['name'] == name]
        #    print(my_gal['2-1 S(1)_err'])
        #    print(my_gal['1-0 S(1)_err'])
        #    print(my_gal['1-0 S(2)_err'])
        #    print(my_gal['1-0 S(0)_err'])
            #ax2.annotate(name, (x, y))
        #if name=="R02" or name=="R05" or name=="R07" or name=="spog21781" or name=="spog115597" or name=="spog53375":
        #    print("#12")
        #    ax2.annotate(name, (x, y))
        ax2.annotate(name, (x, y))
        ax2.errorbar(x,y, y_err, 0, marker='$\\leftarrow$', capsize=5, markersize=25, c=my_color, label=my_label)

df_case_6 = df[(df['2-1 S(1)_err']!='upp') & (df['1-0 S(1)_err']=='upp') & (df['1-0 S(2)_err']!='upp') & (df['1-0 S(0)_err']!='upp')]
if df_case_6.empty != True:
    X = df_case_6['2-1 S(1)']/df_case_6['1-0 S(1)']
    Y = df_case_6['1-0 S(2)']/df_case_6['1-0 S(0)']
    X_num, X_num_err = df_case_6['2-1 S(1)'], df_case_6['2-1 S(1)_err']
    X_den, X_den_err = df_case_6['1-0 S(1)'], df_case_6['1-0 S(1)_err']
    Y_num, Y_num_err = df_case_6['1-0 S(2)'], df_case_6['1-0 S(2)_err']
    y_den, Y_den_err = df_case_6['1-0 S(0)'], df_case_6['1-0 S(0)_err']
    X_den_err = np.array([0 for i in X_den_err])
    X_err = X * np.sqrt(((np.float64(X_num_err))/(np.float64(X_num)))**2 + ((np.float64(X_den_err))/(np.float64(X_den)))**2)
    Y_err = Y * np.sqrt(((np.float64(Y_num_err))/(np.float64(Y_num)))**2 + ((np.float64(Y_den_err))/(np.float64(Y_den)))**2)
    names = [name for name in df_case_6['name']]
    for x, y, x_err, y_err, name in zip(X, Y, X_err, Y_err, names):
        if "H" in name or "S" in name:
            my_color = "#e74c3c"
            my_label = "E+A"
        elif "R" in name:
            my_color = "#3498db"
            my_label = "PCA"
        else:
            my_color = "#2ecc71"
            my_label = "SPOG"
        df_name = df_ideal[df_ideal['name'] == name]
        #if name=="R02" or name=="R05" or name=="R07" or name=="spog21781" or name=="spog115597" or name=="spog53375":
        #    print("#13")
        #    ax2.annotate(name, (x, y))
        ax2.annotate(name, (x, y))
        ax2.errorbar(x,y, y_err, 0, marker='$\\rightarrow$', capsize=5, markersize=25, c=my_color, label=my_label)

df_case_7 = df[(df['2-1 S(1)_err']!='upp') & (df['1-0 S(1)_err']!='upp') & (df['1-0 S(2)_err']!='upp') & (df['1-0 S(0)_err']=='upp')]
if df_case_7.empty != True:
    X = df_case_7['2-1 S(1)']/df_case_7['1-0 S(1)']
    Y = df_case_7['1-0 S(2)']/df_case_7['1-0 S(0)']
    X_num, X_num_err = df_case_7['2-1 S(1)'], df_case_7['2-1 S(1)_err']
    X_den, X_den_err = df_case_7['1-0 S(1)'], df_case_7['1-0 S(1)_err']
    Y_num, Y_num_err = df_case_7['1-0 S(2)'], df_case_7['1-0 S(2)_err']
    Y_den, Y_den_err = df_case_7['1-0 S(0)'], df_case_7['1-0 S(0)_err']
    Y_den_err = np.array([0 for i in Y_den_err])
    X_err = X * np.sqrt(((np.float64(X_num_err))/(np.float64(X_num)))**2 + ((np.float64(X_den_err))/(np.float64(X_den)))**2)
    Y_err = Y * np.sqrt(((np.float64(Y_num_err))/(np.float64(Y_num)))**2 + ((np.float64(Y_den_err))/(np.float64(Y_den)))**2)
    names = [name for name in df_case_7['name']]
    for x, y, x_err, y_err, name in zip(X, Y, X_err, Y_err, names):
        if "H" in name or "S" in name:
            my_color = "#e74c3c"
            my_label = "E+A"
        elif "R" in name:
            my_color = "#3498db"
            my_label = "PCA"
        else:
            my_color = "#2ecc71"
            my_label = "SPOG"
        df_name = df_ideal[df_ideal['name'] == name]
        #if name=="R02" or name=="R05" or name=="R07" or name=="spog21781" or name=="spog115597" or name=="spog53375":
        #    print("#14")
        #    ax2.annotate(name, (x, y))
        ax2.annotate(name, (x, y))
        ax2.errorbar(x,y, 0, x_err, marker='$\\uparrow$', capsize=5, markersize=25, c=my_color, label=my_label)

df_case_8 = df[(df['2-1 S(1)_err']!='upp') & (df['1-0 S(1)_err']!='upp') & (df['1-0 S(2)_err']=='upp') & (df['1-0 S(0)_err']!='upp')]
if df_case_8.empty != True:
    X = df_case_8['2-1 S(1)']/df_case_8['1-0 S(1)']
    Y = df_case_8['1-0 S(2)']/df_case_8['1-0 S(0)']
    X_num, X_num_err = df_case_8['2-1 S(1)'], df_case_8['2-1 S(1)_err']
    X_den, X_den_err = df_case_8['1-0 S(1)'], df_case_8['1-0 S(1)_err']
    Y_num, Y_num_err = df_case_8['1-0 S(2)'], df_case_8['1-0 S(2)_err']
    Y_den, Y_den_err = df_case_8['1-0 S(0)'], df_case_8['1-0 S(0)_err']
    Y_num_err = np.array([0 for i in Y_num_err])
    X_err = X * np.sqrt(((np.float64(X_num_err))/(np.float64(X_num)))**2 + ((np.float64(X_den_err))/(np.float64(X_den)))**2)
    Y_err = Y * np.sqrt(((np.float64(Y_num_err))/(np.float64(Y_num)))**2 + ((np.float64(Y_den_err))/(np.float64(Y_den)))**2)
    names = [name for name in df_case_8['name']]
    for x, y, x_err, y_err, name in zip(X, Y, X_err, Y_err, names):
        if "H" in name or "S" in name:
            my_color = "#e74c3c"
            my_label = "E+A"
        elif "R" in name:
            my_color = "#3498db"
            my_label = "PCA"
        else:
            my_color = "#2ecc71"
            my_label = "SPOG"
        df_name = df_ideal[df_ideal['name'] == name]
        #if name=="R02" or name=="R05" or name=="R07" or name=="spog21781" or name=="spog115597" or name=="spog53375":
        #    print("#15")
        #    ax2.annotate(name, (x, y))
        ax2.annotate(name, (x, y))
        ax2.errorbar(x,y, 0, 0, marker='$\\searrow$', capsize=0, markersize=25, c=my_color, label=my_label)

df_case_9 = df[(df['2-1 S(1)_err']!='upp') & (df['1-0 S(1)_err']!='upp') & (df['1-0 S(2)_err']=='upp') & (df['1-0 S(0)_err']=='upp')]
if df_case_9.empty != True:
    X = df_case_9['2-1 S(1)']/df_case_9['1-0 S(1)']
    Y = df_case_9['1-0 S(2)']/df_case_9['1-0 S(0)']
    X_num, X_num_err = df_case_9['2-1 S(1)'], df_case_9['2-1 S(1)_err']
    X_den, X_den_err = df_case_9['1-0 S(1)'], df_case_9['1-0 S(1)_err']
    Y_num, Y_num_err = df_case_9['1-0 S(2)'], df_case_9['1-0 S(2)_err']
    Y_den, Y_den_err = df_case_9['1-0 S(0)'], df_case_9['1-0 S(0)_err']
    Y_num_err = np.array([0 for i in Y_num_err])
    Y_den_err = np.array([0 for i in Y_den_err])
    X_err = X * np.sqrt(((np.float64(X_num_err))/(np.float64(X_num)))**2 + ((np.float64(X_den_err))/(np.float64(X_den)))**2)
    Y_err = Y * np.sqrt(((np.float64(Y_num_err))/(np.float64(Y_num)))**2 + ((np.float64(Y_den_err))/(np.float64(Y_den)))**2)
    names = [name for name in df_case_9['name']]
    for x, y, x_err, y_err, name in zip(X, Y, X_err, Y_err, names):
        if "H" in name or "S" in name:
            my_color = "#e74c3c"
            my_label = "E+A"
        elif "R" in name:
            my_color = "#3498db"
            my_label = "PCA"
        else:
            my_color = "#2ecc71"
            my_label = "SPOG"
        df_name = df_ideal[df_ideal['name'] == name]
        #if name=="R02" or name=="R05" or name=="R07" or name=="spog21781" or name=="spog115597" or name=="spog53375":
        #    print("#16")
        #    ax2.annotate(name, (x, y))
        ax2.annotate(name, (x, y))
        # ignoring the change here since df_case_9.empty == True
        ax2.errorbar(x,y, y_err, x_err, c=my_color, label=my_label, capsize=5.0, lolims=True, uplims=True, fmt='o')

df_case_10 = df[(df['2-1 S(1)_err']=='upp') & (df['1-0 S(1)_err']!='upp') & (df['1-0 S(2)_err']=='upp') & (df['1-0 S(0)_err']=='upp')]
if df_case_10.empty != True:
    X = df_case_10['2-1 S(1)']/df_case_10['1-0 S(1)']
    Y = df_case_10['1-0 S(2)']/df_case_10['1-0 S(0)']
    X_num, X_num_err = df_case_10['2-1 S(1)'], df_case_10['2-1 S(1)_err']
    X_den, X_den_err = df_case_10['1-0 S(1)'], df_case_10['1-0 S(1)_err']
    Y_num, Y_num_err = df_case_10['1-0 S(2)'], df_case_10['1-0 S(2)_err']
    Y_den, Y_den_err = df_case_10['1-0 S(0)'], df_case_10['1-0 S(0)_err']
    Y_num_err = np.array([0 for i in Y_num_err])
    Y_den_err = np.array([0 for i in Y_den_err])
    X_num_err = np.array([0 for i in X_num_err])
    X_err = X * np.sqrt(((np.float64(X_num_err))/(np.float64(X_num)))**2 + ((np.float64(X_den_err))/(np.float64(X_den)))**2)
    Y_err = Y * np.sqrt(((np.float64(Y_num_err))/(np.float64(Y_num)))**2 + ((np.float64(Y_den_err))/(np.float64(Y_den)))**2)
    names = [name for name in df_case_10['name']]
    for x, y, x_err, y_err, name in zip(X, Y, X_err, Y_err, names):
        if "H" in name or "S" in name:
            my_color = "#e74c3c"
            my_label = "E+A"
        elif "R" in name:
            my_color = "#3498db"
            my_label = "PCA"
        else:
            my_color = "#2ecc71"
            my_label = "SPOG"
        df_name = df_ideal[df_ideal['name'] == name]
        #if name=="R02" or name=="R05" or name=="R07" or name=="spog21781" or name=="spog115597" or name=="spog53375":
        #    print("#17")
        #    ax2.annotate(name, (x, y))
        ax2.annotate(name, (x, y))
        ax2.errorbar(x,2, 3, 0, c=my_color, label=my_label, marker='$\\longleftarrow$', capsize=5, markersize=35)

df_case_11 = df[(df['2-1 S(1)_err']!='upp') & (df['1-0 S(1)_err']=='upp') & (df['1-0 S(2)_err']=='upp') & (df['1-0 S(0)_err']=='upp')]
if df_case_11.empty != True:
    X = df_case_11['2-1 S(1)']/df_case_11['1-0 S(1)']
    Y = df_case_11['1-0 S(2)']/df_case_11['1-0 S(0)']
    X_num, X_num_err = df_case_11['2-1 S(1)'], df_case_11['2-1 S(1)_err']
    X_den, X_den_err = df_case_11['1-0 S(1)'], df_case_11['1-0 S(1)_err']
    Y_num, Y_num_err = df_case_11['1-0 S(2)'], df_case_11['1-0 S(2)_err']
    Y_den, Y_den_err = df_case_11['1-0 S(0)'], df_case_11['1-0 S(0)_err']
    Y_num_err = np.array([0 for i in Y_num_err])
    Y_den_err = np.array([0 for i in Y_den_err])
    X_den_err = np.array([0 for i in X_den_err])
    X_err = X * np.sqrt(((np.float64(X_num_err))/(np.float64(X_num)))**2 + ((np.float64(X_den_err))/(np.float64(X_den)))**2)
    Y_err = Y * np.sqrt(((np.float64(Y_num_err))/(np.float64(Y_num)))**2 + ((np.float64(Y_den_err))/(np.float64(Y_den)))**2)
    names = [name for name in df_case_11['name']]
    for x, y, x_err, y_err, name in zip(X, Y, X_err, Y_err, names):
        if "H" in name or "S" in name:
            my_color = "#e74c3c"
            my_label = "E+A"
        elif "R" in name:
            my_color = "#3498db"
            my_label = "PCA"
        else:
            my_color = "#2ecc71"
            my_label = "SPOG"
        df_name = df_ideal[df_ideal['name'] == name]
        #if name=="R02" or name=="R05" or name=="R07" or name=="spog21781" or name=="spog115597" or name=="spog53375":
        #    print("#18")
        #    ax2.annotate(name, (x, y))
        ax2.annotate(name, (x, y))
        # ignoring the change here since this is never plotted
        ax2.errorbar(x,y, y_err, x_err, c=my_color, label=my_label, capsize=5.0, xlolims=True, lolims=True, uplims=True, fmt='o')

ax1.set_title("H2 Ratio Diagnostic Plot")
ax1.set_xlabel('2-1S(1)/1-0S(1)')
ax2.set_xlabel('2-1S(1)/1-0S(1)')
ax1.set_ylabel('1-0S(3)/1-0S(1)')
ax2.set_ylabel('1-0S(2)/1-0S(0)')
ax1.axvline(x=0.2, linestyle='dotted')
ax1.axvline(x=0.5, linestyle='dotted')
ax2.axvline(x=0.5, linestyle='dotted')
ax2.axvline(x=0.2, linestyle='dotted')
params = {'mathtext.default': 'sf', 'lines.markersize': 18, 'markers.fillstyle': 'none'}
matplotlib.rcParams.update(params)

ax1.scatter([0.084], [0.87], c="#000000", marker="^") #, label="Shock (Brand et al. 1989)"
ax1.scatter([0.025, 0.0062, 0.0062, 0.023, 0.0091, 0.0087], [0.22, 0.24, 0.26, 0.59, 0.38, 0.42], c="#e9a3c9", marker="o") # , label="UV (Sternberg & Dalgarno 1989)"
ax1.scatter([0.097, 0.082, 0.075], [1.099, 1.139, 1.104], c="#af8dc3", marker="X") #, label="X-ray (Draine & Woods 1990)"
ax1.scatter([0.01], [1.2], c="#af8dc3", marker="x") # , label="X-ray (Lepp & McCray 1983)"
ax2.scatter([0.084], [1.5], c="#000000", marker="^") # , label="Shock (Brand et al. 1989)"
ax2.scatter([0.025, 0.0062, 0.0062, 0.023, 0.0091, 0.0087], [0.5, 0.55, 0.58, 1.0, 0.71, 0.81], c="#e9a3c9", marker="o") # , label="UV (Sternberg & Dalgarno 1989)"
ax2.scatter([0.097, 0.082, 0.075], [1.84, 1.94, 1.94], c="#af8dc3", marker="X") # , label="X-ray (Draine & Woods 1990)"
ax2.scatter([0.01], [2.3], c="#af8dc3", marker="x") # , label="X-ray (Lepp & McCray 1983)"

ax1.add_patch(Ellipse((0.065, 1.15), 0.10, 0.20, 30, facecolor='none', edgecolor='#af8dc3', linewidth=2, label='X-ray'))
ax1.add_patch(Ellipse((0.0812, 0.871), 0.11, 0.12, 0, facecolor='none', edgecolor='#000000', linewidth=2, label='Shocks'))
ax1.add_patch(Ellipse((0.018, 0.39), 0.04, 0.58, 0, facecolor='none', edgecolor='#e9a3c9', linewidth=2, label='UV'))

ax2.add_patch(Ellipse((0.0517, 2.087), 0.2, 0.4, 30, facecolor='none', edgecolor='#af8dc3', linewidth=2))
ax2.add_patch(Ellipse((0.0818, 1.477), 0.11, 0.28, 0, facecolor='none', edgecolor='#000000', linewidth=2))
ax2.add_patch(Ellipse((0.020, 0.682), 0.04, 1.0, 0, facecolor='none', edgecolor='#e9a3c9', linewidth=2))
ax2.axvline(x=0)
plt.tight_layout()

############ Comparison Sample ###############
dat_1 = pd.read_csv('comparison_sample_DW90.csv', skiprows=[0])
NGC6240 = dat_1[dat_1['gal'] == 'NGC6240']
ax1.scatter(float(NGC6240['S_1_2_1']/NGC6240['S_1_1_0']), float(NGC6240['S_3_1_0']/NGC6240['S_1_1_0']), marker='s', color='black', s=100, label='Draine & Woods 90')
ax2.scatter(float(NGC6240['S_1_2_1']/NGC6240['S_1_1_0']), float(NGC6240['S_2_1_0']/NGC6240['S_0_1_0']), marker='s', color='black', s=100)

dat_2 = pd.read_csv('comparison_sample_Vais.csv', skiprows=[0])
ax1.scatter(list(dat_2['S_1_2_1_1_1_0']), list(dat_2['S_3_1_0_1_1_0']), marker='H', color='black', s=100, label='Vaisanen +17')
ax2.scatter(list(dat_2['S_1_2_1_1_1_0']), list(dat_2['S_2_1_0_0_1_0']), marker='H', color='black', s=100)

dat_3 = pd.read_csv('comparison_sample_Vivian.csv', skiprows=[0, 3, 5, 6], usecols=[0, 2, 3, 4, 5])
## SKipping row 3 as it has limits and it doesn't add much new info. to the plot
## Skipping rows 5 and 6 as they have no data for the x-axis
S_1_1 = np.array([float(i[0]) for i in list(dat_3['S_1_1'].str.split(';'))])
S_1_1_err = np.array([float(i[1]) for i in list(dat_3['S_1_1'].str.split(';'))])
S_3_1 = np.array([float(i[0]) for i in list(dat_3['S_3_1'].str.split(';'))])
S_3_1_err = np.array([float(i[1]) for i in list(dat_3['S_3_1'].str.split(';'))])
S_2_1 = np.array([float(i[0]) for i in list(dat_3['S_2_1'].str.split(';'))])
S_2_1_err = np.array([float(i[1]) for i in list(dat_3['S_2_1'].str.split(';'))])
S_0_1 = np.array([float(i[0]) for i in list(dat_3['S_0_1'].str.split(';'))])
S_0_1_err = np.array([float(i[1]) for i in list(dat_3['S_0_1'].str.split(';'))])
ax1.errorbar(x=S_1_1, y=S_3_1, fmt='o', color='black', markersize=7, label='U +19')
ax2.errorbar(x=S_1_1, y=S_2_1/S_0_1, fmt='o', color='black', markersize=7)

## Skipping row 2 as well since it has a limit for S_2_1_0, but this galaxy will be present in the
## top plot
dat_4 = pd.read_csv('comparison_sample_AGN.csv', skiprows=[0, 2])
S_1_2_1 = np.array([float(i[0]) for i in list(dat_4['S_1_2_1'].str.split(';'))])
S_1_1_0 = np.array([float(i[0]) for i in list(dat_4['S_1_1_0'].str.split(';'))])
S_2_1_0 = np.array([float(i[0]) for i in list(dat_4['S_2_1_0'].str.split(';'))])
S_0_1_0 = np.array([float(i[0]) for i in list(dat_4['S_0_1_0'].str.split(';'))])
S_3_1_0 = np.array([float(i[0]) for i in list(dat_4['S_3_1_0'].str.split(';'))])
ax1.scatter(x=S_1_2_1/S_1_1_0, y=S_3_1_0/S_1_1_0, marker='x', color='black', s=100, label='Pereira-Santaella+14')
ax2.scatter(x=S_1_2_1/S_1_1_0, y=S_2_1_0/S_0_1_0, marker='x', color='black', s=100)

dat_4 = pd.read_csv('comparison_sample_AGN.csv', skiprows=[0, 3, 4])
S_1_2_1 = np.array([float(i[0]) for i in list(dat_4['S_1_2_1'].str.split(';'))])
S_1_1_0 = np.array([float(i[0]) for i in list(dat_4['S_1_1_0'].str.split(';'))])
#S_2_1_0 = np.array([float(i[0]) for i in list(dat_4['S_2_1_0'].str.split(';'))]) # is a limit
S_0_1_0 = np.array([float(i[0]) for i in list(dat_4['S_0_1_0'].str.split(';'))])
S_3_1_0 = np.array([float(i[0]) for i in list(dat_4['S_3_1_0'].str.split(';'))])
ax1.scatter(x=S_1_2_1/S_1_1_0, y=S_3_1_0/S_1_1_0, marker='x', color='black', s=100)
##############################################

#### FIX LEGEND ####
ax1.errorbar(-2,0,0,0,capsize=5,markersize=5,marker='o',label='E+A',color='#e74c3c')
ax1.errorbar(-2,0,0,0,capsize=5,markersize=5,marker='o',label='SPOG',color='#2ecc71')
ax1.errorbar(-2,0,0,0,capsize=5,markersize=5,marker='o',label='PCA',color='#3498db')
ax2.errorbar(-2,0,0,0,capsize=5,markersize=5,marker='o',label='E+A',color='#e74c3c')
ax2.errorbar(-2,0,0,0,capsize=5,markersize=5,marker='o',label='SPOG',color='#2ecc71')
ax2.errorbar(-2,0,0,0,capsize=5,markersize=5,marker='o',label='PCA',color='#3498db')

hand, labl = ax1.get_legend_handles_labels()
handout = []
lablout = []
for h,l in zip(hand, labl):
    if l not in lablout:
        lablout.append(l)
        handout.append(h)
hand, labl = ax2.get_legend_handles_labels()
fig.legend(handout, lablout, bbox_to_anchor=(0.982,0.96))
####################
#ax1.set_xlim([-0.125, 1.4])
#ax2.set_xlim([-0.125, 1.4])
#ax1.set_ylim([0, 1.5])
#ax2.set_ylim([0, 3.5])
ax1.annotate("Thermal", (0.04, 0.4))
ax1.annotate("Non-Thermal", (0.55, 0.4))
ax2.annotate("Thermal", (0.08, 1.0))
ax2.annotate("Non-Thermal", (0.55, 1.0))
#ax1.set_xscale('log')
#ax1.set_yscale('log')
#ax2.set_xscale('log')
#ax2.set_yscale('log')
#ax1.legend()
#ax2.legend()
plt.show()


# GENERATE LATEX CODE FOR ALL THE FIGURES
"""
plot_dir = os.listdir('plots')
plot_dir.sort()
for emiss_dir in plot_dir:
    emiss_dirs = os.listdir('plots/' + emiss_dir + '/')
    emiss_dirs.sort()
    for emiss_line in emiss_dirs:
        if count%12==0: print("\\begin{figure}[h]")
        if figure ==1:
            print("\ContinuedFloat")
            figure = 0
        print("\includegraphics[width=0.33\linewidth, height=5cm]{" + emiss_dir + '/' + emiss_line + "}")
        count+=1
        if count%12==0:
            print("\caption{Figure}")
            print("\end{figure}\n\n")
            figure=1
    figure=0
    print("\caption{Figure}")
    print("\end{figure}\n\n\n")
    count=12
"""
