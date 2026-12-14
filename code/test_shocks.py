import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv("emission_lines.csv")

#for i in range(len(df['name'])):
#	if df['1-0 S(1)_err'][i] != 'upp' and df['Br_gamma_err'][i] != 'upp':
#		print(str(df['name'][i]) + str("   ") + str(df['1-0 S(1)'][i]/df['Br_gamma'][i] >= 5))
#	elif df['1-0 S(1)_err'][i] == 'upp' and df['Br_gamma_err'][i] != 'upp':
#		print(str(df['name'][i]) + " less than " + str(df['1-0 S(1)'][i]/df['Br_gamma'][i] >= 5))
#	elif df['1-0 S(1)_err'][i] != 'upp' and df['Br_gamma_err'][i] == 'upp':
#		print(str(df['name'][i]) + " greater than " + str(df['1-0 S(1)'][i]/df['Br_gamma'][i] >=5))
#	else:
#		continue

#print("\n\n\n")

#for i in range(len(df['name'])):
#	if df['Fe_II_err'][i] != 'upp' and df['Pa_beta_err'][i] != 'upp':
#		print(str(df['name'][i]) + str("   ") + str(df['Fe_II'][i]/df['Pa_beta'][i] >= 2))
#	elif df['Fe_II_err'][i] == 'upp' and df['Pa_beta_err'][i] != 'upp':
#		print(str(df['name'][i]) + " less than " + str(df['Fe_II'][i]/df['Pa_beta'][i] >= 2))
#	elif df['Fe_II_err'][i] != 'upp' and df['Pa_beta_err'][i] == 'upp':
#		print(str(df['name'][i]) + " greater than " + str(df['Fe_II'][i]/df['Pa_beta'][i] >= 2))
#	else:
#		continue

fig = plt.figure()
ax = fig.add_subplot(111)
# H2/Br_gamma
x_constrain = ['low', 'low', 'low', 'low']
# Fe/Pa_beta
y_constrain = ['low', 'low', 'low', 'low']
names = ['S04', 'S05', 'spog53375', 'spog21781']
for name in names:
	df = pd.read_csv("emission_lines.csv")
	df = df[df['name'] == name]
	print("{0}: H2err={1} BrErr={2} FeErr={3} PaErr={4}".format(name, df['1-0 S(1)_err'].values[0], df['Br_gamma_err'].values[0], df['Fe_II_err'].values[0], df['Pa_beta_err'].values[0]))
	print("{0}: H2/Br={1} Fe/Pa={2}".format(name, float(df['1-0 S(1)'].values[0])/float(df['Br_gamma'].values[0]), float(df['Fe_II'].values[0])/float(df['Pa_beta'].values[0])))
	print("\n")

params = {'mathtext.default': 'sf', 'font.size':10}
import matplotlib
matplotlib.rcParams.update(params)
ax.errorbar(2.75, 2.38, 1.5, 1.5, capsize=5, fmt='o', label='S04', xlolims=True, lolims=True, c='red')
ax.errorbar(2.90, 5.42, 3.5, 1.5, capsize=5, fmt='o', label='S05', xlolims=True, lolims=True, c='orange')
ax.errorbar(5.99, 2.37, 1.5, 2, capsize=5, fmt='o', label='spog53375', xlolims=True, lolims=True, c='blue')
ax.errorbar(10.01, 7.95, 4.5, 5.5, capsize=5, fmt='o', label='spog21781', xlolims=True, lolims=True, c='green')
plt.gca().add_patch(plt.Rectangle((0.01,0.01), 0.4, 0.6, edgecolor=None, facecolor="#FFB2B2"))
plt.gca().add_patch(plt.Rectangle((0, 0.6), 6, 2-0.6, edgecolor=None, facecolor="#B2D8B2"))
plt.gca().add_patch(plt.Rectangle((0.4, 0.01), 6-0.4, 0.6, edgecolor=None, facecolor="#B2D8B2"))
plt.gca().add_patch(plt.Rectangle((6, 0), 200-6, 20, edgecolor=None, facecolor="#FFFFB2"))
plt.gca().add_patch(plt.Rectangle((0.01, 2), 200-0.01, 20-2, edgecolor=None, facecolor="#FFFFB2"))
plt.xlim([0.01, 100])
plt.ylim([0.01, 20])
#plt.title("NIR Diagnostic Diagram")
plt.xlabel(r"$H_{2} (21218 {\AA})/Br\gamma$", size=12)
plt.ylabel(r"$[Fe II] (12570 {\AA})/Pa\beta$", size=12)
plt.legend(edgecolor='black')
plt.text(0.02, 0.02, s="SFGs", size=16)
plt.text(1, 0.1, s="AGNs", size=16)
plt.text(10, 2, s="LINERs", size=16)
plt.xscale('log')
plt.yscale('log')
plt.show()
