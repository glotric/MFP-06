import numpy as np
import matplotlib.pyplot as plt
import matplotlib
import time
import seaborn as sns
import pandas as pd
#import diffeq_tsint as de


'''def dTdt(T_zun, k):
    return lambda T, t: -k * (T - T_zun)

def analiticna(T_0, t, T_zun, k):
    return T_zun + np.exp(-k * t) * (T_0 - T_zun)

def linfunc(x, a, b):
    return x * a + b

k = 0.1
Tzun = 5.
T0 = 21.


t_koncni = 1
h = 0.01
t = np.linspace(0, t_koncni, int(t_koncni/h))
f = dTdt(Tzun, k)

x = de.euler(f, T0, t)'''

napake = np.zeros((100, 100))
kspace = np.linspace(0.01, 10, 100)
hspace = np.linspace(1e-4, 1e-1, 100)

metode = ['Euler', 'Heun', 'Midpoint', 'RK4', 'PC4', 'prazno']


data = pd.DataFrame(data = napake, index=hspace, columns=kspace)

print(data)

fig = plt.figure()
fig.suptitle('Odvisnost napake '+' od $h$ in $k$')



sns.heatmap(data)
plt.xlabel('$k$')
plt.ylabel('$h$')

#plt.savefig('grafi/heatmap-'+'.pdf')
plt.show()