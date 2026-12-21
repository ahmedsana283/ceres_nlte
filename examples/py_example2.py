import diskmodel
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.constants import parsec, au
import time


''' Initialize '''
dist_to_earth = 19.44*parsec/au # [au] distance of the star to the earth
diskmodel.data_init_wrapper(dist_to_earth)


Ncol_rad = 2.5e15 # [cm-3] 
Ncol_vert = 9.9e14 # [cm-3]
b = 5.59e4 # [cm s-1] Doppler broadening parameter/linewidth 
nlevs = 540 
levpop = np.zeros(nlevs)

'''Variation of level population with temperature and electron density'''
R_star = 100.0 # [au] stellar distance at which calculations are performed
Tgas = [20.0, 40.0] # [K]
ne_val = 20
nelec = np.logspace(-2,8,ne_val)

lt = ['-', '--']
c = ['b', 'r', 'g', 'k']
for i in range(len(Tgas)):
    levpop_plot = np.zeros((ne_val, nlevs))
    for j in range(ne_val):
        levpop = diskmodel.data_calc_wrapper(R_star, Tgas[i], nelec[j], Ncol_rad, Ncol_vert, b, nlevs)
        levpop_plot[j,:] = levpop
    
    for j in range(4): # plotting first 4 levels
        plt.plot(nelec, levpop_plot[:,j], ls=lt[i], c=c[j], label=f'J={j}' if i == 0 else None)

leg1 = plt.legend(title='levels')
plt.gca().add_artist(leg1)

style_handles = [Line2D([], [], c='k', ls=lt[i], label=f'{Tgas[i]} K') for i in range(len(Tgas))]
plt.legend(handles=style_handles, title='Tgas')

plt.xscale('log')
plt.yscale('log')
plt.xlabel('electron density (cm-3)')
plt.ylabel('fractional population')
plt.title(f'R = {R_star} au')
plt.savefig(str(R_star)+'au.png')
plt.show()
