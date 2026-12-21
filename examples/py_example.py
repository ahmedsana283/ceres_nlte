import diskmodel
import numpy as np
from scipy.constants import parsec, au

''' Initialize '''
dist_to_earth = 19.44*parsec/au # [au] distance of the star to the earth
diskmodel.data_init_wrapper(dist_to_earth)


''' Calculate level populations '''
R_star = 100.0 # [au] stellar distance at which calculations are performed
Tgas = 20.0 # [K]
nelec = 10.0 # [cm-3]
Ncol_rad = 2.5e15 # [cm-3] 
Ncol_vert = 9.9e14 # [cm-3]
b = 5.59e4 # [cm s-1] Doppler broadening parameter/linewidth 
nlevs = 540 
levpop = np.zeros(nlevs)

levpop = diskmodel.data_calc_wrapper(R_star, Tgas, nelec, Ncol_rad, Ncol_vert, b, nlevs)
# Writing first 10 levels:
print(levpop[0:10])