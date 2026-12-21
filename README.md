# ceres_nlte
This code calculate non-local thermodynamic equilibrium (NLTE) level populations of atoms/molecules, while using the escape probability formalism to account for optical depths. This is a subset of the CERES code for debris disk gas. 

src: contains the source code. Type make in your terminal. This creates a .so object that can be imported into python.

inputs:
CAUTION: When changing input files, the format needs to be maintained. Do not remove headings or change the units.

in_lamda_CO.d : this is the CO line list in LAMDA format

in_radfield_star.d : This is the stellar SED. The first column is wavelength (micrometre) and the second column is flux (Jy). The units must not be changed.

in_radfield_dust.d : This is the dust SED. The first column is wavelength (micrometre) and the second column is flux (Jy). The units must not be changed. Leave it blank if dust SED is not known.

in_radial_sed_dust.d : This is the radius scaling factor of dust SED. This is used to interpolate the dust SED to different distances from the star. The first column is radius (or distance from the star) (au) and the second column is scaling factor (dimensionless). If dust SED is unknown, then you must still give some values (can use the file provided), and it must not be left blank! If radius scaling is not known, then put in a minimum and maxiumum radius with scaling factor = 1. This ensures that the interpolation does not fail. Example: 

10.0 1.0

400.0 1.0

examples:
py_example.py:
This is a standard example file (for the beta Pic disk) that lists all the quantities that need to be supplied as inputs: 
1. dist_to_earth in pc : distance of the star to the earth
2. R_star in au : stellar distance at which calculations are performed
3. Tgas in K : temperature
4. nelec in cm-3 : electron density
5. Ncol_rad in cm-3 : radial column density 
6. Ncol_vert in cm-3 : vertical column density (can be same as radial column density)
7. b in cm s-1 : Doppler broadening parameter or linewidth

Output:
levpop : The code returns populations of 540 CO levels

py_example2.py:
This finds and plots level populations for different values of electron density and temperature.

To run the code: download all src and input files into a single folder. Type make to create the .so object and import into python. 
