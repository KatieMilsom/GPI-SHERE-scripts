# gpi_sphere_scripts
Scripts used to analyse GPI and SPHERE scattered light data (in the form of Q and U 
or Q_phi and U_phi Stokes parameters). Most scripts are written to anaylyse the disc
HD139614, but could be adapted for other targets.

This repository is split into subfolders; a brief summary of these folders is below:

* azimuthal_profiles - codes for creating and plotting azimuthal profiles (flux vs 
angle) for GPI and SPHERE data.

* deprojection - codes for deprojecting a disc to appear face on in an image (using 
the PA and inclination of the disc) rather than at an angle.

* image_processing - codes to initially process the data. This includes codes to 
convert U and Q images to U_phi and Q_phi, to normalise images and scale with r^2, 
and to stack images.

* plotting - codes to plot figures with multiple scattered light images and to plot
images with annotations.

* polar_plots_spiral_fits - codes to analyse whether arcs in a disc, or similar 
features, could be spiral in nature (specifically the arcs in HD139614). The peak 
flux of an arc at a certain angle can be found using radial profiles and the code
'peak_finding_analysis.py'. A spiral can then be fit to the peak flux vs angle using
'spiral_curve_fits.py'. The statistical significance of this fit can be tested by 
calculating chi squared using 'chi_squared.py'. Other codes are for plotting spiral 
fits (either over an image of the disc, or as flux vs angle).

* radial_profiles - codes for creating and plotting radial profiles (flux vs radius)
for GPI and SPHERE data.