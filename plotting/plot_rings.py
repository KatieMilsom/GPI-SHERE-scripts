#Code to plot two rings at a certain radius over an image

#The image must be a fits file. It's directory and parameters can be input at the 
#top of the code.

#In the library imshow, 'clim' can be used to changed the colour bar range.

import matplotlib.pyplot as plt
import sys

from astropy.io import fits


def main():
    #set parameters
    year = 'stacked'
    telescope = 'sphere'
    band = 'j'
    inner = 330     #Radii for the rings
    outer = 430

    qphi = open_fits_file(
        f'../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/qphi_deprojected_interp_zoomed_scaled_norm_stacked_20_90.fits')


    #Determine pixel scale
    pix_scale = pixel_scale(telescope, band) 


    #Create subplot on which to plot the image and rings
    fig, ax = plt.subplots()

    #Determine the limits so that the scale is in arcsec, not pixels
    lim  = (int(qphi.shape[0]*0.5))*pix_scale
    print(int(qphi.shape[0]*0.5))
    #extent = [-lim,lim,-lim,lim]
    extent = [-lim-pix_scale,lim,-lim-pix_scale,lim]

    #plot image
    image = ax.imshow(qphi, clim=(0,0.8), extent=extent, origin='lower', cmap ='plasma', interpolation = 'none')

    #zoom in the figure by changing the axis limts
    ax.set_xlim(-1,1)
    ax.set_ylim(-1,1)

    #colour bar
    fig.colorbar(image, ax=ax)

    #Plot circles on the image for the inner and outer radii
    circ_inner = plt.Circle((0,0), inner/1000, fill=False, color = 'white')
    circ_outer = plt.Circle((0,0), outer/1000, fill=False, color = 'white')
    
    ax.add_patch(circ_inner)
    ax.add_patch(circ_outer)

    plt.savefig(f'outputs/rings_{telescope}_{year}_{inner}_{outer}.png')

    plt.show()



#Function to open a fits file
def open_fits_file(directory):
    #Open the fits file
    hdul = fits.open(directory)

    # First extension has the science data.
    # In older reductions (pre-June 2021), this is the 'SCI' extension.
    try:
        sci_data = hdul['SCI'].data
    except:
        sci_data = hdul[0].data

    #To close the opened file
    hdul.close()

    return sci_data

#Funciton to find the pixel scale
def pixel_scale(telescope, band):
    if telescope == 'gpi':
        pixel_scale = 0.01414
    elif telescope == 'sphere':
        if band == 'j':
            pixel_scale = 0.012263
        elif band == 'h':
            pixel_scale = 0.012251
        else:
            sys.exit('band must be j or h')
    else:
        sys.exit('telescope must be GPI or SPHERE')

    return pixel_scale



if __name__=='__main__':
    main()