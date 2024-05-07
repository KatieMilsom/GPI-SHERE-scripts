#Code to plot a fits file of real/model GPI or SPHERE data. The code plots the image
#with a colour bar and distances in arcsec labelled. A coronagraph covers the star. 
#The telescope parameters and image directory must be input at the top of the code.

#In the library imshow, 'clim' can be used to changed the colour bar range.

import matplotlib.pyplot as plt
import sys

from astropy.io import fits


def main():
    #Image parameters
    telescope = 'sphere'
    band = 'h'

    #Open the fits file data
    qphi = open_fits_file(f'../../HD_139614/model/Hband_qphi_scaled_norm.fits')
    cart_map = qphi

    #Find the image centre
    ycent=int(0.5*cart_map.shape[0])
    xcent=int(0.5*cart_map.shape[1])
    print(xcent,ycent)

    #find the pixel scale
    pix_scale = pixel_scale(telescope, band)

    #--------
    #Plotting
    #--------
    fig, ax = plt.subplots()

    # Define map extent to values in arcsec:
    lim  = (int(qphi.shape[0]*0.5))*pix_scale
    print(lim)
    cart_extent = [-lim-pix_scale,lim,-lim-pix_scale,lim]

    image = ax.imshow(cart_map, origin='lower', clim = (0,0.7),
                            extent=cart_extent, cmap = 'plasma', interpolation = 'none', 
                            rasterized = True)
    
    #zoom in on the figure
    ax.set_xlim(-1,1)
    ax.set_ylim(-1,1)

    #colour bar
    fig.colorbar(image, ax=ax)

    #figure labels
    ax.set_xlabel(r'$\Delta \alpha \,$'+'('+r'$\prime\prime$'+')')
    ax.set_ylabel(r'$\Delta \delta \,$'+'('+r'$\prime\prime$'+')')

    #mask out the coronagraph
    corona = plt.Circle((0,0), 0.0925, color = 'gray')
    ax.add_patch(corona)

    plt.savefig(f'outputs/mdoel_Hband_qphi_scaled_norm.pdf', dpi=300)
    plt.show()



#Function to open a fits file
def open_fits_file(directory):
    #Open the fits file
    hdul = fits.open(directory)

    #Get the data from the file. For an image data tells us about the array of 
    #numbers that makes up the image.
    data = hdul[0].data

    #To close the opened file
    hdul.close()

    return data


#Function to find the radius (in pixels) of the coronagraph
def corona_radius(telescope, band):
    if telescope == 'sphere':
        r = 8
    elif telescope == 'gpi':
        if band == 'j':
            r = 6
        elif band == 'h':
            r = 8
        else:
            sys.exit('band must be h or j')
    else:
        sys.exit('telescope must be SPHERE or GPI')

    return r


#Function that returns the pixel scale in arcsec for GPI and SPHERE
def pixel_scale(telescope, band):
    #conversions
    #h_band = 12.251 #mas/pixel
    #j_band = 12.263 #mas/pixel
    if telescope == 'sphere':
        if band == 'h':
            pix_scale = 0.012251
        elif band == 'j':
            pix_scale = 0.012263
        else:
            sys.exit('band must be h or j')
    elif telescope == 'gpi':
        pix_scale = 0.01414
    else:
        sys.exit('telescope must be SPHERE or GPI')

    return pix_scale



if __name__ == '__main__':
    main()
