#Code to scale an image by r^2 and to normalise it to a percentile of the maximum 
#flux.

#Input and output directories, and the percentile to normalise to are currently hard
#coded. 

from astropy.io import fits
import numpy as np
import sys


def main():
    epoch = '2019'
    band = 'j'

    #Open fits file
    image = open_fits_file(f'../../HD_139614/model/Hband_image_qphi.fits')

    
    #Scale the image by r^2 and create a fits file
    image_scaled = r_scaling(image)
    #image_rotated = np.rot90(image_scaled, k=1, axes=(0, 1))
    hdu = fits.PrimaryHDU(image)
    hdu.writeto(f'outputs/Hband_qphi_scaled.fits', overwrite=True)
    
    
    # #Normalise the image and create a fits file
    # u_phi_norm = normalise(u_phi, 95)
    # hdu = fits.PrimaryHDU(u_phi_norm)
    # hdu.writeto(
    #         f'../../HD_139614/SPHERE_data/normalised_scaled/95th_percentile/u_phi_{epoch}_norm.fits', overwrite=True)
    
    
    #Normalise the scaled image and create a fits file
    image_scaled_norm = normalise(image_scaled, 95)
    hdu = fits.PrimaryHDU(image_scaled_norm)
    hdu.writeto(
           f'outputs/Hband_qphi_scaled_norm_95.fits', overwrite=True)
    
    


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


#Function to scale an image by r^2 to account for the flux dropping off with the 
#inverse square rule.
def r_scaling(image):
    # Create grid of coordinate values for image
    x = np.arange(0, image.shape[1])
    y = np.arange(0, image.shape[0])
    xm, ym = np.meshgrid(x, y)

    x_center = int(0.5*image.shape[1])
    y_center = int(0.5*image.shape[0])

    print(x_center, y_center)

    #scale the images by r^2
    r = np.sqrt((x_center - xm)**2 + (ym - y_center)**2)
    scaled_image = image*(r**2)

    return scaled_image


#Function to normalise an image by dividing by the flux of a certain percentile
#(eg. the 90th percentile).
def normalise(image, percentile):
    print(np.nanpercentile(image, percentile))
    return image*(1/np.nanpercentile(image, percentile))



if __name__=='__main__':
    main()