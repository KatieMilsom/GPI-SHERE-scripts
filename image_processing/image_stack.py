#Code to stack images by adding each flux value together. Code requires directories
#of fits files to be stacked to be changed at the top of the code.

from astropy.io import fits

import numpy as np

def main():
    im1 = open_fits_file('../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/qphi_deprojected_interp_zoomed_2016.fits')
    im2 = open_fits_file('../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/qphi_deprojected_interp_zoomed_2017.fits')
    im3 = open_fits_file('../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/qphi_deprojected_interp_zoomed_2018.fits')

    
    im_list = [im1, im2, im3]

    stacked_image = np.sum(im_list, axis=0)

    hdu = fits.PrimaryHDU(stacked_image)
    hdu.writeto(f'stacked_image.fits', overwrite=True)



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



if __name__ == '__main__':
    main()