#Code to open the fits files for the SPHERE data for HD 136914. The code 
#transforms Q and U images to Q_phi and U_phi (using the formulas from monnier
#et al 2019 for the transformation and the value for phi from Schmidt et al
#2006). The code can then plot a fits file.

#The code expects the name of the files for the Q data and U data as command-line
#arguments.

#The code is currently written for SPHERE dat on HD139614, but could be modified.

from astropy.io import fits
import numpy as np
import matplotlib.pyplot as plt
import sys


def main():
    #Check that two command line arguments are given
    if len(sys.argv) != 3:
        sys.exit('Two command line arguments needed: name of files for Q\
        and U data')

    q = open_fits_file(f'../HD_139614/SPHERE_data/{sys.argv[1]}')
    u = open_fits_file(f'../HD_139614/SPHERE_data/{sys.argv[2]}')

    q_phi, u_phi = radial_transform(q, u)

    hdu = fits.PrimaryHDU(q_phi)
    hdu.writeto('outputs/q_phi.fits', overwrite=True)

    hdu = fits.PrimaryHDU(u_phi)
    hdu.writeto('outputs/u_phi.fits', overwrite=True)



def open_fits_file(directory):
    #Open the fits file
    hdul = fits.open(directory)

    #Get the data from the file. For an image data tells us about the array of 
    #numbers that makes up the image.
    data = hdul[0].data

    #To close the opened file
    hdul.close()

    return data


#Function to transform Q and U images to Qphi and U phi. It writes a fits file 
#for the new images.
def radial_transform(q, u):
    #Check that q and u are the same size
    if q.shape != u.shape:
        sys.exit('Q and U images are different sizes, cannot carry out\
             transformation')

    # Create grid and compute angle
    x = np.arange(0, q.shape[1])
    y = np.arange(0, q.shape[0])
    xm, ym = np.meshgrid(x, y)

    x_center = 0.5*x[-1]
    y_center = 0.5*y[-1]
    
    #The y values are effectively multiplied by -1 to find phi because in the 
    #reference frame that we have created, (0,0) is in the top left corner, where
    #as for the fits files themselves, (0,0) is in the bottom left corner. So 
    #that we are working in the same reference frame y is flipped over the x-axis
    #by a multiplcation of -1.
    phi = np.arctan2((x_center - xm), (ym - y_center))

    # Compute Q_phi- and U_phi-images
    q_phi = -q*np.cos(2*phi) - u*np.sin(2*phi)
    u_phi = q*np.sin(2*phi) - u*np.cos(2*phi)

    #compute the total polarisation image
    # lpi = np.sqrt(q_phi**2 + u_phi**2)

    return q_phi, u_phi



if __name__=="__main__":
    main()