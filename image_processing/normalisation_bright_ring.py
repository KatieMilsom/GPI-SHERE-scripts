#Code to normalise an image (specifically of HD 139614) to the bright ring in the
#image. The image is is normalised so that the average of this bright ring is one.
#The bright ring is defined to be between 100 and 150 mas and between 20-90 degrees.

#Code expects three command-line arguments - epoch of image, band of image (j/h),
#telescope (GPI/SPHERE)

#Currently the directory of the image needs to be added at the top of the code and 
#the output directory at the bottom of the code.

import numpy as np
import pandas as pd

from astropy.io import fits
from scipy.stats import sem

import sys

def main():
    r1 = 100        #inner radius of the bright ring in mas
    r2 = 160        #outer radius of the bright ring in mas
    a1 = 20         #Range of angles in which to include flux values
    a2 = 90

    #Check that the correct number of command-line arguments are given
    if len(sys.argv) != 4:
        sys.exit(
            'Code needs three command-line arguments: epoch, band, telescope')

    #paramaters (from command-line input)
    epoch = sys.argv[1]
    band = sys.argv[2].lower()
    telescope = sys.argv[3].lower()

    i, qphi, u_phi, q, u, lpi = open_fits_file(f'../../HD_139614/GPI_data/HD_139614_GPI_2019-05-13_J.fits')
    #qphi = open_fits_file('../../HD_139614/model/Jband_qphi_scaled.fits')
    
    #Find the centre of the image
    x_cent = int(0.5*qphi.shape[0])
    print(x_cent)
    y_cent = int(0.5*qphi.shape[1])

    #Convert radii to pixels
    r1 = pixel_convert(r1, band, telescope)
    r2 = pixel_convert(r2, band, telescope)

    #-----------------------------------
    #Find the fluxes in the radius range
    #-----------------------------------
    #Create a new file to store the coordinates and corresponding radii for all 
    #pixels in the image.
    with open('radii.txt', 'w') as file:
        file.write('x y r phi\n')

    #Add the coordinates and r to the file
    with open('radii.txt', 'a') as file:
        for x in range(qphi.shape[1]+1):
            for y in range(qphi.shape[0]+1):
                file.write(f'{x} {y} {calc_r(x,y,x_cent)} {calc_phi(x,y,x_cent)}\n')


    #Create a dataframe from the file 'radii.txt'
    df = pd.read_csv('./radii.txt', delimiter=' ')

    #create a second dataframe which just contains values in the radius range
    df_radii = df.loc[(df['r'] >= r1) & (df['r'] <= r2)]

    #save the dataframe to a csv file
    df_radii.to_csv(f'./radii_range.txt', index=False, sep=' ')

    #Create a dataframe which just contains values in the angle range
    if a1 < a2:
        df_angles = df_radii.loc[(df_radii['phi'] >= np.radians(a1)) & (df_radii['phi'] < np.radians(a2))]
    elif a1 > a2:
        #This accounts for an angle range that crosses 0. eg: 330 - 30 degrees
        df_angles_a = df_radii.loc[(df_radii['phi'] >= np.radians(a1)) & (df_radii['phi'] <= np.radians(360))]
        df_angles_b = df_radii.loc[(df_radii['phi'] >= np.radians(0)) & (df_radii['phi'] < np.radians(a2))]
        df_angles = pd.concat([df_angles_a, df_angles_b])

    df_angles.to_csv('./radii_angle_range.txt', index=False, sep=' ')

    #Empty list to store the fluxes in the radius range
    fluxes = []

    #Find the fluxes for the coordinates in this data frame
    for ind in df_angles.index:
        fluxes.append((qphi[df_angles['y'][ind], df_angles['x'][ind]]))

    #Remove negative values for flux. This is to exclude artifacts such as in the 
    #GPI 2017 epoch 
    negative_values = []
    for i in range(len(fluxes)):
        if fluxes[i] < 0:
            negative_values.append(fluxes[i])

    for i in range(len(negative_values)):
        fluxes.remove(negative_values[i])

    for i in range(len(fluxes)):
        if fluxes[i] < 0:
            print('failed to remove negative values')
            

    #---------------------
    #Normalising the image
    #---------------------
    #Average the fluxes to find the normalisation factor
    norm = np.nanmean(fluxes)
    print(f'normalisation factor: {norm}')

    #Find the error in this mean
    error = sem(fluxes)
    print(f'Error in normalisation factor: +/-{error}')

    #Divide all fluxes in the image by the normalisation factor
    qphi_norm = qphi/norm

    #Create a fits file for the normalised image
    hdu = fits.PrimaryHDU(qphi_norm)
    hdu.writeto(
            f'../../HD_139614/model/Jband_qphi_scaled_norm.fits', overwrite=True)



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


#Function to convert mas to pixels for SPHERE images
def pixel_convert(n, band, telescope):
    #conversions
    #h_band = 12.251 #mas/pixel
    #j_band = 12.263 #mas/pixel
    n = float(n)

    if telescope == 'sphere':
        if band == 'h':
            pixels = int(n/12.251)
        elif band == 'j':
            pixels = int(n/12.263)
        else:
            sys.exit('band must be h or j')
    elif telescope == 'gpi':
        pixels = int(n/14.14)
    else:
        sys.exit('telescope must be SPHERE or GPI')

    return pixels


#Funtion to work out r given coordinates of pixels
def calc_r(x, y, centre):
    return ((centre - x)**2 + (y - centre)**2)**0.5

#Function to work out phi given coordinates of pixels
def calc_phi(x, y, centre):
    return np.arctan2((centre - x), (y - centre))



if __name__ == '__main__':
    main()