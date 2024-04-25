#Code to produce a normalised radial profile. The code averages the fluxes for a 
#defined range of angles for each radius bin. The number of bins over which to 
#average the radii is input by the user.

#The code outputs the coordinate files into a folder called 'coordainte_files'

#The epoch, band, and telescope used to collect the data need to be input at the top
#of the code. The angle range (over which to calculate the radial profile), number 
#of bins and maximum and minimum radii (over which to calclate the profile) also 
#need to be input here.

from astropy.io import fits
from scipy.stats import sem

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import sys


def main():
    epoch = 'stacked'
    band = 'j'
    telescope = 'sphere'
    a1 = 270
    a2 = 330
    bins = 30
    r_min = 93      #in mas - 93 for coronagraph for SPHERE
    r_max = 1650

    qphi = open_fits_file(
        f'../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/qphi_deprojected_interp_zoomed_scaled_norm_stacked_20_90.fits')

    x_cent = int(0.5*qphi.shape[1])
    y_cent = int(0.5*qphi.shape[0])

    pix_scale = pixel_scale(band, telescope)

    #convert mas to pixels
    r_min = r_min/pix_scale

    #------------------------------------
    #Calculating phi and r for each pixel
    #------------------------------------
    #Create a new file to store the coordinate variables
    with open('coordinate_files/coordinates.txt', 'w') as file:
        file.write('x y phi r\n')

    #Add the coordinates, phi and r to the file 'coordinates'
    with open('coordinate_files/coordinates.txt', 'a') as file:
        for x in range(qphi.shape[1]):
            for y in range(qphi.shape[0]):
                file.write(f'{x} {y} {calc_phi(x,y,x_cent,y_cent)} {calc_r(x,y,x_cent,y_cent)}\n')


    #-------------------------------
    #Finding data in the angle range
    #-------------------------------
    #Create a dataframe for just the coordinates in the angle range
    #create a dataframe from the file 'coordinates.txt'
    df = pd.read_csv('coordinate_files/coordinates.txt', delimiter=' ')

    #Change the angles so that they are from 0 to 2pi
    df['phi'] = df['phi'].apply(change_angles)

    #create a second dataframe which just contains values in the angle range
    if a1 < a2:
        df2 = df.loc[(df['phi'] >= np.radians(a1)) & (df['phi'] < np.radians(a2))]
    elif a1 > a2:
        #This accounts for an angle range that crosses 0. eg: 330 - 30 degrees
        df2a = df.loc[(df['phi'] >= np.radians(a1)) & (df['phi'] <= np.radians(360))]
        df2b = df.loc[(df['phi'] >= np.radians(0)) & (df['phi'] < np.radians(a2))]
        df2 = pd.concat([df2a, df2b])

    df2.to_csv('coordinate_files/coordinates_new_angles.txt', index=False, sep=' ')


    #--------------------------------------------
    #Finding the average flux for each radius bin
    #--------------------------------------------
    av_flux = []        #list of the average flux for each bin
    error = []          #list of the standard error of the mean for each bin

    #Create bins for the radii
    #Radii at the edge of each bin
    rbins_edges = np.linspace(r_min,r_max,bins+1)

    #Calculate the width of each bin from its mid-point
    r_range = (r_max/2)/(bins)
    #Radii at the centre of each bin
    rbins = rbins_edges + r_range
    rbins = rbins[:-1]


    for i in range(len(rbins)):
        #create an empty list for the fluxes in the area
        fluxes = []

        #Collect the data for the current radius bin into a dataframe
        df3 = df2.loc[((rbins[i]-r_range) <= (df2['r'])) & ((df2['r']) < (rbins[i]+r_range))]
        
        #save the dataframe to a csv file
        df3.to_csv(f'coordinate_files/coordinates_new_a_{rbins[i]}.txt', index=False, sep=' ')
        #Obtain the fluxes for the coordinates in the current radius bin
        for ind in df3.index:
            fluxes.append((qphi[df3['y'][ind], df3['x'][ind]]))      

        #Plot the unaveraged fluxes as a scatter diagram to check the error bars
        plt.scatter([rbins[i]]*len(fluxes), fluxes)

        av_flux.append(np.mean(fluxes)) #append the average flux in the bin to the list
        error.append(sem(fluxes))   #append the standard error of this mean to the list


    #------------------------------------------------
    #Plotting the azimuthally averaged radial profile
    #------------------------------------------------
    #With scatter points (not normalised)
    plt.errorbar(rbins,av_flux,error)
    plt.xlabel('Radius (Pixels)')
    plt.ylabel(r'Surface brightness (mJy/arcsec$^2$)')
    plt.show()

    '''
    fig, ax = plt.subplots()
    lim  = qphi.shape[0]*0.5*pix_scale
    extent = [-lim,lim,-lim,lim]
    image = ax.imshow(qphi, origin='lower', extent=extent, cmap ='plasma', interpolation = 'none')
    fig.colorbar(image, ax=ax)
    plt.show()
    '''

    #Without scatter points (not normalised)
    plt.errorbar(rbins*pix_scale,av_flux,error, color='blue')
    plt.xlabel('Radius (mas)')
    #plt.ylabel(r'Surface brightness (mJy/arcsec$^2$)')
    plt.ylabel(r'Flux')
    plt.show()

    #Save this data to a txt file - can be used for plotting outside of this code
    with open(f'outputs/radial_profile_{epoch}_scaled_bright_norm_{band}_{a1}_{a2}_{bins}.txt', 'w') as file:
        file.close()

    with open(f'outputs/radial_profile_{epoch}_scaled_bright_norm_{band}_{a1}_{a2}_{bins}.txt', 'a') as file:
        for i in range(len(av_flux)):
            file.write(f'{rbins[i]} {av_flux[i]} {error[i]}\n')


    #Normalise the flux and standard deviation
    norm = np.nanmax(av_flux)
    av_flux_norm = av_flux/norm
    error_norm = error/norm

    #Save this data to a txt file - can be used for plotting outside of this code
    with open(f'outputs/radial_profile_norm_{epoch}_{band}_{a1}_{a2}_{bins}.txt', 'w') as file:
        file.close()

    with open(f'outputs/radial_profile_norm_{epoch}_{band}_{a1}_{a2}_{bins}.txt', 'a') as file:
        for i in range(len(av_flux)):
            file.write(f'{rbins[i]} {av_flux_norm[i]} {error_norm[i]}\n')


    plt.errorbar(rbins*pix_scale, av_flux_norm, error_norm, color='blue')
    plt.xlabel('Radius (mas)')
    plt.ylabel(r'Normalised flux')


    plt.savefig(
        f'outputs/radial_profile_norm_{epoch}_{band}_{a1}_{a2}_{bins}.png')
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

#Function that returns the pixel scale
def pixel_scale(band, telescope):
    if telescope == 'sphere':
        if band == 'h':
            pix = 12.251
        elif band == 'j':
            pix = 12.263
        else:
            sys.exit('band must be h or j')
    elif telescope == 'gpi':
        pix = 14.14
    else:
        sys.exit('telescope must be SPHERE or GPI')

    return pix


#Function to work out phi given coordinates of pixels
def calc_phi(x, y, x_c, y_c):
    return np.arctan2((x_c - x), (y - y_c))

#Funtion to work out r given coordinates of pixels
def calc_r(x, y, x_c, y_c):
    return ((x_c - x)**2 + (y - y_c)**2)**0.5

#Function to change the angles in the file so they are between 0 and 360, not 
#-180 and 180.
def change_angles(a):
    if a < 0:
        return a + (2*np.pi)
    return a


if __name__ == '__main__':
    main()