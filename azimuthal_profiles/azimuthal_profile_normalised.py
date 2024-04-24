#Code to calculate a radially averaged azimuthal profile.

#We must set the azimuthal bins which we wish to average over (eg. 10 bins would 
#be 0-36, 37-72, ... degrees) and the range of radii that we average over (eg. 
#100-150mas). The code then takes all the pixels in this area and finds the 
#average surface brightness. It does this for every azimuthal bin and plots an
#averaged azimuthal profile (surface brightness vs position angle).

#To find which surface brightness values to include in each bin, the code works 
#out phi and r for every pixel in the image and only includes pixels in the angle 
#and radius range for that bin.

#The code normalises the azimuthal profile to the maximum surface brightness 
#value in the profile (which it sets to 1).

#The code expects six command-line arguments: The epoch of the image file; the
#band of the image; the lower bound for the range of radii (in mas); the upper 
#bound (in mas); the number of bins; the telescope (SPHERE or GPI).

#The code needs to be in the same directory as a folder called 'coordinates' in 
#which it saves the txt files the phi and r values for each pixel. It also needs 
#to be in a directory with a folder tilted 'outputs' in which it saves a txt and 
#png file of the azimuthal profile it creates.

#The directory of the fits file used to make the azimuthal profile currently needs
#changing at the top of the code itself.

from astropy.io import fits
from scipy.stats import sem

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import sys


def main():
    #To check the number of command-line arguments
    if len(sys.argv) != 7:
        sys.exit('Six command-line arguments needed: epoch, band, lower radius, \
upper radius, number of angle bins, telescope')

    #Define the command-line arguments:
    epoch = sys.argv[1]
    band = sys.argv[2].lower()
    r1 = sys.argv[3]
    r2 = sys.argv[4]
    bins = int(sys.argv[5])
    telescope = sys.argv[6].lower()

    #open the fits file
    qphi = open_fits_file('../../HD_139614/model/Hband_qphi_scaled.fits')


    #Convert mas to pixles for the radii
    r1 = pixel_convert(r1, band, telescope)
    r2 = pixel_convert(r2, band, telescope)

    x_cent = int(0.5*qphi.shape[1])
    y_cent = int(0.5*qphi.shape[0])

    #------------------------------------
    #Calculating phi and r for each pixel
    #------------------------------------
    #Create a new file to store the coordinate variables
    with open('coordinates/coordinates.txt', 'w') as file:
        file.write('x y phi r\n')

    #Add the coordinates, phi and r to the file 'coordinates'
    with open('coordinates/coordinates.txt', 'a') as file:
        for x in range(qphi.shape[1]+1):
            for y in range(qphi.shape[0]+1):
                file.write(f'{x} {y} {calc_phi(x,y,x_cent)} {calc_r(x,y,x_cent)}\n')


    #--------------------------------
    #Finding data in the radius range
    #--------------------------------
    #Create a dataframe for just the coordinates in the radius range
    #create a dataframe from the file 'coordinates.txt'
    df = pd.read_csv('coordinates/coordinates.txt', delimiter=' ')

    #create a second dataframe which just contains values in the radius range
    df2 = df.loc[(df['r'] >= r1) & (df['r'] <= r2)]
    #Change the angles so that they are from 0 to 2pi
    df2['phi'] = df2['phi'].apply(change_angles)
    df2.to_csv('coordinates/coordinates_new_r.txt', index=False, sep=' ')


    #-------------------------------------------
    #Finding the average flux for each angle bin
    #-------------------------------------------
    av_flux = []    #list of the average flux for each bin
    error = []         #list of the standard error of the mean for each bin

    #Create bins for the angles (in radians)
    abins = np.linspace(0,2*np.pi,bins)
    #To remove the point where 0 and 2pi overlap
    abins_plot = abins[:-1]

    #Calculate the width of each bin from its mid-point
    a_range = np.pi/(bins)

    for i in range(len(abins_plot)):
        #create an empty list for the fluxes in the area
        fluxes = []

        #Get the data that is in the wedge with 0 in the middle (so goes into the 
        #zone where 360 overlaps with 0)
        if i ==0:
            #Collect the data for the zero angle bin into a dataframe
            df3 = df2.loc[(((abins[len(abins)-1]-a_range) <= df2['phi']) & (df2['phi'] < abins[len(abins)-1]))]
            df4 = df2.loc[(abins[i] <= (df2['phi'])) & ((df2['phi']) < (abins[i]+a_range))]
            df5 = pd.concat([df3, df4])
        else:
            #Collect the data for the current angle bin into a dataframe
            df5 = df2.loc[((abins[i]-a_range) <= (df2['phi'])) & ((df2['phi']) < (abins[i]+a_range))]
        
        #save the dataframe to a csv file
        df5.to_csv(f'coordinates/coordinates_new_a_{abins[i]}.txt', index=False, sep=' ')
        #Obtain the fluxes for the coordinates in the current angle bin
        for ind in df5.index:
            fluxes.append((qphi[df5['y'][ind], df5['x'][ind]]))        

        #Plot the unaveraged fluxes as a scatter diagram to check the error bars
        a_value = [(abins_plot[i]/(2*np.pi))*360 for _ in fluxes]
        plt.scatter(a_value, fluxes)

        av_flux.append(np.mean(fluxes)) #append the average flux in the bin to the list
        error.append(sem(fluxes))   #append the standard error of this mean to the list


    #------------------------------------------------
    #Plotting the radially averaged azimuthal profile
    #------------------------------------------------
    #Convert the angles to degrees
    abins_plot = (abins_plot/(2*np.pi))*360
    
    plt.errorbar(abins_plot,av_flux,error)
    plt.xlabel('Position angle (deg)')
    plt.ylabel(r'Surface brightness (mJy/arcsec$^2$)')
    plt.show()

    #Normalise the flux and standard deviation
    norm = np.nanmax(av_flux)
    av_flux_norm = av_flux/norm
    error_norm = error/norm

    #Save this data to a txt file - can be used for plotting outside of this code
    #with open(f'azimuthal_profile_norm_noloop_{epoch}_{band}_{sys.argv[3]}_{sys.argv[4]}_{bins}.txt', 'w') as file:
        #file.close()

    #with open(f'azimuthal_profile_norm_noloop_{epoch}_{band}_{sys.argv[3]}_{sys.argv[4]}_{bins}.txt', 'a') as file:
        #for i in range(len(av_flux)):
            #file.write(f'{abins_plot[i]} {av_flux_norm[i]} {error_norm[i]}\n')

    #shifted angles
    abins_total = np.concatenate(((abins_plot-360), abins_plot, (abins_plot+360)))
    av_flux_total = np.concatenate((av_flux_norm, av_flux_norm, av_flux_norm))
    error_total = np.concatenate((error_norm, error_norm, error_norm))


    #Save this data to a txt file - can be used for plotting outside of this code
    with open(f'outputs/azimuthal_profile_norm_{epoch}_{band}_{sys.argv[3]}_{sys.argv[4]}_{bins}.txt', 'w') as file:
        file.close()

    with open(f'outputs/azimuthal_profile_norm_{epoch}_{band}_{sys.argv[3]}_{sys.argv[4]}_{bins}.txt', 'a') as file:
        for i in range(len(av_flux_total)):
            file.write(f'{abins_total[i]} {av_flux_total[i]} {error_total[i]}\n')


    plt.errorbar(abins_total, av_flux_total, error_total, color='blue')
    plt.xlabel('PA (\xb0)')
    plt.ylabel(r'Normalised flux')
    plt.grid()
    plt.xlim(-60,360)
    #plt.title(f'Azimuthal profile {band.upper()} band {epoch}')

    plt.savefig(
        f'outputs/azimuthal_profile_norm_{epoch}_{band}_{sys.argv[3]}_{sys.argv[4]}_{bins}.png')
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


#CHANGE SO IT WORKS OUT THE CENTERS/ HAS THEM FROM ABOVE
#Function to work out phi given coordinates of pixels
def calc_phi(x, y, centre):
    return np.arctan2((centre - x), (y - centre))

#Funtion to work out r given coordinates of pixels
def calc_r(x, y, centre):
    return ((centre - x)**2 + (y - centre)**2)**0.5

#Function to change the angles in the file so they are between 0 and 360, not 
#-180 and 180.
def change_angles(a):
    if a < 0:
        return a + (2*np.pi)
    return a


if __name__ == '__main__':
    main()