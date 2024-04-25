#Code to create a deprojected (face-on) image of an inclined disk. The code
#creates an empty image which is the same size as the original image and 
#transforms the coordinates of this image to the corresponding positions in the
#orignal (inclined disk) image  using the postion angle and inclination of the disc.
#Then it uses the flux value from the new coordinates to fill in the flux for the 
#empty image. It works out which flux values in the original image should correspond
#to the deprojected image using interpolation (if finds the flux in the original 
#image from a non-integer coordinate value for the pixel position). 

#As the deprojected image produced is the same size as the original image, the edges
#of the deprojected image are cut off and not included in the new image.

#https://docs.scipy.org/doc/scipy/reference/generated/scipy.interpolate.RegularGridInterpolator.html

#Currently the directory of the fits file to be deprojeted needs to be changed at 
#the top of the code. Code outputs results into a folder  tilted 'output_files'

from astropy.io import fits
from scipy.interpolate import RegularGridInterpolator, griddata

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


def main():
    #Open the fits file for the inclined disk
    i, qphi, uphi, q, u, lpi = open_fits_file('../../HD_139614/GPI_data/HD_139614_GPI_2017-04-06_J.fits')

    image = uphi

    #For SPHERE data:
    #x_c = 512       #disk centre x-coordinate
    #y_c = 512       #disk centre y-coordinate
    #pa = 186.5      #position angle from the semi-minor axis
    #incl = 17.6     #Anle of inclination

    #For GPI data:
    #x_c = 140       #disk centre x-coordinate
    #y_c = 140       #disk centre y-coordinate
    pa = 186.5      #position angle from the semi-minor axis
    incl = 17.6     #Anle of inclination

    #For test data
    #x_c = 50        #disk centre x-coordinate
    #y_c = 50        #disk centre y-coordinate
    #pa = 135        #position angle from the semi-minor axis
    #incl = 60       #Angle of inclanation

    
    #OPTIONAL:
    #Crop images manually to remove nans round the edge
    #For GPI
    image = image[65:215, 65:215]
    x_c = int(0.5*image.shape[1])
    y_c = int(0.5*image.shape[0])
    print(image.shape)
    print(x_c, y_c)

    #remove nans and infs from the image
    #image = remove_nans(image)
    
    #Create a new file to store the coordinates for the deprojected image
    with open('output_files/deprojected.txt', 'w') as file:
        file.write('x_final y_final x y\n')

    #Add the coordinates to 'deprojected.txt'
    with open('output_files/deprojected.txt', 'a') as file:
        for x in range(image.shape[1]):
            for y in range(image.shape[0]):
                file.write(f'{x} {y} {x} {y}\n')


    #Store the data in deprojected.txt as a data-frame
    dep_df = pd.read_csv(
        'output_files/deprojected.txt', delimiter=' ')


    #-----------------------
    #Rotation of coordinates
    #-----------------------
    #Shift the coordinates to (0,0)
    dep_df['x'] = dep_df['x'].apply(shift, shift= -x_c)
    dep_df['y'] = dep_df['y'].apply(shift, shift= -y_c)

    dep_df.to_csv(
        'output_files/shifted.txt', index=False, sep=' ')

    #Rotate the coordinates clockwise (so the semi-major axis of the disk is
    #parallel with the x-axis).
    #Rotation matrix to rotate the disk clockwise using the PA
    theta = np.radians(pa)
    c, s = np.cos(theta), np.sin(theta)
    rot_matrix = np.array(((c, s), (-s, c)))

    #empty lists for the rotated values
    x_rot = []
    y_rot = []

    #iterate over each row of the datframe
    for ind in dep_df.index:

        #de-rotate each coordinate value in the dataframe
        xy = np.array([[dep_df['x'][ind]], [dep_df['y'][ind]]])
        xy_rot = np.matmul(rot_matrix, xy)

        #add the de-rotated values to lists
        x_rot.append(xy_rot[0][0])
        y_rot.append(xy_rot[1][0])
    
    #Add the lists of de-rotated coordinates to the dataframe
    dep_df['x_rot'] = x_rot
    dep_df['y_rot'] = y_rot
    
    dep_df.to_csv(
        'output_files/rotated.txt', index=False, sep=' ')


    #------------------------
    #Projection to an ellipse
    #------------------------
    #squash the circle in the y-direction to create an ellipse
    dep_df['y_rot'] = dep_df['y_rot'].apply(project, angle=incl)

    dep_df.to_csv(
        'output_files/squashed.txt', index=False, sep=' ')


    #-----------------------------------
    #Rotation to orginal refernece frame
    #-----------------------------------
    #Rotate back to the original reference frame
    theta = np.radians(pa)
    c, s = np.cos(theta), np.sin(theta)
    rot_matrix = np.array(((c, -s), (s, c)))

    #empty lists for the de-rotated values
    x_rot2 = []
    y_rot2 = []

    #iterate over each row of the datframe
    for ind in dep_df.index:

        #de-rotate each coordinate value in the dataframe
        xy2 = np.array([[dep_df['x_rot'][ind]], [dep_df['y_rot'][ind]]])
        xy_rot2 = np.matmul(rot_matrix, xy2)

        #add the de-rotated values to lists
        x_rot2.append(xy_rot2[0][0])
        y_rot2.append(xy_rot2[1][0])
    
    #Add the lists of de-rotated coordinates to the dataframe
    dep_df['x_original'] = x_rot2
    dep_df['y_original'] = y_rot2
    
    dep_df.to_csv(
        'output_files/rotated_back.txt', index=False, sep=' ')

    #Shift the coordinates back to the centre of the image
    dep_df['x_original'] = dep_df['x_original'].apply(shift, shift= x_c)
    dep_df['y_original'] = dep_df['y_original'].apply(shift, shift= y_c)


    #Remove coordinate values outside the shape of the original image (negative 
    #values or values that are too large).
    df = dep_df.loc[
        (dep_df['x_original'] >= 0) & (dep_df['x_original'] <= image.shape[1])]

    df_final = df.loc[
        (dep_df['y_original'] >= 0) & (dep_df['y_original'] <= image.shape[0])]

    df_final.to_csv(
        'output_files/original.txt', index=False, sep=' ')

    
    #----------------------------------------------
    #Interpolate the fluxes from the original image
    #----------------------------------------------
    #Points defining the grid (the coordinate points)
    x = np.arange(0.5, image.shape[0], 1)
    y = np.arange(0.5, image.shape[1], 1)

    print(np.round(x, decimals=2))

    #Define an interpolating function from the data
    interp = RegularGridInterpolator(
        (x, y), image, method = 'cubic', bounds_error = False, fill_value=None)

    #Index this way round because arrays index rows then columns (x then y)
    points = np.array(df_final[['y_original','x_original']])

    df_final['interp_flux'] = interp(points)


    #Fluxes without interpolation (for comparison)
    fluxes = []

    for ind in df_final.index:
        x_index = df_final['x_original'][ind]
        y_index = df_final['y_original'][ind]
        x_index = int(x_index)
        y_index = int(y_index)
        fluxes.append(image[y_index][x_index])
    
    df_final['flux'] = fluxes

    df_final.to_csv(
        'output_files/fluxes.txt', index=False, sep=' ')

    
    #--------------------------------
    #Create final array and fits file
    #--------------------------------
    #create an empty array to store the new flux values in:
    deprojected = np.full((image.shape[0], image.shape[1]), np.nan)

    #Store the fluxes from df_final into the array at the location corresponding 
    #to the final coordinate values.
    for ind in df_final.index:
        x_index = df_final['x_final'][ind]
        y_index = df_final['y_final'][ind]
        x_index = int(x_index)
        y_index = int(y_index)
        deprojected[y_index][x_index] = df_final['interp_flux'][ind]

    #create a fits file of this array
    hdu = fits.PrimaryHDU(deprojected)
    hdu.writeto(
        'output_files/uphi_deprojected_interp_2017_zoomed.fits', overwrite=True)


    '''
    #PLOTTING
    #Plot the deprojected image
    fig, ax = plt.subplots()
    image = ax.imshow(
        deprojected, origin='lower', cmap ='plasma', interpolation = 'none')
    fig.colorbar(image, ax=ax)

    #Plot circle on the image for the deprojected disk (for test.fits)
    #circle = plt.Circle((50,50), 30, fill=False, color = 'white')
    #ax.add_patch(circle)
    plt.show()

    #Plot the original image
    fig2, ax2 = plt.subplots()
    image2 = ax2.imshow(
        qphi, origin='lower', cmap ='plasma', interpolation = 'none')
    fig2.colorbar(image2, ax=ax2)
    plt.show()
    '''
    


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


#Funciton remove nans and infs from image/array by replacing them with values 
#interpolated from the surrounding pixels
def remove_nans(array):
    x = np.arange(0, array.shape[1])
    y = np.arange(0, array.shape[0])
    
    #mask invalid values
    array = np.ma.masked_invalid(array)
    xx, yy = np.meshgrid(x, y)
    #get only the valid values
    x1 = xx[~array.mask]
    y1 = yy[~array.mask]
    newarr = array[~array.mask]

    #Return an array where the nans/infs are replaced with interpolated values
    array = griddata((x1, y1), newarr.ravel(), (xx, yy), method='cubic')

    return array


#funciton to linerly shift coordinate points by a value denoted by 'shift'
def shift(x, shift):
    return x + shift


#Function to project a circle to an ellipse by stetching y-coordinates
def project(y, angle):
    return y*(np.cos(np.radians(angle)))


if __name__=="__main__":
     main()