#Code to create a deprojected (face-on) image of an inclined disk. The code creates
#an empty image and transforms the coordinates of this image to the corresponding 
#positions in the orignal (inclined disk) image using the postion angle and 
#inclination of the disc. Then it uses the flux value from the new coordinates to 
#fill in the flux for the empty image. It works out which flux values in the 
#original image should correspond to the deprojected image using interpolation (it
#finds the flux in the original image from a non-integer coordinate value for the 
#pixel position). 

#This code works out the coordinate positions of the corners of the new image (by 
#transforming the coordinates from the old image). From these corners it can work 
#out the maximum x and y values in the new image so it knows what size to create the
#empty new image.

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
    qphi = open_fits_file(f'../../HD_139614/SPHERE_data/q_phi_stacked_image.fits')

    #For SPHERE data:
    x_c = 512       #disk centre x-coordinate
    y_c = 512       #disk centre y-coordinate
    pa = 186.5      #position angle from the semi-minor axis
    incl = 17.6     #Anle of inclination

    #For GPI data:
    #x_c = 140       #disk centre x-coordinate
    #y_c = 140       #disk centre y-coordinate
    #pa = 186.5      #position angle from the semi-minor axis
    #incl = 17.6     #Anle of inclination

    #OPTIONAL:
    #Crop images manually to remove nans round the edge
    #For GPI
    #qphi = qphi[65:215, 65:215]
    #x_c = int(0.5*qphi.shape[1])
    #y_c = int(0.5*qphi.shape[0])

    #print(f'Cropped image:\nSize: {qphi.shape}\nCentre: ({x_c},{y_c})')


    #parameters for the size of the final image
    x_max, y_max = image_size(qphi, x_c, y_c, pa, incl)

    x_c_dep = int(0.5*x_max)
    y_c_dep = int(0.5*y_max)

    print(
        f'x max:{int(x_max)}\ny max:{int(y_max)}\nimage centre:({x_c_dep}, {y_c_dep})')


    #remove nans and infs from the image
    #qphi = remove_nans(qphi)

    
    #Create a new file to store the coordinates for the deprojected image
    with open('output_files/deprojected.txt', 'w') as file:
        file.write('x_final y_final x y\n')

    #Add the coordinates to 'deprojected.txt'
    with open('output_files/deprojected.txt', 'a') as file:
        for x in range(int(x_max) + 1):
            for y in range(int(y_max) + 1):
                file.write(f'{x} {y} {x} {y}\n')

    #Store the data in deprojected.txt as a data-frame
    dep_df = pd.read_csv(
        'output_files/deprojected.txt', delimiter=' ')


    #-----------------------
    #Rotation of coordinates
    #-----------------------
    #Shift the coordinates to (0,0)
    dep_df['x'] = dep_df['x'].apply(shift, shift= -x_c_dep)
    dep_df['y'] = dep_df['y'].apply(shift, shift= -y_c_dep)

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


    dep_df.to_csv(
        'output_files/shifted_back.txt', index=False, sep=' ')


    #Remove coordinate values outside the shape of the original image (negative 
    #values or values that are too large).
    df = dep_df.loc[
        (dep_df['x_original'] >= 0) & (dep_df['x_original'] <= qphi.shape[1])]

    df_final = df.loc[
        (dep_df['y_original'] >= 0) & (dep_df['y_original'] <= qphi.shape[0])]

    df_final.to_csv(
        'output_files/original.txt', index=False, sep=' ')

    
    #----------------------------------------------
    #Interpolate the fluxes from the original image
    #----------------------------------------------
    #Points defining the grid (the coordinate points)
    x = np.arange(0.5, qphi.shape[0], 1)
    y = np.arange(0.5, qphi.shape[1], 1)

    print(np.round(x, decimals=2))

    #Define an interpolating function from the data
    interp = RegularGridInterpolator(
        (x, y), qphi, method = 'cubic', bounds_error = False, fill_value=None)

    #Index this way round because arrays index rows then columns (x then y)
    points = np.array(df_final[['y_original','x_original']])

    df_final['interp_flux'] = interp(points)

    
    #--------------------------------
    #Create final array and fits file
    #--------------------------------
    #create an empty array to store the new flux values in:
    deprojected = np.full((int(y_max) +1, int(x_max)+1), np.nan)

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
        'output_files/qphi_deprojected_interp_full_stacked.fits', overwrite=True)

    
    #PLOTTING
    #Plot deprojected image
    fig, ax = plt.subplots()
    image = ax.imshow(
        deprojected, origin='lower', cmap ='plasma', interpolation = 'none')
    fig.colorbar(image, ax=ax)

    #Plot circle on the image for the deprojected disk (for test.fits)
    #circle = plt.Circle((x_c_dep,y_c_dep), 30, fill=False, color = 'white')
    #ax.add_patch(circle)
    plt.show()

    #Plot original image
    fig2, ax2 = plt.subplots()
    image2 = ax2.imshow(qphi, origin='lower', cmap ='plasma', interpolation = 'none')
    fig2.colorbar(image2, ax=ax2)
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


#Function to work out y_max and x_max for the final image
#It will be the corners of the rectangle when rotated that stick out in the x and y
#direction the most. This code carries out the rotation and stretching on each of 
#the corner pixles to work out which ones stick out the most. The final image can 
#then be made this size and the centre of the image and the shifting determined by 
#this.
def image_size(og_image, x_c, y_c, pa, incl):
    #x and y coordinates for the corners 
    x_corner = [0, og_image.shape[0], og_image.shape[0], 0]
    y_corner = [0,0,og_image.shape[1], og_image.shape[1]]

    #Empty list for the transformed coordinates
    transformed_x = []
    transformed_y = []

    #Transform the corners from the original image to their positions in the final 
    #image.
    for i in range(len(x_corner)):
        x = x_corner[i]
        y = y_corner[i]

        #shift
        x = x - x_c
        y = y - y_c

        #rotate
        theta = np.radians(pa)
        c, s = np.cos(theta), np.sin(theta)
        rot_matrix = np.array(((c, s), (-s, c)))

        xy = np.array((int(x),int(y)))
        xy_rot = np.matmul(rot_matrix, xy)

        x = xy_rot[0]
        y = xy_rot[1]

        #Stretch
        y = y/(np.cos(np.radians(incl)))

        #rotate back
        theta = np.radians(pa)
        c, s = np.cos(theta), np.sin(theta)
        rot_matrix = np.array(((c, -s), (s, c)))

        xy = np.array((int(x),int(y)))
        xy_rot = np.matmul(rot_matrix, xy)

        x = xy_rot[0]
        y = xy_rot[1]

        transformed_x.append(x)
        transformed_y.append(y)

    #Maximum x and y coordinate once transformed
    x_max = max(transformed_x)
    y_max = max(transformed_y)

    #Difference between the maximum  transfromed coordinate and the original 
    #coordinate.
    x_diff = x_max - x_c
    y_diff = y_max - y_c

    #The difference must be added on twice to get the image size as it is added on 
    #both sides of the square. The centre of the image is then shifted by this 
    #differnce too.
    x_shift_max = og_image.shape[0] + (2*x_diff)
    y_shift_max = og_image.shape[1] + (2*y_diff)

    return x_shift_max, y_shift_max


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