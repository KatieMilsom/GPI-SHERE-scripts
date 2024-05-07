#Code to plot line(s) at certain PA(s) over an image of a disk. The line starts
#from the centre of the image and is drawn outwards at an angle. 

#The directory of the fits file of the image of the disc must be changed at the top
#of the code. The epoch, telescope used, and band of the image must also be input.
#Finally, the angle(s) and length(s) of the line(s) must be input.

#The code outputs the image into a folder tilted 'outputs' in the same directory as
#this code.

#In the library imshow, 'clim' can be used to changed the colour bar range.

import matplotlib.pyplot as plt
import sys
import math

from astropy.io import fits

def main():
    #set parameters
    epoch = 'stacked'
    telescope = 'sphere'
    band = 'j'
    a1 = 210        #angles to plot
    a2 = 240
    len1 = 50       #Length of the line in pixels
    len2 = len1

    qphi = open_fits_file(
        f'../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/qphi_deprojected_interp_zoomed_scaled_norm_stacked_20_90.fits')


    #Determine pixel scale
    pix_scale = pixel_scale(telescope, band)

    #Determine the center of the image
    x_c = int(0.5*qphi.shape[1])
    y_c = int(0.5*qphi.shape[0])

    #correct the angles
    a1 = correct_angle(a1)
    a2 = correct_angle(a2)

    #Find the end points of the lines
    x1, y1 = end_coordinates(x_c, y_c, len1, a1)
    x2, y2 = end_coordinates(x_c, y_c, len2, a2)

    #--------
    #Plotting
    #--------
    fig, ax = plt.subplots()

    #Determine the limits so that the scale is in arcsec, not pixels
    #lim  = qphi.shape[0]*0.5*pix_scale
    #extent = [-lim,lim,-lim,lim]

    #plot image
    image = ax.imshow(qphi, origin='lower',clim=(0,0.7), cmap ='plasma', interpolation = 'none')
    #image = ax.imshow(qphi, extent=extent, origin='lower', cmap ='plasma', interpolation = 'none')

    #zoom in the figure by changing the axis limts
    ax.set_xlim(412,612)
    ax.set_ylim(412,612)

    #colour bar
    fig.colorbar(image, ax=ax)

    #Plot the lines
    ax.plot([x_c, x1], [y_c, y1], color = 'white')
    ax.plot([x_c, x2], [y_c, y2], color = 'white')

    plt.savefig(f'outputs/angle_{telescope}_{epoch}_{a1}_{a2}.png')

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

#Function to correct the angles so that 0 degrees is at 12 o'clock, rather than at
#3 o'clock
def correct_angle(angle):
    angle = angle + 90 
    return angle


#Function to find the end of a line (of a certain length) at an angle from the 
#centre
def end_coordinates(x_c, y_c, length, angle):
    endy = y_c + length * math.sin(math.radians(angle))
    endx = x_c + length * math.cos(math.radians(angle))
    return endx, endy


if __name__ == '__main__':
    main()