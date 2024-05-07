#code to plot two images of the stacked SPHERE data for HD139614 with one image 
#annotated with the main features of the disc. Labels are to be added later.

#This code is specifically written to annotate features in HD139614 including spiral
#parameters calculated from a previous code.

#The code outputs the image into a folder tilted 'outputs' in the same directory as
#this code.

#In the library imshow, 'clim' can be used to changed the colour bar range.

import numpy as np
import matplotlib.pyplot as plt
import matplotlib
import sys

from astropy.io import fits


def main():
    #Image parameters
    telescope = 'sphere'
    band = 'j'

    #Open the fits file data
    qphi = open_fits_file(f'../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/qphi_deprojected_interp_zoomed_scaled_norm_stacked_20_90.fits')
    cart_map = qphi

    #Find the image centre
    ycent=int(0.5*cart_map.shape[0])
    xcent=int(0.5*cart_map.shape[1])
    print(xcent,ycent)

    #find the pixel scale
    pix_scale = pixel_scale(telescope, band)

    #---Line for arcs---
    #Finding the coordinates for the arcs
    x1,y1 = arc_spiral(0.112,0.03,270,330)
    x2,y2 = arc_spiral(0.338,0.011,270,330)

    #Rotate the coordinates anticlockwise by 90 degrees so that zero starts at 
    #the top like in the qphi image
    x1_rot, y1_rot = rotate_90(x1,y1)
    x2_rot, y2_rot = rotate_90(x2,y2)

    #--------
    #Plotting
    #--------
    #set up the figure with two plots (blank and annotated)
    fig = plt.figure()
    fig.set_figheight(5)
    fig.set_figwidth(12)
    gs  = fig.add_gridspec(1,3, wspace=0.3,hspace=0, width_ratios= [1,1,0.08])
    ax_blank = fig.add_subplot(gs[0,0])
    ax_annotated = fig.add_subplot(gs[0,1])

    # Define map extent to values in arcsec:
    lim  = (int(qphi.shape[0]*0.5))*pix_scale
    extent = [-lim-pix_scale,lim,-lim-pix_scale,lim]


    #-----Plot balnk image-----
    blank_image = ax_blank.imshow(cart_map, origin='lower', clim = (0,0.7),
                            extent=extent, cmap = 'plasma', interpolation = 'none', 
                            rasterized = True)
    
    #zoom in on the figure
    ax_blank.set_xlim(-1,1)
    ax_blank.set_ylim(-1,1)

    #colour bar
    fig.colorbar(blank_image, cax=fig.add_subplot(gs[0,2]), label='Surface brightness')

    #figure labels
    ax_blank.set_xlabel(r'$\Delta \alpha \,$'+'('+r'$\prime\prime$'+')')
    ax_blank.set_ylabel(r'$\Delta \delta \,$'+'('+r'$\prime\prime$'+')')

    #mask out the coronagraph
    corona = plt.Circle((0,0), 0.0925, color = 'gray')
    ax_blank.add_patch(corona)


    #-----Plot annotated image-----
    annotated_image = ax_annotated.imshow(cart_map, origin='lower', clim = (0,0.7),
                            extent=extent, cmap = 'plasma', interpolation = 'none', 
                            rasterized = True)
    
    #zoom in on the figure
    ax_annotated.set_xlim(-1,1)
    ax_annotated.set_ylim(-1,1)

    #figure labels
    ax_annotated.set_xlabel(r'$\Delta \alpha \,$'+'('+r'$\prime\prime$'+')')

    #mask out the coronagraph
    corona = plt.Circle((0,0), 0.0925, color = 'gray')
    ax_annotated.add_patch(corona)

    #Plot line for arc 3
    arc3 = matplotlib.patches.Arc(
        (0,0), width=0.36, height=0.36, angle=90, theta1=190, theta2=270, color='white',linestyle=':', linewidth=1.5)
    ax_annotated.add_patch(arc3)

    #Plot lines for arcs 1 and 2
    ax_annotated.plot(x1_rot,y1_rot, color='white',linestyle = ':', linewidth=2)
    ax_annotated.plot(x2_rot,y2_rot, color='white',linestyle = ':', linewidth=2)
    
    #Create a shaded wedge over the shadow
    shadow = matplotlib.patches.Wedge((0,0),0.5, 90, 320, width=0.29, alpha =0.25, color='white')
    ax_annotated.add_patch(shadow)


    plt.savefig(f'outputs/annotated_figure.pdf', dpi=300)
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


#Function to return the x and y coordinates of an Archimedean spiral given the
#constants a and b, and the range of angles over which to plot the spiral.
#
#The formula for an Archimedean spiral is r = a + b*theta where a and b are 
#constants. In cartesian coordinates x = r*cos(theta) and y = r*sin(theta).
#(https://en.wikipedia.org/wiki/Archimedean_spiral)
def arc_spiral(a, b, a_lower, a_upper):
    #Create an array of thetas
    theta = np.arange(np.radians(a_lower), np.radians(a_upper), np.radians(1))

    #Get the x and y values
    x=(a+(b*theta))*np.cos(theta)
    y=(a+(b*theta))*np.sin(theta)

    return x,y


#Function to rotate coordinates anticlockwise by 90 degrees
def rotate_90(x,y):
    rot_matrix = np.array(((0, -1), (1, 0)))

    x_rot=[]
    y_rot=[]
    
    for i in range(len(x)):
        xy = np.array([x[i], y[i]])
        
        xy_rot = np.matmul(rot_matrix, xy)

        #add the de-rotated values to lists
        x_rot.append(xy_rot[0])
        y_rot.append(xy_rot[1])

    return x_rot, y_rot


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
