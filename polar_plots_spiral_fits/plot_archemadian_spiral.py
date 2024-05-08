#Code to plot an archimedean spiral fit (r = a + b*theta) over the stacked SPHERE 
#image of HD139614 to see if the arcs have a spiral shape. The parameters a and b 
#for the spiral must be input into the code.

#The directory of the fits file over which to plot the spiral can be changed at the
#top of the code.

import numpy as np
import matplotlib.pyplot as plt
import sys

from astropy.io import fits


def main():
    #Image parameters
    telescope = 'sphere'
    band = 'j'

    #Spiral parameters (a and b)
    #Inner arc
    a_in = 0.112          
    b_in = 0.03
    #Outer arc
    a_out = 0.338          
    b_out = 0.011


    #Open the fits file data
    qphi = open_fits_file(f'../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/qphi_deprojected_interp_zoomed_scaled_norm_stacked_20_90.fits')
    cart_map = qphi

    #Find the image centre
    ycent=int(0.5*cart_map.shape[0])
    xcent=int(0.5*cart_map.shape[1])
    print(xcent,ycent)

    #find the pixel scale
    pix_scale = pixel_scale(telescope, band)

    #Finding the coordinates for the spiral
    #Over the arcs
    x1,y1 = arc_spiral(a_in,b_in,270,330)
    x2,y2 = arc_spiral(a_out,b_out,270,330)

    #Over 360 degrees of spiral
    x3,y3 = arc_spiral(a_in,b_in,0,360)
    x4,y4 = arc_spiral(a_out,b_out,0,360)

    #Rotate the coordinates anticlockwise by 90 degrees so that zero starts at 
    #the top like in the qphi image
    x1_rot, y1_rot = rotate_90(x1,y1)
    x2_rot, y2_rot = rotate_90(x2,y2)
    x3_rot, y3_rot = rotate_90(x3,y3)
    x4_rot, y4_rot = rotate_90(x4,y4)

    #--------
    #Plotting
    #--------
    fig, ax = plt.subplots()

    # Define map extent to values in arcsec:
    lim  = (int(qphi.shape[0]*0.5))*pix_scale
    cart_extent = [-lim-pix_scale,lim,-lim-pix_scale,lim]

    image = ax.imshow(cart_map, origin='lower', clim = (0,0.7),
                            extent=cart_extent, cmap = 'plasma', interpolation = 'none', 
                            rasterized = True)
    
    #zoom in on the figure
    ax.set_xlim(-1,1)
    ax.set_ylim(-1,1)

    #colour bar
    fig.colorbar(image, ax=ax)

    #figure labels
    ax.set_xlabel(r'$\Delta \alpha \,$'+'('+r'$\prime\prime$'+')')
    ax.set_ylabel(r'$\Delta \delta \,$'+'('+r'$\prime\prime$'+')')

    #mask out the coronagraph
    corona = plt.Circle((0,0), 0.0925, color = 'gray')
    ax.add_patch(corona)

    #Plot spirals
    plt.plot(x1_rot,y1_rot, color='white')
    plt.plot(x2_rot,y2_rot, color='white')
    #plt.plot(x3_rot,y3_rot, 'w--')
    #plt.plot(x4_rot,y4_rot, 'w--')

    plt.savefig(f'outputs/archimedean_spiral.pdf', dpi=300)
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