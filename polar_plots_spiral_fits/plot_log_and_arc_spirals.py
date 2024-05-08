#Code to create a figure showing both the logarithmic spiral (r = r_0*exp(k*x)) and
#the Archimedean spiral (r = a + b*theta) plotted over the stacked SPHERE data for 
#HD139614 on the same plot as two different images.

#Spiral parameters (a,b,r_0,k) can be changed at the top of the code.
#The directory of the fits file over which to plot the spiral can be changed at the
#top of the code.

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.cm
import sys

from astropy.io import fits


def main():
    #Image parameters
    telescope = 'sphere'
    band = 'j'

    #Open the fits file data
    qphi = open_fits_file(f'../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/qphi_deprojected_interp_zoomed_scaled_norm_stacked_20_90.fits')

    #find the pixel scale
    pix_scale = pixel_scale(telescope, band)

    #Logarithmic spiral parameters
    #inner arc
    r0_in = 0.112
    k_in = 0.166
    #outer arc
    r0_out = 0.338
    k_out = 0.030

    #Archimdean spiral parameters
    #Inner arc
    a_in = 0.112          
    b_in = 0.03
    #Outer arc
    a_out = 0.338          
    b_out = 0.011


    #------------------
    #Logarithmic spiral
    #------------------
    #Finding the coordinates for the spiral
    #Over the arcs
    x_log1,y_log1 = log_spiral(r0_in,k_in,270,330)
    x_log2,y_log2 = log_spiral(r0_out,k_out,270,330)

    #over 360 degrees
    x_log3,y_log3 = log_spiral(r0_in,k_in,0,360)
    x_log4,y_log4 = log_spiral(r0_out,k_out,0,360)

    #Rotate the coordinates anticlockwise by 90 degrees so that zero starts at 
    #the top like in the qphi image
    x_log1_rot, y_log1_rot = rotate_90(x_log1,y_log1)
    x_log2_rot, y_log2_rot = rotate_90(x_log2,y_log2)
    x_log3_rot, y_log3_rot = rotate_90(x_log3,y_log3)
    x_log4_rot, y_log4_rot = rotate_90(x_log4,y_log4)


    #------------------
    #Archimedean spiral
    #------------------
    #Finding the coordinates for the spiral
    x_arc1,y_arc1 = arc_spiral(a_in,b_in,270,330)
    x_arc2,y_arc2 = arc_spiral(a_out,b_out,270,330)

    x_arc3,y_arc3 = arc_spiral(a_in,b_in,0,360)
    x_arc4,y_arc4 = arc_spiral(a_out,b_out,0,360)

    #Rotate the coordinates anticlockwise by 90 degrees so that zero starts at 
    #the top like in the qphi image
    x_arc1_rot, y_arc1_rot = rotate_90(x_arc1,y_arc1)
    x_arc2_rot, y_arc2_rot = rotate_90(x_arc2,y_arc2)
    x_arc3_rot, y_arc3_rot = rotate_90(x_arc3,y_arc3)
    x_arc4_rot, y_arc4_rot = rotate_90(x_arc4,y_arc4)


    #--------
    #Plotting
    #--------
    fig = plt.figure()
    fig.set_figheight(5)
    fig.set_figwidth(12)
    gs  = fig.add_gridspec(1,3, wspace=0.3,hspace=0, width_ratios= [1,1,0.08])
    ax_log = fig.add_subplot(gs[0,0])
    ax_arc = fig.add_subplot(gs[0,1])

    # Define cartesian map extent to values in arcsec:
    lim  = (int(qphi.shape[0]*0.5))*pix_scale
    extent = [-lim-pix_scale,lim,-lim-pix_scale,lim]

    # ---- Logarithmic ----
    cax_log = ax_log.imshow(qphi, origin='lower', clim = (0,0.7),
                            extent=extent, cmap = 'plasma', interpolation = 'none', 
                            rasterized = True)
    
    #zoom in on the cartesian figure
    ax_log.set_xlim(-1,1)
    ax_log.set_ylim(-1,1)
    
    # Set "bad" colour (NaN or outside range) to the lowest value in the colour map
    #for the cartesian plot
    cax_log.cmap.set_bad( matplotlib.cm.get_cmap('plasma')(0.0) )

    #  ---- Archimedean ----
    cax_arc = ax_arc.imshow(qphi, origin='lower', clim = (0,0.7),
                            extent=extent, cmap = 'plasma', interpolation = 'none', 
                            rasterized = True)
    
    #zoom in on the cartesian figure
    ax_arc.set_xlim(-1,1)
    ax_arc.set_ylim(-1,1)
    
    # Set "bad" colour (NaN or outside range) to the lowest value in the colour map
    #for the cartesian plot
    cax_arc.cmap.set_bad( matplotlib.cm.get_cmap('plasma')(0.0) )

    #cax = fig.add_axes([1, 0, 1, 1])
    fig.colorbar(cax_log, cax=fig.add_subplot(gs[0,2]), label='Surface brightness')
    #plt.colorbar(cax_pol, label='Surface brightness', shrink = 0.8)

    # ---- Fit spirals ----
    #Logarithmic
    ax_log.plot(x_log1_rot,y_log1_rot, color='white')
    ax_log.plot(x_log2_rot,y_log2_rot, color='white')
    #ax_log.plot(x_log3_rot,y_log3_rot, 'w--')
    #ax_log.plot(x_log4_rot,y_log4_rot, 'w--')

    #Archimedean
    ax_arc.plot(x_arc1_rot,y_arc1_rot, color='white')
    ax_arc.plot(x_arc2_rot,y_arc2_rot, color='white')
    #ax_arc.plot(x_arc3_rot,y_arc3_rot, 'w--')
    #ax_arc.plot(x_arc4_rot,y_arc4_rot, 'w--')



    #figure labels
    ax_log.set_xlabel(r'$\Delta \alpha \,$'+'('+r'$\prime\prime$'+')')
    ax_log.set_ylabel(r'$\Delta \delta \,$'+'('+r'$\prime\prime$'+')')
    ax_arc.set_xlabel(r'$\Delta \alpha \,$'+'('+r'$\prime\prime$'+')')
    ax_arc.set_ylabel(r'$\Delta \delta \,$'+'('+r'$\prime\prime$'+')')

    #mask out the coronagraph
    corona_log = plt.Circle((0,0), 0.0925, color = 'gray')
    corona_arc = plt.Circle((0,0), 0.0925, color = 'gray')
    ax_log.add_patch(corona_log)
    ax_arc.add_patch(corona_arc)

    plt.savefig(f'log_arc_spiral.pdf', dpi=300)
    plt.show()

#---------
#Functions
#---------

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


#Function to return the x and y coordinates of a logarithmic spiral given the
#constant r_0, k (related to the pitch angle), and the range of angles to plot
#the spiral.
#
#The formula for a logarithmic spiral is r = r_0 e^(k*theta) where r_0 and k are 
#constants. The pitch angle is given by arctan(k). In cartesian coordinates 
#x = r_0 e^(k*theta) cos(theta) and y = r_0 e^(k*theta) sin(theta).
#(https://en.wikipedia.org/wiki/Logarithmic_spiral)
def log_spiral(r_0, k, a_lower, a_upper):
    #Create an array of thetas
    theta = np.arange(np.radians(a_lower), np.radians(a_upper), np.radians(1))

    #Get the x and y values
    x = r_0 * np.exp(k*theta) * np.cos(theta)
    y = r_0 * np.exp(k*theta) * np.sin(theta)

    return x,y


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