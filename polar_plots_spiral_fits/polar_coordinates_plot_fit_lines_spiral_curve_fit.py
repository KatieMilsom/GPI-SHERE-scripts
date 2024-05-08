#Code to de-project a map from cartesian to polar coordinates. The code produces a
#map of fluxes for position angle vs radius. The code fits an Archimedean spiral 
#to the arcs using 'curve fit' (same method as in the code 'spiral_curve_fit.py') 
#and plots the sprials on the cartesian and polar plot.

#The projected plane is on-sky coordinates - this script doesn't account for 
#inclination of the object.

#The code is based on Anna Laws demo_deproject code

#The code expects three command-line inputs: epoch, band, telescope

#The directory of the fits file to plot can be changed in the code.
#The code also expects directories for txt files with columns: angle, radius of peak
#flux of arc, error in angle, error in peak flux.

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.cm
import matplotlib
import sys
import csv

from astropy.io import fits
from scipy.optimize import curve_fit


def main():
    #Check the number of command-line inputs
    if len(sys.argv) != 4:
        sys.exit('Three command-line inputs required: epoch, band, telescope')

    #Set the font size for all plots
    matplotlib.rcParams['font.size'] = 10

    telescope = sys.argv[3]
    band = sys.argv[2]
    epoch = sys.argv[1]

    #Open the fits file data
    qphi = open_fits_file(f'../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/qphi_deprojected_interp_zoomed_scaled_norm_stacked_20_90.fits')
    cart_map = qphi

    #Find the image centre
    ycent=int(0.5*cart_map.shape[0])
    xcent=int(0.5*cart_map.shape[1])
    print(xcent,ycent)

    #find the pixel scale
    pix_scale = pixel_scale(telescope, band)    
    
    # Make deprojected map, radius vs position angle.
    # Position angle "start_pa" will be placed on the left of the polar plot:
    start_pa = 150  #Shift the start of the plot
    rmap, rads, angles = deproject_map(cart_map, xcent, ycent, start_pa = start_pa)
    angles = angles * 180.0/np.pi   # convert angles to degrees
    rads = rads * pix_scale       # convert radii to arcsec


    #------------------
    #Find best fit line
    #------------------
    #Add points plotting the radial position of the peak of the bright arcs vs angle
    #(on the polar plot)
    directory = '../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/radial_profiles/'
    angle1, peak1_radius, x_err1, y_err1 = open_txt(f'{directory}outer_arcs/peak1_position_vs_angle.txt')
    angle2, peak2_radius, x_err2, y_err2 = open_txt(f'{directory}outer_arcs/peak2_position_vs_angle.txt')

    #convert lists to arrays 
    angle1 = np.array(angle1)
    peak1_radius = np.array(peak1_radius)*0.001
    x_err1 = np.array(x_err1)
    y_err1 = np.array(y_err1)*0.001

    angle2 = np.array(angle2)
    peak2_radius = np.array(peak2_radius)*0.001
    x_err2 = np.array(x_err2)
    y_err2 = np.array(y_err2)*0.001

    #Find the archimedean spiral fit (for the polar plot)
    params1, _ = curve_fit(
        arc_function, np.radians(angle1), peak1_radius, sigma=y_err1)
    
    params2, _ = curve_fit(
        arc_function, np.radians(angle2), peak2_radius, sigma=y_err2)
    
    a1, b1 = params1
    a2, b2 = params2

    print(f'a1: {a1} \n b1: {b1}')
    print(f'a2: {a2} \n b2: {b2}')

    #Convert the archimdean spiral for the cartesian plot
    #Finding the coordinates for the spiral
    x1,y1 = arc_spiral(a1,b1,270,330)
    x2,y2 = arc_spiral(a2,b2,270,330)
    x3,y3 = arc_spiral(a1,b1,0,360)
    x4,y4 = arc_spiral(a2,b2,0,360)

    # Rotate the coordinates anticlockwise by 90 degrees so that zero starts at 
    # the top like in the qphi image
    x1_rot, y1_rot = rotate_90(x1,y1)
    x2_rot, y2_rot = rotate_90(x2,y2)
    x3_rot, y3_rot = rotate_90(x3,y3)
    x4_rot, y4_rot = rotate_90(x4,y4)


    #--------
    #Plotting
    #--------
    # Plot the cartesian and polar maps:
    fig = plt.figure()
    fig.set_figheight(5)
    fig.set_figwidth(12)
    gs  = fig.add_gridspec(1,3, wspace=0.5,hspace=0, width_ratios= [1,1,0.08])
    ax_cart = fig.add_subplot(gs[0,0])
    ax_pol = fig.add_subplot(gs[0,1])

    # Define cartesian map extent to values in arcsec:
    lim  = (int(qphi.shape[0]*0.5))*pix_scale
    cart_extent = [-lim-pix_scale,lim,-lim-pix_scale,lim]
    # Define polar map extent (default is array shape, useless here):
    pol_extent = [min(angles),max(angles),min(rads),max(rads)]

    # ---- Cartesian ----
    # These two maps should share the same colour scale by default
    # (they contain the same min and max value, just in different places).
    cax_cart = ax_cart.imshow(cart_map, origin='lower', clim = (0,0.7),
                            extent=cart_extent, cmap = 'plasma', interpolation = 'none', 
                            rasterized = True)
    
    #zoom in on the cartesian figure
    ax_cart.set_xlim(-1,1)
    ax_cart.set_ylim(-1,1)
    
    # Set "bad" colour (NaN or outside range) to the lowest value in the colour map
    #for the cartesian plot
    cax_cart.cmap.set_bad( matplotlib.cm.get_cmap('plasma')(0.0) )

    #  ---- Polar ----
    cax_pol = ax_pol.imshow(rmap,origin='lower', cmap='plasma', clim = (0,0.7),
                    extent=pol_extent, interpolation='none', rasterized= True)
    
    #set "bad" colout for the polar plot
    cax_pol.cmap.set_bad( matplotlib.cm.get_cmap('plasma')(0.0) )

    #cax = fig.add_axes([1, 0, 1, 1])
    fig.colorbar(cax_pol, cax=fig.add_subplot(gs[0,2]), label='Surface brightness')
    #plt.colorbar(cax_pol, label='Surface brightness', shrink = 0.8)

    # Update polar plot's aspect ratio to make it less squashed:
    ax_pol.set_aspect(  (390-180) /
                        (0.5-0.0925) )
    

    # ---- fit lines ----
    #ax_pol.scatter(angle1, peak1_radius, color = 'white', s=20, marker = 'x')
    ax_pol.errorbar(angle1,peak1_radius,yerr=y_err1,xerr=x_err1,fmt=",", color='white')
    ax_pol.plot(angle1, (a1*np.radians(angle1)+b1), color = 'white')

    #ax_pol.scatter(angle2, peak2_radius, color = 'white', s=20, marker = 'x')
    ax_pol.errorbar(angle2,peak2_radius,yerr=y_err2,xerr=x_err2,fmt=",", color='white')
    ax_pol.plot(angle2, (a2*np.radians(angle2)+b2), color = 'white')

    
    #Change the x-axis labels to be between 0 and 360 (otherwise the angles will be 
    #greater than 360 if start_pa != 0).
    #To get the ticks to be every 30 degrees
    ticks = (start_pa+np.arange(0.0,390,30))
    #To get the labels to be between 0 and 360
    labels = []
    for i in range(len(ticks)):
        if int(ticks[i]) >= 360:
            labels.append(ticks[i]-360)
        else:
            labels.append(ticks[i])
        
    #Only keep labels that are multiples of 90
    for i in range(len(labels)):
        if labels[i] % 90 != 0:
            labels[i] = ''

    ax_pol.set_xticks(ticks,labels)


    #Zoom in on the polarised plot
    ax_pol.set_xlim(180,390)
    ax_pol.set_ylim(0.0925,0.5)

    #figure labels
    ax_cart.set_xlabel(r'$\Delta \alpha \,$'+'('+r'$\prime\prime$'+')')
    ax_cart.set_ylabel(r'$\Delta \delta \,$'+'('+r'$\prime\prime$'+')')
    ax_pol.set_xlabel('Position angle (deg)')
    ax_pol.set_ylabel('Radius ('+r'$\prime\prime$'+')')

    #mask out the coronagraph
    corona = plt.Circle((0,0), 0.0925, color = 'gray')
    ax_cart.add_patch(corona)

    #plot the archimedean spiral on the cartesian plot
    ax_cart.plot(x1_rot,y1_rot, color='white')
    ax_cart.plot(x2_rot,y2_rot, color='white')
    ax_cart.plot(x3_rot,y3_rot, 'w--')
    ax_cart.plot(x4_rot,y4_rot, 'w--')

    #fig.tight_layout()
    plt.savefig(f'outputs/polar_coordinates_stacked_image_line.pdf', dpi=300)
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


#Function to open a txt file and return each column as a list
def open_txt(directory):
    col1 = []
    col2 = []
    col3 = []
    col4 = []
 
    with open(directory, 'r') as datafile:
        file = csv.reader(datafile, delimiter=' ')
        
        for rows in file:
            col1.append(float(rows[0]))
            col2.append(float(rows[1]))
            col3.append(float(rows[2]))
            col4.append(float(rows[3]))
        
    return col1, col2, col3, col4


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


#Function to find the indicies of the pixels at some distance r (minr <= r <= maxr)
#from the image centre.
def getmidvalues(xcent,ycent,maxr,minr=0.0):
    
    #sanity check
    if minr>maxr:
        print('getmidvalues: minr is greater than maxr')

    # Get grid of distances from centre pixel, r0 (units of pixels).
    # First get two 2D arrays of the right size. yy0 has rows of
    # -ycent,-(ycent-1),...,+(ycent-1),+ycent
    # and xx0 has columns of the same for xcent.
    xx0, yy0 = np.meshgrid(np.arange(-ycent,ycent),
                           np.arange(-xcent,xcent))

    # print('xx0.shape',xx0.shape)
    r0 = (yy0**2.0 + xx0**2.0)**0.5

    # Find coordinates xpix,ypix within allowed range of the centre:
    xpix, ypix = np.where( (r0<=maxr) & (r0>=minr))
    return xpix, ypix



def deproject_map(map, xcent, ycent, start_pa=0.0):
    """
    Convert map from x,y to radius,azimuth coordinates.

    --INPUTS:
    map  -- A map in cartesian x,y coords to transform to r,theta.
    --OPTIONAL:
    srat_pa -- An angle in degrees to place in the first column of RMAP.

    --OUTPUTS:
    rmap -- The transformed map in r,theta coordinates.
    rads -- List of sampled radii.
    angles -- List of sampled angles.
            Use rads and angles to plot rmap with the right extent.
    """

    # Generate sample points in a series of circles.
    # Points lie every degree around the way, and every pixel out the way.

    #max radius of the largest circle - distance from center to corner
    rmax    = (xcent**2.0 + ycent**2.0)**0.5 
    rads    = np.arange(0.0,rmax+1.0,1.0)                           #range of radii
    angles    = (start_pa+np.arange(0.0,360.0,1.0))*(np.pi/180.0)   #range of angles

    # Create empty map rmap to fill with values from MAP.
    rmap = np.full( (len(rads),len(angles)), np.NaN )
    for r in range(len(rads)):
        for a in range(len(angles)):
            # Find which x,y pixel this r,theta lies in, and keep the
            # central coordinate of this pixel.
            x = int(round( rads[r]*np.cos(angles[a]),0))
            y = int(round(-rads[r]*np.sin(angles[a]),0))
            # Add offset. x,y currently centered on (0,0) but we want them
            # to be centered on the centre coordinate of map.
            x += xcent
            y += ycent

            # If x or y is less than zero, it would use the coordinate
            # map[-x,-y] - giving a mirror image.
            # Instead set negative x,y so that the next "if" discards them.
            if x<0: x = map.shape[1]
            if y<0: y = map.shape[0]
            # Discard generated coordinates that lie outside the cartesian
            # image. Save other valid values to Rmap.
            if abs(x)<map.shape[1] and abs(y)<map.shape[0]:
                rmap[r,a] = map[x,y]
    return rmap, rads, angles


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
    x=(b+(a*theta))*np.cos(theta)
    y=(b+(a*theta))*np.sin(theta)

    return x,y

#Function for an archimedean spiral
def arc_function(theta, a, b):
    return a*theta+b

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


if __name__ == '__main__':
    main()
