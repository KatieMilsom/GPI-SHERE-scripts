#Code to de-project a map from cartesian to polar coordinates. The code produces a
#map of fluxes for position angle vs radius. 

#The projected plane is on-sky coordinates - this script doesn't account for 
#inclination of the object.

#The code is based on Anna Laws' demo_deproject code

#The code expects three command-line inputs: epoch, band, telescope

#The directory for the fits file of the cartesian image of the disc can be changed
#at the top of the code.

#FOR AN IMPROVED VERSION OF THIS CODE SEE 
#'polar_coordinates_plot_fit_lines_spiral_cure_fit.py'

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.cm
import sys

from astropy.io import fits


def main():
    #Check the number of command-line inputs
    if len(sys.argv) != 4:
        sys.exit('Three command-line inputs required: epoch, band, telescope')

    telescope = sys.argv[3]
    band = sys.argv[2]
    epoch = sys.argv[1]

    #Open the fits file data
    qphi = open_fits_file(f'../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/qphi_deprojected_interp_zoomed_scaled_norm_stacked_20_90.fits')
    cart_map = qphi

    #Find the image centre
    ycent=int(0.5*cart_map.shape[0])
    xcent=int(0.5*cart_map.shape[1])

    #find the pixel scale
    pix_scale = pixel_scale(telescope, band)

    
    # Mask out the coronagraphic spot region.
    maxr = corona_radius(telescope,band)    #Find the radius of the coronagraph (pix)
    xpix,ypix = getmidvalues(xcent=xcent,ycent=ycent,maxr=maxr)    #Find the pixels in this radius
    cart_map[ypix,xpix]=np.NaN              #convert these pixels to NaN
    
    # Make deprojected map, radius vs position angle.
    # Position angle "start_pa" will be placed on the left of the polar plot:
    start_pa = 150  #Shift the start of the plot
    rmap, rads, angles = deproject_map(cart_map, xcent, ycent, start_pa = start_pa)
    angles = angles * 180.0/np.pi   # convert angles to degrees
    rads = rads * pix_scale       # convert radii to arcsec

    #create a fits file of the rmap
    #hdu = fits.PrimaryHDU(rmap)
    #hdu.writeto(f'polar_coordinates_map_{epoch}.fits', overwrite=True)

    #--------
    #Plotting
    #--------
    # Plot the cartesian and polar maps:
    fig, axs = plt.subplots(1,2,figsize=(10,4))
    ax_cart = axs[0]
    ax_pol  = axs[1]

    # Define cartesian map extent to values in arcsec:
    cart_extent = np.array([-xcent,xcent,-ycent,ycent])*pix_scale
    # Define polar map extent (default is array shape, useless here):
    pol_extent = [min(angles),max(angles),min(rads),max(rads)]

    # ---- Cartesian ----
    # These two maps should share the same colour scale by default
    # (they contain the same min and max value, just in different places).
    cax_cart = ax_cart.imshow(cart_map, origin='lower', clim = (0,1.5),
                            extent=cart_extent, cmap = 'plasma', interpolation = 'none')
    
    #zoom in on the cartesian figure
    ax_cart.set_xlim(-1,1)
    ax_cart.set_ylim(-1,1)
    
    # Set "bad" colour (NaN or outside range) to the lowest value in the colour map
    #for the cartesian plot
    cax_cart.cmap.set_bad( matplotlib.cm.get_cmap('plasma')(0.0) )


    #  ---- Polar ----
    cax_pol = ax_pol.imshow(rmap,origin='lower', cmap='plasma', clim = (0,1.5),
                    extent=pol_extent, interpolation='none')
    
    #set "bad" colout for the polar plot
    cax_pol.cmap.set_bad( matplotlib.cm.get_cmap('plasma')(0.0) )
    
    plt.colorbar(cax_pol, label='Surface brightness')

    # Update polar plot's aspect ratio to make it less squashed:
    ax_pol.set_aspect(  (390-180) /
                        (0.6-0) )
    
    #ax_pol.set_aspect(  (pol_extent[1]-pol_extent[0]) /
                    #(0.6-pol_extent[2]) )

    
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
    #ax_pol.set_xlim(0,360)
    ax_pol.set_xlim(180,390)
    ax_pol.set_ylim(0,0.6)


    #figure labels
    ax_cart.set_xlabel(r'$\Delta \alpha \,$'+'('+r'$\prime\prime$'+')')
    ax_cart.set_ylabel(r'$\Delta \delta \,$'+'('+r'$\prime\prime$'+')')
    ax_pol.set_xlabel('Position angle (deg)')
    ax_pol.set_ylabel('Radius ('+r'$\prime\prime$'+')')

    plt.savefig(f'outputs/polar_coordinates_stacked_image.png')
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


if __name__ == '__main__':
    main()
