#Code to plot multiple images to create one big subpllot in a landscape format.

#This code is specifically written to plot the GPI and SHPERE epochs for HD139617 on
#one plot.

#In the library imshow, 'clim' can be used to changed the colour bar range.

import matplotlib.pyplot as plt
import matplotlib.lines as lines

from astropy.io import fits


def main():

    #open fits files
    directory_gpi = '../../HD_139614/gpi_data/deprojected/method2_interp/'
    gpi_2017 = open_fits_file(
        f'{directory_gpi}qphi_deprojected_interp_zoomed_scaled_norm_2017_20_90.fits')
    gpi_2018 = open_fits_file(
        f'{directory_gpi}qphi_deprojected_interp_zoomed_scaled_norm_2018_20_90.fits')
    gpi_2019 = open_fits_file(
        f'{directory_gpi}qphi_deprojected_interp_zoomed_scaled_norm_2019_20_90.fits')
    
    directory_sphere = '../../HD_139614/sphere_data/deprojected_images/method2_interpolation/'
    sphere_2016 = open_fits_file(
        f'{directory_sphere}qphi_deprojected_interp_zoomed_scaled_norm_2016_20_90.fits')
    sphere_2017 = open_fits_file(
        f'{directory_sphere}qphi_deprojected_interp_zoomed_scaled_norm_2017_20_90.fits')
    sphere_2018 = open_fits_file(
        f'{directory_sphere}qphi_deprojected_interp_zoomed_scaled_norm_2018_20_90.fits')
    

    #-----------
    #Create plot
    #-----------
    #Create grid for subplots
    
    fig = plt.figure()
    fig.set_figheight(5.9)
    fig.set_figwidth(9)
    gs  = fig.add_gridspec(2,4, wspace=0, hspace=0, width_ratios= [1,1,1,0.08])
    ax1 = fig.add_subplot(gs[0,0])
    ax2 = fig.add_subplot(gs[0,1])
    ax3 = fig.add_subplot(gs[0,2])
    ax4 = fig.add_subplot(gs[1,0])
    ax5 = fig.add_subplot(gs[1,1])
    ax6 = fig.add_subplot(gs[1,2])


    #Lists of axis
    axs_sphere = [ax1, ax2, ax3]
    axs_gpi = [ax4, ax5, ax6]

    #Lists of images
    image_sphere = [sphere_2016, sphere_2017, sphere_2018]
    image_gpi = [gpi_2017, gpi_2018, gpi_2019]

    #list of all plotted images
    gpi_plotted = []
    sphere_plotted = []

    #-------------
    #Plot GPI data
    #-------------
    gpi_yr = 2017
    gpi_band = ['J', 'H', 'J']
    gpi_corona_r = [0.085,0.113,0.085]


    for i in range(len(axs_gpi)):
        #Change the axis label to RA and Dec rather than pixles (using 'extent')
        pixel_scale = 0.01414   #GPI
        lim  = image_gpi[i].shape[0]*0.5*pixel_scale
        print(image_gpi[i].shape[0]*0.5)
        #extent = [-lim,lim,-lim,lim]
        extent = [-lim-pixel_scale,lim,-lim-pixel_scale,lim]
                
        #plot image
        image = axs_gpi[i].imshow(image_gpi[i], clim=(0,0.7), extent=extent, origin='lower', cmap ='plasma', interpolation = 'none', rasterized = True)
        gpi_plotted.append(image)

        #zoom in the figure by changing the axis limts
        axs_gpi[i].set_xlim(-1,1)
        axs_gpi[i].set_ylim(-1,1)

        #Add label
        fig_label = axs_gpi[i].text(-0.9,0.75, f'GPI {gpi_yr + i} {gpi_band[i]}', color= 'black', fontweight='semibold')
        fig_label.set_bbox(dict(color='white', alpha=0.7))

        #Add coronagraphic spot
        corona = plt.Circle((0,0), gpi_corona_r[i], color = 'gray')
        axs_gpi[i].add_patch(corona)


    #----------------
    #Plot SPHERE data
    #----------------
    #Sphere pixel scale (j,h,j)
    sphere_pixel = [0.012263,0.012251,0.012263]
    sphere_band = ['J', 'H', 'J']
    sphere_yr = 2016

    for i in range(len(axs_sphere)):
        #Change the axis label to RA and Dec rather than pixles (using 'extent')
        lim  = image_sphere[i].shape[0]*0.5*sphere_pixel[i]
        print(image_sphere[i].shape[0]*0.5)
        extent = [-lim-pixel_scale,lim,-lim-pixel_scale,lim]
        
        #plot image
        #image = axs_sphere[i].imshow(image_sphere[i], clim=(0.0,0.6), extent=extent, origin='lower', cmap ='plasma', interpolation = 'none', aspect='auto')
        image = axs_sphere[i].imshow(image_sphere[i], clim=(0,0.7), extent=extent, origin='lower', cmap ='plasma', interpolation = 'none', rasterized = True)
        sphere_plotted.append(image)

        #zoom in the figure by changing the axis limts
        axs_sphere[i].set_xlim(-1,1)
        axs_sphere[i].set_ylim(-1,1)

        #Add label
        fig_label = axs_sphere[i].text(-0.9,0.75, f'SPHERE {sphere_yr + i} {sphere_band[i]}', color= 'black', fontweight = 'semibold')
        fig_label.set_bbox(dict(color='white', alpha=0.7))

        #Add coronagraphic spot
        corona = plt.Circle((0,0), 0.093, color = 'gray')
        axs_sphere[i].add_patch(corona)

        
    #-----------
    #Add to plot
    #-----------
    #axis labels
    unit = r'$\prime\prime$'    #Unit for axis labels
    
    #x label
    axs_gpi[1].set_xlabel(r'$\Delta \alpha \,$'+'('+unit+')', fontsize=10)

    #y label
    axs_sphere[0].set_ylabel(r'$\Delta \delta \,$'+'('+unit+')', fontsize=12)
    axs_gpi[0].set_ylabel(r'$\Delta \delta \,$'+'('+unit+')', fontsize=12)

    #colour bars
    fig.colorbar(sphere_plotted[0], cax=fig.add_subplot(gs[:,3]), label='Surface brightness')

    #Scale bar
    axs_gpi[0].add_artist(lines.Line2D([-0.75, -0.376], [-0.8, -0.8], color='white', linewidth = 3))
    axs_gpi[0].text(-0.75,-0.73, f'50 AU', color= 'white', fontweight = 'semibold')

    #Make so that the axis labels are only on the outdside axis
    for ax in fig.get_axes():
        ax.label_outer()

    #place x ticks
    tick_positions = [-1,-0.75,-0.5,-0.25,0,0.25,0.5,0.75,1]
    ax4.set_xticks(tick_positions)
    ax5.set_xticks(tick_positions)
    ax6.set_xticks(tick_positions)

    #Get tick labels
    ax1_y_labels = ax1.get_yaxis().get_ticklabels()
    ax4_y_labels = ax4.get_yaxis().get_ticklabels()
    ax4_x_labels = ax4.get_xaxis().get_ticklabels()
    ax5_x_labels = ax5.get_xaxis().get_ticklabels()
    ax6_x_labels = ax6.get_xaxis().get_ticklabels()

    #stop overlapping tick labels y-axis
    remove = [0,1,3,5,7]
    remove_end = [1,3,5,7]
    for i in range(len(remove)):
        #stop overlapping tick labels y-axis
        ax1_y_labels[remove[i]].set_visible(False)
        #Stop overlapping tick labels x-axis
        ax5_x_labels[remove[i]].set_visible(False)
        ax6_x_labels[remove[i]].set_visible(False)

    for i in range(len(remove_end)):
        ax4_y_labels[remove_end[i]].set_visible(False)
        ax4_x_labels[remove_end[i]].set_visible(False)


    #Remove y-ticks for colum 1
    ax2.set_yticks([])
    ax3.set_yticks([])
    ax5.set_yticks([])
    ax6.set_yticks([])

    #Remove xticks for rows 0, 1
    ax1.set_xticks([])
    ax2.set_xticks([])
    ax3.set_xticks([])


    plt.savefig('outputs/qphi_deprojected_scaled_normalised_landscape.pdf', dpi=300)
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



if __name__=='__main__':
    main()