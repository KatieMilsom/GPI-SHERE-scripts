#Code to plot azimuthal profiles on one plot.
#The code needs data for the azimuthal profiles from txt files with columns 
#(separated by spaces): angle, flux, error in y. 

#This code plots the azimuthal profiles: GPI epochs and SPHERE epochs

#Currently the directories for the txt files containing the data for the azimuthal
#profiles must be inout at the top of the code.

#Code needs to be in a directory with a folder titled  'outputs' in which it outputs
#the results.

import matplotlib.pyplot as plt
import numpy as np

import csv

def main():
    #GPI data
    gpi_directory = f'../../HD_139614/GPI_data/deprojected/method2_interp/azimuthal_profiles_scaled_images/bright_ring/'
    gpi_2017_angle, gpi_2017_flux, gpi_2017_sd = open_txt(
        f'{gpi_directory}azimuthal_profile_norm_2017_j_100_160_10.txt')
    gpi_2018_angle, gpi_2018_flux, gpi_2018_sd = open_txt(
        f'{gpi_directory}azimuthal_profile_norm_2018_h_100_160_10.txt')
    gpi_2019_angle, gpi_2019_flux, gpi_2019_sd = open_txt(
        f'{gpi_directory}azimuthal_profile_norm_2019_j_100_160_10.txt')
    
    #SPHERE data
    sphere_directory = f'../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/azimuthal_profiles/scaled_images/bright_ring/'
    sphere_2016_angle, sphere_2016_flux, sphere_2016_sd = open_txt(
        f'{sphere_directory}azimuthal_profile_norm_2016_j_100_160_10.txt')
    sphere_2017_angle, sphere_2017_flux, sphere_2017_sd = open_txt(
        f'{sphere_directory}azimuthal_profile_norm_2017_h_100_160_10.txt')
    sphere_2018_angle, sphere_2018_flux, sphere_2018_sd = open_txt(
        f'{sphere_directory}azimuthal_profile_norm_2018_j_100_160_10.txt')

    
    gpi_angles = [gpi_2017_angle, gpi_2018_angle, gpi_2019_angle]
    gpi_fluxes = [gpi_2017_flux, gpi_2018_flux, gpi_2019_flux]
    gpi_sd = [gpi_2017_sd, gpi_2018_sd, gpi_2019_sd]

    gpi_labels = ['GPI 2017', 'GPI 2018', 'GPI 2019']
    gpi_linestyle = ['--', '--', '--']
    gpi_color = ['#d62728', '#2ca02c', '#ff7f0e']
    
    sphere_angles = [sphere_2016_angle, sphere_2017_angle, sphere_2018_angle]
    sphere_fluxes = [sphere_2016_flux, sphere_2017_flux, sphere_2018_flux,]
    sphere_sd = [sphere_2016_sd, sphere_2017_sd, sphere_2018_sd]

    sphere_labels = ['SPHERE 2016', 'SPHERE 2017', 'SPHERE 2018']
    sphere_linestyle = ['-', '-', '-']
    sphere_color = ['#1f77b4', '#d62728', '#2ca02c']
    
    tot_angles = np.concatenate((sphere_angles, gpi_angles))
    tot_fluxes = np.concatenate((sphere_fluxes, gpi_fluxes))
    tot_labels = np.concatenate((sphere_labels, gpi_labels))
    tot_sd = np.concatenate((sphere_sd, gpi_sd))
    tot_linestyle = np.concatenate((sphere_linestyle, gpi_linestyle))
    tot_color = np.concatenate((sphere_color, gpi_color))


    #plot_shifted(sphere_angles, sphere_fluxes, sphere_labels)
    plot_shifted(tot_angles, tot_fluxes, tot_labels)

    plot_together(tot_angles, tot_fluxes, tot_sd, tot_labels, tot_linestyle, tot_color)



#Function to open a txt file and return each column as a list
def open_txt(directory):
    angle = []
    flux = []
    sd =[]
 
    with open(directory, 'r') as datafile:
        file = csv.reader(datafile, delimiter=' ')
        
        for rows in file:
            angle.append(float(rows[0]))
            flux.append(float(rows[1]))
            sd.append(float(rows[2]))
        
    return angle, flux, sd


#Function to plot the profiles on the same graph (at the same position) with a
#legend (lables).
def plot_together(angle, flux, sd, labels, linestyle, color):
    #plot with shaded error region
    for i in range(len(angle)):
        #plt.errorbar(angle[i], flux[i], sd[i], label=labels[i])
        plt.plot(angle[i], flux[i], label=labels[i], linestyle=linestyle[i], color=color[i])
        plt.fill_between(angle[i], flux[i]-sd[i], flux[i]+sd[i], alpha=0.3, color=color[i])

    plt.legend(loc="upper right")
    plt.xlabel('PA (\xb0)')
    plt.ylabel(r'Normalised surface brightness')
    plt.xlim(-60,360)
    plt.ylim(0,1.2)

    plt.savefig(
        f'outputs/azimuthal_profiles_100_160_10_errors.pdf')
    plt.show()

    #plot with no error bars
    for i in range(len(angle)):
        plt.plot(angle[i], flux[i], label=labels[i], linestyle=linestyle[i], color=color[i])

    plt.legend(loc="upper right")
    plt.xlabel('PA (\xb0)')
    plt.ylabel(r'Normalised surface brightness')
    plt.xlim(-60,360)
    plt.ylim(0,1.2)

    #plt.savefig(
        #f'outputs/azimuthal_profiles_100_160_10.pdf')
    plt.show()



#Function to plot the profiles on the same graph, but shifted (with a legend, no 
#error bars)
def plot_shifted(angle, flux, labels):
    for i in range(len(angle)):
        shift_flux = [f+(0.4*i) for f in flux[i]]

        plt.plot(angle[i], shift_flux, label=labels[i])

    plt.legend(loc="upper right")
    plt.xlabel('PA (\xb0)')
    plt.ylabel(r'Normalised surface brightness')
    plt.xlim(-60,360)

    #plt.savefig(
        #f'outputs/azimuthal_profiles_shifted_150_190.png')
    plt.show()


#Function to plot the profiles on the same graph, but shifted (with a legend, with 
#error bars)

def plot_shifted_errors(angle, flux, sd, labels):
    for i in range(len(angle)):
        shift_flux = [f+(0.4*i) for f in flux[i]]
        plt.errorbar(angle[i], shift_flux, sd[i], label=labels[i])

    plt.legend(loc="upper right")
    plt.xlabel('PA (\xb0)')
    plt.ylabel(r'Normalised flux')
    plt.xlim(-60,360)

    plt.savefig(
        f'outputs/azimuthal_profiles_shifted_errors.png')

    plt.show()



if __name__ == '__main__':
    main()