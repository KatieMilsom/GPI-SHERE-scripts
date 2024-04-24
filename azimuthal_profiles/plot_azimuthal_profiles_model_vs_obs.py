#Code to plot azimuthal profiles on one plot.
#The code needs data for the azimuthal profiles from txt files with columns 
#(separated by spaces): angle, flux, error in y. 

#This code plots the azimuthal profiles: the model versus the observations

#Currently the directories for the txt files containing the data for the azimuthal
#profiles must be inout at the top of the code.

#Code needs to be in a directory with a folder titled  'outputs' in which it outputs
#the results.

import matplotlib.pyplot as plt
import numpy as np

import csv

def main():
    

    model_j_angle, model_j_flux, model_j_sd = open_txt(
        '../../HD_139614/model/azimuthal_profiles/azimuthal_profile_norm_model_j_100_160_20.txt')
        
    model_h_angle, model_h_flux, model_h_sd = open_txt(
        '../../HD_139614/model/azimuthal_profiles/azimuthal_profile_norm_model_h_100_160_20.txt')
        
    obs_angle, obs_flux, obs_sd = open_txt(
        '../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/azimuthal_profiles/scaled_images/bright_ring/azimuthal_profile_norm_stacked_j_100_160_20.txt')

        
    tot_angles = [model_j_angle, model_h_angle, obs_angle]
    tot_fluxes = [model_j_flux, model_h_flux, obs_flux]
    tot_labels = ['Model J band', 'Model H band', 'Observations']
    tot_sd = [model_j_sd, model_h_sd, obs_sd]

    plot_together(np.array(tot_angles), np.array(tot_fluxes), np.array(tot_sd), tot_labels)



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
def plot_together(angle, flux, sd, labels):
    #plot with shaded error region
    for i in range(len(angle)):
        #plt.errorbar(angle[i], flux[i], sd[i], label=labels[i])
        plt.plot(angle[i], flux[i], label=labels[i])
        plt.fill_between(angle[i], flux[i]-sd[i], flux[i]+sd[i], alpha=0.3)

    plt.legend(loc="upper right")
    plt.xlabel('PA (\xb0)')
    plt.ylabel(r'Normalised flux')
    plt.xlim(-60,360)

    plt.savefig(
        f'outputs/azimuthal_profiles_model_vs_obs_errors.pdf')
    plt.show()

    #plot with no error bars
    for i in range(len(angle)):
        plt.plot(angle[i], flux[i], label=labels[i])

    plt.legend(loc="upper right")
    plt.xlabel('PA (\xb0)')
    plt.ylabel(r'Normalised flux')
    plt.xlim(-60,360)

    plt.savefig(
        f'outputs/azimuthal_profiles_model_vs_obs.png')
    plt.show()



#Function to plot the profiles on the same graph, but shifted (with a legend, no 
#error bars)
def plot_shifted(angle, flux, labels, bin):
    for i in range(len(angle)):
        shift_flux = [f+(0.4*i) for f in flux[i]]

        plt.plot(angle[i], shift_flux, label=labels[i])

    plt.legend(loc="upper right")
    plt.xlabel('PA (\xb0)')
    plt.ylabel(r'Normalised flux')
    plt.xlim(-60,360)

    plt.savefig(
        f'outputs/azimuthal_profiles_shifted_{bin}.png')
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