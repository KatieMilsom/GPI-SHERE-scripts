#Code to create an average radial profile from some radial profile plots
import csv

import numpy as np
import matplotlib.pyplot as plt

def main():
    directory = '../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/radial_profiles/find_bright_ring/'
    r1, f1, err1 = open_txt(f'{directory}radial_profile_stacked_j_0_24_20.txt')
    r2, f2, err2 = open_txt(f'{directory}radial_profile_stacked_j_24_48_20.txt')
    r3, f3, err3 = open_txt(f'{directory}radial_profile_stacked_j_48_72_20.txt')
    r4, f4, err4 = open_txt(f'{directory}radial_profile_stacked_j_72_96_20.txt')
    r5, f5, err5 = open_txt(f'{directory}radial_profile_stacked_j_96_120_20.txt')

    #sum the flux components of the lists
    total_flux = []
    for i in range(len(r1)):
        total_flux.append(f1[i]+f2[i]+f3[i]+f4[i]+f5[i])    

    #Find the average flux
    av_flux = []
    for i in range(len(total_flux)):
        av_flux.append(total_flux[i]/sum(total_flux))

    #normalise the the maximum
    norm = np.nanmax(av_flux)
    av_flux_norm = av_flux/norm
    

    #Save this data to a txt file - can be used for plotting outside of this code
    with open(f'outputs/radial_profiles_averaged.txt', 'w') as file:
        file.close()

    with open(f'outputs/radial_profiles_averaged.txt', 'a') as file:
        for i in range(len(av_flux)):
            file.write(f'{r1[i]} {av_flux_norm[i]}\n')


    #Convert r to mas from pixels
    for i in range(len(r1)):
        r1[i] = r1[i]*12.263

    #plot the profile
    plt.plot(r1, av_flux_norm, color='blue')
    plt.xlabel('Radius (mas)')
    plt.ylabel(r'Normalised flux')

    plt.savefig(f'outputs/radial_profiles_averaged.png')
    plt.show()


#Function to open a txt file and return each column as a list
def open_txt(directory):
    radius = []
    flux = []
    error =[]
 
    with open(directory, 'r') as datafile:
        file = csv.reader(datafile, delimiter=' ')
        
        for rows in file:
            radius.append(float(rows[0]))
            flux.append(float(rows[1]))
            error.append(float(rows[2]))
        
    return radius, flux, error


if __name__ == '__main__':
    main()