#Code to plot multiple radial profiles on the same graph

import matplotlib.pyplot as plt
import numpy as np

import csv

def main():
    # directory = '../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/radial_profiles/outer_arcs/'
    # r1, f1, err1 = open_txt(f'{directory}radial_profile_norm_stacked_j_267_273_20.txt')
    # r2, f2, err2 = open_txt(f'{directory}radial_profile_norm_stacked_j_282_288_20.txt')
    # r3, f3, err3 = open_txt(f'{directory}radial_profile_norm_stacked_j_297_303_20.txt')
    # r4, f4, err4 = open_txt(f'{directory}radial_profile_norm_stacked_j_312_318_20.txt')
    # r5, f5, err5 = open_txt(f'{directory}radial_profile_norm_stacked_j_327_333_20.txt')

    # radii = np.array([r1, r2, r3, r4, r5])
    # fluxes = [f1, f2, f3, f4, f5]
    # errors = np.array([err1, err2, err3, err4, err5])
    # labels = ['270 degrees', '285 degrees', '300 degrees', '315 degrees', '330 degrees']

    # directory = '../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/radial_profiles/'
    # r1, f1, err1 = open_txt(f'{directory}radial_profile_stacked_scaled_bright_norm_j_20_90_30.txt')
    # r2, f2, err2 = open_txt(f'{directory}radial_profile_stacked_scaled_bright_norm_j_270_330_30.txt')
    # r3, f3, err3 = open_txt(f'{directory}radial_profile_stacked_scaled_bright_norm_j_210_240_30.txt')

    r1, f1, err1 = open_txt('../../HD_139614/model/radial_profiles/radial_profile_norm_model_j_20_90_30.txt')
    r2, f2, err2 = open_txt('../../HD_139614/model/radial_profiles/radial_profile_norm_model_h_20_90_30.txt')
    r3, f3, err3 = open_txt(
        '../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/radial_profiles/radial_profile_norm_stacked_scaled_j_20_90_30.txt')

    radii = np.array([r1, r2, r3])
    fluxes = [f1, f2, f3]
    errors = np.array([err1, err2, err3])
    labels = ['Model J band', 'Model H band', 'Observations']
    #labels = [u'Bright Ring (55\u00b0)', 'Arcs 1 and 2 (300\u00b0)', 'Arc 3 (225\u00b0)']

    plot_together(radii, fluxes, errors, labels)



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


#Function to plot the profiles on the same graph (at the same position) with a
#legend (lables).
def plot_together(radius, flux, sd, labels):
    #plot with shaded error region
    for i in range(len(radius)):
        plt.errorbar(radius[i]*12.263, flux[i], sd[i], label=labels[i])
        #plt.plot(radius[i]*12.263, flux[i], label=labels[i])
        #plt.fill_between(radius[i]*12.263, flux[i]-sd[i], flux[i]+sd[i], alpha=0.3)

    plt.legend(loc="upper right")
    plt.xlabel('Radius (mas)')
    plt.ylabel(r'Normalised flux')
    #plt.ylim(0,1.2)

    plt.savefig(
        f'outputs/radial_profiles_errors_model_vs_obs20_90_30.pdf')
    plt.show()

    #plot with no error bars
    for i in range(len(radius)):
        plt.plot(radius[i]*12.263, flux[i], label=labels[i])

    plt.legend(loc="upper right")
    plt.xlabel('Radius (mas)')
    plt.ylabel(r'Normalised flux')

    plt.savefig(
        f'outputs/radial_profiles_model_vs_obs_20_90_30.png')
    plt.show()


if __name__ == '__main__':
    main()