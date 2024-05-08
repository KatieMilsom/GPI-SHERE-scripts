#Code to fit data to a function using the SciPy curve_fit function.

#This code is written to fit different spirals to data (of r vs theta) to see if the
#data is spiral or circular in nature.

#In this code we are fitting the function for a:
#logarithmic spiral (r=r_0*e^{k*theta}) to the points r and theta. The curve fitting
#function will give us the parameters r_0 and k.

#Archimedean spiral (r=a*theta + b) to the points r and theta. The curve fitting
#function will give us the parameters a and b.

#Circle or constant radius (r=c) to the points r and theta. The curve fitting
#function will give us the parameter c.

#The code expects the directory for txt files with columns: angle, radius of peak 
#flux of arc, error in angle, error in peak flux to fit the models to. It could be 
#used for different data though.

from scipy.optimize import curve_fit

import numpy as np
import matplotlib.pyplot as plt
import csv

def main():
    #import x and y values (r and theta)
    directory = '../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/radial_profiles/outer_arcs/'
    x, y, err_x, err_y = open_txt(f'{directory}peak2_position_vs_angle_extra_points_discarded.txt')
    x = np.array(x)
    y = np.array(y)
    err_y = np.array(err_y)

    #convert theta values to radians from degrees
    x = np.radians(x)
    #convert r values to arcsec from mas
    y = y*0.001
    err_y = err_y*0.001

    #---------------
    #Logarithmic fit
    #---------------
    #use the curve fitting function to get the parameters (r_0 and k) and the 
    #covariance. p0 are initial guesses for the parameters.
    params_log, covs_log = curve_fit(
        log_function, x, y, sigma=err_y)
    
    r_0, k = params_log
    #to compute one standard deviation errors on the parameters
    err = np.sqrt(np.diag(covs_log))
    r_0_err, k_err = err

    print('Logarithmic fit:')
    print(f'r_0: {r_0} +/- {r_0_err}')
    print(f'k: {k} +/- {k_err}')

    #find the pitch angle from k (phi = arctan(k))
    pitch_angle = np.degrees(np.arctan(k))
    upper_err = np.degrees(np.arctan(k+k_err)) - pitch_angle
    lower_err = -np.degrees(np.arctan(k-k_err)) + pitch_angle

    print(f'pitch angle: {pitch_angle} degrees')
    print(f'errors in pitch_angle:  + {upper_err}; - {lower_err}')

    plt.errorbar(np.degrees(x),y,yerr=err_y,xerr=err_x,fmt="o")
    plt.plot(np.degrees(x), r_0*np.exp(x*k), label='Logarithmic Spiral')
    #plt.title('Logarithmic Spiral')
    #plt.show()
    

    #---------------
    #Archimedean fit
    #---------------
    #use the curve fitting function to get the parameters (a and b) and the 
    #covariance. p0 are initial guesses for the parameters.
    params_arc, covs_arc = curve_fit(
        arc_function, x, y, sigma=err_y)
    
    a, b = params_arc
    #to compute one standard deviation errors on the parameters
    err_arc = np.sqrt(np.diag(covs_arc))
    a_err, b_err = err_arc

    print('Archimedean fit:')
    print(f'a: {a} +/- {a_err}')
    print(f'b: {b} +/- {b_err}')
    #print('covariance:\n', covs)

    plt.errorbar(np.degrees(x),y,yerr=err_y,xerr=err_x,fmt="o")
    plt.plot(np.degrees(x), a*x+b, label='Archimedean Spiral')
    #plt.title('Archimedean Spiral')
    plt.legend(loc='upper left')
    plt.show()

    #------------
    #Constant fit
    #------------
    # #use the curve fitting function to get the parameter, const, and the 
    # #covariance. p0 are initial guesses for the parameters.
    # params_const, covs_const = curve_fit(
    #     const_funciton, x, y, sigma=err_y)
    
    # c = params_const

    # #to compute one standard deviation errors on the parameters
    # err_const = np.sqrt(np.diag(covs_const))
    # c_err = err_const

    # print('Constant fit:')
    # print(f'c: {c} +/- {c_err}')

    # plt.errorbar(np.degrees(x),y,yerr=err_y,xerr=err_x,fmt="o")
    # plt.plot(np.degrees(x), x*0 + c, label='Constant fit')
    # #plt.legend(loc='upper left')
    # plt.show()

    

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


#Function for a logarithmic spiral
def log_function(theta, r_0, k):
    return r_0*np.exp(theta*k)

#Function for an archimedean spiral
def arc_function(theta, a, b):
    return a*theta+b

def const_funciton(x, const):
    return x*0 + const

if __name__ == '__main__':
    main()