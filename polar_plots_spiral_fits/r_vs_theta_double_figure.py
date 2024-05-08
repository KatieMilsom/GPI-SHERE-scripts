#Code to plot two graphs of radius of peak flux of the arcs in HD139614 vs theta on 
#one figure. The code plots a best fit lines for the spiral models fit to the data 
#(logarthmic and Archimedean - see spiral_curve_fit.py). The code also calculates 
#the pitch angle of the spirals from these models. 

#The code expects directories for txt files with columns: angle, radius of peak flux
#of arc, error in angle, error in peak flux.

from scipy.optimize import curve_fit

import matplotlib.pyplot as plt
import numpy as np
import csv

def main():
    #Open txt files
    directory = '../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/radial_profiles/outer_arcs/'
    x1, y1, err_x1, err_y1 = open_txt(f'{directory}peak1_position_vs_angle.txt')
    x2, y2, err_x2, err_y2 = open_txt(f'{directory}peak2_position_vs_angle.txt')

    #Convert x and y values to arrays
    x1 = np.array(x1)
    y1 = np.array(y1)
    x2 = np.array(x2)
    y2 = np.array(y2)

    #---------------
    #Archimedean fit
    #---------------
    #use the curve fitting function to get the parameters (a and b) and the 
    #covariance. p0 are initial guesses for the parameters.
    params_arc_1, _ = curve_fit(
        arc_function, x1, y1, sigma=err_y1)
    params_arc_2, _ = curve_fit(
        arc_function, x2, y2, sigma=err_y2)
    
    a1, b1 = params_arc_1
    a2, b2 = params_arc_2

    #---------------
    #Logarithmic fit
    #---------------
    params_log_1, covs_log_1 = curve_fit(
        log_function, np.radians(x1), y1*0.001, sigma=err_y1)
    params_log_2, covs_log_2 = curve_fit(
        log_function, np.radians(x2), y2*0.001, sigma=err_y2)
    
    r_01, k1 = params_log_1
    r_02, k2 = params_log_2

    x1_log, y1_log = log_spiral_coords(r_01, k1, 270, 330)
    x2_log, y2_log = log_spiral_coords(r_02, k2, 270, 330)

    #-----------
    #pitch angle
    #-----------
    #Get the pitch angle from k from the logarithmic fit
    #to compute one standard deviation errors on the parameters
    err_log_1 = np.sqrt(np.diag(covs_log_1))
    r_01_err, k1_err = err_log_1

    err_log_2 = np.sqrt(np.diag(covs_log_2))
    r_02_err, k2_err = err_log_2

    #find the pitch angle from k (phi = arctan(k))
    pitch_angle1 = np.degrees(np.arctan(k1))
    upper_err1 = np.degrees(np.arctan(k1+k1_err)) - pitch_angle1
    lower_err1 = -np.degrees(np.arctan(k1-k1_err)) + pitch_angle1

    pitch_angle2 = np.degrees(np.arctan(k2))
    upper_err2 = np.degrees(np.arctan(k2+k2_err)) - pitch_angle2
    lower_err2 = -np.degrees(np.arctan(k2-k2_err)) + pitch_angle2

    print(f'peak 1 pitch angle: {pitch_angle1} degrees')
    print(f'errors in pitch_angle:  + {upper_err1}; - {lower_err1}')

    print(f'peak 2 pitch angle: {pitch_angle2} degrees')
    print(f'errors in pitch_angle:  + {upper_err2}; - {lower_err2}')


    #--------
    #Plotting
    #--------
    fig = plt.figure()
    fig.set_figheight(5)
    fig.set_figwidth(12)
    gs  = fig.add_gridspec(1,2, wspace=0.2,hspace=0, width_ratios= [1,1])
    #gs  = fig.add_gridspec(1,2, wspace=0.3, hspace=0)
    ax_peak1 = fig.add_subplot(gs[0,0])
    ax_peak2 = fig.add_subplot(gs[0,1])

    ax_peak2.errorbar(x2,y2,yerr=err_y2,xerr=err_x2,fmt="o")
    ax_peak2.plot(x2, a2*x2+b2, label='Archimedean')
    ax_peak2.plot(x2_log, y2_log, label='Logarithmic')

    ax_peak1.errorbar(x1,y1,yerr=err_y1,xerr=err_x1,fmt="o")
    ax_peak1.plot(x1, a1*x1+b1, label='Archimedean')
    ax_peak1.plot(x1_log, y1_log, label='Logarithmic')

    ax_peak1.legend(loc='lower right')
    ax_peak2.legend(loc='lower right')
    
    ax_peak1.set_xlabel('PA (\xb0)')
    ax_peak1.set_ylabel('Radial position of peak (mas)')

    ax_peak2.set_xlabel('PA (\xb0)')
    ax_peak2.set_ylabel('Radial position of peak (mas)')

    plt.savefig(f'outputs/logarithmic_vs_archimedean_graph_peaks_1_and_2.pdf', dpi=300)
    plt.show()



#Funciton to find the coordinates to plot the logarithmic spiral on an r vs theta
#graph. The function requires r_0, k, and the angle range over which to plot the 
#points.
def log_spiral_coords(r_0, k, a_lower, a_upper):
    theta = np.arange(np.radians(a_lower), np.radians(a_upper), np.radians(1))

    x_log = np.degrees(theta)
    y_log = (r_0 * np.exp(k*theta))*10**3

    return x_log, y_log

#Function for an archimedean spiral
def arc_function(theta, a, b):
    return a*theta+b

#Function for a logarithmic spiral
def log_function(theta, r_0, k):
    return r_0*np.exp(theta*k)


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

if __name__ == '__main__':
    main()