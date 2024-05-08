#Code to calculate chi squared for a linear/constant/logarithmic model (in the form 
#f(x) = ax+b / f(x) = c / f(x) = r_0*exp(k*x)) to test how good a fit is. The 
#parameters for each model and degrees of freedom must be changed in the code. The 
#x and f(x) values for the model can be input in a txt file.

import numpy as np
import csv

def main():
    #Import data points from a txt file
    directory = '../../HD_139614/SPHERE_data/deprojected_images/method2_interpolation/radial_profiles/outer_arcs/'
    x, y, err_x, err_y = open_txt(f'{directory}peak1_position_vs_angle.txt')

    #Calculate the model y values from the linear model
    # a=0.02876064
    # b=0.11587389
    # a =  0.01361021924376682
    # b = 0.3241305420029795
    # a =  0.02885798119293288
    # b = 0.23532319205341692
    # y_mod = linear_model(np.radians(x), a, b)

    # #For the constant model
    # c = 0.26330409
    # y_mod = constant_model(x, c)

    #For the logarithmic model
    r_0 = 0.1523573173081537
    k = 0.10656900362934835
    y_mod = log_model(np.radians(x), r_0, k)


    #Calculate chi squared
    print(y*0.001, y_mod)
    chi_sq = chi_squared(y*0.001, y_mod, sd=err_y*0.001)
    print(f'chi squared: {chi_sq}')

    #Calculte reduced chi squared using the formula for degrees of freedon: N-P
    #where N is the nunmber of data points and P is the number of fit parameters
    degf = 4
    red_chi_sq = chi_sq/degf
    print(f'reduced chi squared: {red_chi_sq}')


#Function to open a txt file and return each column as an array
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
        
    return np.array(col1), np.array(col2), np.array(col3), np.array(col4)


#Function that returns values for y from a linear model, given the data points, 
#x, and the constants (a and b) for the model.
def linear_model(x,a,b):
    return a*x + b

#Funciton that returns values for y from a 1D linear model (with the gradient set
#to zero).
def constant_model(x,c):
    return 0*x + c

def log_model(x,r_0, k):
    return r_0*np.exp(k*x)

#Function to calculate chi squared (including errors in y)
def chi_squared(y, y_mod, sd):
   return np.sum( ((y-y_mod)/sd)**2 )  



if __name__ == '__main__':
    main()