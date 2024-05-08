#Code to find the centre of a peak using d_bar = (sum(f*d)/sum(f)) where d_bar is 
#the centre of the peak, d is the distance along the axis and f is the flux at that
#distance.

#The code expects an input txt file with columns: distance (d), flux (f), error in 
#flux.

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

import sys
import csv

def main():
    pix_scale = 14.14
    #Parameters - the bounds so that we know which section of the graph the peak is
    #in. These are the d-values which correspond to the upper and lower bound 
    #containing the peak
    lower = 21.23055162659123 #Lower bound for slice
    upper = 23.385195662423385   #Upper bound for slice

    #The directory of the txt file to be read
    directory = '../../HD_139614/GPI_data/deprojected/method2_interp/radial_profiles/'

    #Obtain the columns from the txt file as lists
    d, f, error = open_txt(f'{directory}radial_profile_norm_2019_j_327_333_30.txt')

    #Take a slice of the graph containing the peak
    index1 = d.index(lower)
    index2 = d.index(upper)

    d = d[index1: index2+1]
    f = f[index1: index2+1]
    error = error[index1: index2+1]

    #Replace nans in the error file with 0s
    error = np.array(error)
    error[np.isnan(error)] = 0

    #normalise
    #norm = np.max(f)
    #f = np.array(f)/norm
    #error = np.array(error)/norm

    #Find the peak
    max, max_error = find_max(d,f,error)
    print(f'max: {max} pixels; {max*pix_scale} mas')
    print(f'error in max: {max_error} pixels; {max_error*pix_scale} mas')

    #print(f'min: {min}, max: {max}')
    #print(f'{max} +/- {min-max}')

    plt.plot(np.array(d)*pix_scale, f, color='blue')
    plt.axvline(x = max*pix_scale, color = 'r', linestyle = '-')
    plt.xlabel('Radius')
    plt.ylabel(r'Normalised flux')
    plt.savefig('peak_of_graph.png')
    plt.show()


    #Create a new file to store the sliced graph
    with open('./sliced_graph.txt', 'w') as file:
        file.write('x y err\n')

    #Add the coordinates, phi and r to the file 'coordinates'
    with open('sliced_graph.txt', 'a') as file:
        for i in range(len(d)):
            file.write(f'{d[i]} {f[i]} {error[i]}\n')


#Function to open a txt file and return each column as a list
def open_txt(directory):
    col1 = []
    col2 = []
    col3 =[]
 
    with open(directory, 'r') as datafile:
        file = csv.reader(datafile, delimiter=' ')
        
        for rows in file:
            col1.append(float(rows[0]))
            col2.append(float(rows[1]))
            col3.append(float(rows[2]))
        
    return col1, col2, col3


#Funciton to find the maximum of a peak using d_bar = (sum(f*d)/sum(f)) where d_bar 
#is the centre of the peak, d is the distance along the axis and f is the flux at 
#that distance.
def find_max(d,f,err_f):
    #sum fd
    sum_fd = 0
    for i in range(len(d)):
        sum_fd = sum_fd + (f[i]*d[i])

    #sum f 
    sum_f = sum(f)

    #find d_bar
    d_bar = sum_fd/sum_f

    #------
    #Errors
    #------
    err_d = 0.6     #in pixels
    #err_d = 3

    #Find the error in the sum of f:
    err_sum_f = 0
    for i in range(len(err_f)):
        err_sum_f = err_sum_f + (err_f[i])**2
    
    err_sum_f = (err_sum_f)**0.5

    #Find the error in the sum of fd:
    err_sum_fd = 0
    for i in range(len(err_f)):
        err_sum_fd = err_sum_fd + (d[i]*err_f[i])**2 + (f[i]*err_d)**2
        #err_sum_fd = err_sum_fd + (d[i]*err_f[i])**2

    err_sum_fd = (err_sum_fd)**0.5

    #Find the error in d_bar (= sum_fd/sum_f)
    err_d_bar = (
        ((1/sum_f)*err_sum_fd)**2 + ((sum_fd/(sum_f**2))*err_sum_f)**2)**0.5
    
    return d_bar, err_d_bar

#Funciton to find the minimum of a peak
def find_min(d,f):
    #sum fd
    fd_sum = 0
    for i in range(len(d)):
        fd_sum = fd_sum + ((1-f[i])*d[i])

    #sum f 
    f_sum = sum(f)

    #find d_bar
    d_bar = fd_sum/f_sum
    
    return d_bar



if __name__ == '__main__':
    main()