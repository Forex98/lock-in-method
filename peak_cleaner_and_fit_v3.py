#!/usr/bin/env python3
# -*- coding: utf-8 -*-

#---------------GOAL
# THIS CODE FILTERS OUT CAPACITIVE SPIKES
# TAKING ARBITRARLY ONE POINT IN BETWEEN
# TWO CONSECUTIVE MAXIMA OR MINIMA

#---------STILL TO DO
# - MAKE IT A FUNCTION SO AS TO NOT SAVE DATA TO TXT (DONE)
# - SOART OUTPUT DATA AND REMOVE BOUNDARY EFFECTS BEFORE SAVING (DONE)
# - ADD AN OPTION FOR PLOTTING WHEN THE USER WANTS


import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import find_peaks
from scipy.optimize import curve_fit

## FUNCTIONS
def clean_up(yindex, yheight):

    for i in range(2, len(yheight) -  1):

        height = yheight[i]
        mean_side = (yheight[i-1] + yheight[i+1]) / 2.0
        if height < (mean_side + 3e-4):
            yindex[i] = -1


    yindex[0] = -1
    yindex[1] = -1
    yindex[-1] = -1
    yindex[-2] = -1
    mask = (yindex != -1)
    yindex_out = yindex[mask]

    return yindex_out

def positive_peaks_decay(t, A, t0, tau, V):

    y = A * np.exp(- (t - t0) / tau) + V

    return y

def negative_peaks_decay(t, A, t0, tau, V):

    y = -A * np.exp(- (t - t0) / tau) + V

    return y

def fit_peaks(function, yindex, xdata, ydata):

    fitted_offset = np.ones(np.shape(yindex))
    error_fitted_offset = np.ones(np.shape(yindex))
    fitted_decay_time = np.ones(np.shape(yindex))
    error_fitted_decay_time = np.ones(np.shape(yindex))


    for i, peak in enumerate(yindex):

        # DATA TO BE FITTED

        tdata = xdata[peak:(peak + 500)]
        sdata = ydata[peak:(peak + 500)]

        # ESTIMATE PARAMENTER OF INTEREST
        # AMPLITUDE - DECAY TIME - OFFSET

        p0 = [sdata[0]-sdata[-1], 0.05, sdata[-1]]

        # FIND BEST FIT PARAMETERS

        parameters, covariance = curve_fit(lambda t, A, tau, V: function(t, A, tdata[0], tau, V), tdata, sdata, p0)
        fitted_amplitude, fitted_decay_time[i], fitted_offset[i] = parameters
        errors = np.sqrt(np.diag(covariance))
        error_fitted_decay_time[i] = errors[1]
        error_fitted_offset[i] = 3*errors[2]

        # PLOT BEST FIT EXPONENTIALS

        #plt.plot(tdata, function(tdata, fitted_amplitude, tdata[0], fitted_decay_time[i], fitted_offset[i]))

    return fitted_offset, error_fitted_offset

def get_points(xdata, ydatamin, ydatamax, yerrmin, yerrmax, indexmin, indexmax):

    # CONCATENATE MAX AND MIN DATA

    xdata_min = xdata[indexmin] + 0.2
    xdata_max = xdata[indexmax] + 0.2
    xconc = np.concatenate((xdata_max, xdata_min))
    yconc = np.concatenate((ydatamax, ydatamin))
    yconc_err = np.concatenate((yerrmax, yerrmin))

    # SORT DATA BY INDEX

    ind = np.argsort(xconc, axis = None)
    x_out = xconc[ind]
    #print(x_out)
    y_out = yconc[ind]
    yerr_out = yconc_err[ind]

    return x_out, y_out, yerr_out

def spikes_cleaner(time, signal):


    # DETECT MAXIMUM AND MINIMUM

    peaks_max, properties_max = find_peaks(signal + 10., height=0)
    peaks_min, properties_min = find_peaks(-signal + 10., height=0)

    # SAVING MAXIMUM - MINIMUM HEIGHTS

    heights_max = properties_max["peak_heights"]
    heights_min = properties_min["peak_heights"]


    # CLEAN UP POSITIVE PEAKS

    peaks_max = clean_up(peaks_max, heights_max)


    # CLEAN UP NEGATIVE PEAKS

    peaks_min = clean_up(peaks_min, heights_min)

    #plt.plot(time,signal)
    #plt.plot(time,S)
    #plt.plot(time[peaks_max],signal[peaks_max],"kx")
    #plt.plot(time[peaks_min],signal[peaks_min],"ro")

    # FIT POSITIVE PEAKS

    fitted_offset, error_fitted_offset = fit_peaks(positive_peaks_decay, peaks_max, time, signal)

    # FIT NEGATIVE PEAKS

    fitted_offset_min, error_fitted_offset_min = fit_peaks(negative_peaks_decay, peaks_min, time, signal)

    #plt.errorbar(time[peaks_max]+0.2, fitted_offset, yerr=error_fitted_offset, fmt='ko')
    #plt.errorbar(time[peaks_min]+0.2, fitted_offset_min, yerr=error_fitted_offset_min, fmt='ko')
    #plt.ylim(0, 8.5e-3)

    # EXTRACT POINTS OF INTEREST

    x, y, dy = get_points(
                          time, fitted_offset_min, fitted_offset, error_fitted_offset_min,
                          error_fitted_offset, peaks_min, peaks_max
                         )

    return x, y, dy


#%%
#path = '/home/alessandro/Documenti/Marseille/17_12_2025/files/raw_data/'
#save_data = '/home/alessandro/Documenti/Marseille/17_12_2025/files/output/filtered_files/'
#filename = '17_12_2025_002.txt'

#data = np.loadtxt(path + filename, comments='%', delimiter = ';', unpack = True)

# UNPACKING

#time, signal = data

#x, y, dy = peak_cleaner(time, signal)

#plt.legend()
#plt.show()

