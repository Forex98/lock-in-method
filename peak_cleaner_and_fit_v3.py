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

    fitted_offset = []
    error_fitted_offset = []
    fitted_decay_time = []
    error_fitted_decay_time = []
    valid_peaks = []

    for i, peak in enumerate(yindex):

        # DATA TO BE FITTED
        tdata = xdata[peak:(peak + 500)]
        sdata = ydata[peak:(peak + 500)]

        # ESTIMATE PARAMETER OF INTEREST
        p0 = [sdata[0]-sdata[-1], 0.05, sdata[-1]]

        try:
            # FIT
            parameters, covariance = curve_fit(
                lambda t, A, tau, V: function(t, A, tdata[0], tau, V),
                tdata, sdata, p0, maxfev=2000
            )


            fitted_amplitude, tau_val, offset_val = parameters
            errors = np.sqrt(np.diag(covariance))

            fitted_decay_time.append(tau_val)
            fitted_offset.append(offset_val)
            error_fitted_decay_time.append(errors[1])
            error_fitted_offset.append(3*errors[2])
            valid_peaks.append(peak)

        except (RuntimeError, ValueError) as e:

            print(f"DEBUG: Fit failed at index {peak}. ErrorR: {e}")
            continue

    return fitted_offset, error_fitted_offset, valid_peaks

def get_points(xdata, ydatamin, ydatamax, yerrmin, yerrmax, indexmin, indexmax):

    # CONCATENATE MAX AND MIN DATA

    xdata_min = xdata[indexmin] + 0.2
    xdata_max = xdata[indexmax] + 0.2
    xconc = np.concatenate((xdata_max, xdata_min))
    yconc = np.concatenate((ydatamax, ydatamin))
    yconc_err = np.concatenate((yerrmax, yerrmin))

    # checks
    print(len(xconc), len(yconc))

    # SORT DATA BY INDEX

    ind = np.argsort(xconc, axis = None)
    x_out = xconc[ind]
    y_out = yconc[ind]
    yerr_out = yconc_err[ind]

    return x_out, y_out, yerr_out

def spikes_cleaner(time, signal):


    # DETECT MAXIMUM AND MINIMUM

    peaks_max, properties_max = find_peaks(signal + 20., height=0)
    peaks_min, properties_min = find_peaks(-signal + 20., height=0)

    # SAVING MAXIMUM - MINIMUM HEIGHTS

    heights_max = properties_max["peak_heights"]
    heights_min = properties_min["peak_heights"]


    # CLEAN UP POSITIVE PEAKS

    peaks_max = clean_up(peaks_max, heights_max)


    # CLEAN UP NEGATIVE PEAKS

    peaks_min = clean_up(peaks_min, heights_min)

    # plt.plot(time,signal)
    # #plt.plot(time,S)
    # plt.plot(time[peaks_max],signal[peaks_max],"kx")
    # plt.plot(time[peaks_min],signal[peaks_min],"ro")

    # FIT POSITIVE PEAKS

    fitted_offset, error_fitted_offset, valid_peaks = fit_peaks(positive_peaks_decay, peaks_max, time, signal)

    # FIT NEGATIVE PEAKS

    fitted_offset_min, error_fitted_offset_min, valid_peaks_min = fit_peaks(negative_peaks_decay, peaks_min, time, signal)

    # plt.errorbar(time[valid_peaks]+0.2, fitted_offset, yerr=error_fitted_offset, fmt='ko')
    # plt.errorbar(time[valid_peaks_min]+0.2, fitted_offset_min, yerr=error_fitted_offset_min, fmt='ko')
    # #plt.ylim(0, 8.5e-3)

    # EXTRACT POINTS OF INTEREST

    x, y, dy = get_points(
                          time, fitted_offset_min, fitted_offset, error_fitted_offset_min,
                          error_fitted_offset, valid_peaks, valid_peaks_min
                         )

    return x, y, dy


# # #%%
# path = '/home/alessandro/Documenti/Marseille/lock-in/'
# #save_data = '/home/alessandro/Documenti/Marseille/17_12_2025/files/output/filtered_files/'
# filename = 'mrfea_000.txt'
#
# data = np.loadtxt(path + filename, comments='%', delimiter = ';', unpack = True)
#
# # UNPACKING
#
# time, signal = data
#
# x, y, dy = spikes_cleaner(time, signal)
#
# plt.show()




