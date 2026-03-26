import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from peak_cleaner_and_fit_v3 import spikes_cleaner

import os

#%% FILES
directory_files = '/home/alessandro/Documenti/Marseille/16_12_2025/set-2/'
directory_plots = directory_files + 'plots/'

##FUNCTIONS
def load_files(directory):
    file_list = []

    for filename in os.listdir(directory):
        if filename.endswith('.txt'):
            path = os.path.join(directory, filename)
            file_list.append(path)

    return file_list

def load_data(filename):

    data = np.loadtxt(filename, comments='%', delimiter = ';', unpack = True)

    return data

def clean(x, y, dy):

    # SORT MY SIGNAL ARRAY

    n = len(x)

    # SET THE SAME OFFSET FOR ANY CURVE
    x = x - x[0]

    # GET RID OF BOUDARY EFFECTS
    x = x[6:n-5]
    y = y[6:n-5]
    dy = dy[6:n-5]

    # ELIMINATE UNECESSARY LEFTOVERS
    mask = (y>0.0029) & (y<0.0060)

    x_out = x[mask]
    y_out = y[mask]
    dy_out = dy[mask]

    return x_out, y_out, dy_out

def flat_line(x, k):

    return k*np.ones(np.shape(x))

def straight_line(x, m, q):

    return m*x + q

def fit_PI(x, y, dy):

    # DEFINE THE POSITIVE IONS REGION
    x_min = 0
    x_max = 16
    mask = (x>x_min) & (x<x_max)

    # MASKING DATA
    x_fit = x[mask]
    y_fit = y[mask]
    dy_fit = dy[mask]

    # FITTING THE PI REGION WITH A FLAT LINE
    parameter, covariance = curve_fit(flat_line, x_fit, y_fit, sigma=dy_fit, absolute_sigma=True)
    errors = np.sqrt(np.diag(covariance))
    k0 = parameter[0]
    dk = errors[0]

    return k0, dk

def fit_NI(x_value, y_value, dy_value):

    'fit the negative ion region with a straight line'
    'y = mx + q'

    # INPUTS:
    'x_value: time'
    'y_value: NI current'
    'dy_value: uncertainty on NI current'



    # define the range to perfom my linear fit
    x_min = 37
    x_max = 50

    # apply the mask to voltage and current
    mask = (x_value > x_min) & (x_value < x_max)
    x_fit = x_value[mask]
    y_fit = y_value[mask]
    dy_fit = dy_value[mask]


    # time to fit
    p0 = [1, 1]

    popt, pcov = curve_fit(straight_line, x_fit, y_fit, p0, sigma = dy_fit, absolute_sigma = True)
    uncertainty = np.sqrt(np.diag(pcov))

    return popt, uncertainty, straight_line

def get_comparison(file_list):

    gain = 5e5 # uammeter gain
    correction = np.pi*1e9/(gain*0.95*np.sqrt(2)) # - output measured in nA - inclueded uammeter attenuation
    # correction factor converts the voltage measured by lock-in amplifier into a current

    fig, ax = plt.subplots()
    ax.set_xlabel('Time [s]')
    ax.set_ylabel('Current [nA]')
    ax.grid(ls = '-.')

    for i, file in enumerate(file_list):

        # LOAD DATA
        xraw, yraw = load_data(file)

        # FILTER SPIKES

        xfiltered, yfiltered, dyfiltered = spikes_cleaner(xraw, yraw)

        # CLEAN UP FURTHER

        xclean, yclean, dyclean = clean(xfiltered, yfiltered, dyfiltered)

        # APPLY CONVERSION FACTOR WITH CORRECTIONs
        ycorr = correction*yclean
        dycorr = correction*dyclean

        # GET BASELINE
        baseline, dbaseline = fit_PI(xclean, ycorr, dycorr) # calculate modulated positive ions current

        # SUBTRACT THE BASELINE TO THE SIGNAL
        ni_signal = (ycorr - baseline) # get rid of modulated PI current
        ni_err = (dycorr + dbaseline) # propagate error

        # PLOT
        ax.errorbar(xclean, ni_signal, ni_err, ls = '', marker = '.', label = str(i))
        ax.legend()

        # FITTING DATA WITH A STRAIGHT LINE
        popt0, errors, fit_line = fit_NI(xclean, ni_signal, ni_err)
        m0, q0 = popt0
        dm, dq = errors

        # PRINTING NI CURRENT AT -3V

        print('\nBest fit parameters\n')
        print(f'm: %f +- %f' % (m0, dm))
        print(f'q: %f +- %f' % (q0, dq))

        NI_37s = straight_line(37, m0, q0)
        sigma_NI_37s = np.sqrt((37* dm)**2 + dq**2)

        print('\nNI curent at 37s\n')
        print(f'NI: %f +- %f' % (NI_37s, sigma_NI_37s))

        #plt.savefig(directory_plots + 'Fig_' + str(i))

    return fig

def save_results_to_file(filename, xdata, ydata):
    """Save results to a text file"""

    with open(filename, 'w') as f:

        for x, y in zip(xdata, ydata):
            f.write(f'%f   %f \n' % (x, y))



##MAIN

def main():

    # LOAD FILTERED LOCK-IN FILES

    lockin_files = load_files(directory_files)

    # PLOT THE NEGATIVE ION CURRENTS

    fig = get_comparison(lockin_files)

    return 0

def test_main():

    filename = '/home/alessandro/Documenti/Marseille/lock-in/mrfea_000.txt'
    # LOAD DATA
    xraw, yraw = load_data(filename)

    # FILTER SPIKES

    xfiltered, yfiltered, dyfiltered = spikes_cleaner(xraw, yraw)

    print(len(xfiltered), len(yfiltered))

    # CLEAN UP FURTHER

    xclean, yclean, dyclean = clean(xfiltered, yfiltered, dyfiltered)

    print(len(xclean), len(yclean))

    gain = 5e5 # uammeter gain
    correction = np.pi*1e9/(gain*0.95*np.sqrt(2)) # - output measured in nA - inclueded uammeter attenuation
    # correction factor converts the voltage measured by lock-in amplifier into a current

    fig, ax = plt.subplots()
    ax.set_xlabel('Time [s]')
    ax.set_ylabel('Current [nA]')
    ax.grid(ls = '-.')

    # APPLY CONVERSION FACTOR WITH CORRECTIONs
    ycorr = correction*yclean
    dycorr = correction*dyclean

    # GET BASELINE
    baseline, dbaseline = fit_PI(xclean, ycorr, dycorr) # calculate modulated positive ions current

    # SUBTRACT THE BASELINE TO THE SIGNAL
    ni_signal = (ycorr - baseline) # get rid of modulated PI current
    ni_err = (dycorr + dbaseline) # propagate error

    # FITTING DATA WITH A STRAIGHT LINE
    popt0, errors, fit_line = fit_NI(xclean, ni_signal, ni_err)
    m0, q0 = popt0
    dm, dq = errors

    # PRINTING NI CURRENT AT -3V

    print('\nBest fit parameters\n')
    print(f'm: %f +- %f' % (m0, dm))
    print(f'q: %f +- %f' % (q0, dq))

    NI_37s = straight_line(37, m0, q0)
    sigma_NI_37s = np.sqrt((37* dm)**2 + dq**2)

    print('\nNI curent at 37s\n')
    print(f'NI: %f +- %f' % (NI_37s, sigma_NI_37s))


    # PLOT
    ax.errorbar(xfiltered, yfiltered, dyfiltered, ls = '', marker = '.')
    ax.legend()
    plt.show()

    # SAVE DATA TO TXT
    #outputfile = '/home/alessandro/Documenti/Marseille/16_12_2025/set-1/output-2025-12-16-000.txt'
    #save_results_to_file(outputfile, xclean, ni_signal)



    return 0

test_main()
