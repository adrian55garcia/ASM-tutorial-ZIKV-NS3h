#!/usr/bin/env python3
import sys
import numpy as np

def autocorrelation_time(x, max_lag):
    """
    Computes the autocorrelation time of a time series x up to a maximum lag.
    
    Args:
        x (numpy.ndarray): The time series data.
        max_lag (int): The maximum lag at which to calculate the autocorrelation time.
    
    Returns:
        float: The autocorrelation time of the time series.
    """
    x = x - np.mean(x) # center the data
    autocorr = np.correlate(x, x, mode='full')[len(x)-1:] # calculate the autocorrelation function
    autocorr /= autocorr[0] # normalize the autocorrelation function
    cutoff = np.exp(-1) # set the threshold for determining the autocorrelation time
    idx = len(autocorr) - np.argmax(autocorr[::-1] > cutoff) # find the index of the last elementin autocorr larger than cutoff + 1
    return min(idx, len(autocorr))


def get_tau(filename):
	data = np.loadtxt(filename, skiprows=1)
	tau = autocorrelation_time(data, 500) # calculate the autocorrelation time up to a maximum lag of 100
	return tau*2

print(np.mean([get_tau(f'../{i+1}.dat') for i in range(90)]))

