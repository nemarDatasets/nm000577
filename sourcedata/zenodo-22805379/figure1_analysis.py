import numpy as np
import matplotlib.pyplot as plt
import scipy.signal as sps
from sklearn.metrics import root_mean_squared_error
import pandas as pd
import os
import scipy as sp


plt.rcParams['svg.fonttype'] = 'none'


def detect_epochs(signal, fs, freq, threshold=None):
    time_points = np.arange(len(signal)) / fs
    if threshold == None:
        threshold = np.max(signal) / 5
    min_peak_dist = round(3/1000*fs)
    peak_indices = sps.find_peaks(signal, height=threshold, distance=min_peak_dist)[0]
    epoch_indices = {}
    epoch_id = 0
    tolerance = 0.2
    
    for index, i in enumerate(peak_indices):
        current = time_points[i]
        try:
            next_point = time_points[peak_indices[index + 1]]
        except IndexError:
            pass
        
        if next_point >= current + (1-tolerance) / freq and next_point <= current + (1+tolerance) / freq:
            try:
                epoch_indices[epoch_id].append(i)
            except KeyError:
                epoch_indices[epoch_id] = [i]
        else:
            try:
                epoch_indices[epoch_id].append(i)
            except KeyError:
                epoch_indices[epoch_id] = [i]
            epoch_id += 1
    
    
    invalid_keys = [key for key, value in epoch_indices.items() if len(value) <= 1]
    for i in invalid_keys:
        del epoch_indices[i]
        
    all_indices = []
    for key, value in epoch_indices.items():
        all_indices.append(value)
    
    return all_indices
    
def epoch_is_af(signal, peaks, fs):
    radius = int(1.5/1000 * fs)
    wave = signal[peaks[0]-radius: peaks[0]+radius]
    if wave.argmin() > wave.argmax():
        return True
    return False

def remove_double_stims(signal, peaks, fs):
    radius = int(5/1000 * fs)
    invalid_peaks = []
    for i, peak in enumerate(peaks):
        buffer = signal[peak-radius: peak+radius]
        threshold = 0.5 * max(buffer)
        buffer_peaks = sps.find_peaks(buffer, height=threshold)[0]
        if len(buffer_peaks) >= 2:
            # If more than 2 peaks, double-artifact exists.
            invalid_peaks.append(i)
    return np.delete(peaks, invalid_peaks)

def extract_ISIs(dirpath, f, nucleus="not_GPi", filter_params=None):
    fs = 10000
    shift = int(0.001*fs)
    span = int(1/f*fs)
    waves = np.zeros((1, span))
    for file in os.listdir(dirpath):
        signal = pd.read_csv(f"{dirpath}/{file}")["Values"].values
        
        stimtrains = detect_epochs(signal, fs, freq=f)
        stimtrains_cf = [train for train in stimtrains if not epoch_is_af(signal, train, fs)]
        
        for train in stimtrains_cf:
            norm = np.std(signal[train[0]-int(1.01*fs): train[0]-int(0.01*fs)])
            
            segment = signal[train[0]-int(fs): train[-1]+int(fs)]
            train -= (train[0] - int(fs))
            
            if filter_params != None:
                b, a = sps.iirfilter(filter_params["order"], filter_params["corner"], btype=filter_params["passband"], fs=fs)
                signal_filt = sps.lfilter(b, a, segment)
            else:
                signal_filt = segment
            
            train = remove_double_stims(segment, train, fs)
            
            if nucleus == "GPi" and f == 100:    # Extract only first ISI of each HF train
                wave = signal_filt[train[0]-shift: train[0]-shift+span]
                wave = (wave - np.median(wave)) / norm
                waves = np.append(waves, wave.reshape(1, -1), axis=0)
                continue
            
            waves_i = np.asarray([signal_filt[i-shift: i-shift+span] for i in train])
            waves_i = (waves_i - np.median(waves_i, axis=1).reshape(-1, 1)) / norm
            waves = np.append(waves, waves_i, axis=0)
            
    return np.delete(waves, 0, axis=0)

def compute_ci(waves):
    lb = np.mean(waves, axis=0) - 1.96*np.std(waves, axis=0)/np.sqrt(waves.shape[0])
    ub = np.mean(waves, axis=0) + 1.96*np.std(waves, axis=0)/np.sqrt(waves.shape[0])
    return lb, ub


def figure1():
    
    STN_DIRPATH = './data/stn'
    GPI_DIRPATH = './data/gpi'
    WMT_DIRPATH = './data/wmt'
    
    bands = ["highpass", "lowpass", "bandpass"]
    corners = {"highpass": [10, 50, 150, 300],
               "lowpass": [500, 750, 1000, 2000],
               "bandpass": [[10, 2000], [50, 1000], [150, 750], [300, 500]]}
    orders = [2, 4, 6]
    
    fs = 10000
    
    # plot setup
    mosaic = [[".", "raw", "."]]
    for b in bands:
        mosaic.append([])
        for o in orders:
            mosaic[-1].append(f"{b}_o={o}")
    for nucleus, dirpath in {"WMT": WMT_DIRPATH, "STN": STN_DIRPATH, "GPi": GPI_DIRPATH}.items():
        print(f"Making {nucleus} plot...")
        fig, ax = plt.subplot_mosaic(mosaic, figsize=(8.27, 11.69*0.8), layout='constrained', sharey=False, sharex=True)
        
        # Raw waveforms
        waves = extract_ISIs(dirpath, f=100, nucleus=nucleus)
        mean = np.mean(waves, axis=0)
        cilb, ciub = compute_ci(waves)
        
        t = (np.arange(len(mean))-int(1*1e-3*fs))/fs*1e3
        ax["raw"].plot(t, mean)
        ax["raw"].fill_between(t, cilb, ciub, alpha=0.2)
        ax["raw"].set_xlim([t[0], t[-1]])
        ax["raw"].set_ylabel("Norm.")
        if nucleus == "WMT":
            ax["raw"].set_ylim([-2, 2])
        elif nucleus == "STN":
            ax["raw"].set_ylim([-1, 1])
        elif nucleus == "GPi":
            ax["raw"].set_ylim([-5, 5])
    
        # Filtered waveforms
        for b in bands:
            for o in orders:
                axl = f"{b}_o={o}"
                for c in corners[b]:
                    params = {"order": o, "corner": c, "passband": b}
                    
                    waves_filt = extract_ISIs(dirpath, f=100, filter_params=params, nucleus=nucleus)
                    mean_filt = np.mean(waves_filt, axis=0)
                    cilb_filt, ciub_filt = compute_ci(waves_filt)
                    
                    ax[axl].plot(t, mean_filt, label=f"fc = {c}")
                    ax[axl].set_xlim([t[0], t[-1]])
                    
                    if nucleus == "WMT":
                        if b == "highpass":
                            if o == 2:
                                ax[axl].set_ylim([-2, 2])
                            elif o == 4:
                                ax[axl].set_ylim([-5, 5])
                            elif o == 6:
                                ax[axl].set_ylim([-10, 10])
                        elif b == "lowpass":
                            if o == 2:
                                ax[axl].set_ylim([-10, 10])
                            elif o == 4:
                                ax[axl].set_ylim([-10, 10])
                            elif o == 6:
                                ax[axl].set_ylim([-20, 20])
                        elif b == "bandpass":
                            if o == 2:
                                ax[axl].set_ylim([-5, 5])
                            elif o == 4:
                                ax[axl].set_ylim([-5, 5])
                            elif o == 6:
                                ax[axl].set_ylim([-10, 10])
                    elif nucleus == "STN":
                        if b == "highpass":
                            if o == 2:
                                ax[axl].set_ylim([-2, 2])
                            elif o == 4:
                                ax[axl].set_ylim([-7.5, 7.5])
                            elif o == 6:
                                ax[axl].set_ylim([-13, 13])
                        elif b == "lowpass":
                            if o == 2:
                                ax[axl].set_ylim([-1, 1])
                            elif o == 4:
                                ax[axl].set_ylim([-4, 4])
                            elif o == 6:
                                ax[axl].set_ylim([-20, 20])
                        elif b == "bandpass":
                            if o == 2:
                                ax[axl].set_ylim([-10, 10])
                            elif o == 4:
                                ax[axl].set_ylim([-10, 10])
                            elif o == 6:
                                ax[axl].set_ylim([-15, 15])
                    elif nucleus == "GPi":
                        if b == "highpass":
                            if o == 2:
                                ax[axl].set_ylim([-8, 8])
                            elif o == 4:
                                ax[axl].set_ylim([-15, 15])
                            elif o == 6:
                                ax[axl].set_ylim([-30, 30])
                        elif b == "lowpass":
                            if o == 2:
                                ax[axl].set_ylim([-5, 5])
                            elif o == 4:
                                ax[axl].set_ylim([-10, 10])
                            elif o == 6:
                                ax[axl].set_ylim([-20, 20])
                        elif b == "bandpass":
                            if o == 2:
                                ax[axl].set_ylim([-20, 20])
                            elif o == 4:
                                ax[axl].set_ylim([-20, 20])
                            elif o == 6:
                                ax[axl].set_ylim([-40, 40])
                
                ax[axl].plot(t, mean, label="raw")
                if b == bands[-1]:
                    ax[axl].set_xlabel("Time (ms)")
                if o == orders[0]:
                    ax[axl].set_ylabel("Norm.")
                    ax[axl].legend()
                    ax[axl].legend()
                    ax[axl].legend()
                    
        fig.suptitle(nucleus)
        print("DONE")
        print()
        
    plt.show()


if __name__ == "__main__":
    figure1()