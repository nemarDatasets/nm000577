import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import os
import scipy as sp
import json

plt.rcParams['svg.fonttype'] = 'none'

def detect_epochs(signal, fs, freq, threshold=None):
    time_points = np.arange(len(signal)) / fs
    if threshold == None:
        threshold = np.max(signal) / 5
    min_peak_dist = round(3/1000*fs)
    peak_indices = sp.signal.find_peaks(signal, height=threshold, distance=min_peak_dist)[0]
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
        buffer_peaks = sp.signal.find_peaks(buffer, height=threshold)[0]
        if len(buffer_peaks) >= 2:
            # If more than 2 peaks, double-artifact exists.
            invalid_peaks.append(i)
    return np.delete(peaks, invalid_peaks)

def extract_ISIs(dirpath, f, nucleus="not_GPi", filter_params=None):
    fs = 10000
    shift = int(0.001*fs)
    span = int(1/f*fs)
    waves = np.zeros((1, span))
    latencies = np.zeros(0)
    for file in os.listdir(dirpath):
        signal = pd.read_csv(f"{dirpath}/{file}")["Values"].values
        
        stimtrains = detect_epochs(signal, fs, freq=f)
        stimtrains_cf = [train for train in stimtrains if not epoch_is_af(signal, train, fs)]
        
        for train in stimtrains_cf:
            norm = np.std(signal[train[0]-int(1.01*fs): train[0]-int(0.01*fs)])
            
            segment = signal[train[0]-int(fs): train[-1]+int(fs)]
            train -= (train[0] - int(fs))
            
            if filter_params != None:
                if filter_params["filter"] == "fir":
                    b, a = sp.signal.firwin(filter_params["order"], filter_params["corner"], pass_zero=filter_params["passband"], fs=fs), 1
                    if filter_params["direction"] == "fwd":
                        latency = int((filter_params["order"] - 1) / 2)
                    elif filter_params["direction"] == "bwd":
                        latency = -int((filter_params["order"] - 1) / 2)
                    elif filter_params["direction"] == "zero":
                        latency = 0
                elif filter_params["filter"] == "butter" or filter_params["filter"] == "cheby1":
                    b, a = sp.signal.iirfilter(filter_params["order"], filter_params["corner"], btype=filter_params["passband"], ftype=filter_params["filter"], rp=0.5, fs=fs)
                    latency = 0
                
                if filter_params["direction"] == "fwd":
                    signal_filt = sp.signal.lfilter(b, a, segment)
                elif filter_params["direction"] == "bwd":
                    signal_filt = sp.signal.lfilter(b, a, segment[::-1])[::-1]
                elif filter_params["direction"] == "zero":
                    signal_filt = sp.signal.filtfilt(b, a, segment)
            else:
                signal_filt = segment
                latency = 0
            
            if nucleus == "GPi" and f == 100:    # Extract only first ISI of each HF train
                wave = signal_filt[train[0]-shift+latency: train[0]-shift+span+latency]
                wave = (wave - np.median(wave)) / norm
                waves = np.append(waves, wave.reshape(1, -1), axis=0)
                continue
            train = remove_double_stims(signal, train, fs)
            waves_i = np.asarray([signal_filt[i-shift+latency: i-shift+span+latency] for i in train])
            waves_i = (waves_i - np.median(waves_i, axis=1).reshape(-1, 1)) / norm
            waves = np.append(waves, waves_i, axis=0)
            
            lats = np.asarray([np.argmax(signal_filt[i+int(0.002*fs): i+int(0.005*fs)])/fs*1e3+2 for i in train])
            latencies = np.append(latencies, lats)
            
    return np.delete(waves, 0, axis=0), latencies

def compute_ci(waves):
    lb = np.mean(waves, axis=0) - 1.96*np.std(waves, axis=0)/np.sqrt(waves.shape[0])
    ub = np.mean(waves, axis=0) + 1.96*np.std(waves, axis=0)/np.sqrt(waves.shape[0])
    return lb, ub


def figureS8(design):

    STN_DIRPATH = "./data/stn"
    
    fs = 10000
    
    mosaic = [["fwd", "bwd", "zero"]]
    fig, ax = plt.subplot_mosaic(mosaic, figsize=(11.69, 8.27/2.5), layout='constrained', sharey=True, sharex=True)
    
    # design = "fir"    # butter, cheby1, fir
    b = "lowpass"
    # o = 41    # Butter: 2, Cheby: 2, FIR: 41
    if design == "butter" or design == "cheby1":
        o = 2
    elif design == "fir":
        o = 41
    
    corners = [500, 750, 1000, 2000]
    
    waves_raw, latencies_raw = extract_ISIs(STN_DIRPATH, f=100)
    mean_raw = np.mean(waves_raw, axis=0)
    cilb, ciub = compute_ci(waves_raw)
    
    t = (np.arange(len(mean_raw))-int(1*1e-3*fs))/fs*1e3
    summary = {d: {str(c): None for c in corners} for d in mosaic[0]}
    stats = []
    comps = []
    for d in mosaic[0]:
        
        ax[d].plot(t, mean_raw, c="k")
        ax[d].fill_between(t, cilb, ciub, alpha=0.2)
        ax[d].set_xlim([t[0], t[-1]])
        ax[d].set_ylim([-0.75, 0.75])
        ax[d].set_xlabel("Time (ms)")
        ax[d].set_title(d)
        
        for c in corners:
            
            params = {"order": o, "corner": c, "passband": b, "direction": d, "filter": design}
            
            waves_filt, latencies_filt = extract_ISIs(STN_DIRPATH, f=100, filter_params=params)
            mean_filt = np.mean(waves_filt, axis=0)
            cilb_filt, ciub_filt = compute_ci(waves_filt)
            
            ax[d].plot(t, mean_filt, label=f"fc = {c}")
            ax[d].fill_between(t, cilb, ciub, alpha=0.2)
            ax[d].set_xlim([t[0], t[-1]])
            
            latency_diffs = latencies_filt - latencies_raw
            result = sp.stats.ttest_1samp(latency_diffs, 0)
            stats.append([np.mean(latency_diffs), result])
            comps.append(f"{d} {c}")
    
    ps = [s[1].pvalue for s in stats]
    for qi, q in enumerate(sp.stats.false_discovery_control(ps, method="bh")):
        d, c = comps[qi].split(" ")
        stat = stats[qi][1]
        summary[d][c] = {"diff-statistic": float(stats[qi][0]),
                         "t-statistic": float(stat.statistic),
                         "p-value": float(q),
                         "df": int(stat.df)}
    
    ax["fwd"].set_ylabel("Normalized amp.")
    ax["zero"].legend()
    
    # Uncomment next line to save statistical summary output.
    # json.dump(summary, open(f"./suppfig_phases_{design}_summary.json", "w"), indent=4)
    
    plt.show()


design = "butter"    # Options: butter, cheby1, fir

if __name__ == "__main__":
    figureS8(design)
