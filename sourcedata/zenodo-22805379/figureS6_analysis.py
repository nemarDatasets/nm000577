import numpy as np
import matplotlib.pyplot as plt
import scipy.signal as sps
from sklearn.metrics import root_mean_squared_error
import pandas as pd
import os
import scipy as sp
import json
import sklearn as sk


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

def calculate_scores(ref, vals):
    return sk.metrics.r2_score(ref, vals, multioutput="raw_values")

def compute_metrics(dirpath, f, nucleus="not_GPi", filter_params=None):
    fs = 10000
    stim_r = int(0.001*fs)
    cut = int(0.000*fs)
    span = int(1/f*fs)
    metrics = np.empty(0)
    for file in os.listdir(dirpath):
        signal = pd.read_csv(f"{dirpath}/{file}")["Values"].values
        
        stimtrains = detect_epochs(signal, fs, freq=f)
        stimtrains_cf = [train for train in stimtrains if not epoch_is_af(signal, train, fs)]
        
        for train in stimtrains_cf:
            norm = np.std(signal[train[0]-int(1.01*fs): train[0]-int(0.01*fs)])
            
            segment = signal[train[0]-int(fs): train[-1]+int(fs)]
            train -= (train[0] - int(fs))
            
            if filter_params != None:
                h = sps.firwin(filter_params["order"], filter_params["corner"], pass_zero=filter_params["passband"], fs=fs)
                signal_filt = sps.lfilter(h, 1, segment)
                latency = int((filter_params["order"] - 1) / 2)
            else:
                signal_filt = segment
                latency = 0
            
            train = remove_double_stims(segment, train, fs)
            
            waves_raw = np.asarray([segment[i+stim_r+cut: i+span-stim_r] for i in train])
            waves_raw = (waves_raw - np.median(waves_raw, axis=1).reshape(-1, 1)) / norm
            
            if nucleus == "GPi" and f == 100 and filter_params != None:
                wave = signal_filt[train[0]+stim_r+cut+latency: train[0]+span-stim_r+latency]
                wave = (wave - np.median(wave)) / norm
                met = calculate_scores(waves_raw[0], wave)
                metrics = np.append(metrics, met)
                continue
            
            waves_i = np.asarray([signal_filt[i+stim_r+cut+latency: i+span-stim_r+latency] for i in train])
            waves_i = (waves_i - np.median(waves_i, axis=1).reshape(-1, 1)) / norm
            
            mets = calculate_scores(waves_raw.T, waves_i.T)
            metrics = np.append(metrics, mets)
            
    return metrics


def figureS6():
    
    STN_DIRPATH = './data/stn'
    GPI_DIRPATH = './data/gpi'
    WMT_DIRPATH = './data/wmt'
    
    nuclei = {"WMT": WMT_DIRPATH, "STN": STN_DIRPATH, "GPi": GPI_DIRPATH}
    
    bands = ["highpass", "lowpass", "bandpass"]
    corners = {"highpass": [10, 50, 150, 300],
               "lowpass": [500, 750, 1000, 2000],
               "bandpass": [[10, 2000], [50, 1000], [150, 750], [300, 500]]}
    orders = [41, 71, 101]
    
    mosaic = [["highpass_wmt", "highpass_stn", "highpass_gpi"],
              ["lowpass_wmt", "lowpass_stn", "lowpass_gpi"],
              ["bandpass_wmt", "bandpass_stn", "bandpass_gpi"]]
    fig, ax = plt.subplot_mosaic(mosaic, figsize=(11.69, 8.27), layout='constrained')
    cmaps = {"WMT": "Blues", "STN": "Reds", "GPi": "Greens"}
    
    summary = {}
    comps = []
    stats = []
    for n, dirpath in nuclei.items():
        
        summary[n] = {b: {} for b in bands}
        
        for b in bands:
            axl = f"{b}_{n.lower()}"
            grid = [[None for j in range(len(corners[b]))] for i in range(len(orders))]
            for oi, o in enumerate(orders):
                
                for ci, c in enumerate(corners[b]):
                    
                    print(f"Processing: {n}, band={b}, order={o}")
                    params = {"order": o, "corner": c, "passband": b}
                    metrics_filt = compute_metrics(dirpath, f=100, nucleus=n, filter_params=params)
                    
                    statistic = np.median(metrics_filt)
                    p = len(metrics_filt[metrics_filt > 0.95]) / len(metrics_filt)
                    
                    grid[oi][ci] = round(statistic, 2)
                    ax[axl].text(ci, oi, round(statistic, 2), ha="center", va="center", color="k")
                    
                    comps.append(f"{n} {b} {o} {str(c).replace(' ', '')}")
                    stats.append([statistic, p])
                    
                    if b == bands[-1] and oi == len(orders)-1 and ci == len(corners[b])-1:
                        print(f"{n}: {len(metrics_filt)} intervals")
            
            vmin = np.percentile(grid, 25)
            ax[axl].imshow(grid, cmap=cmaps[n], vmin=vmin, vmax=1)
            ax[axl].set_yticks(np.arange(len(orders)), labels=orders)
            ax[axl].set_xticks(np.arange(len(corners[b])), labels=corners[b])
            ax[axl].set_ylabel("Orders")
            ax[axl].set_xlabel("Corners (fc)")
            if b == "highpass":
                ax[axl].set_title(n)
    
    ps = [s[1] for s in stats]
    for qi, q in enumerate(sp.stats.false_discovery_control(ps, method="bh")):
        comp_label = comps[qi].split(" ")
        n, b, o, c = comp_label
        comp = f"order = {o}, fc = {c}"
        summary[n][b][comp] = {"R2-statistic": stats[qi][0],
                               "p-value": q}
    
    # Uncomment next line to save statistical summary output.
    # json.dump(summary, open("./fig_quant_fir_summary.json", "w"), indent=4)
        
    plt.show()


if __name__ == "__main__":
    figureS6()


