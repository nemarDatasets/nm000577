import pandas as pd
import numpy as np
import os
import scipy as sp
import matplotlib.pyplot as plt
import sklearn as sk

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

def compute_ci(waves):
    lb = np.mean(waves, axis=0) - 1.96*np.std(waves, axis=0)/np.sqrt(waves.shape[0])
    ub = np.mean(waves, axis=0) + 1.96*np.std(waves, axis=0)/np.sqrt(waves.shape[0])
    return lb, ub

def extract_ISIs(dirpath, f, nucleus="not_GPi", filter_params=None, artifact_method=None):
    fs = 10000
    shift = int(0.0015*fs)
    span = int(1/f*fs)
    waves = np.zeros((1, span+shift))
    for file in os.listdir(dirpath):
        signal = pd.read_csv(f"{dirpath}/{file}")["Values"].values
        
        stimtrains = detect_epochs(signal, fs, freq=f)
        stimtrains_cf = [train for train in stimtrains if not epoch_is_af(signal, train, fs)]
        
        for train in stimtrains_cf:
            norm = np.std(signal[train[0]-int(1.01*fs): train[0]-int(0.01*fs)])
            
            segment = signal[train[0]-int(fs): train[-1]+int(fs)]
            train -= (train[0] - int(fs))
            
            stim_r = int(0.002*fs)
            if artifact_method == "B":
                for i in train:
                    segment[i-stim_r: i+stim_r] = segment[i-stim_r]    # np.linspace(segment[i-stim_r], segment[i+stim_r], 2*stim_r)
            elif artifact_method == "L":
                for i in train:
                    segment[i-stim_r: i+stim_r] =  np.linspace(segment[i-stim_r], segment[i+stim_r], 2*stim_r)
            
            if filter_params != None:
                b, a = sp.signal.iirfilter(filter_params["order"], filter_params["corner"], btype=filter_params["passband"], fs=fs)
                signal_filt = sp.signal.lfilter(b, a, segment)
            else:
                signal_filt = segment
            
            if nucleus == "GPi" and f == 100:    # Extract only first ISI of each HF train
                wave = signal_filt[train[0]-2*shift: train[0]-shift+span]
                wave = (wave - np.median(wave)) / norm
                waves = np.append(waves, wave.reshape(1, -1), axis=0)
                continue            
            if artifact_method == None:
                train = remove_double_stims(signal, train, fs)
            waves_i = np.asarray([signal_filt[i-2*shift: i-shift+span] for i in train])
            waves_i /= norm
            waves = np.append(waves, waves_i, axis=0)
        
    return np.delete(waves, 0, axis=0)

def calculate_scores(ref, vals):
    return sk.metrics.r2_score(ref, vals, multioutput="raw_values")

def compute_metrics(dirpath, f, nucleus="not_GPi", filter_params=None, artifact_method=None):
    fs = 10000
    stim_r = int(0.002*fs)
    span = int(1/f*fs)
    metrics = np.empty(0)
    for file in os.listdir(dirpath):
        signal = pd.read_csv(f"{dirpath}/{file}")["Values"].values
        
        stimtrains = detect_epochs(signal, fs, freq=f)
        stimtrains_cf = [train for train in stimtrains if not epoch_is_af(signal, train, fs)]
        
        for train in stimtrains_cf:
            norm = np.std(signal[train[0]-int(1.01*fs): train[0]-int(0.01*fs)])
            
            train = remove_double_stims(signal, train, fs)
            waves_raw = np.asarray([signal[i+stim_r: i+span-stim_r] for i in train])
            waves_raw = (waves_raw - np.median(waves_raw, axis=1).reshape(-1, 1)) / norm
            
            segment = signal[train[0]-int(fs): train[-1]+int(fs)]
            train -= (train[0] - int(fs))
            
            if artifact_method == "B":
                for i in train:
                    segment[i-stim_r: i+stim_r] = segment[i-stim_r]
            elif artifact_method == "L":
                for i in train:
                    segment[i-stim_r: i+stim_r] =  np.linspace(segment[i-stim_r], segment[i+stim_r], 2*stim_r)
            
            if filter_params != None:
                b, a = sp.signal.iirfilter(filter_params["order"], filter_params["corner"], btype=filter_params["passband"], fs=fs)
                signal_filt = sp.signal.lfilter(b, a, segment)
            else:
                signal_filt = segment
            
            if nucleus == "GPi" and f == 100 and filter_params != None:
                wave = signal_filt[train[0]+stim_r: train[0]+span-stim_r]
                wave = (wave - np.median(wave)) / norm
                met = calculate_scores(waves_raw[0], wave)
                metrics = np.append(metrics, met)
                continue
            waves_i = np.asarray([signal_filt[i+stim_r: i+span-stim_r] for i in train])
            waves_i = (waves_i - np.median(waves_i, axis=1).reshape(-1, 1)) / norm
            mets = calculate_scores(waves_raw.T, waves_i.T)
            metrics = np.append(metrics, mets)
            
    return metrics


def figure5A():
    
    WMT_DIRPATH = './data/wmt'
    
    methods = ["B", "L"]
    bands = ["highpass", "lowpass", "bandpass"]
    corners = {"highpass": [10, 50, 150, 300],
               "lowpass": [500, 750, 1000, 2000],
               "bandpass": [[10, 2000], [50, 1000], [150, 750], [300, 500]]}
    o = 4
    
    mosaic = [["raw", "raw", f"raw-{methods[0]}", f"highpass-{methods[0]}", f"lowpass-{methods[0]}", f"bandpass-{methods[0]}"],
              ["raw", "raw", f"raw-{methods[1]}", f"highpass-{methods[1]}", f"lowpass-{methods[1]}", f"bandpass-{methods[1]}"]]
    fig, ax = plt.subplot_mosaic(mosaic, figsize=(11.69, 8.27/1.75), layout='constrained', sharey=False, sharex=True)
    
    fs = 10000
    shift = int(0.0015*fs)
    pp_disp = 1.5
    
    waves_raw = extract_ISIs(WMT_DIRPATH, f=100)
    mean_raw = np.mean(waves_raw, axis=0)
    cilb, ciub = compute_ci(waves_raw)
    
    t = (np.arange(len(mean_raw))-2*shift)/fs*1e3
    ax["raw"].plot(t, mean_raw)
    ax["raw"].fill_between(t, cilb, ciub, alpha=0.2)
    ax["raw"].set_xlim([t[0], t[-1]-1])
    ax["raw"].set_ylim([-pp_disp, pp_disp])
    ax["raw"].set_xlabel("Time (ms)")
    ax["raw"].set_ylabel("Normalized amp.")
    ax["raw"].set_title("Raw")
    
    for m in methods:
        
        waves_rej = extract_ISIs(WMT_DIRPATH, f=100, artifact_method=m)
        mean_rej = np.mean(waves_rej, axis=0)
        cilb_rej, ciub_rej = compute_ci(waves_rej)
        ax[f"raw-{m}"].plot(t, mean_raw, "k", alpha=0.5)
        ax[f"raw-{m}"].plot(t, mean_rej, c="fuchsia")
        ax[f"raw-{m}"].fill_between(t, cilb_rej, ciub_rej, alpha=0.2)
        ax[f"raw-{m}"].set_xlim([t[0], t[-1]-1])
        ax[f"raw-{m}"].set_ylim([-pp_disp, pp_disp])
        if m == methods[1]:
            ax[f"raw-{m}"].set_xlabel("Time (ms)")
        if m == methods[0]:
            ax[f"raw-{m}"].set_title("Rejected")
        
        for b in bands:
            axl = f"{b}-{m}"
            if m == methods[1]:
                ax[axl].set_xlabel("Time (ms)")
            if m == methods[0]:
                ax[axl].set_title(b)
            
            for c in corners[b]:
                
                params = {"order": o, "corner": c, "passband": b}
                
                waves_filt = extract_ISIs(WMT_DIRPATH, f=100, filter_params=params, artifact_method=m)
                mean_filt = np.mean(waves_filt, axis=0)
                cilb_filt, ciub_filt = compute_ci(waves_filt)
                
                ax[axl].plot(t, mean_filt, label=f"fc = {c}")
                ax[axl].set_ylim([-pp_disp, pp_disp])
                ax[axl].set_yticks([])
            
            ax[axl].plot(t, mean_raw, "k", alpha=0.5)
            ax[axl].plot(t, mean_rej, c="fuchsia")
            
            if m == methods[0]:
                ax[axl].legend()
    
    plt.show()


def figure5B():

    WMT_DIRPATH = './data/wmt'
    
    refs = ["raw", "non"]
    methods = ["B", "L"]
    bands = ["highpass", "lowpass", "bandpass"]
    corners = {"highpass": [10, 50, 150, 300],
               "lowpass": [500, 750, 1000, 2000],
               "bandpass": [[10, 2000], [50, 1000], [150, 750], [300, 500]]}
    o = 4
    
    mosaic = [[f"raw-{bi}" for bi in bands],
              [f"non-{bi}" for bi in bands]]
    fig, ax = plt.subplot_mosaic(mosaic, figsize=(11.69, 8.27/1.75), layout='constrained', sharey=False, sharex=False)
    
    summary = {"raw": {b: {} for b in bands},
               "non": {b: {} for b in bands}}
    comps = []
    stats = [] 
    for b in bands:
        grid_raw = [[None for j in range(len(corners[b]))] for i in range(len(methods))]
        grid_non = [[None for j in range(len(corners[b]))] for i in range(len(methods))]
        for mi, m in enumerate(methods):
            
            for ci, c in enumerate(corners[b]):
                
                params = {"order": o, "corner": c, "passband": b}
                
                metrics_rej = compute_metrics(WMT_DIRPATH, f=100, filter_params=params, artifact_method=m)
                metrics_non = compute_metrics(WMT_DIRPATH, f=100, filter_params=params)
                
                stat_rej = np.median(metrics_rej)
                stat_non = np.median(metrics_non)
                p_raw = len(metrics_rej[metrics_rej > 0.95]) / len(metrics_rej)
                
                result = sp.stats.mannwhitneyu(metrics_rej, metrics_non)
                
                grid_raw[mi][ci] = stat_rej
                grid_non[mi][ci] = stat_rej - stat_non
                ax[f"raw-{b}"].text(ci, mi, round(stat_rej, 2), ha="center", va="center", color="k")
                ax[f"non-{b}"].text(ci, mi, round(stat_rej-stat_non, 2), ha="center", va="center", color="k")
                
                comps += [f"{ref} {b} {m} {str(c).replace(' ', '')}" for ref in refs]
                stats += [[stat_rej, p_raw], [result.statistic, result.pvalue]]
        
        vmin_raw = np.percentile(grid_raw, 25)    # np.mean(grid_raw)-(1-np.mean(grid_raw))
        range_non = np.max(np.abs(grid_non))
        imraw = ax[f"raw-{b}"].imshow(grid_raw, cmap="Blues", vmin=vmin_raw, vmax=1)
        imnon = ax[f"non-{b}"].imshow(grid_non, cmap="RdBu_r", vmin=-range_non, vmax=range_non)
        ax[f"raw-{b}"].set_yticks(np.arange(len(methods)), labels=methods)
        ax[f"non-{b}"].set_yticks(np.arange(len(methods)), labels=methods)
        ax[f"raw-{b}"].set_xticks(np.arange(len(corners[b])), labels=corners[b])
        ax[f"non-{b}"].set_xticks(np.arange(len(corners[b])), labels=corners[b])
        ax[f"raw-{b}"].set_xlabel("Corner frequencies (Hz)")
        ax[f"non-{b}"].set_xlabel("Corner frequencies (Hz)")
        ax[f"raw-{b}"].set_ylabel("Method")
        ax[f"non-{b}"].set_ylabel("Method")
        ax[f"raw-{b}"].set_title(b)
        
        if b == "bandpass":
            fig.colorbar(imraw, ax=ax[f"raw-{b}"], location="right")
            fig.colorbar(imnon, ax=ax[f"non-{b}"], location="right")
    
    ps = [s[1] for s in stats]
    for qi, q in enumerate(sp.stats.false_discovery_control(ps, method="bh")):
        comp = comps[qi]
        ref, b, m, c = comp.split(" ")
        cm = f"method = {m}, fc = {c}"
        summary[ref][b][cm] = {"statistic": stats[qi][0],
                               "p-value": q}
    
    # Uncomment next line to save statistical summary output.
    # json.dump(summary, open("./fig5B_summary.json", "w"), indent=4)
        
    plt.show()
        

if __name__ == "__main__":
    figure5A()
    figure5B()