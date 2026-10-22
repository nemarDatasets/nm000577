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
                if filter_params["filter"] == "fir":
                    b, a = sp.signal.firwin(filter_params["order"], filter_params["corner"], pass_zero=filter_params["passband"], fs=fs), 1
                    latency = int((filter_params["order"] - 1) / 2)
                elif filter_params["filter"] == "butter" or filter_params["filter"] == "cheby1":
                    b, a = sp.signal.iirfilter(filter_params["order"], filter_params["corner"], btype=filter_params["passband"], ftype=filter_params["filter"], rp=0.5, fs=fs)
                    latency = 0
                signal_filt = sp.signal.lfilter(b, a, segment)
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

def transform(x, method="cuberoot"):
    if method == "cuberoot":
        return np.cbrt(x)
    elif method == "none":
        return x

def figureA(design):
    
    # design = "butter"    # butter, cheby1, fir
    # orders = [2, 4, 6]    # Butter or Cheby: [2, 4, 6], FIR: [41, 61, 101]
    if design == "butter" or design == "cheby1":
        orders = [2, 4, 6]
    elif design == "fir":
        orders = [41, 61, 101]
    
    STN_DIRPATH = './data/stn'
    GPI_DIRPATH = './data/gpi'
    WMT_DIRPATH = './data/wmt'
    
    nuclei = {"WMT": WMT_DIRPATH, "STN": STN_DIRPATH, "GPi": GPI_DIRPATH}
    bands = ["highpass", "lowpass"]
    transform_method = "cuberoot"
    
    mosaic = [["highpass_wmt", "highpass_stn", "highpass_gpi"],
              ["lowpass_wmt", "lowpass_stn", "lowpass_gpi"]]
    fig, ax = plt.subplot_mosaic(mosaic, figsize=(11.69, 8.27*0.7), layout='constrained')
    
    for n, dirpath in nuclei.items():
        
        for b in bands:
            axl = f"{b}_{n.lower()}"
            mins = []
            for oi, o in enumerate(orders):
                statistics = np.empty(0)
                p_intervals = np.zeros((2, 1))
                count = 1
                
                n_corners = 20
                if design == "butter" and o == 6:
                    c0 = 10
                elif design == "cheby1" and o == 6:
                    c0 = 10
                else:
                    c0 = 1
                corners = {"highpass": np.linspace(c0, 100, n_corners),
                           "lowpass": np.linspace(300, 2000, n_corners)}
                
                for ci, c in enumerate(corners[b]):
                    
                    print(f"({count}) Processing: {n}, band={b}, order={o}, fc={c}")
                    count += 1
                    
                    params = {"order": o, "corner": c, "passband": b, "filter": design}
                    metrics = compute_metrics(dirpath, f=100, nucleus=n, filter_params=params)
                    metrics = transform(metrics, method=transform_method)
                    
                    statistic = np.median(metrics)
                    pilb, piub = np.percentile(metrics, 5), np.percentile(metrics, 95)
                    
                    statistics = np.append(statistics, statistic)
                    p_intervals = np.append(p_intervals, np.reshape([pilb, piub], (2, 1)), axis=1)
                print()
                
                p_intervals = np.delete(p_intervals, 0, axis=1)
                c_toplot = corners[b][-len(statistics):]
                ax[axl].plot(c_toplot, statistics, ".-", label=f"Order = {o}")
                ax[axl].fill_between(c_toplot, p_intervals[0], p_intervals[1], alpha=0.2)
                ax[axl].axhline(transform(0.95, method=transform_method), linestyle="dashed")
                
                mins.append(min(statistics))
            
            ax[axl].legend()
            ax[axl].set_ylabel("R2 values")
            ax[axl].set_xlabel("Corner Frequencies (Hz)")
            if b == "highpass":
                ax[axl].set_title(n)
            
            s = 1.1
            m = min(mins)
            if m < 0:
                ax[axl].set_ylim([s*m, 1+abs((s-1)*m)])
            else:
                ax[axl].set_ylim([m-(s-1)*(1-m), 1+(s-1)*(1-m)])
        

def generate_data_figB(design):
    
    STN_DIRPATH = './data/stn'
    GPI_DIRPATH = './data/gpi'
    WMT_DIRPATH = './data/wmt'
    
    nuclei = {"WMT": WMT_DIRPATH, "STN": STN_DIRPATH, "GPi": GPI_DIRPATH}
    
    design = "fir"    # butter, cheby1, fir
    b = "bandpass"
    # # orders = [2, 4, 6]    # Butter or Cheby
    # orders = [41, 61, 101]    # FIR
    if design == "butter" or design == "cheby1":
        orders = [2, 4, 6]
    elif design == "fir":
        orders = [41, 61, 101]
    
    for oi, o in enumerate(orders):
        for n, dirpath in nuclei.items():
            if design == "butter" and o == 6:
                c0 = 30    # butter: 30 Hz, cheby: 60 Hz, FIR: 1
            elif design == "cheby1" and o == 6:
                c0 = 60
            else:
                c0 = 1
            cs_lower, cs_upper = np.meshgrid(np.linspace(c0, 300, 10), np.linspace(500, 2000, 10))
            grid = np.zeros(cs_lower.shape)
            count = 1
            for i in range(cs_lower.shape[0]):
                for j in range(cs_lower.shape[1]):
                    c0, c1 = cs_lower[i][j], cs_upper[i][j]
                    print(f"({count}) Processing: {n}, order={o}, fc=[{c0}, {c1}]")
                    params = {"order": o, "corner": [c0, c1], "passband": b, "filter": design}
                    metrics = compute_metrics(dirpath, f=100, nucleus=n, filter_params=params)
                    grid[i][j] = np.median(metrics)
                    count += 1
            np.save(f"./griddata_{design}_o{o}_{n}.npy", grid)
            print("Grid saved.\n")


def figureB(design):
    
    STN_DIRPATH = './data/stn'
    GPI_DIRPATH = './data/gpi'
    WMT_DIRPATH = './data/wmt'
    
    nuclei = {"WMT": WMT_DIRPATH, "STN": STN_DIRPATH, "GPi": GPI_DIRPATH}
    
    # design = "fir"    # butter, cheby1, fir
    # orders = [2, 4, 6]    # Butter or Cheby
    # orders = [41, 61, 101]    # FIR
    if design == "butter" or design == "cheby1":
        orders = [2, 4, 6]
    elif design == "fir":
        orders = [41, 61, 101]
        
    transform_method = "cuberoot"
    
    mosaic = [[f"o{o}_{n}" for n in nuclei.keys()] for o in orders]
    fig, ax = plt.subplot_mosaic(mosaic, figsize=(11.69, 8.27), layout='constrained')
    
    res_full = 90
    for o in orders:
        ax[f"o{o}_WMT"].set_ylabel(f"Order = {o}")
        for n in nuclei.keys():
            if o == 2 or o == 41:
                ax[f"o{o}_{n}"].set_title(n)
            elif o == 6 or o == 101:
                ax[f"o{o}_{n}"].set_xlabel("Lower f")
            
            if o == 6 and design == "butter":
                c0 = 31
            elif o == 6 and design == "cheby1":
                c0 = 61
            else:
                c0 = 1
            cs_lower, cs_upper = np.meshgrid(np.linspace(c0, 300, 10), np.linspace(500, 2000, 10))
            grid = np.load(f"./griddata_{design}_o{o}_{n}.npy")
            
            grid = transform(grid, method=transform_method)
            
            corner_coords = np.transpose([np.ravel(cs_lower), np.ravel(cs_upper)])
            
            cs_full_lower, cs_full_upper = np.meshgrid(np.linspace(c0, 300, res_full), np.linspace(500, 2000, res_full))
            corner_full_coords = np.transpose([np.ravel(cs_full_lower), np.ravel(cs_full_upper)])
            grid_full = sp.interpolate.griddata(corner_coords, np.ravel(grid), corner_full_coords).reshape((res_full,res_full))
            
            axl = f"o{o}_{n}"
            img = ax[axl].imshow(grid_full, cmap="magma", vmax=1, vmin=-4)
            x_every_n = 50
            y_every_n = 250
            
            labels_x = np.arange(c0-1, 301, x_every_n)
            labels_y = np.arange(500, 2001, y_every_n)
            locs_x = [np.abs(cs_full_lower[0]-li).argmin() for li in labels_x]
            locs_y = [np.abs(cs_full_upper[:,0]-li).argmin() for li in labels_y]
            ax[axl].set_xticks(locs_x, labels=labels_x)
            ax[axl].set_yticks(locs_y, labels=labels_y)
            
            fig.colorbar(img, ax=ax[axl])
            
    plt.show()



design = "butter"    # Options: butter, cheby1, fir

if __name__ == "__main__":
    figureA(design)
    
    generate_data_figB(design)    # Must be run before figureB(). Outputs files to the working directory. Might take a while.
    figureB(design)
