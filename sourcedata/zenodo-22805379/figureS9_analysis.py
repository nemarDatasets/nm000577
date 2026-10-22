import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd
import scipy as sp
import sklearn as sk
import os

plt.rcParams['svg.fonttype'] = 'none'

def fourier_transform(x, fs):
    N = len(x)
    period = 1 / fs
    freqs = sp.fft.fftfreq(N, period)
    return freqs[:N//2], 2.0/N * np.abs(sp.fft.fft(x))[:N//2]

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

def sm_filter(x, kernel_size=101):
    lf_comp = sp.signal.medfilt(x, kernel_size=kernel_size)
    hf_comp = x - lf_comp
    return hf_comp, lf_comp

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
                signal_filt, _ = sm_filter(segment, kernel_size=filter_params["kernel_size"])
                # b, a = sp.signal.iirfilter(4, filter_params["corner"], btype="highpass", fs=fs)
                # signal_filt = sp.signal.lfilter(b, a, segment)
            else:
                signal_filt = segment
            
            train = remove_double_stims(segment, train, fs)
            
            waves_raw = np.asarray([segment[i+stim_r+cut: i+span-stim_r] for i in train])
            waves_raw = (waves_raw - np.median(waves_raw, axis=1).reshape(-1, 1)) / norm
            
            if nucleus == "GPi" and f == 100 and filter_params != None:
                wave = signal_filt[train[0]+stim_r+cut: train[0]+span-stim_r]
                wave = (wave - np.median(wave)) / norm
                met = calculate_scores(waves_raw[0], wave)
                metrics = np.append(metrics, met)
                continue
            
            waves_i = np.asarray([signal_filt[i+stim_r+cut: i+span-stim_r] for i in train])
            waves_i = (waves_i - np.median(waves_i, axis=1).reshape(-1, 1)) / norm
            
            mets = calculate_scores(waves_raw.T, waves_i.T)
            metrics = np.append(metrics, mets)
            
    return metrics


def figureS9A():
    
    demo_filepath = "./data/stn/p2_s1_stn.csv"
    fs = 10000
    
    mosaic = [["raw", "raw", "zraw"],
              ["filt", "filt", "zfilt"]]
    fig, ax = plt.subplot_mosaic(mosaic, figsize=(8.27, 11.69/2.5), layout='constrained', sharey=False, sharex=False)
    mosaicf = [["raw", "filt"]]
    figf, axf = plt.subplot_mosaic(mosaicf, figsize=(8.27, 11.69/3), layout='constrained', sharey=True, sharex=True)
    
    signal = pd.read_csv(demo_filepath)["Values"].values
    stimtrain = detect_epochs(signal, fs=fs, freq=100)[2]
    
    pre_train = int(0.15*fs)
    n_pulses = 50
    zoom_pulses = [30, 38]
    buffer = int(0.005*fs)
    
    segment_indices = np.arange(stimtrain[0]-pre_train, stimtrain[n_pulses])
    zoom_indices = np.arange(stimtrain[zoom_pulses[0]]+buffer, stimtrain[zoom_pulses[1]]-buffer)
    
    hp_raw, lp_raw = sm_filter(signal, kernel_size=201)
    segment = signal[segment_indices]
    hp_segment, lp_segment = hp_raw[segment_indices], lp_raw[segment_indices]
    segment_zoom = signal[zoom_indices]
    hp_zoom, lp_zoom = hp_raw[zoom_indices], lp_raw[zoom_indices]
    
    f, fft_segment = fourier_transform(segment, fs)
    f, fft_hp = fourier_transform(hp_segment, fs)
    axf["raw"].plot(f, fft_segment)
    axf["filt"].plot(f, fft_hp)
    lim = 750
    axf["raw"].set_xlim([-0.05*lim, lim])
    axf["raw"].set_xlabel("Frequency (Hz)")
    axf["filt"].set_xlabel("Frequency (Hz)")
    axf["raw"].set_ylabel("Amplitude")
    axf["raw"].set_title("Raw")
    axf["filt"].set_title("filt")
    
    t = np.arange(len(segment))/fs*1e3
    t_zoom = (zoom_indices - (stimtrain[0]-pre_train))/fs*1e3
    
    t0z = t[stimtrain[zoom_pulses[0]]+buffer-(stimtrain[0]-pre_train)]
    tfz = t[stimtrain[zoom_pulses[1]]+buffer-(stimtrain[0]-pre_train)]
    
    ax["raw"].plot(t, segment)
    ax["raw"].plot(t, lp_segment)
    ax["filt"].plot(t, hp_segment)
    
    ax["zraw"].plot(t_zoom, segment_zoom)
    ax["zraw"].plot(t_zoom, lp_zoom)
    ax["zfilt"].plot(t_zoom, hp_zoom)
    
    pp = 1
    ppz = 0.25
    
    rect_width = len(t_zoom)/fs*1e3
    rect_raw = mpl.patches.Rectangle(xy=(t0z, -ppz), 
                                     width=rect_width, 
                                     height=2*ppz,
                                     fill=False,
                                     edgecolor='k',
                                     lw=2,
                                     zorder=3,
                                     )
    rect_flat = mpl.patches.Rectangle(xy=(t0z, -ppz),
                                       width=rect_width,
                                       height=2*ppz,
                                       fill=False,
                                       edgecolor='k',
                                       lw=2,
                                       zorder=3,
                                       )
    ax['raw'].add_patch(rect_raw)
    ax['filt'].add_patch(rect_flat)
    
    ax["raw"].set_ylim([-pp, pp])
    ax["filt"].set_ylim([-pp, pp])
    ax["zraw"].set_ylim([-ppz, ppz])
    ax["zfilt"].set_ylim([-ppz, ppz])
    ax["raw"].set_xlim([t[0], t[-1]])
    ax["filt"].set_xlim([t[0], t[-1]])
    ax["zraw"].set_xlim([t_zoom[0], t_zoom[-1]])
    ax["zfilt"].set_xlim([t_zoom[0], t_zoom[-1]])
    
    plt.show()


def figureS9B():
    
    STN_DIRPATH = './data/stn'
    GPI_DIRPATH = './data/gpi'
    WMT_DIRPATH = './data/wmt'
    
    nuclei = {"WMT": WMT_DIRPATH, "STN": STN_DIRPATH, "GPi": GPI_DIRPATH}
    fs = 1000
    
    kernel_sizes = np.linspace(int(0.001*fs), int(0.03*fs), 50, dtype=int)
    
    mosaic = [["WMT", "STN", "GPi"]]
    fig, ax = plt.subplot_mosaic(mosaic, figsize=(8.27, 11.69/4.25), layout='constrained')
    
    for n, dirpath in nuclei.items():
        statistics = np.empty(0)
        pvalues = np.empty(0)
        p_intervals = np.zeros((2, 1))
        for ki, k in enumerate(kernel_sizes):
            
            if k % 2 == 0:
                k += 1
            params = {"kernel_size": k}
            
            print(n, ki, k)
            
            metrics = compute_metrics(dirpath, f=100, nucleus=n, filter_params=params)
            
            stat = np.median(metrics)
            p = len(metrics[metrics > 0.95]) / len(metrics)
            pilb, piub = np.percentile(metrics, 5), np.percentile(metrics, 95)
            
            statistics = np.append(statistics, stat)
            pvalues = np.append(pvalues, p)
            p_intervals = np.append(p_intervals, np.reshape([pilb, piub], (2, 1)), axis=1)
        
        p_intervals = np.delete(p_intervals, 0, axis=1)
        ks = kernel_sizes/fs*1e3
        ax[n].plot(ks, statistics, ".-")
        ax[n].fill_between(ks, p_intervals[0], p_intervals[1], alpha=0.2)
        ax[n].axhline(0.95, linestyle="dashed")
        
        ax[n].set_title(n)
        ax[n].set_xlabel("Kernel size (ms)")
    
    ax["WMT"].set_ylabel("R2 statistic")
    
    plt.show()


if __name__ == "__main__":
    figureS9A()
    figureS9B()            
