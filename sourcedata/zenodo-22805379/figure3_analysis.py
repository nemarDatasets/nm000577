import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import scipy.signal as sps
import os
import math
from sklearn.metrics import mean_squared_error


STN_DIRPATH = './data/stn'
GPI_DIRPATH = './data/gpi'
CONTROL_DIRPATH = './data/wmt'
ALL_DIRS = [STN_DIRPATH, GPI_DIRPATH, CONTROL_DIRPATH]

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


def get_af_cathodic_peaks(signal, af_peaks, fs):
    '''
    Changes index of AF stim to index of cathodic phase, since anodic phase is picked up by find_peaks method.
    '''
    radius = int(1.5/1000 * fs)
    cathodic_peaks = np.empty(0)
    for i in af_peaks:
        wave = signal[i-radius: i+radius]
        new_peak = i - radius + wave.argmin()    # Takes cathodic peak index for that stim.
        cathodic_peaks = np.append(cathodic_peaks, new_peak)
    return cathodic_peaks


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


def local_max_normalization(waves, shift, fs):
    '''
    Normalizes voltages according to maximum voltage across all ISIs within epoch.
    '''
    shift_thresh = 2
    if shift < shift_thresh:
        shift_idx = int((shift_thresh-shift)/1000*fs)
        post_stim = waves[:, shift_idx:]
        
        factor = np.max(post_stim)
    else:
        factor = np.max(waves)
    return waves / factor


def noise_normalization(waves, peaks, signal, fs):
    '''
    Normalizes voltages according to the variance of background noise before each epoch.
    '''
    # distance = int(0.5 * fs)
    # width = int(1 * fs)
    # segment = signal[int(peaks[0]-distance-width): int(peaks[0]-distance)]
    # factor = mean_squared_error([np.mean(segment)]*len(segment), segment, squared=False)
    # return waves / factor
    waves /= np.std(signal[int(peaks[0]-int(1.01*fs)): int(peaks[0]-int(0.01*fs))])
    return waves


def wave_avgs(dirpath, window, shift, freq, f_design=None, f_order=None, fc=None, w0=None, f_band='highpass', norm_method=1, target=None):
    fs = 10000
        
    af_waves = np.zeros((1, int(window/1000*fs)))
    cf_waves = np.zeros((1, int(window/1000*fs)))
    
    files = os.listdir(dirpath)
    for file_count, file in enumerate(files):            
        if not file.endswith('csv'):
            continue
        print(f'Processing: {file}')
        signal = pd.read_csv(f'{dirpath}/{file}')["Values"].values
        raw = signal.copy()
        if f_design != None:
            signal = filter_signal(signal, fs, f_design=f_design, w0=w0, fc=fc, order=f_order)
        
        epoch_indices = detect_epochs(signal, fs, freq=freq)
        
        for epoch_count, peaks in enumerate(epoch_indices):
            shift_idx = int(shift / 1000 * fs)
            window_idx = int(window / 1000 * fs)
            print(f'Processing epoch {epoch_count}')
            peaks = remove_double_stims(raw, peaks, fs)
            if len(peaks) == 0:
                continue
            af_epoch = epoch_is_af(signal, peaks, fs)
            if af_epoch:
                peaks = get_af_cathodic_peaks(signal, peaks, fs)
            epoch_waves = np.zeros((1, window_idx))
            for peak_count, i in enumerate(peaks):
                waveform = signal[int(i+shift_idx): int(i+shift_idx+window_idx)].reshape((1, window_idx))
                epoch_waves = np.append(epoch_waves, waveform, axis=0)
            epoch_waves = np.delete(epoch_waves, 0, axis=0)
            if norm_method == 1:
                norm_waves = noise_normalization(epoch_waves, peaks, signal, fs)
            elif norm_method == 2:
                norm_waves = local_max_normalization(epoch_waves, shift, fs)
            if af_epoch:
                af_waves = np.append(af_waves, norm_waves, axis=0)
            else:
                cf_waves = np.append(cf_waves, norm_waves, axis=0)
        
    af_waves = np.delete(af_waves, 0, axis=0)
    cf_waves = np.delete(cf_waves, 0, axis=0)
        
    return af_waves, cf_waves, fs


def confidence_intervals(cf_data, af_data):
    af_means = np.nanmean(af_data, axis=0)
    cf_means = np.nanmean(cf_data, axis=0)
    af_sd = np.nanstd(af_data, axis=0)
    cf_sd = np.nanstd(cf_data, axis=0)
    af_upper_ci = af_means + 1.96 * af_sd / math.sqrt(af_data.shape[0])
    af_lower_ci = af_means - 1.96 * af_sd / math.sqrt(af_data.shape[0])
    cf_upper_ci = cf_means + 1.96 * cf_sd / math.sqrt(cf_data.shape[0])
    cf_lower_ci = cf_means - 1.96 * cf_sd / math.sqrt(cf_data.shape[0])
    
    return af_lower_ci, af_upper_ci, cf_lower_ci ,cf_upper_ci


def filter_signal(signal, fs, f_design, f_band='highpass', fc=None, order=None, w0=None):
    bw = 30
    
    if f_design == 'notch' and w0 != None:
        b, a = sps.iirnotch(w0=w0, Q=w0/bw, fs=fs)
    elif f_design == 'butter' and fc != None and order != None:
        b, a = sps.iirfilter(order, fc, btype=f_band, ftype=f_design, fs=fs)
    
    return sps.filtfilt(b, a, signal)


def figure3():
    
    plot_map = [['cf0', 'cf1', 'cf2', 'cf3'],
                ['cf0', 'cf1', 'cf2', 'cf3'],
                ['af0', 'af1', 'af2', 'af3'],
                ['af0', 'af1', 'af2', 'af3'],
                ['.', '.', '.', '.'],
                ['.', '.', '.', '.'],
                ['.', '.', '.', '.'],
                ['.', '.', '.', '.'],
                ['.', '.', '.', '.'],
                ['.', '.', '.', '.']]
    fig, ax = plt.subplot_mosaic(plot_map, figsize=(8.27, 11.69), layout='constrained')
    
    w0 = 275
    stim_f = 100
    window = 10
    shift = -1
    
    norm_method = 1
    
    af_control_waves, cf_control_waves, fs = wave_avgs(CONTROL_DIRPATH, window, shift, stim_f, norm_method=norm_method)
    af_filt_waves, cf_filt_waves, _ = wave_avgs(CONTROL_DIRPATH, window, shift, stim_f, f_design='notch', w0=w0, norm_method=norm_method)
    af_stn_waves, cf_stn_waves, _ = wave_avgs(STN_DIRPATH, window, shift, stim_f, norm_method=norm_method)
    af_gpi_waves, cf_gpi_waves, _ = wave_avgs(GPI_DIRPATH, window, shift, freq=1, norm_method=norm_method, target='GPi')
    
    af_lower_ci_control, af_upper_ci_control, cf_lower_ci_control, cf_upper_ci_control = confidence_intervals(cf_control_waves, af_control_waves)
    af_lower_ci_filt, af_upper_ci_filt, cf_lower_ci_filt, cf_upper_ci_filt = confidence_intervals(cf_filt_waves, af_filt_waves)
    af_lower_ci_stn, af_upper_ci_stn, cf_lower_ci_stn, cf_upper_ci_stn = confidence_intervals(cf_stn_waves, af_stn_waves)
    af_lower_ci_gpi, af_upper_ci_gpi, cf_lower_ci_gpi, cf_upper_ci_gpi = confidence_intervals(cf_gpi_waves, af_gpi_waves)
    
    times = np.arange(shift, window+shift, 1000/fs)
        
    af_pp = 0.5
    cf_pp = 0.5
    lw = 3
    
    af_means = [np.mean(af_control_waves, axis=0), np.mean(af_filt_waves, axis=0), np.mean(af_stn_waves, axis=0), np.mean(af_gpi_waves, axis=0)]
    cf_means = [np.mean(cf_control_waves, axis=0), np.mean(cf_filt_waves, axis=0), np.mean(cf_stn_waves, axis=0), np.mean(cf_gpi_waves, axis=0)]
    
    af_ci_bounds = [
        [af_lower_ci_control, af_upper_ci_control],
        [af_lower_ci_filt, af_upper_ci_filt],
        [af_lower_ci_stn, af_upper_ci_stn],
        [af_lower_ci_gpi, af_upper_ci_gpi]]
    cf_ci_bounds = [
        [cf_lower_ci_control, cf_upper_ci_control],
        [cf_lower_ci_filt, cf_upper_ci_filt],
        [cf_lower_ci_stn, cf_upper_ci_stn],
        [cf_lower_ci_gpi, cf_upper_ci_gpi]]
    
    num_pairs = 4
    axis_pairs = [(f'cf{i}', f'af{i}') for i in range(num_pairs)]
    i = 0
    for cf_ax, af_ax in axis_pairs:
        times = np.arange(shift, len(cf_means[i])/fs*1000 + shift, 1000/fs)
        
        ax[cf_ax].plot(times, cf_means[i], linewidth=lw)
        ax[cf_ax].fill_between(x=times, y1=cf_ci_bounds[i][0], y2=cf_ci_bounds[i][1], alpha=0.5, label='_nolegend_')
        if norm_method == 2:
            ax[cf_ax].set_ylim([cf_means[i][0]-af_pp, cf_means[i][0]+af_pp])
        ax[cf_ax].set_xlim([shift, window+shift])
        ax[af_ax].plot(times, af_means[i], linewidth=lw)
        ax[af_ax].fill_between(x=times, y1=af_ci_bounds[i][0], y2=af_ci_bounds[i][1], alpha=0.5, label='_nolegend_')
        if norm_method == 2:
            ax[af_ax].set_ylim([af_means[i][0]-af_pp, af_means[i][0]+af_pp])
        ax[af_ax].set_xlim([shift, window+shift])
        
        # ax[cf_ax].set_ylim([-0.2, 0.5])
        # ax[af_ax].set_ylim([-0.35, 0.35])
        k = 5
        ax[cf_ax].set_ylim([k*-0.2, k*0.5])
        ax[af_ax].set_ylim([k*-0.35, k*0.35])
        if cf_ax == "cf0":
            ax[cf_ax].set_yticks(np.arange(k*-0.1, k*0.5, k*0.1))
            ax[af_ax].set_yticks(np.arange(k*-0.25, k*0.35, k*0.1))
        else:
            ax[cf_ax].set_yticks([])
            ax[af_ax].set_yticks([])
        ax[cf_ax].set_xlim([shift, window+shift])
        ax[af_ax].set_xlim([shift, window+shift])
        ax[cf_ax].set_xticks(np.arange(window-1))
        ax[af_ax].set_xticks(np.arange(window-1))
        
        i += 1
    
    fig.suptitle('Filler title')
    ax['cf0'].set_title('WMT')
    ax['cf1'].set_title('WMT-FIO.')
    ax['cf2'].set_title('STN')
    ax['cf3'].set_title('GPi')
    
    ax['cf0'].set_ylabel('CF')
    ax['af0'].set_ylabel('AF')
    ax['af0'].set_xlabel('Time (ms)')
    ax['af1'].set_xlabel('Time (ms)')
    ax['af2'].set_xlabel('Time (ms)')
    ax['af3'].set_xlabel('Time (ms)')
    
    k = 6
    ax3_ylim = [k*-0.2, k*0.7]
    ax['cf3'].set_ylim([ax3_ylim[0], ax3_ylim[1]])
    ax['af3'].set_ylim([ax3_ylim[0], ax3_ylim[1]])
    ax['cf3'].set_yticks(np.arange(ax3_ylim[0]+0.2, ax3_ylim[1], k*0.2))
    ax['af3'].set_yticks(np.arange(ax3_ylim[0]+0.2, ax3_ylim[1], k*0.2))
        
    plt.show()


if __name__ == "__main__":
    figure3()

