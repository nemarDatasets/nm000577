import scipy as sp
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd


def make_pulse(t, A, C, g, t_start):
    phaseorder="CF"
    amplitude=100
    pulsewidth=150
    interphasedelay=53
    
    fs = 10000
    
    pulse = np.zeros(len(t))
    if phaseorder.upper() == "CF":
        phases = [-1, 1]
    elif phaseorder.upper() == "AF":
        phases = [1, -1]
    
    I_source = np.zeros(len(t))
    I_source[t <= pulsewidth] = phases[0]*amplitude
    I_source[(t >= pulsewidth+interphasedelay) & (t <= 2*pulsewidth+interphasedelay)] = phases[-1]*amplitude
    
    shift = int(t_start*1e-6*fs)
    if shift > 0:
        I_source = np.append([0]*shift, I_source)[:-shift]
    
    def dVdt(t, V, I):
        return 1/C*(I - g*V)

    V0 = 0
    Vt = np.asarray([V0])
    h = np.diff(t)[0]
    for i, ti in enumerate(t):
        Vi = Vt[-1]
        Ii = I_source[i]
        V_next = Vi + h*dVdt(ti, Vi, Ii)
        Vt = np.append(Vt, V_next)
    pulse = A*Vt[:-1]
    
    return pulse


def fourier_transform(x, fs):
    N = len(x)
    period = 1 / fs
    freqs = sp.fft.fftfreq(N, period)
    return freqs[:N//2], 2.0/N * np.abs(sp.fft.fft(x))[:N//2]


def figure4():
    
    filepath = "./data/wmt/p7_s1_wmt.csv"
    
    fs = 10000
    values = pd.read_csv(filepath)["Values"].values
    
    values = values[: int(15*fs)]
    t = np.arange(len(values))/fs
    
    b, a = sp.signal.iirfilter(4, 100, btype="highpass", fs=fs)
    filtered = sp.signal.filtfilt(b, a, values)
    stims, _ = sp.signal.find_peaks(filtered, height=max(filtered)/2)
    
    r_pre = 0.4
    r_post = 2
    
    waves = [values[i-int(r_pre/1000*fs): i+int(r_post/1000*fs)] for i in stims]
    mean = np.mean(waves, axis=0)
    
    t = np.arange(int(r_pre/1000*fs)+int(r_post/1000*fs))/fs*1000*1000
    
    C0 =  15
    g0 =  0.1
    t_start0 = 0
    
    pulse = make_pulse(t, 1, C0, g0, t_start0)
    A0 = (max(mean)-min(mean)) / (max(pulse)-min(pulse))
    
    p0 = [A0, C0, g0, t_start0]
    popt, _ = sp.optimize.curve_fit(make_pulse, t, mean, p0, maxfev=100000, nan_policy="omit")
    fit = make_pulse(t, *popt)
    
    # Generate stimulation train
    freq = 100    # Hz
    duration = 3    # seconds
    
    train = np.zeros(int(duration*fs))
    t = np.arange(len(train))/fs*1000
    for i in np.linspace(0, len(train), freq*duration, dtype=int)[:-1]:
        train[i: i+len(fit)] = fit
    
    # Plots
    # Fig 2A: demo of time- and frequency-domain representation of stimulation trains
    plt.rcParams['svg.fonttype'] = 'none'
    mosaic = [["td-demo", "td-demo", "td-demo", "fd-demo", "fd-demo", "fd-demo"],
            ["td-n0", "td-n0", "td-n1", "td-n1", "td-n2", "td-n2"],
            ["fd-n0", "fd-n0", "fd-n1", "fd-n1", "fd-n2", "fd-n2"],
            ["td-hp", "td-hp", "td-lp", "td-lp", "td-bp", "td-bp"],
            ["fd-hp", "fd-hp", "fd-lp", "fd-lp", "fd-bp", "fd-bp"]
            ]
    fig, ax = plt.subplot_mosaic(mosaic, figsize=(8.27, 11.69/1.25), layout='constrained')
    
    slice_indices = np.arange(int(0.0065*fs), int((0.0065+4*0.01)*fs))
    upper_f_lim = 1500
    
    train_f, train_fd = fourier_transform(train, fs)
    ax["td-demo"].plot(t[slice_indices], train[slice_indices])
    ax["fd-demo"].plot(train_f[train_f < upper_f_lim], train_fd[train_f < upper_f_lim])
    ax["td-demo"].set_yticks([])
    ax["fd-demo"].set_yticks([])
    ax["fd-demo"].set_xticks(np.arange(0, upper_f_lim, 200))
    ax["td-demo"].set_title("time domain: 100 Hz artificial stimulation train")
    ax["fd-demo"].set_title("frequency domain: 100 Hz harmonic distribution")
    ax["td-demo"].set_xlabel("Time (ms)")
    ax["fd-demo"].set_xlabel("Frequency (Hz)")
    
    # Fig 2B: notch knock-outs -- filter-induced blanking of harmonics to demonstrate the origins of FIO
    def notch_params(f, fs):
        return sp.signal.iirnotch(f, 9.17, fs)
    pp_scaler = 3
    
    n0_td = sp.signal.lfilter(*notch_params(100, fs), train)
    n0_f, n0_fd = fourier_transform(n0_td, fs)
    ax["td-n0"].plot(t[slice_indices], n0_td[slice_indices])
    ax["fd-n0"].plot(train_f[train_f < upper_f_lim], train_fd[train_f < upper_f_lim], "r--")
    ax["fd-n0"].plot(n0_f[n0_f < upper_f_lim], n0_fd[n0_f < upper_f_lim])
    ax["td-n0"].set_yticks([])
    ax["fd-n0"].set_yticks([])
    ax["fd-n0"].set_xticks(np.arange(0, upper_f_lim, 200))
    ax["td-n0"].set_ylabel("time domain")
    ax["fd-n0"].set_ylabel("frequency domain")
    ax["td-n0"].set_title("100 Hz")
    ax["td-n0"].set_ylim(-max(n0_td)/pp_scaler, max(n0_td)/pp_scaler)
    ax["td-n0"].set_xlabel("Time (ms)")
    ax["fd-n0"].set_xlabel("Frequency (Hz)")
    
    n1_td = sp.signal.lfilter(*notch_params(200, fs), train)
    n1_f, n1_fd = fourier_transform(n1_td, fs)
    ax["td-n1"].plot(t[slice_indices], n1_td[slice_indices])
    ax["fd-n1"].plot(train_f[train_f < upper_f_lim], train_fd[train_f < upper_f_lim], "r--")
    ax["fd-n1"].plot(n1_f[n1_f < upper_f_lim], n1_fd[n1_f < upper_f_lim])
    ax["td-n1"].set_yticks([])
    ax["fd-n1"].set_yticks([])
    ax["fd-n1"].set_xticks(np.arange(0, upper_f_lim, 200))
    ax["td-n1"].set_title("200 Hz")
    ax["td-n1"].set_ylim(-max(n1_td)/pp_scaler, max(n1_td)/pp_scaler)
    ax["td-n1"].set_xlabel("Time (ms)")
    ax["fd-n1"].set_xlabel("Frequency (Hz)")
    
    n2_td = sp.signal.lfilter(*notch_params(500, fs), train)
    n2_f, n2_fd = fourier_transform(n2_td, fs)
    ax["td-n2"].plot(t[slice_indices], n2_td[slice_indices])
    ax["fd-n2"].plot(train_f[train_f < upper_f_lim], train_fd[train_f < upper_f_lim], "r--")
    ax["fd-n2"].plot(n2_f[n2_f < upper_f_lim], n2_fd[n2_f < upper_f_lim])
    ax["td-n2"].set_yticks([])
    ax["fd-n2"].set_yticks([])
    ax["fd-n2"].set_xticks(np.arange(0, upper_f_lim, 200))
    ax["td-n2"].set_title("500 Hz")
    ax["td-n2"].set_ylim(-max(n2_td)/pp_scaler, max(n2_td)/pp_scaler)
    ax["td-n2"].set_xlabel("Time (ms)")
    ax["fd-n2"].set_xlabel("Frequency (Hz)")
    
    # Fig 2C: HP, LP, BP examples at common frequencies to show combined harmonic removal cases
    hpco = 300
    lpco = 1000
    hp_td = sp.signal.lfilter(*sp.signal.iirfilter(4, hpco, btype="highpass", fs=fs), train)
    hp_f, hp_fd = fourier_transform(hp_td, fs)
    ax["td-hp"].plot(t[slice_indices], hp_td[slice_indices])
    ax["fd-hp"].plot(train_f[train_f < upper_f_lim], train_fd[train_f < upper_f_lim], "r--")
    ax["fd-hp"].plot(hp_f[hp_f < upper_f_lim], hp_fd[hp_f < upper_f_lim])
    ax["td-hp"].set_yticks([])
    ax["fd-hp"].set_yticks([])
    ax["fd-hp"].set_xticks(np.arange(0, upper_f_lim, 200))
    ax["td-hp"].set_ylabel("time domain")
    ax["fd-hp"].set_ylabel("frequency domain")
    ax["td-hp"].set_title(f"{hpco} highpass")
    ax["td-hp"].set_ylim(-max(hp_td)/pp_scaler, max(hp_td)/pp_scaler)
    ax["td-hp"].set_xlabel("Time (ms)")
    ax["fd-hp"].set_xlabel("Frequency (Hz)")
    
    lp_td = sp.signal.lfilter(*sp.signal.iirfilter(4, lpco, btype="lowpass", fs=fs), train)
    lp_f, lp_fd = fourier_transform(lp_td, fs)
    ax["td-lp"].plot(t[slice_indices], lp_td[slice_indices])
    ax["fd-lp"].plot(train_f[train_f < upper_f_lim], train_fd[train_f < upper_f_lim], "r--")
    ax["fd-lp"].plot(lp_f[lp_f < upper_f_lim], lp_fd[hp_f < upper_f_lim])
    ax["td-lp"].set_yticks([])
    ax["fd-lp"].set_yticks([])
    ax["fd-lp"].set_xticks(np.arange(0, upper_f_lim, 200))
    ax["td-lp"].set_title(f"{lpco} lowpass")
    ax["td-lp"].set_ylim(-max(lp_td)/pp_scaler, max(lp_td)/pp_scaler)
    ax["td-lp"].set_xlabel("Time (ms)")
    ax["fd-lp"].set_xlabel("Frequency (Hz)")
    
    bp_td = sp.signal.lfilter(*sp.signal.iirfilter(4, [hpco, lpco], btype="bandpass", fs=fs), train)
    bp_f, bp_fd = fourier_transform(bp_td, fs)
    ax["td-bp"].plot(t[slice_indices], bp_td[slice_indices])
    ax["fd-bp"].plot(train_f[train_f < upper_f_lim], train_fd[train_f < upper_f_lim], "r--")
    ax["fd-bp"].plot(bp_f[bp_f < upper_f_lim], bp_fd[bp_f < upper_f_lim])
    ax["td-bp"].set_yticks([])
    ax["fd-bp"].set_yticks([])
    ax["fd-bp"].set_xticks(np.arange(0, upper_f_lim, 200))
    ax["td-bp"].set_title(f"{hpco}, {lpco} bandpass")
    ax["td-bp"].set_ylim(-max(bp_td)/pp_scaler, max(bp_td)/pp_scaler)
    ax["td-bp"].set_xlabel("Time (ms)")
    ax["fd-bp"].set_xlabel("Frequency (Hz)")
    
    plt.show()


if __name__ == "__main__":
    figure4()
