function [x, f_th] = generate_signal(il, scenario, C, Fe, T_rec)
% GENERATE_SIGNAL  Simulated stator current, calibrated on ITSC-UDG.
% Same signal model as the Monte Carlo benchmark of the paper
% (FFT / ESPRIT / MUSIC / SERBES): same fault frequencies
%     fccd = |fs_line*((kk/p_poles)*(1-g) + i_idx)|
%     fccg = |fs_line*((kk/p_poles)*(1-g) - i_idx)|
% same parameters (g = 0.033, p_poles = 2, i_idx = [1 3 5]), fundamental
% of amplitude 2.0, sine waves with random phases. Only the LEVELS of the lines,
% the noise and the effects of the real machine (S2..S5) come from the
% calibration on the ITSC-UDG measurements.
%
%   [x, f_th] = generate_signal(il, scenario, C, Fe, T_rec)
%
%   il       : fault level index = row of C.Lf
%              (1 = healthy, 2 = 10 %, 3 = 20 %, 4 = 30 %, 5 = 40 %)
%   scenario : 1..5, each scenario adds one effect to the previous one
%              S1 : fundamental + fault components (measured levels) + noise
%              S2 : + supply harmonics (C.harm)
%              S3 : + measured spurious lines (C.interf), stationary
%              S4 : + C.n_lines weak lines (-50 to -30 dB), random frequencies
%              S5 : + slow drift of the spurious line frequencies
%   C        : calibration (fields Lf, i_idx, SNR, harm, interf, n_lines),
%              optional fields: fs_line, g, p_poles, A0, driftHz, driftPer
%   Fe       : sampling frequency (Hz)
%   T_rec    : signal duration (s)
%
%   x        : real signal (column)
%   f_th     : TRUE frequencies of the fault components (column, sorted),
%              in the order of the columns of C.Lf (~31, 89, 151, 209, 271, 329 Hz)
%
% DESIGN CHOICES
%   - fs_line = 60 Hz (supply grid of the ITSC-UDG machine; the paper uses
%     50 Hz). With the paper's formula, 60 Hz gives exactly the
%     columns of C.Lf (~30, 90, ..., 330 Hz) and places the measured spurious
%     lines (57.6 / 62.4 Hz) around the fundamental.
%   - Nh = number of columns of C.Lf / (2 * number of i_idx) = 1: the measurement
%     shows 6 fault components (kk = 1).
%   - white Gaussian noise with standard deviation A0*sqrt(10^(-SNR/10)):
%     SNR = 33 dB -> median floor ~ -58.5 dB relative to the fundamental
%     over 1 s, as in the measurement. In the paper's convention
%     (awgn 'measured': SNR relative to the signal power),
%     this corresponds to an SNR ~ 30 dB.
%   - S4: lines placed more than 3 Hz away from the fault components, so that
%     the ground truth remains unambiguous.
%   - S5: instantaneous frequency f0 + driftHz*sin(2*pi*t/driftPer + phi),
%     driftHz = 0.5 Hz, driftPer = 5 s, random phase.

    % --- parameters (paper; can be overridden by the optional fields of C) ---
    fs_line  = getf(C, 'fs_line',  60);      % Hz (ITSC-UDG)
    g        = getf(C, 'g',        0.033);   % slip (paper)
    p_poles  = getf(C, 'p_poles',  2);       % pole pairs (paper)
    A0       = getf(C, 'A0',       2.0);     % fundamental amplitude (paper)
    driftHz  = getf(C, 'driftHz',  0.5);
    driftPer = getf(C, 'driftPer', 5);
    i_idx    = C.i_idx(:).';
    Nh       = size(C.Lf, 2) / (2*numel(i_idx));

    t = (0:1/Fe:T_rec-1/Fe).';

    % --- fault frequencies (paper's formula) ---
    fccd = []; fccg = [];
    for kk = 1:Nh
        fccd = [fccd, abs(fs_line .* ((kk./p_poles).*(1-g) + i_idx))]; %#ok<AGROW>
        fccg = [fccg, abs(fs_line .* ((kk./p_poles).*(1-g) - i_idx))]; %#ok<AGROW>
    end
    f_th = sort([fccd, fccg]).';
    A_th = A0 * 10.^(C.Lf(il, :).'/20);       % measured levels (dB / fundamental)

    % --- S1 : fundamental + fault components ---
    x = A0 * sin(2*pi*fs_line*t + 2*pi*rand);
    for i = 1:numel(f_th)
        x = x + A_th(i) * sin(2*pi*f_th(i)*t + 2*pi*rand);
    end

    % --- S2 : supply harmonics ---
    if scenario >= 2
        for i = 1:size(C.harm, 1)
            x = x + A0*10^(C.harm(i,2)/20) * sin(2*pi*C.harm(i,1)*fs_line*t + 2*pi*rand);
        end
    end

    % --- S3 : measured spurious lines (S5 : with slow drift) ---
    if scenario >= 3
        for i = 1:size(C.interf, 1)
            f0 = C.interf(i,1); a0 = A0*10^(C.interf(i,2)/20);
            ph = 2*pi*f0*t;
            if scenario >= 5      % phase = integral of the instantaneous frequency
                ph = ph - driftHz*driftPer*cos(2*pi*t/driftPer + 2*pi*rand);
            end
            x = x + a0 * sin(ph + 2*pi*rand);
        end
    end

    % --- S4 : many weak lines (dense spectrum) ---
    if scenario >= 4
        nl = 0;
        while nl < C.n_lines
            fl = 5 + (Fe/2 - 10)*rand;
            if min(abs(fl - f_th)) < 3, continue; end
            x  = x + A0*10^((-50 + 20*rand)/20) * sin(2*pi*fl*t + 2*pi*rand);
            nl = nl + 1;
        end
    end

    % --- noise (measured floor) ---
    x = x + A0*sqrt(10^(-C.SNR/10)) * randn(size(t));
end

function v = getf(C, name, default)
    if isfield(C, name), v = C.(name); else, v = default; end
end
