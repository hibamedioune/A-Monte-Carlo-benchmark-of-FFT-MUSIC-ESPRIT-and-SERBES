% =========================================================================
% RIGOROUS AND FAIR BENCHMARK: FFT, ESPRIT, MUSIC and SERBES
% PREREQUISITE: multFreqEst.m in the same folder
% =========================================================================
 
rng(1); % Correction 8: Seed fixing for reproducibility
 
Nh = 8; 
snr_list = 0:10:30; % SNR from 0 to 30 dB with a step of 10
num_iterations = 100; % Configuration at 100 iterations
  
% Fixed physical assumption for SERBES (No cheating with f_theo_all!)
min_spacing_hypothese = 5.0; % Correction 6: Maintained at 5 Hz (correct and blind)
 
% Initialization of matrices to store the final average metrics
mean_rmse = zeros(length(snr_list), 4); % columns: FFT, ESPRIT, MUSIC, SERBES
mean_mae  = zeros(length(snr_list), 4);
mean_nmse = zeros(length(snr_list), 4);
mean_pd   = zeros(length(snr_list), 4); % Detection Rate (Pd)
mean_time = zeros(length(snr_list), 4);
mean_mem  = zeros(length(snr_list), 4); % Storage of average memory occupation (KB)
 
% Fixed tolerance threshold for a fair benchmark (in Hz)
tol_match_globale = 1.5; 
 
for snr_idx = 1:length(snr_list)
    current_snr = snr_list(snr_idx);
    
    % Accumulators for iterations
    accum_rmse = zeros(num_iterations, 4);
    accum_mae  = zeros(num_iterations, 4);
    accum_nmse = zeros(num_iterations, 4);
    accum_pd   = zeros(num_iterations, 4);
    accum_time = zeros(num_iterations, 4);
    accum_mem  = zeros(num_iterations, 4); % Memory accumulator per iteration
    
    fprintf('\n>>> Running simulation for SNR = %d dB (%d iterations)... <<<\n', current_snr, num_iterations);
 
    % Start of iteration loop (executed 100 times)
    for iter = 1:num_iterations
        
        %% --- 1. PARAMETERS AND THEORETICAL CALCULATION ---
        fs_line = 50;
        g       = 0.033;
        p_poles = 2;
        i_idx   = [1, 3, 5];
        Fs      = 1000;
        T       = 3.0;
        t       = 0:1/Fs:T-1/Fs;
 
        fccd = []; fccg = [];
        for kk = 1:Nh
            fccd = [fccd, abs(fs_line .* ((kk./p_poles).*(1-g) + i_idx))];
            fccg = [fccg, abs(fs_line .* ((kk./p_poles).*(1-g) - i_idx))];
        end
        f_theo_all = sort(unique([fs_line, fccd, fccg]))';
        K = length(f_theo_all); 
 
        %% --- 2. REAL SIGNAL GENERATION ---
        amplitude_defaut = 1.4;  
        x_real = 2.0 * sin(2*pi*fs_line*t);
        for f = [fccd, fccg]
            x_real = x_real + amplitude_defaut * sin(2*pi*f*t);
        end
        x_real = awgn(x_real, current_snr, 'measured');
 
        %% --- 2bis. COMPLEX SIGNAL FOR ALL METHODS ---
        phi_line = 2*pi*rand();
        x_complex = 2.0 * exp(1i*(2*pi*fs_line*t + phi_line));
        for f = [fccd, fccg]
            phi_k = 2*pi*rand();
            x_complex = x_complex + amplitude_defaut * exp(1i*(2*pi*f*t + phi_k));
        end
        noise_power = var(x_real) / 10^(current_snr/10);
        noise_complex = sqrt(noise_power/2) * (randn(size(t)) + 1i*randn(size(t)));
        x_complex = x_complex + noise_complex;
 
        %% --- 3. CORRECTED FFT ALGORITHM (PURE TIME & HIGH RESOLUTION) ---
        tic;
        N_fft  = length(x_complex);
        X_fft  = abs(fft(x_complex)/N_fft);
        f_axis = (0:N_fft-1)*(Fs/N_fft);
        info = whos('X_fft','f_axis');
        mem_fft = sum([info.bytes])/1024;   % KB
        t_fft = toc; % End of pure FFT timing (Correction 9: correct)
 
        % FFT post-processing (Excluded from time)
        matched_fft = zeros(size(f_theo_all));
        for i = 1:length(f_theo_all)
            zone = (f_axis > f_theo_all(i)-tol_match_globale & f_axis < f_theo_all(i)+tol_match_globale);
            [~, idx_max] = max(X_fft(zone));
            f_zone = f_axis(zone);
            if ~isempty(f_zone) && any(zone)
               matched_fft(i) = f_zone(idx_max);
            else
               matched_fft(i) = NaN;
            end
        end
 
 
        %% --- 4. CORRECTED ESPRIT ALGORITHM (PURE TIME) ---
        tic;
        L = floor(length(x_complex)/3);
        H_mat = hankel(x_complex(1:L), x_complex(L:end));
        [U, S, V] = svd(H_mat,'econ');
        p_order = K; 
        Us  = U(:, 1:p_order);
        Phi = Us(1:end-1,:) \ Us(2:end,:);
        info = whos('H_mat','U','S','V','Us','Phi');
        mem_esprit = sum([info.bytes])/1024;
        f_esprit_raw   = angle(eig(Phi)) * Fs / (2*pi);
        t_esprit = toc; % End of pure ESPRIT timing (Correction 9: correct)
 
        % ESPRIT post-processing (Excluded from time)
        f_esprit_pos   = f_esprit_raw(f_esprit_raw > 0.5 & f_esprit_raw < Fs/2);
        % Correction 5: Rounding precision increased to 6 decimals
        f_esprit_clean = unique(round(sort(f_esprit_pos), 6));
        
        matched_esprit = zeros(size(f_theo_all));
        used_esp = false(size(f_esprit_clean));
        for i = 1:length(f_theo_all)
            if isempty(f_esprit_clean)
                matched_esprit(i) = NaN;
                continue;
            end
            dists = abs(f_esprit_clean - f_theo_all(i));
            dists(used_esp) = Inf;
            [val, idx] = min(dists);
            if val < tol_match_globale
                matched_esprit(i) = f_esprit_clean(idx);
                used_esp(idx) = true;
            else
                matched_esprit(i) = NaN;
            end
        end
 
        %% --- 4bis. CORRECTED MUSIC ALGORITHM (PURE TIME) ---
        tic;
        [P_music, f_music_axis] = pmusic(x_complex, p_order, 65536, Fs, ...
                                             floor(length(x_complex)/4), floor(length(x_complex)/4) - 1); % Correction R2: maximum overlap (nwin-1) -> 2251 segments instead of 7
        info = whos('P_music','f_music_axis');
        mem_music = sum([info.bytes])/1024;
        t_music = toc; % End of pure MUSIC timing (Correction 9: correct)
 
        % MUSIC post-processing (Excluded from time)
        % Correction 4: Robust peak search with MinPeakDistance
        [pks, locs] = findpeaks(P_music, ...
            'SortStr', 'descend', ...
            'MinPeakDistance', round(1/(Fs/65536))); % Correction R2: 1 Hz < 2*g*fs = 3.3 Hz (5 Hz eliminated 98.35 and 201.65 Hz)
            
        [~, sort_idx] = sort(pks, 'descend');
        top_locs = locs(sort_idx(1:min(length(locs), p_order)));
        f_music_peaks = sort(f_music_axis(top_locs));
        matched_music = zeros(size(f_theo_all));
        used_mus = false(size(f_music_peaks));
        for i = 1:length(f_theo_all)
            if isempty(f_music_peaks)
                matched_music(i) = NaN;
                continue;
            end
            dists = abs(f_music_peaks - f_theo_all(i));
            dists(used_mus) = Inf;
            [val, idx] = min(dists);
            if val < tol_match_globale
                matched_music(i) = f_music_peaks(idx);
                used_mus(idx) = true;
            else
                matched_music(i) = NaN;
            end
        end
 
        %% --- 5. SERBES ALGORITHM (PURE TIME - STRICT ORDER K) ---
        tic;  
        % Direct use of theoretical order K without any modification
        [f_serbes_raw, ~] = multFreqEst(x_complex, K, 'Fs', Fs); 
        
        info = whos('f_serbes_raw');
        mem_serbes = sum([info.bytes])/1024;
        t_serbes = toc; 
 
        % SERBES post-processing
        f_serbes_pos = sort(real(f_serbes_raw));
        f_serbes_pos = f_serbes_pos(f_serbes_pos > 0.5 & f_serbes_pos < Fs/2);
 
        matched_serbes = zeros(size(f_theo_all));
        used_ser = false(size(f_serbes_pos));
        for i = 1:length(f_theo_all)
            if isempty(f_serbes_pos), matched_serbes(i) = NaN; continue; end
            dists = abs(f_serbes_pos - f_theo_all(i));
            dists(used_ser) = Inf;
            [val, idx] = min(dists);
            if val < tol_match_globale
                matched_serbes(i) = f_serbes_pos(idx);
                used_ser(idx) = true;
            else
                matched_serbes(i) = NaN;
            end
        end
 
 
        %% --- 6. ERROR CALCULATION FOR THIS ITERATION ---
        Erreur_FFT    = abs(f_theo_all - matched_fft);
        Erreur_ESPRIT = abs(f_theo_all - matched_esprit);
        Erreur_MUSIC  = abs(f_theo_all - matched_music);
        Erreur_SERBES = abs(f_theo_all - matched_serbes);
 
        %% --- 7. METRICS CALCULATION (WITH DETECTION RATE AND OMITNAN) ---
        % Correction 10: Robust NaN handling with 'omitnan'
        calc_metrics = @(err, f_ref) deal( ...
          sqrt(mean(err(~isnan(err)).^2, 'omitnan')), ...
          mean(abs(err(~isnan(err))), 'omitnan'), ...
          mean(err(~isnan(err)).^2, 'omitnan') / mean(f_ref(~isnan(err)).^2, 'omitnan'), ...
          sum(~isnan(err)) / length(err) * 100); % Detection Rate (Pd)
 
        [r_fft, m_fft, n_fft, pd_fft] = calc_metrics(Erreur_FFT,  f_theo_all);
        [r_esp, m_esp, n_esp, pd_esp] = calc_metrics(Erreur_ESPRIT, f_theo_all);
        [r_mus, m_mus, n_mus, pd_mus] = calc_metrics(Erreur_MUSIC, f_theo_all);
        [r_ser, m_ser, n_ser, pd_ser] = calc_metrics(Erreur_SERBES, f_theo_all);
 
        accum_rmse(iter, :) = [r_fft, r_esp, r_mus, r_ser];
        accum_mae(iter, :)  = [m_fft, m_esp, m_mus, m_ser];
        accum_nmse(iter, :) = [n_fft, n_esp, n_mus, n_ser];
        accum_pd(iter, :)   = [pd_fft, pd_esp, pd_mus, pd_ser];
        accum_time(iter, :) = [t_fft, t_esprit, t_music, t_serbes];
        accum_mem(iter, :)  = [mem_fft, mem_esprit, mem_music, mem_serbes];
        
    end % End of iteration loop 'iter'
    
    %% --- 8. CALCULATION OF AVERAGES FOR CURRENT SNR ---
    mean_rmse(snr_idx, :) = mean(accum_rmse, 1, 'omitnan');
    mean_mae(snr_idx, :)  = mean(accum_mae, 1, 'omitnan');
    mean_nmse(snr_idx, :) = mean(accum_nmse, 1, 'omitnan');
    mean_pd(snr_idx, :)   = mean(accum_pd, 1, 'omitnan');
    mean_time(snr_idx, :) = mean(accum_time, 1, 'omitnan');
    mean_mem(snr_idx, :)  = mean(accum_mem, 1, 'omitnan');
    
    %% --- 9. RESULTS DISPLAY ---
    fprintf('\n================ AVERAGE RESULTS SNR = %d dB (Nh=%d, %d Iterations) ================\n', current_snr, Nh, num_iterations);
    T_res = table(f_theo_all, matched_fft, Erreur_FFT, matched_esprit, Erreur_ESPRIT, ...
                matched_music, Erreur_MUSIC, matched_serbes, Erreur_SERBES, ...
        'VariableNames', {'Theory', 'FFT', 'Err_FFT', 'ESPRIT', 'Err_ESPRIT', 'MUSIC', 'Err_MUSIC', 'SERBES', 'Err_SERBES'});
    disp(T_res);
    
    fprintf('\n--- GLOBAL METRICS COMPARISON (AVERAGE) ---\n');
    fprintf('FFT    : RMSE = %.4f | MAE = %.4f | NMSE = %.2e | Detection = %.1f%%\n', mean_rmse(snr_idx, 1), mean_mae(snr_idx, 1), mean_nmse(snr_idx, 1), mean_pd(snr_idx, 1));
    fprintf('ESPRIT : RMSE = %.4f | MAE = %.4f | NMSE = %.2e | Detection = %.1f%%\n', mean_rmse(snr_idx, 2), mean_mae(snr_idx, 2), mean_nmse(snr_idx, 2), mean_pd(snr_idx, 2));
    fprintf('MUSIC  : RMSE = %.4f | MAE = %.4f | NMSE = %.2e | Detection = %.1f%%\n', mean_rmse(snr_idx, 3), mean_mae(snr_idx, 3), mean_nmse(snr_idx, 3), mean_pd(snr_idx, 3));
    fprintf('SERBES : RMSE = %.4f | MAE = %.4f | NMSE = %.2e | Detection = %.1f%%\n', mean_rmse(snr_idx, 4), mean_mae(snr_idx, 4), mean_nmse(snr_idx, 4), mean_pd(snr_idx, 4));
    
    fprintf('\n--- RESOURCE PERFORMANCE (AVERAGE) ---\n');
    fprintf('Time (s)    | FFT: %.5f | ESPRIT: %.5f | MUSIC: %.5f | SERBES: %.5f\n', ...
          mean_time(snr_idx, 1), mean_time(snr_idx, 2), mean_time(snr_idx, 3), mean_time(snr_idx, 4));
    fprintf('Memory(KB)  | FFT: %.2f | ESPRIT: %.2f | MUSIC: %.2f | SERBES: %.2f\n', ...
          mean_mem(snr_idx, 1), mean_mem(snr_idx, 2), mean_mem(snr_idx, 3), mean_mem(snr_idx, 4));
end
 
%% --- 10. COMPARATIVE PLOTS AS A FUNCTION OF SNR ---
algos = {'FFT', 'ESPRIT', 'MUSIC', 'SERBES'};
colors = [0.2 0.6 1; 0.2 0.8 0.2; 1 0.4 0.2; 0.8 0.2 0.8];
 
figure('Name', 'Average RMSE vs SNR');
hold on;
for idx = 1:4
    plot(snr_list, mean_rmse(:, idx), '-o', 'LineWidth', 2, 'Color', colors(idx, :), 'DisplayName', algos{idx});
end
xlabel('SNR (dB)'); ylabel('Average RMSE (Hz)');
title(sprintf('RMSE as a function of SNR (Nh = %d, %d Iterations)', Nh, num_iterations));
legend('Location', 'best'); grid on;
 
% Evolution of Average MAE vs SNR
figure('Name', 'Average MAE vs SNR');
hold on;
for idx = 1:4
    plot(snr_list, mean_mae(:, idx), '-s', 'LineWidth', 2, 'Color', colors(idx, :), 'DisplayName', algos{idx});
end
xlabel('SNR (dB)'); ylabel('Average MAE (Hz)');
title(sprintf('MAE as a function of SNR (Nh = %d, %d Iterations)', Nh, num_iterations));
legend('Location', 'best'); grid on;
 
% Evolution of Detection Rate (Method Robustness)
figure('Name', 'Detection Rate vs SNR');
hold on;
for idx = 1:4
    plot(snr_list, mean_pd(:, idx), '-d', 'LineWidth', 2, 'Color', colors(idx, :), 'DisplayName', algos{idx});
end
xlabel('SNR (dB)'); ylabel('Detection Rate (%)');
title(sprintf('Detection reliability as a function of SNR (%d Iterations)', num_iterations));
ylim([0 105]); legend('Location', 'best'); grid on;
 
% Evolution of Average NMSE (Logarithmic Scale) vs SNR
figure('Name', 'Average NMSE vs SNR');
hold on;
for idx = 1:4
    semilogy(snr_list, mean_nmse(:, idx), '-^', 'LineWidth', 2, 'Color', colors(idx, :), 'DisplayName', algos{idx});
end
xlabel('SNR (dB)'); ylabel('Average NMSE (Log)');
title(sprintf('NMSE as a function of SNR (Nh = %d, %d Iterations)', Nh, num_iterations));
legend('Location', 'best'); grid on;
 
% Bar comparison of execution time
figure('Name', 'Average execution time per method');
b_time = bar(mean_time');
set(gca, 'XTickLabel', algos);
ylabel('Average time (s)');
title('Comparison of actual computation times (without post-processing)');
legend(arrayfun(@(x) sprintf('%d dB', x), snr_list, 'UniformOutput', false), 'Location', 'best');
grid on;
 
% New graph: Bar comparison of memory consumption (KB)
figure('Name', 'Average memory occupation per method');
b_mem = bar(mean_mem');
set(gca, 'XTickLabel', algos);
ylabel('Average memory (KB)');
title('Comparison of memory occupation (KB) (without post-processing)');
legend(arrayfun(@(x) sprintf('%d dB', x), snr_list, 'UniformOutput', false), 'Location', 'best');
grid on;