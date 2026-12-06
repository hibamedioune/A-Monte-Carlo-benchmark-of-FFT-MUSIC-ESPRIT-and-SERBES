% =========================================================================
% VALIDATION ON REAL DATA (RAWData_ITSC): FFT, ESPRIT, MUSIC, SERBES
% Prerequisite: multFreqEst.m in the same folder
% Toolboxes: Signal Processing (hilbert, findpeaks, pmusic)
%
% DATABASE STRUCTURE: S.itsc.<CASE>.RepetitionXX = 5000 x 3 matrix
%   CASE = ITSC_HLT (healthy), ITSC_A10..A40, ITSC_B10..B40, ITSC_C10..C40
%   -> each column x each repetition = 1 "Monte Carlo" trial (15/case)
%
% PRINCIPLE
%  1. Real signal -> analytic signal (hilbert), as in the simulation.
%  2. REFERENCE (no ground truth): mean periodogram (Hann, zero-
%     padding x8) of all trials of the case; prominent peaks = K
%     reference frequencies. Can be forced with cfg.fRefManual.
%  3. Each method estimates K frequencies on each trial, blindly.
%  4. Optional: additional complex noise (snr_list) to reproduce the
%     RMSE(SNR) curve of the simulation.
%  5. Metrics: RMSE, MAE, Pd, time, memory + bootstrap 95% CI, per case
%     and pooled; automatic check of the claimed ranking.
% =========================================================================
clear; clc; close all;
rng(1);

%% ========================= CONFIGURATION ================================
cfg.dataPath = 'RAWData_ITSC.mat';
cfg.root     = 'itsc';
cfg.Fs       = 1000;      % <<< MANDATORY: sampling frequency (Hz)
cfg.cols     = 1:3;      % analysed columns (phases)
cfg.maxReps  = Inf;      % max number of repetitions per case
cfg.cases    = {};       % {} = all; e.g. {'ITSC_HLT','ITSC_A10','ITSC_A40'}
cfg.snr_list = [Inf 10]; % Inf = raw data; otherwise SNR of the ADDED noise (dB)
cfg.noiseRep = 1;        % noise realisations per trial (if SNR is finite)
cfg.tol      = 1.5;      % matching tolerance (Hz)
cfg.minSepHz = 1.0;      % min. separation between peaks (Hz)
cfg.promDB   = 35;       % min. prominence of the reference peaks (dB)
cfg.peakAboveMedDB = 20; % a reference peak must exceed the spectrum median (noise floor) by this many dB
cfg.refMode  = 'trial';  % 'trial': reference PER TRIAL (full recording), test on sub-windows; 'case': reference common to the whole case
cfg.subDur   = 2.0;      % duration of the tested sub-windows (s) if refMode='trial'
cfg.nSub     = 3;        % number of sub-windows per trial
cfg.Kmax     = 20;       % max number of reference frequencies
cfg.fRefManual = [];     % imposed reference (Hz), otherwise automatic
cfg.useMDL   = true;     % true: K UNKNOWN, estimated blindly on each window (requested mode); false: K = reference K
cfg.kMethod  = 'mdl';    % K estimator: 'mdl' (Wax-Kailath) or 'peaks' (lines above the noise floor)
cfg.mdlSnapFactor = 1;   % MDL: multiplies the number of independent observations N/m (sensitivity; do not tune it to match K_ref)
cfg.mdlM     = 150;      % size of the covariance matrix for MDL (> KmaxMDL, << N)
cfg.mdlEffSnap = true;   % true: MDL with the number of INDEPENDENT observations (N/m) -> avoids overestimating K
cfg.mdlPlot  = false;     % plots the eigenvalues and the MDL curve of the 1st trial of the 1st case
cfg.KmaxMDL  = 40;       % maximum K allowed for MDL
cfg.quickMode = true;   % true: 3 cases, 2 repetitions, lightweight MUSIC

musicOverlapFrac = [];   % [] = maximum overlap (nwin-1) as in the simulation
if cfg.quickMode
    cfg.cases = {'ITSC_HLT','ITSC_A10','ITSC_A40'};
    cfg.maxReps = 2; musicOverlapFrac = 0.9;
end

algos  = {'FFT','ESPRIT','MUSIC','SERBES'};
claim.rmse = {'SERBES','ESPRIT','MUSIC','FFT'};
claim.time = {'FFT','SERBES','ESPRIT','MUSIC'};
claim.mem  = {'SERBES','FFT','MUSIC','ESPRIT'};

if isnan(cfg.Fs)
    error(['Set cfg.Fs. Tip: x=S.itsc.ITSC_HLT.Repetition01(:,1); x=x-mean(x); ' ...
           '[~,k]=max(abs(fft(x,2^20))(1:2^19)); Fs = f_grid/((k-1)/2^20)']);
end
Fs = cfg.Fs;

%% ========================= LOADING ======================================
S = load(cfg.dataPath);
root = S.(cfg.root);
caseNames = fieldnames(root);
if ~isempty(cfg.cases), caseNames = intersect(caseNames(:), cfg.cases(:), 'stable'); end
fprintf('%d cases to process. Fs = %g Hz\n', numel(caseNames), Fs);

nS = numel(cfg.snr_list);
pool = struct('sa',cell(1,nS),'ss',[],'cnt',[],'tot',[],'T',[],'Mem',[],'Ke',[],'ssC',[],'cntC',[]);
for si = 1:nS, pool(si).sa=[]; pool(si).ss=[]; pool(si).cnt=[]; pool(si).tot=[]; pool(si).T=[]; pool(si).Mem=[]; pool(si).Ke=[]; pool(si).ssC=[]; pool(si).cntC=[]; end
allRes = struct('case',{},'K',{},'fref',{},'snr',{},'tab',{});
didWarm = false;

%% ========================= LOOP OVER CASES ==============================
for ci = 1:numel(caseNames)
    cn = caseNames{ci};
    reps = fieldnames(root.(cn)); reps = reps(1:min(numel(reps), cfg.maxReps));
    X = {};
    for r = 1:numel(reps)
        A = root.(cn).(reps{r});
        for c = cfg.cols
            x = double(A(:,c)); x = x - mean(x);
            X{end+1} = hilbert(x); %#ok<SAGROW>
        end
    end
    nT = numel(X); N = numel(X{1});
    if ci == 1
        fprintf('N = %d samples/trial (%.3f s), FFT resolution = %.3f Hz\n', N, N/Fs, Fs/N);
    end

    if isempty(cfg.fRefManual), fref = refFromTrials(X, Fs, cfg);
    else, fref = sort(cfg.fRefManual(:)); end
    K = numel(fref);
    fprintf('\n#################### %s : %d trials, K = %d ####################\n', cn, nT, K);
    disp(fref.');
    if K < 1, warning('No reference for %s (lower promDB).', cn); continue; end

    if ~didWarm, warmup(X{1}, Fs, K, cfg, musicOverlapFrac); didWarm = true; end

    % --- per-trial references (full recording) if refMode = 'trial' ---
    isTrial = strcmp(cfg.refMode,'trial');
    trialRef = cell(nT,1);
    for it = 1:nT
        if ~isTrial || ~isempty(cfg.fRefManual), trialRef{it} = fref;
        else, trialRef{it} = refFromTrials(X(it), Fs, cfg); end
    end
    if isTrial
        fprintf('    Reference K per trial: mean %.1f (min %d, max %d)\n', ...
            mean(cellfun(@numel,trialRef)), min(cellfun(@numel,trialRef)), max(cellfun(@numel,trialRef)));
        Nsub = round(cfg.subDur*Fs); nW = cfg.nSub;
    else
        Nsub = N; nW = 1;
    end
    wStarts = round(linspace(1, N-Nsub+1, nW));

    for si = 1:nS
        snr = cfg.snr_list(si);
        nR  = ternary(isfinite(snr), cfg.noiseRep, 1);
        nTot = nT*nW*nR;
        sa = zeros(nTot,4); ss = sa; cnt = sa; TT = sa; MM = sa; ssC = sa; cntC = sa;
        Mf = nan(nTot, max(cfg.Kmax,K), 4);
        Kv = zeros(nTot,1); Ktot = zeros(nTot,1);
        row = 0;
        for it = 1:nT
            frT = trialRef{it}; Kt = numel(frT);
            for w = 1:nW
                for nr = 1:nR
                    row = row + 1;
                    Ktot(row) = Kt;
                    if Kt < 1, continue; end
                    seg = X{it}(wStarts(w):wStarts(w)+Nsub-1);
                    Nseg = numel(seg);
                    if isfinite(snr)
                        Pn  = mean(abs(seg).^2) / 10^(snr/10);
                        seg = seg + sqrt(Pn/2)*(randn(Nseg,1) + 1i*randn(Nseg,1));
                    end
                    % --- model order: MDL (blind) or reference K ---
                    if cfg.useMDL && strcmp(cfg.kMethod,'peaks')
                        [Ke, tMDL] = est_kpeaks(seg, Fs, cfg);
                    elseif cfg.useMDL
                        Meff = []; if cfg.mdlEffSnap, Meff = max(round(cfg.mdlSnapFactor*Nseg/cfg.mdlM),2); end
                        [Ke, tMDL, lamD, mdlD] = est_mdl(seg, cfg.mdlM, cfg.KmaxMDL, Meff);
                        if cfg.mdlPlot && ci==1 && si==1 && it==1 && w==1 && nr==1
                            figure('Name','MDL diagnostic');
                            subplot(1,2,1); plot(10*log10(lamD),'-o'); grid on; xlim([1 min(60,numel(lamD))]);
                            xlabel('index'); ylabel('eigenvalue (dB)'); title('Eigenvalue spectrum');
                            subplot(1,2,2); plot(0:numel(mdlD)-1, mdlD,'-o'); grid on;
                            xlabel('k'); ylabel('MDL(k)'); title(sprintf('K MDL = %d | K ref = %d', Ke, Kt));
                        end
                    else
                        Ke = Kt; tMDL = 0;
                    end
                    Kv(row) = Ke;
                    [f1,t1,m1] = est_fft   (seg, Fs, Ke, cfg.minSepHz);
                    [f2,t2,m2] = est_esprit(seg, Fs, Ke);
                    [f3,t3,m3] = est_music (seg, Fs, Ke, cfg.minSepHz, musicOverlapFrac);
                    [f4,t4,m4] = est_serbes(seg, Fs, Ke);
                    % the MDL time is added to each method (all of them need K)
                    t1 = t1+tMDL; t2 = t2+tMDL; t3 = t3+tMDL; t4 = t4+tMDL;
                    fe = {f1,f2,f3,f4};
                    MMa = nan(Kt,4);
                    for a = 1:4
                        mm = matchFreqs(frT, fe{a}, cfg.tol);
                        MMa(:,a) = mm(:);
                        e  = abs(frT(:) - mm(:));
                        ok = ~isnan(e);
                        sa(row,a) = sum(e(ok)); ss(row,a) = sum(e(ok).^2); cnt(row,a) = sum(ok);
                        Mf(row,1:Kt,a) = mm(:).';
                    end
                    % lines found by ALL FOUR methods: comparison on an identical set
                    comm = all(~isnan(MMa),2);
                    for a = 1:4
                        d = frT(comm) - MMa(comm,a);
                        ssC(row,a) = sum(d.^2); cntC(row,a) = sum(comm);
                    end
                    TT(row,:) = [t1 t2 t3 t4]; MM(row,:) = [m1 m2 m3 m4];
                end
            end
        end

        valid = Ktot > 0;
        rmse = sqrt(sum(ss,1)./max(sum(cnt,1),1)).';
        mae  = (sum(sa,1)./max(sum(cnt,1),1)).';
        pd   = 100*(sum(cnt,1)/max(sum(Ktot),1)).';
        sd = zeros(4,1);
        if ~isTrial   % inter-trial dispersion: only with a common reference
            for a = 1:4, sd(a) = mean(std(Mf(:,1:K,a),0,1,'omitnan'),'omitnan'); end
        else
            sd(:) = NaN;
        end
        rmseC = sqrt(sum(ssC,1)./max(sum(cntC,1),1)).';
        tab = table(algos(:), rmse, rmseC, mae, sd, pd, mean(TT(valid,:),1).', mean(MM(valid,:),1).', ...
            'VariableNames', {'Method','RMSE_Hz','RMSE_common_Hz','MAE_Hz','StdInterTrial_Hz','Pd_pct','Time_s','Mem_KB'});
        fprintf('\n--- %s | added SNR = %g dB ---\n', cn, snr); disp(tab);
        fprintf('    Mean reference K = %.1f | estimated K (MDL): mean %.1f, min %d, max %d, exact in %.0f %% of the windows\n', ...
            mean(Ktot(valid)), mean(Kv(valid)), min(Kv(valid)), max(Kv(valid)), 100*mean(Kv(valid)==Ktot(valid)));
        allRes(end+1) = struct('case',cn,'K',K,'fref',fref,'snr',snr,'tab',tab); %#ok<SAGROW>

        pool(si).sa  = [pool(si).sa;  sa];  pool(si).ss  = [pool(si).ss;  ss];
        pool(si).cnt = [pool(si).cnt; cnt]; pool(si).tot = [pool(si).tot; Ktot];
        pool(si).T   = [pool(si).T;   TT];  pool(si).Mem = [pool(si).Mem; MM];
        pool(si).Ke  = [pool(si).Ke;  [Kv, Ktot]];
        pool(si).ssC = [pool(si).ssC; ssC]; pool(si).cntC = [pool(si).cntC; cntC];
    end
end

%% ========================= POOLED RESULTS ===============================
fprintf('\n\n================ POOLED RESULTS (all cases) ================\n');
pooledTab = table();
for si = 1:nS
    snr = cfg.snr_list(si); P = pool(si);
    rmse = sqrt(sum(P.ss,1)./max(sum(P.cnt,1),1)).';
    mae  = (sum(P.sa,1)./max(sum(P.cnt,1),1)).';
    pd   = 100*(sum(P.cnt,1)/sum(P.tot)).';
    tm   = mean(P.T,1).'; mm = mean(P.Mem,1).';
    ci   = bootstrapRMSE_CI(P.ss, P.cnt, 1000);
    rmseC = sqrt(sum(P.ssC,1)./max(sum(P.cntC,1),1)).';
    ciC   = bootstrapRMSE_CI(P.ssC, P.cntC, 1000);
    tab  = table(algos(:), rmse, ci(:,1), ci(:,2), rmseC, ciC(:,1), ciC(:,2), mae, pd, tm, mm, ...
        'VariableNames', {'Method','RMSE_Hz','CI95_low','CI95_high','RMSE_common','CIc_low','CIc_high','MAE_Hz','Pd_pct','Time_s','Mem_KB'});
    fprintf('\n--- POOLED | added SNR = %g dB ---\n', snr); disp(tab);
    checkOrder(rmse, algos, claim.rmse, 'RMSE ');
    checkOrder(rmseC, algos, claim.rmse, 'RMSEco');
    fprintf('  (RMSEco = RMSE on the lines found by all 4 methods: %d common line-windows)\n', sum(P.cntC(:,1)));
    checkOrder(tm,   algos, claim.time, 'Time');
    checkOrder(mm,   algos, claim.mem,  'Memory');
    fprintf('  Estimated K (%s): mean estimated K = %.1f vs mean reference K = %.1f | exact in %.0f %% | mean bias = %+.1f\n', ...
        cfg.kMethod, mean(P.Ke(:,1)), mean(P.Ke(:,2)), 100*mean(P.Ke(:,1)==P.Ke(:,2)), mean(P.Ke(:,1)-P.Ke(:,2)));
    tab.SNR_dB = repmat(snr, 4, 1); pooledTab = [pooledTab; tab]; %#ok<AGROW>
end

%% ========================= PLOTS ========================================
colors = [0.2 0.6 1; 0.2 0.8 0.2; 1 0.4 0.2; 0.8 0.2 0.8];
snrLbl = arrayfun(@(s) ternary(isfinite(s), sprintf('%g dB',s), 'raw'), cfg.snr_list, 'UniformOutput', false);
figure('Name','ITSC validation - pooled results');
mets = {'RMSE_Hz','Pd_pct','Time_s'}; ylab = {'RMSE (Hz)','Detection (%)','Time (s)'};
for k = 1:3
    subplot(1,3,k); hold on;
    Y = reshape(pooledTab.(mets{k}), 4, nS);
    for a = 1:4
        plot(1:nS, Y(a,:), '-o','LineWidth',2,'Color',colors(a,:),'DisplayName',algos{a});
    end
    set(gca,'XTick',1:nS,'XTickLabel',snrLbl); xlabel('Added SNR'); ylabel(ylab{k});
    if k ~= 2, set(gca,'YScale','log'); end
    grid on; legend('Location','best');
end

% RMSE per case (raw data or 1st SNR of the list)
cn_all = unique({allRes.case},'stable'); si0 = 1;
R = zeros(numel(cn_all),4);
for i = 1:numel(cn_all)
    j = find(strcmp({allRes.case},cn_all{i}) & [allRes.snr]==cfg.snr_list(si0), 1);
    R(i,:) = allRes(j).tab.RMSE_Hz.';
end
figure('Name','RMSE per case'); b = bar(R); for a=1:4, b(a).FaceColor = colors(a,:); end
set(gca,'XTick',1:numel(cn_all),'XTickLabel',strrep(cn_all,'_','\_'),'XTickLabelRotation',45);
ylabel('RMSE (Hz)'); legend(algos,'Location','best'); grid on;
title(sprintf('RMSE per case (added SNR = %g dB)', cfg.snr_list(si0)));

save('validation_ITSC_results.mat','allRes','pooledTab','cfg');
writeSummaryCSV(allRes, pooledTab, 'validation_ITSC_summary.csv');
fprintf('\nSaved: validation_ITSC_results.mat / validation_ITSC_summary.csv\n');

% =========================================================================
%                          LOCAL FUNCTIONS
% =========================================================================
function fref = refFromTrials(X, Fs, cfg)
    N = numel(X{1}); Nfft = 2^nextpow2(8*N);
    w = 0.5 - 0.5*cos(2*pi*(0:N-1)'/(N-1));            % Hann
    Pm = zeros(Nfft,1);
    for i = 1:numel(X), Pm = Pm + abs(fft(X{i}.*w, Nfft)).^2; end
    P = 10*log10(Pm/numel(X) + eps);
    f = (0:Nfft-1)'*Fs/Nfft; df = Fs/Nfft;
    band = f > 0.5 & f < Fs/2;
    Pb = P(band); fb = f(band);
    [pk, loc] = findpeaks(Pb,'MinPeakProminence',cfg.promDB, 'MinPeakHeight',median(Pb)+cfg.peakAboveMedDB, ...
                          'MinPeakDistance',max(1,round(cfg.minSepHz/df)));
    [~,o] = sort(pk,'descend'); loc = loc(o(1:min(numel(o),cfg.Kmax)));
    fref = sort(fb(loc));
end

function m = matchFreqs(fref, fest, tol)
    m = nan(size(fref)); fest = fest(:); used = false(size(fest));
    for i = 1:numel(fref)
        if isempty(fest), break; end
        d = abs(fest - fref(i)); d(used) = Inf;
        [v,idx] = min(d);
        if v < tol, m(i) = fest(idx); used(idx) = true; end
    end
end

% ---------------------------- Estimators ---------------------------------
% ---------------- Order K estimation: MDL criterion ----------------------
% Wax & Kailath (1985), complex data. Covariance from a sliding window
% (m x M Hankel matrix). K = argmin_k MDL(k), k = 0..Kmax.
function [Kest, t, lam, mdl] = est_mdl(x, m, Kmax, Meff)
    tic;
    x = x(:); N = numel(x);
    if nargin < 4 || isempty(Meff), M = N - m + 1; else, M = Meff; end   % observations (independent if Meff)
    Mc = N - m + 1;                              % columns of the Hankel matrix
    M0 = Mc;
    H = hankel(x(1:m), x(m:N));                 % m x Mc
    R = (H*H')/M0;
    lam = sort(real(eig((R+R')/2)), 'descend');
    lam = max(lam, eps*lam(1));                 % avoids log(0)
    Kmax = min(Kmax, m-2);
    mdl = zeros(Kmax+1,1);
    for k = 0:Kmax
        tail = lam(k+1:m);
        g = exp(mean(log(tail)));               % geometric mean
        a = mean(tail);                         % arithmetic mean
        mdl(k+1) = -(m-k)*M*log(g/a) + 0.5*k*(2*m-k)*log(M);
    end
    [~,i] = min(mdl);
    Kest = max(i-1, 1);
    t = toc;
end

% -------- K estimation by counting the lines above the noise ---------------
% Periodogram (Hann, zero-padding x8); lines = prominent peaks (promDB)
% exceeding the spectrum median by peakAboveMedDB dB. Blind: uses
% only the tested window (not the reference).
function [Kest, t] = est_kpeaks(x, Fs, cfg)
    tic;
    x = x(:); N = numel(x); Nfft = 2^nextpow2(8*N);
    w = 0.5 - 0.5*cos(2*pi*(0:N-1)'/(N-1));
    P = 20*log10(abs(fft(x.*w, Nfft)) + eps);
    f = (0:Nfft-1)'*Fs/Nfft;
    band = f > 0.5 & f < Fs/2;
    Pb = P(band); df = Fs/Nfft;
    [pk,~] = findpeaks(Pb,'MinPeakProminence',cfg.promDB, ...
                       'MinPeakHeight',median(Pb)+cfg.peakAboveMedDB, ...
                       'MinPeakDistance',max(1,round(cfg.minSepHz/df)));
    Kest = min(max(numel(pk),1), cfg.KmaxMDL);
    t = toc;
end

function [f,t,memKB] = est_fft(x, Fs, K, minSepHz)
    tic; N = numel(x);
    X = abs(fft(x)/N); f_axis = (0:N-1)'*(Fs/N);
    t = toc;
    info = whos('X','f_axis'); memKB = sum([info.bytes])/1024;
    Xm = X; Xm(~(f_axis>0.5 & f_axis<Fs/2)) = 0;
    [~,locs] = findpeaks(Xm,'SortStr','descend','MinPeakDistance',max(1,round(minSepHz/(Fs/N))));
    f = sort(f_axis(locs(1:min(K,numel(locs)))));
end

function [f,t,memKB] = est_esprit(x, Fs, K)
    tic; L = floor(numel(x)/3);
    H = hankel(x(1:L), x(L:end));
    [U,S,V] = svd(H,'econ');
    Us = U(:,1:K); Phi = Us(1:end-1,:) \ Us(2:end,:);
    info = whos('H','U','S','V','Us','Phi'); memKB = sum([info.bytes])/1024;
    fr = angle(eig(Phi))*Fs/(2*pi);
    t = toc;
    f = sort(fr(fr>0.5 & fr<Fs/2));
end

function [f,t,memKB] = est_music(x, Fs, K, minSepHz, ovFrac)
    N = numel(x); nwin = floor(N/4);
    if isempty(ovFrac), nov = nwin-1; else, nov = floor(ovFrac*nwin); end
    tic; [P,fa] = pmusic(x, K, 65536, Fs, nwin, nov); t = toc;
    info = whos('P','fa'); memKB = sum([info.bytes])/1024;   % output only (underestimated)
    ok = fa>0.5 & fa<Fs/2; P = P(ok); fa = fa(ok);
    [~,locs] = findpeaks(P,'SortStr','descend','MinPeakDistance',max(1,round(minSepHz/(Fs/65536))));
    f = sort(fa(locs(1:min(K,numel(locs)))));
end

function [f,t,memKB] = est_serbes(x, Fs, K)
    tic; fr = multFreqEst(x, K, 'Fs', Fs); t = toc;
    N = numel(x);   % ESTIMATED working memory (s, shat, 2 complex exp. + n + X(2N) + m(2N))
    memKB = (4*16*N + 8*N + 16*2*N + 8*2*N)/1024;
    fr = sort(real(fr)); f = fr(fr>0.5 & fr<Fs/2);
end

function warmup(seg, Fs, K, cfg, ov)
    est_fft(seg,Fs,K,cfg.minSepHz); est_esprit(seg,Fs,K);
    est_music(seg,Fs,K,cfg.minSepHz,ov); est_serbes(seg,Fs,K);
end

% ------------------------------ Statistics -------------------------------
function ci = bootstrapRMSE_CI(ss, cnt, B)
    n = size(ss,1); ci = zeros(4,2);
    for a = 1:4
        r = zeros(B,1);
        for b = 1:B
            idx = randi(n,n,1);
            r(b) = sqrt(sum(ss(idx,a))/max(sum(cnt(idx,a)),1));
        end
        ci(a,:) = prctile(r,[2.5 97.5]);
    end
end

function checkOrder(vals, algos, claimed, label)
    [~,o] = sort(vals,'ascend'); obs = algos(o);
    ok = isequal(obs(:), claimed(:));
    fprintf('  Observed %-7s order: %s   | claimed: %s   -> %s\n', label, ...
        strjoin(obs,' < '), strjoin(claimed,' < '), ternary(ok,'CONFIRMED','NOT confirmed'));
end

function r = ternary(c, a, b)
    if c, r = a; else, r = b; end
end

function writeSummaryCSV(allRes, pooledTab, out)
    T = table();
    for i = 1:numel(allRes)
        t = allRes(i).tab; h = height(t);
        t.Case = repmat({allRes(i).case},h,1);
        t.Added_SNR_dB = repmat(allRes(i).snr,h,1);
        t.K_ref = repmat(allRes(i).K,h,1);
        T = [T; t]; %#ok<AGROW>
    end
    writetable(T, out);
    writetable(pooledTab, strrep(out,'.csv','_pooled.csv'));
end
