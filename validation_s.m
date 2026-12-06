% =========================================================================
% VALIDATION ON RAWData_ITSC (ITSC-UDG): FFT / ESPRIT / MUSIC / SERBES
% Prerequisite: multFreqEst.m in the same folder.
% Toolboxes: Signal Processing (hilbert, findpeaks, pmusic)
%
% SCOPE: the database has NO ground truth. The "reference frequencies"
% are SPECTRAL PSEUDO-REFERENCES (peaks of the high-resolution spectrum).
% This is a validation against a spectral reference, not against known
% exact frequencies.
%
% PROTOCOL
%  - real signal -> trimming (fault switched on during the recording) ->
%    analytic signal (hilbert)
%  - refMode 'disjoint': the reference comes from one HALF of the recording,
%    the test is done on the OTHER half (roles swapped): the reference
%    contains no data from the test window.
%    refMode 'full': reference on the whole recording, test on
%    sub-windows (the reference is then NOT independent of the test).
%  - two modes for K: 'MDL' (K unknown, estimated blindly) and 'Kref'
%    (K = number of reference lines, a control that isolates the estimators
%    from the MDL error)
%  - metrics: RMSE and MAE of the matched lines, detection rate,
%    missed lines, false detections, penalised RMSE (missed line = error
%    equal to the tolerance), RMSE on the lines common to the 4 methods,
%    time, memory (model), MDL error on K
%  - 95 % CI and paired tests by bootstrap PER RECORDING
% =========================================================================
clear; clc; close all; rng(1);

%% ========================= CONFIGURATION ================================
cfg.dataPath = 'RAWData_ITSC.mat';
cfg.root     = 'itsc';
cfg.Fs       = 1000;      % Hz
cfg.cols     = 1:3;       % analysed phases
cfg.cases    = {};        % {} = all; e.g. {'ITSC_HLT','ITSC_A10','ITSC_A40'}
cfg.maxReps  = Inf;       % max number of repetitions per case
cfg.trimSec  = 1.0;       % seconds trimmed at the start and at the end (0 = none)
cfg.refMode  = 'disjoint';% 'disjoint' (recommended) or 'full'
cfg.subDur   = 2.0;       % refMode 'full': duration of the test windows (s)
cfg.nSub     = 3;         % refMode 'full': number of windows per recording
cfg.tol      = 1.5;       % matching tolerance (Hz)
cfg.minSepHz = 1.0;       % min. separation between peaks (Hz)
% --- reference ---
cfg.promDB   = 35;        % min. prominence of the reference peaks (dB)
cfg.peakAboveMedDB = 20;  % min. height above the noise floor (dB)
cfg.Kmax     = 20;        % max number of reference lines
% --- MDL ---
cfg.mdlM     = 150;       % size of the covariance matrix
cfg.KmaxMDL  = 40;        % maximum allowed K
cfg.mdlSnapFactor = 1;    % independent observations = factor * N/m
cfg.mdlFactors = [0.25 0.5 1 2 4 8];   % MDL sensitivity analysis
cfg.kModes   = {'MDL','Kref'};
cfg.musicWinFrac = 0.25;  % MUSIC: window = fraction * N
cfg.nBoot    = 2000;
cfg.reuseState = true;   % true: reloads validation_simple_state.mat and skips the computation (resume after a stop)
cfg.quickMode = true;     % true: 3 cases, 2 repetitions, lightweight MUSIC

musicOverlapFrac = [];    % [] = maximum overlap (as in the simulation)
if cfg.quickMode
    cfg.cases = {'ITSC_HLT','ITSC_A10','ITSC_A40'};
    cfg.maxReps = 2; musicOverlapFrac = 0.9;
end
algos = {'FFT','ESPRIT','MUSIC','SERBES'};
modes = cfg.kModes; nM = numel(modes); nF = numel(cfg.mdlFactors);
Fs = cfg.Fs;

%% ========================= LOADING ======================================
S = load(cfg.dataPath);
root = S.(cfg.root);
caseNames = fieldnames(root);
if ~isempty(cfg.cases), caseNames = intersect(caseNames(:), cfg.cases(:), 'stable'); end
fprintf('%d cases, Fs = %g Hz, refMode = %s, K modes = %s\n', numel(caseNames), Fs, cfg.refMode, strjoin(modes,'+'));

stateFile = 'validation_simple_state.mat';
if cfg.reuseState && isfile(stateFile)
    load(stateFile, 'R','KFAC','KREFv','ISH','allTab');
    fprintf('State reloaded from %s: computation skipped.\n', stateFile);
else
R = repmat(newAcc(), 1, nM);          % accumulated over all cases, per mode
KFAC = []; KREFv = []; ISH = [];      % MDL analysis
allTab = table();
trialId = 0; didWarm = false;

%% ========================= LOOP OVER CASES ==============================
for ci = 1:numel(caseNames)
    cn = caseNames{ci}; isH = contains(cn,'HLT');
    reps = fieldnames(root.(cn)); reps = reps(1:min(numel(reps), cfg.maxReps));
    C = repmat(newAcc(), 1, nM);

    for r = 1:numel(reps)
        A = root.(cn).(reps{r});
        for c = cfg.cols
            trialId = trialId + 1;
            nTrim = round(cfg.trimSec*Fs);
            if size(A,1) <= 2*nTrim + round(cfg.subDur*Fs), nTrim = 0; end
            x  = double(A(nTrim+1:end-nTrim, c)); x = x - mean(x);
            xa = hilbert(x);
            folds = makeFolds(xa, cfg, Fs);

            for f = 1:numel(folds)
                fref = refFromTrial(folds{f}.ref, Fs, cfg); fref = fref(:);
                Kt = numel(fref);
                if Kt < 1, continue; end
                for w = 1:numel(folds{f}.tests)
                    seg = folds{f}.tests{w}; Nseg = numel(seg);

                    if ~didWarm     % 1st call not timed, MDL included (JIT compilation)
                        [lamW,~] = mdl_eig(seg, cfg.mdlM); mdl_pick(lamW, cfg.mdlM, cfg.KmaxMDL, 10);
                        Kw = min(Kt, 10);
                        est_fft(seg,Fs,Kw,cfg.minSepHz); est_esprit(seg,Fs,Kw);
                        est_music(seg,Fs,Kw,cfg.minSepHz,musicOverlapFrac,cfg.musicWinFrac); est_serbes(seg,Fs,Kw);
                        didWarm = true;
                    end

                    % ---- MDL: eigenvalues, then choice of K ----
                    [lam, tLam] = mdl_eig(seg, cfg.mdlM);
                    Kfac = zeros(1,nF);
                    for q = 1:nF
                        Kfac(q) = mdl_pick(lam, cfg.mdlM, cfg.KmaxMDL, max(round(cfg.mdlFactors(q)*Nseg/cfg.mdlM),2));
                    end
                    Meff = max(round(cfg.mdlSnapFactor*Nseg/cfg.mdlM), 2);
                    tic; Kmdl = mdl_pick(lam, cfg.mdlM, cfg.KmaxMDL, Meff); tMDL = tLam + toc;
                    KFAC = [KFAC; Kfac]; KREFv = [KREFv; Kt]; ISH = [ISH; isH]; %#ok<AGROW>

                    for mi = 1:nM
                        if strcmp(modes{mi},'MDL'), K = Kmdl; tK = tMDL; else, K = Kt; tK = 0; end
                        [f1,t1] = est_fft   (seg, Fs, K, cfg.minSepHz);
                        [f2,t2] = est_esprit(seg, Fs, K);
                        [f3,t3] = est_music (seg, Fs, K, cfg.minSepHz, musicOverlapFrac, cfg.musicWinFrac);
                        [f4,t4] = est_serbes(seg, Fs, K);
                        wr = scoreWindow(fref, {f1,f2,f3,f4}, cfg.tol);
                        wr.T   = [t1 t2 t3 t4] + tK;
                        wr.MEM = [memModel('FFT',Nseg,K,cfg,musicOverlapFrac) memModel('ESPRIT',Nseg,K,cfg,musicOverlapFrac) ...
                                  memModel('MUSIC',Nseg,K,cfg,musicOverlapFrac) memModel('SERBES',Nseg,K,cfg,musicOverlapFrac)];
                        wr.TOT = Kt; wr.K = K; wr.KREF = Kt; wr.ID = trialId;
                        C(mi) = appendAcc(C(mi), wr); R(mi) = appendAcc(R(mi), wr);
                    end
                end
            end
        end
    end

    % ---- results of the case ----
    for mi = 1:nM
        tab = metricsTable(algos, C(mi));
        t2 = tab; t2.Case = repmat({cn},4,1); t2.ModeK = repmat(modes(mi),4,1); allTab = [allTab; t2]; %#ok<AGROW>
        if mi == 1
            fprintf('\n=== %s [K: %s]: %d windows | mean K ref = %.1f | mean K used = %.1f ===\n', ...
                cn, modes{mi}, size(C(mi).K,1), mean(C(mi).KREF), mean(C(mi).K));
            disp(tab);
        end
    end
end

save(stateFile, 'R','KFAC','KREFv','ISH','allTab');   % save the state (resume possible)
end   % end of the computation (or reload)
ISH = logical(ISH);                                    % [] + logical -> double: convert back

%% ========================= MDL ANALYSIS =================================
fprintf('\n================ MDL ERROR ON K (K_MDL - K_ref) ================\n');
rowsK = table();
for q = 1:nF
    e = KFAC(:,q) - KREFv;
    for g = 1:3
        if g == 1, sel = true(size(e)); nm = 'all';
        elseif g == 2, sel = ISH; nm = 'healthy (HLT)';
        else, sel = ~ISH; nm = 'faulty'; end
        if ~any(sel), continue; end
        rowsK = [rowsK; table(cfg.mdlFactors(q), {nm}, mean(KFAC(sel,q)), mean(KREFv(sel)), mean(e(sel)), ...
            mean(abs(e(sel))), 100*mean(e(sel)==0), ...
            'VariableNames', {'Meff_factor','Group','K_MDL_mean','K_ref_mean','Bias','MAE_K','Exact_pct'})]; %#ok<AGROW>
    end
end
disp(rowsK);
fprintf('(Meff = factor * N/m; factor used for the results: %g)\n', cfg.mdlSnapFactor);

%% ========================= OVERALL RESULTS ==============================
for mi = 1:nM
    A = R(mi);
    tabAll = metricsTable(algos, A);
    bs = clusterBoot(A, cfg.nBoot);
    ci_r  = prctile(bs.rmse,[2.5 97.5]).';  ci_m = prctile(bs.mae,[2.5 97.5]).';
    ci_p  = prctile(bs.rmsePen,[2.5 97.5]).'; ci_pd = prctile(bs.pd,[2.5 97.5]).';
    tabAll.RMSE_CI95 = arrayfun(@(a) sprintf('[%.3f ; %.3f]',ci_r(a,1),ci_r(a,2)), (1:4)', 'UniformOutput', false);
    tabAll.MAE_CI95  = arrayfun(@(a) sprintf('[%.3f ; %.3f]',ci_m(a,1),ci_m(a,2)), (1:4)', 'UniformOutput', false);
    tabAll.RMSEpen_CI95 = arrayfun(@(a) sprintf('[%.3f ; %.3f]',ci_p(a,1),ci_p(a,2)), (1:4)', 'UniformOutput', false);
    tabAll.Pd_CI95 = arrayfun(@(a) sprintf('[%.1f ; %.1f]',ci_pd(a,1),ci_pd(a,2)), (1:4)', 'UniformOutput', false);

    fprintf('\n================ OVERALL RESULTS | K: %s | %d recordings, %d windows ================\n', ...
        modes{mi}, numel(unique(A.ID)), size(A.K,1));
    eK = A.K - A.KREF;
    fprintf('Mean K used = %.1f | mean K ref = %.1f | bias = %+.1f | MAE_K = %.1f | exact in %.0f %% of the windows\n', ...
        mean(A.K), mean(A.KREF), mean(eK), mean(abs(eK)), 100*mean(eK==0));
    disp(tabAll(:, {'Method','RMSE_Hz','MAE_Hz','RMSE_pen_Hz','RMSE_common_Hz','Pd_pct','Missed','FalseAlarms','FA_pct','Time_s','Mem_model_KB'}));
    disp(tabAll(:, {'Method','RMSE_CI95','MAE_CI95','RMSEpen_CI95','Pd_CI95'}));

    fprintf('Paired test (bootstrap by recording): P(A better than B)\n');
    pairs = [4 2; 2 3; 3 1; 4 3; 4 1; 2 1];
    for qq = 1:size(pairs,1)
        a = pairs(qq,1); b = pairs(qq,2);
        fprintf('  %-6s vs %-6s : RMSE %.2f | MAE %.2f | RMSE_pen %.2f | Pd %.2f\n', algos{a}, algos{b}, ...
            mean(bs.rmse(:,a) < bs.rmse(:,b)), mean(bs.mae(:,a) < bs.mae(:,b)), ...
            mean(bs.rmsePen(:,a) < bs.rmsePen(:,b)), mean(bs.pd(:,a) > bs.pd(:,b)));
    end
    fprintf('  (>= 0.95: significant difference; between 0.05 and 0.95: inconclusive)\n');
    fprintf('Ranking (best -> worst):\n');
    rankPrint('RMSE (matched)   ', tabAll.RMSE_Hz,        algos, 'ascend');
    rankPrint('MAE  (matched)   ', tabAll.MAE_Hz,         algos, 'ascend');
    rankPrint('Penalised RMSE   ', tabAll.RMSE_pen_Hz,    algos, 'ascend');
    rankPrint('RMSE common lines', tabAll.RMSE_common_Hz, algos, 'ascend');
    rankPrint('Detection        ', tabAll.Pd_pct,         algos, 'descend');
    rankPrint('Time             ', tabAll.Time_s,         algos, 'ascend');
    rankPrint('Memory (model)   ', tabAll.Mem_model_KB,   algos, 'ascend');
    tabAll.ModeK = repmat(modes(mi),4,1);
    if mi == 1, globTab = tabAll; else, globTab = [globTab; tabAll]; end %#ok<AGROW>

    % ---- plots ----
    colors = [0.2 0.6 1; 0.2 0.8 0.2; 1 0.4 0.2; 0.8 0.2 0.8];
    mets = {'RMSE_Hz','MAE_Hz','RMSE_pen_Hz','Pd_pct','Time_s','Mem_model_KB'};
    ylab = {'RMSE (Hz)','MAE (Hz)','Penalised RMSE (Hz)','Detection rate (%)','Time (s)','Model memory (KB)'};
    figure('Name', ['ITSC validation | K: ' modes{mi}]);
    for k = 1:6
        subplot(2,3,k); b = bar(tabAll.(mets{k})); b.FaceColor = 'flat';
        for a = 1:4, b.CData(a,:) = colors(a,:); end
        set(gca,'XTickLabel',algos); ylabel(ylab{k}); grid on;
        if k >= 5, set(gca,'YScale','log'); end
        % ---- ADDED: value of each method at the top of its bar ----
        vBar = tabAll.(mets{k});
        for a = 1:4
            if isfinite(vBar(a)) && (k < 5 || vBar(a) > 0)
                text(a, vBar(a), sprintf('%.3g', vBar(a)), 'HorizontalAlignment','center', ...
                     'VerticalAlignment','bottom', 'FontSize',8, 'FontWeight','bold');
            end
        end
        vOk = vBar(isfinite(vBar) & vBar > 0);          % top margin so that the labels are not cut off
        if ~isempty(vOk)
            if k >= 5, ylim([min(vOk)/2, max(vOk)*3]); else, ylim([0, max(vOk)*1.15]); end
        end
        % ---- END OF ADDITION ----
    end

    % ---- ADDED: table of the values at the top of each bar of figure 1 ----
    mxVal = zeros(4, numel(mets));
    for jj = 1:numel(mets), mxVal(:,jj) = tabAll.(mets{jj}); end
    mxTab = array2table(mxVal, 'VariableNames', mets, 'RowNames', algos);
    [mxMax, mxIdx] = max(mxVal, [], 1);                  % highest bar of each subplot
    mxTab = [mxTab; array2table(mxMax, 'VariableNames', mets, 'RowNames', {'MAX'})];
    fprintf('\n--- Bar values of figure 1 | K: %s ---\n', modes{mi});
    disp(mxTab);
    for jj = 1:numel(mets)
        fprintf('  %-14s : max = %.4g (%s)\n', mets{jj}, mxMax(jj), algos{mxIdx(jj)});
    end
    writetable(mxTab, sprintf('validation_simple_bars_fig1_%s.csv', modes{mi}), 'WriteRowNames', true);
    % ---- END OF ADDITION ----

    % ---- ADDED: figure with 95 % CI and standard deviation (bootstrap per recording) ----
    icNames = {'RMSE_Hz','MAE_Hz','RMSE_pen_Hz','Pd_pct'};
    icLab   = {'RMSE (Hz)','MAE (Hz)','Penalised RMSE (Hz)','Detection rate (%)'};
    icBoot  = {bs.rmse, bs.mae, bs.rmsePen, bs.pd};      % bootstrap distributions (nBoot x 4)
    icCI    = {ci_r, ci_m, ci_p, ci_pd};                  % 95 % CI already computed (4 x 2)
    figure('Name', ['95% CI and standard deviation | K: ' modes{mi}]);
    for kk = 1:4
        subplot(2,2,kk); hold on;
        icEst = tabAll.(icNames{kk});                     % overall value of the metric
        icLo  = icCI{kk}(:,1); icHi = icCI{kk}(:,2);
        icSd  = std(icBoot{kk}, 0, 1).';                  % bootstrap standard deviation (= standard error)
        hb = bar(1:4, icEst, 0.6); hb.FaceColor = 'flat';
        for aa = 1:4, hb.CData(aa,:) = colors(aa,:); end
        hIC = errorbar(((1:4)-0.12).', icEst, max(icEst-icLo,0), max(icHi-icEst,0), 'k', ...
                       'LineStyle','none', 'LineWidth',1.4, 'CapSize',8);
        hSD = errorbar(((1:4)+0.12).', icEst, icSd, 'r', ...
                       'LineStyle','none', 'LineWidth',1.4, 'CapSize',8);
        for aa = 1:4
            text(aa, max(icHi(aa), icEst(aa)+icSd(aa)), ...
                 {sprintf('[%.3g ; %.3g]', icLo(aa), icHi(aa)), sprintf('\\sigma = %.3g', icSd(aa))}, ...
                 'HorizontalAlignment','center', 'VerticalAlignment','bottom', 'FontSize',7);
        end
        icTop = max([icHi; icEst+icSd]);
        if icTop > 0, ylim([0, icTop*1.35]); end
        set(gca,'XTick',1:4,'XTickLabel',algos); ylabel(icLab{kk}); grid on; box on;
        if kk == 1
            legend([hIC hSD], {'95 % CI', '\pm 1 standard deviation'}, 'Location','northwest', 'FontSize',7);
        end
        hold off;
    end
    if exist('sgtitle','file')
        sgtitle(sprintf('Value, 95 %% CI and standard deviation (bootstrap per recording, B = %d) | K: %s', ...
                cfg.nBoot, modes{mi}));
    end
    % ---- END OF ADDITION ----
end

fprintf('\n------------------------------------------------------------------\n');
fprintf('READING NOTES\n');
fprintf(' * Reference = spectral pseudo-reference (no exact frequencies known).\n');
fprintf(' * refMode = %s: %s\n', cfg.refMode, ternary(strcmp(cfg.refMode,'disjoint'), ...
    'reference and test on disjoint halves of the same recording.', ...
    'WARNING: the reference contains the test data (not independent).'));
fprintf(' * "Matched" RMSE/MAE ignore missed lines: always read them together with Pd,\n');
fprintf('   Missed, FalseAlarms and RMSE_pen (missed = error equal to the tolerance %.1f Hz).\n', cfg.tol);
fprintf(' * Memory = MODEL of the working memory (see function memModel), not a measurement;\n');
fprintf('   MUSIC is a lower bound (internal memory of pmusic not modelled).\n');
fprintf('------------------------------------------------------------------\n');

writetable(allTab,  'validation_simple_per_case.csv');
writetable(globTab, 'validation_simple_global.csv');
writetable(rowsK,   'validation_simple_MDL_K.csv');
save('validation_simple_results.mat', 'allTab', 'globTab', 'rowsK', 'cfg');
fprintf('Saved: validation_simple_per_case.csv, _global.csv, _MDL_K.csv, .mat\n');

% =========================================================================
%                          LOCAL FUNCTIONS
% =========================================================================
function A = newAcc()
    A = struct('SA',[],'SS',[],'CNT',[],'SSP',[],'SSC',[],'CNTC',[],'MISS',[],'FALSE',[], ...
               'NEST',[],'T',[],'MEM',[],'TOT',[],'K',[],'KREF',[],'ID',[]);
end

function A = appendAcc(A, w)
    fn = fieldnames(A);
    for i = 1:numel(fn), A.(fn{i}) = [A.(fn{i}); w.(fn{i})]; end
end

function w = scoreWindow(fref, fe, tol)
    Kt = numel(fref); MMa = nan(Kt,4);
    w.SA = zeros(1,4); w.SS = w.SA; w.CNT = w.SA; w.SSP = w.SA; w.SSC = w.SA; w.CNTC = w.SA;
    w.MISS = w.SA; w.FALSE = w.SA; w.NEST = w.SA;
    for a = 1:4
        mm = matchFreqs(fref, fe{a}, tol); MMa(:,a) = mm(:);
        ok = ~isnan(mm(:)); e = abs(fref(:) - mm(:));
        w.SA(a) = sum(e(ok)); w.SS(a) = sum(e(ok).^2); w.CNT(a) = sum(ok);
        w.MISS(a) = Kt - sum(ok); w.NEST(a) = numel(fe{a}); w.FALSE(a) = numel(fe{a}) - sum(ok);
        w.SSP(a) = w.SS(a) + w.MISS(a)*tol^2;      % missed line = error equal to the tolerance
    end
    comm = all(~isnan(MMa),2);                      % lines found by the 4 methods
    for a = 1:4
        d = fref(comm) - MMa(comm,a);
        w.SSC(a) = sum(d.^2); w.CNTC(a) = sum(comm);
    end
end

function tab = metricsTable(algos, A)
    cnt = max(sum(A.CNT,1),1); tot = max(sum(A.TOT),1);
    tab = table(algos(:), ...
        sqrt(sum(A.SS,1)./cnt).', (sum(A.SA,1)./cnt).', sqrt(sum(A.SSP,1)/tot).', ...
        sqrt(sum(A.SSC,1)./max(sum(A.CNTC,1),1)).', ...
        100*(sum(A.CNT,1)/tot).', mean(A.MISS,1).', mean(A.FALSE,1).', ...
        100*(sum(A.FALSE,1)./max(sum(A.NEST,1),1)).', mean(A.T,1).', mean(A.MEM,1).', ...
        'VariableNames', {'Method','RMSE_Hz','MAE_Hz','RMSE_pen_Hz','RMSE_common_Hz','Pd_pct', ...
                          'Missed','FalseAlarms','FA_pct','Time_s','Mem_model_KB'});
end

function bs = clusterBoot(A, B)
    [~,~,g] = unique(A.ID); n = max(g);
    SS = zeros(n,4); SA = SS; CNT = SS; SSP = SS;
    for a = 1:4
        SS(:,a) = accumarray(g, A.SS(:,a)); SA(:,a) = accumarray(g, A.SA(:,a));
        CNT(:,a) = accumarray(g, A.CNT(:,a)); SSP(:,a) = accumarray(g, A.SSP(:,a));
    end
    TOT = accumarray(g, A.TOT);
    bs.rmse = zeros(B,4); bs.mae = bs.rmse; bs.rmsePen = bs.rmse; bs.pd = bs.rmse;
    for b = 1:B
        idx = randi(n,n,1);
        c = max(sum(CNT(idx,:),1),1); t = max(sum(TOT(idx)),1);
        bs.rmse(b,:)    = sqrt(sum(SS(idx,:),1)./c);
        bs.mae(b,:)     = sum(SA(idx,:),1)./c;
        bs.rmsePen(b,:) = sqrt(sum(SSP(idx,:),1)/t);
        bs.pd(b,:)      = 100*sum(CNT(idx,:),1)/t;
    end
end

function rankPrint(label, v, algos, dirn)
    [~,o] = sort(v, dirn); fprintf('  %s : %s\n', label, strjoin(algos(o), ' > '));
end

function r = ternary(c, a, b)
    if c, r = a; else, r = b; end
end

function folds = makeFolds(xa, cfg, Fs)
    N = numel(xa);
    if strcmp(cfg.refMode,'disjoint')
        h = floor(N/2);
        folds{1}.ref = xa(1:h);       folds{1}.tests = {xa(h+1:2*h)};
        folds{2}.ref = xa(h+1:2*h);   folds{2}.tests = {xa(1:h)};
    else
        Nsub = min(round(cfg.subDur*Fs), N);
        nW = ternary(Nsub < N, cfg.nSub, 1);
        st = round(linspace(1, N-Nsub+1, nW));
        folds{1}.ref = xa;
        folds{1}.tests = arrayfun(@(s) xa(s:s+Nsub-1), st, 'UniformOutput', false);
    end
end

function fref = refFromTrial(xa, Fs, cfg)
    N = numel(xa); Nfft = 2^nextpow2(8*N);
    w = 0.5 - 0.5*cos(2*pi*(0:N-1)'/(N-1));
    Pdb = 20*log10(abs(fft(xa.*w, Nfft)) + eps);
    f = (0:Nfft-1)'*Fs/Nfft; df = Fs/Nfft;
    band = f > 0.5 & f < Fs/2; Pb = Pdb(band); fb = f(band);
    [pk, loc] = findpeaks(Pb,'MinPeakProminence',cfg.promDB, ...
                          'MinPeakHeight',median(Pb)+cfg.peakAboveMedDB, ...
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

% ---------------- MDL (Wax & Kailath, complex data) ----------------------
% The columns of the Hankel matrix overlap: they are not
% independent. The number of independent observations is taken as
% Meff = factor * N/m (non-overlapping segments of length m).
% The sensitivity analysis (cfg.mdlFactors) shows the effect of this choice.
function [lam, t] = mdl_eig(x, m)
    tic;
    x = x(:); N = numel(x); Mc = N - m + 1;
    H = hankel(x(1:m), x(m:N));
    R = (H*H')/Mc;
    lam = sort(real(eig((R+R')/2)), 'descend');
    lam = max(lam, eps*lam(1));
    t = toc;
end

function Kest = mdl_pick(lam, m, Kmax, Meff)
    Kmax = min(Kmax, m-2); mdl = zeros(Kmax+1,1);
    for k = 0:Kmax
        tail = lam(k+1:m);
        g = exp(mean(log(tail))); a = mean(tail);
        mdl(k+1) = -(m-k)*Meff*log(g/a) + 0.5*k*(2*m-k)*log(Meff);
    end
    [~,i] = min(mdl); Kest = max(i-1, 1);
end

% ---------------------------- Estimators ---------------------------------
function [f,t] = est_fft(x, Fs, K, minSepHz)
    tic; N = numel(x);
    X = abs(fft(x)/N); f_axis = (0:N-1)'*(Fs/N);
    t = toc;
    Xm = X; Xm(~(f_axis>0.5 & f_axis<Fs/2)) = 0;
    [~,locs] = findpeaks(Xm,'SortStr','descend','MinPeakDistance',max(1,round(minSepHz/(Fs/N))));
    f = sort(f_axis(locs(1:min(K,numel(locs)))));
end

function [f,t] = est_esprit(x, Fs, K)
    tic; L = floor(numel(x)/3);
    H = hankel(x(1:L), x(L:end));
    [U,~,~] = svd(H,'econ');
    Us = U(:,1:K); Phi = Us(1:end-1,:) \ Us(2:end,:);
    fr = angle(eig(Phi))*Fs/(2*pi);
    t = toc;
    f = sort(fr(fr>0.5 & fr<Fs/2));
end

function [f,t] = est_music(x, Fs, K, minSepHz, ovFrac, winFrac)
    N = numel(x); nwin = floor(winFrac*N);
    if isempty(ovFrac), nov = nwin-1; else, nov = floor(ovFrac*nwin); end
    tic; [P,fa] = pmusic(x, K, 65536, Fs, nwin, nov); t = toc;
    ok = fa>0.5 & fa<Fs/2; P = P(ok); fa = fa(ok);
    [~,locs] = findpeaks(P,'SortStr','descend','MinPeakDistance',max(1,round(minSepHz/(Fs/65536))));
    f = sort(fa(locs(1:min(K,numel(locs)))));
end

function [f,t] = est_serbes(x, Fs, K)
    tic; fr = multFreqEst(x, K, 'Fs', Fs); t = toc;
    fr = sort(real(fr)); f = fr(fr>0.5 & fr<Fs/2);
end

% ------------------ WORKING MEMORY MODEL (KB) ----------------------------
% Common convention: memory of the arrays created by the algorithm for a
% window of N complex samples, INPUT SIGNAL EXCLUDED; complex
% double = 16 bytes, real double = 8 bytes; peak = arrays alive at the
% same time + largest batch of temporaries. This is NOT a measurement.
%   FFT    : complex fft(x) N, real |.| N, real frequency axis N, real masked copy N.
%   ESPRIT : H (L x C), U (L x L), S (L x L), V (C x L), Us (L x K), Phi (K x K),
%            L = N/3, C = N-L+1 (internal LAPACK workspace not counted).
%   MUSIC  : LOWER BOUND: data matrix nwin x nseg, covariance and eigenvectors
%            nwin x nwin, output (P, f) on 65536 points. The internal memory of pmusic
%            (spectrum on 65536 points per eigenvector) is not modelled.
%   SERBES : (from reading multFreqEst, z = 2) s, shat (complex N), n (real N), X (complex zN),
%            m (real zN) + temporaries of the largest computation (exp(.) on zN: 6 complex vectors
%            of zN, or 3 complex vectors of N for the sums S+/S-).
function kb = memModel(alg, N, K, cfg, ov)
    switch alg
        case 'FFT'
            b = 16*N + 8*N + 8*N + 8*N;
        case 'ESPRIT'
            L = floor(N/3); Cc = N - L + 1;
            b = 16*(L*Cc + 2*L*L + Cc*L + L*K + K*K);
        case 'MUSIC'
            nwin = floor(cfg.musicWinFrac*N);
            if isempty(ov), nov = nwin-1; else, nov = floor(ov*nwin); end
            nseg = floor((N - nov)/(nwin - nov));
            b = 16*nwin*nseg + 2*16*nwin^2 + 16*65536;
        case 'SERBES'
            zN = 2*N;
            b = 16*N + 16*N + 8*N + 16*zN + 8*zN + max(48*N, 96*zN);
        otherwise
            b = NaN;
    end
    kb = b/1024;
end
