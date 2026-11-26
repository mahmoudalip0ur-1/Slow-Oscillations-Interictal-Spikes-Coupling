%% S10_IIS_Triggered_SO_Average.m
% =========================================================================
% Step 10 of 10 - IIS-triggered SO average (reciprocal SO-IIS analysis)
%
% WHAT IT DOES
%   Part A  For each origin (PFC, thalamus, SOZ) and vigilance state: the
%           SO-band signal (0.1-4 Hz, zero-phase band-pass) of every contact
%           is averaged in +/-2 s windows aligned to the SOZ IIS peaks (all
%           IIS as triggers), with per-epoch baseline z-scoring; the
%           reference is the average over matched epochs free of both IIS
%           and SOs. Contact means are averaged across contacts (SEM across
%           contacts); a cluster-based sign-flip permutation test compares
%           the IIS-triggered and reference averages in the pre-spike window
%           (-1 to 0 s). The post-spike interval also contains the IIS's own
%           after-going slow wave, and the zero-phase filter can spread IIS
%           energy into the pre-spike interval.
%   Part B  PFC average restricted to the prefrontal/frontal channels
%           without the lateral frontal channels (F7, F8, F9, F10).
%
% MANUSCRIPT  Results 3.2 (reciprocal SO-IIS analysis);
%             Supplementary Figures S5 and S6
%
% INPUT   cfg.dirs.tables (S04), cfg.dirs.preproc
% OUTPUT  cfg.dirs.analysis/IIS_triggered_SO_average/
% REQUIRES  MATLAB R2021a or later, Signal Processing and Statistics and
%           Machine Learning Toolboxes
% =========================================================================

cfg = config_study();
set(groot, 'defaultTextFontName', cfg.fig.font, 'defaultAxesFontName', cfg.fig.font, 'defaultLegendFontName', cfg.fig.font);

iis_triggered_average(cfg);        % Part A
pfc_channel_subset_average(cfg);   % Part B

%% =======================================================================
%% Analysis steps
%% =======================================================================

function iis_triggered_average(cfg)
    %% =========================================================================
    %% USER CONFIGURATION   (edit this section only)
    %% =========================================================================

    VERSION  = '1.0';


    MASTER_DIR  = cfg.dirs.tables;
    PREPROC_DIR = cfg.dirs.preproc;
    OUT_BASE    = fullfile(cfg.dirs.analysis, 'IIS_triggered_SO_average');

    ORIGINS = {'PFC', 'Thal', 'SOZ'};

    %% --- Stages ---
    STAGES_ALL   = [0, 2, 3, 23];      % 23 = NREM (N2+N3)
    STAGES_RAW   = [0, 2, 3];
    STAGE_LABELS = containers.Map('KeyType','double','ValueType','char');
    STAGE_LABELS(0)=' Wake'; STAGE_LABELS(2)='N2'; STAGE_LABELS(3)='N3'; STAGE_LABELS(23)='NREM';

    %% --- STA window ---
    STA_WINDOW_SEC = 2.0;

    %% --- Filter mode ---
    STA_FILTER_MODE = 'lowpass';       % 'lowpass' | 'SOband' | 'broadband'
    LOWPASS_BAND_HZ = [0.1, 4.0];
    SOBAND_HZ       = [0.5, 1.5];
    FILT_ORDER      = 2;

    %% --- Per-trial normalization ---
    NORMALIZE_MODE = 'baseline_z';     % 'baseline_z' | 'none'
    BASELINE_FRAC  = 0.75;

    %% --- (A) Epoch-level quality guard ---
    EPOCH_Z_CAP = 20;    % reject any epoch whose z-scored |amplitude| exceeds this

    %% --- (B) Contact-level outlier rejection ---
    CONTACT_OUTLIER_K = 5;   % drop contacts with max|mean_sta| > median + K*MAD

    %% --- (C) Cluster-based permutation test (pre-spike window) ---
    PERM_WINDOW_SEC = [-1.0, 0.0];   % interval tested (SO->spike gating side)
    N_PERM          = 1000;
    PERM_ALPHA      = 0.05;

    %% --- Random-epoch control ---
    EF_EXCL_SEC        = 3.0;
    CTRL_CAND_STEP_SEC = 0.25;
    CTRL_MAX_ITERS     = 6;
    CTRL_MATCH_COUNT   = true;

    %% --- Inclusion ---
    MIN_SPIKES_PER_CONTACT = 20;

    %% --- Figures ---
    SAVE_FIGURES  = true;
    EXPORT_DPI    = 300;

    %% --- Resumability ---
    FORCE_REBUILD = false;   % true = ignore checkpoints and recompute everything
    CKPT_SUFFIX   = '';      % checkpoint filename suffix

    %% =========================================================================
    %% SETUP
    %% =========================================================================
    if ~exist(OUT_BASE, 'dir'), mkdir(OUT_BASE); end

    masterFiles = dir(fullfile(MASTER_DIR, 'session_master_Sub*_*.mat'));
    assert(~isempty(masterFiles), 'No master files in %s. Run S04 first.', MASTER_DIR);
    fprintf('STA %s | Found %d master session file(s).\n\n', VERSION, numel(masterFiles));

    REQUIRED_FIELDS = {'meta','stage_intervals','IIS_SOZ','SO_PFC','SO_Thal','SO_SOZ'};

    STAGE_COLORS = containers.Map('KeyType','double','ValueType','any');
    STAGE_COLORS(0)=[0.85 0.33 0.10]; STAGE_COLORS(2)=[0.00 0.45 0.74];
    STAGE_COLORS(3)=[0.47 0.25 0.80]; STAGE_COLORS(23)=[0.13 0.55 0.13];

    % Bundle aggregation/test config so helpers get a single struct
    CFG = struct('EPOCH_Z_CAP',EPOCH_Z_CAP, 'CONTACT_OUTLIER_K',CONTACT_OUTLIER_K, ...
        'PERM_WINDOW_SEC',PERM_WINDOW_SEC, 'N_PERM',N_PERM, 'PERM_ALPHA',PERM_ALPHA, ...
        'NORMALIZE_MODE',NORMALIZE_MODE);

    %% =========================================================================
    %% MAIN LOOP
    %% =========================================================================
    for oIdx = 1:numel(ORIGINS)
        origin = ORIGINS{oIdx};
        fprintf('=============================================================\n');
        fprintf('ORIGIN: %s\n', origin);
        fprintf('=============================================================\n');

        ckptMat = fullfile(OUT_BASE, sprintf('STA_rows_%s%s.mat', origin, CKPT_SUFFIX));
        if isfile(ckptMat) && ~FORCE_REBUILD
            S = load(ckptMat);
            sta_rows_origin = S.sta_rows_origin;
            done_sessions   = S.done_sessions;
            fprintf('  [RESUME] loaded %d rows, %d session(s) already done.\n', ...
                numel(sta_rows_origin), numel(done_sessions));
        else
            sta_rows_origin = {};
            done_sessions   = {};
        end

        for iS = 1:numel(masterFiles)
            sessName = masterFiles(iS).name;
            if any(strcmp(sessName, done_sessions))
                fprintf('  [SKIP-DONE] %s\n', sessName); continue;
            end

            Mpath = fullfile(masterFiles(iS).folder, sessName);
            info  = whos('-file', Mpath);
            if ~all(ismember(REQUIRED_FIELDS, {info.name}))
                fprintf('  [SKIP] session %d missing fields.\n', iS);
                done_sessions{end+1} = sessName; %#ok<AGROW>
                save(ckptMat, 'sta_rows_origin', 'done_sessions', '-v7.3'); continue;
            end
            M       = load(Mpath, REQUIRED_FIELDS{:});
            subj    = char(M.meta.Subject(1));
            dateTag = char(M.meta.DateTag(1));
            Fs      = double(M.meta.Fs(1));

            SO        = pick_origin_SO_table(M, origin);
            IIS       = M.IIS_SOZ;
            stage_ivs = M.stage_intervals;
            if isempty(SO) || height(SO)==0 || isempty(IIS) || height(IIS)==0
                done_sessions{end+1} = sessName; %#ok<AGROW>
                save(ckptMat, 'sta_rows_origin', 'done_sessions', '-v7.3'); continue;
            end
            SO  = SO( ismember(double(SO.Stage),  STAGES_RAW), :);
            IIS = IIS(ismember(double(IIS.Stage), STAGES_RAW), :);
            if height(SO)==0 || height(IIS)==0
                done_sessions{end+1} = sessName; %#ok<AGROW>
                save(ckptMat, 'sta_rows_origin', 'done_sessions', '-v7.3'); continue;
            end

            data_file = fullfile(PREPROC_DIR, sprintf( ...
                ['Data_Sub%s_%s' cfg.files.preproc_suffix], ...
                subj, dateTag));
            if ~isfile(data_file)
                fprintf('  [SKIP] Sub%s %s: signal file not found.\n', subj, dateTag);
                done_sessions{end+1} = sessName; %#ok<AGROW>
                save(ckptMat, 'sta_rows_origin', 'done_sessions', '-v7.3'); continue;
            end
            D = load(data_file);

            switch STA_FILTER_MODE
                case 'lowpass',   band = LOWPASS_BAND_HZ; do_filt = true;
                case 'SOband',    band = SOBAND_HZ;       do_filt = true;
                case 'broadband', band = [];              do_filt = false;
                otherwise, error('Unknown STA_FILTER_MODE: %s', STA_FILTER_MODE);
            end
            if do_filt
                [zb,pb,kb]  = butter(FILT_ORDER, band/(Fs/2), 'bandpass');
                [SOS_B,G_B] = zp2sos(zb,pb,kb);
            end

            half   = round(STA_WINDOW_SEC * Fs);
            lags   = (-half:half) / Fs;
            nLag   = numel(lags);
            base_m = abs(lags) > BASELINE_FRAC * STA_WINDOW_SEC;

            if ismember('GroupName', SO.Properties.VariableNames)
                ckey_all = strcat(string(SO.GroupName), "::", string(SO.ChannelName));
            else
                ckey_all = string(SO.ChannelName);
            end
            contacts  = unique(ckey_all, 'stable');
            nContacts = numel(contacts);
            [~, first_occ] = unique(ckey_all, 'stable');
            grp_names = string(SO.GroupName(first_occ));
            chn_names = string(SO.ChannelName(first_occ));

            all_so_sorted  = sort(double(SO.Trough_Time_sec(:)));
            all_iis_sorted = sort(double(IIS.SpikeTimeSec(:)));
            iis_times_all  = double(IIS.SpikeTimeSec);

            nStg          = numel(STAGES_ALL);
            spk_by_stage  = cell(nStg,1);
            ctrl_by_stage = cell(nStg,1);
            nspk_report   = zeros(nStg,1);
            for si = 1:nStg
                st = STAGES_ALL(si);
                if st == 23
                    iis_mask = is_in_stage_fast(iis_times_all, stage_ivs, [2 3]);
                    stg_rows = stage_ivs(ismember(double(stage_ivs.Stage), [2 3]), :);
                else
                    iis_mask = is_in_stage_fast(iis_times_all, stage_ivs, st);
                    stg_rows = stage_ivs(double(stage_ivs.Stage) == st, :);
                end
                spk = iis_times_all(iis_mask);
                nspk_report(si) = numel(spk);
                if numel(spk) < MIN_SPIKES_PER_CONTACT
                    spk_by_stage{si}=[]; ctrl_by_stage{si}=[]; continue;
                end
                spk_by_stage{si}  = spk;
                ctrl_by_stage{si} = sample_event_free_windows(stg_rows, STA_WINDOW_SEC, ...
                    EF_EXCL_SEC, all_so_sorted, all_iis_sorted, numel(spk), ...
                    CTRL_CAND_STEP_SEC, CTRL_MAX_ITERS);
            end

            for ci = 1:nContacts
                x = extract_channel_signal(D, origin, char(grp_names(ci)), char(chn_names(ci)));
                if isempty(x), continue; end
                x = double(x(:)); x(~isfinite(x)) = 0;
                if do_filt, x = filtfilt(SOS_B, G_B, x); end
                Nsamp = numel(x);

                for si = 1:nStg
                    st  = STAGES_ALL(si);
                    spk = spk_by_stage{si};
                    if isempty(spk), continue; end

                    [Msta, nSpk] = build_epochs_vec(x, spk, Fs, half, Nsamp, base_m, ...
                                                    NORMALIZE_MODE, EPOCH_Z_CAP);
                    if nSpk < MIN_SPIKES_PER_CONTACT, continue; end
                    mean_sta = mean(Msta, 1, 'omitnan');
                    trialSD  = mean(std(Msta, 0, 1, 'omitnan'), 'omitnan');

                    ct = ctrl_by_stage{si};
                    if CTRL_MATCH_COUNT && numel(ct) > nSpk
                        ct = ct(randperm(numel(ct), nSpk));
                    end
                    [Mctrl, nCtrl] = build_epochs_vec(x, ct, Fs, half, Nsamp, base_m, ...
                                                      NORMALIZE_MODE, EPOCH_Z_CAP);
                    if nCtrl >= 1, mean_ctrl = mean(Mctrl, 1, 'omitnan');
                    else,          mean_ctrl = nan(1, nLag); end

                    sta_rows_origin{end+1} = struct( ...
                        'Origin',origin, 'Stage',st, 'Subject',subj, ...
                        'Contact',char(contacts(ci)), ...
                        'mean_sta',mean_sta, 'mean_ctrl',mean_ctrl, 'trialSD',trialSD, ...
                        'nSpk',nSpk, 'nCtrl',nCtrl, 'lags',lags); %#ok<AGROW>
                end
                clear x;
            end

            done_sessions{end+1} = sessName; %#ok<AGROW>
            save(ckptMat, 'sta_rows_origin', 'done_sessions', 'VERSION', '-v7.3');

            stg_str = strjoin(arrayfun(@(k) sprintf('%s=%d', strtrim(STAGE_LABELS(STAGES_ALL(k))), ...
                nspk_report(k)), 1:nStg, 'UniformOutput', false), '  ');
            fprintf('  Sub%s %s | %s | %d contacts | saved\n', subj, dateTag, stg_str, nContacts);
        end

        % NOTE: figures are drawn later from a shared cache (computed once) to
        % avoid running the permutation test twice per origin x stage.
        fprintf('  [COMPUTE DONE] %s\n', origin);
    end

    %% =========================================================================
    %% AGGREGATE + TEST ONCE PER (ORIGIN x STAGE), THEN DRAW EVERYTHING
    %% =========================================================================
    rows_by_origin = containers.Map('KeyType','char','ValueType','any');
    for oIdx = 1:numel(ORIGINS)
        ckptMat = fullfile(OUT_BASE, sprintf('STA_rows_%s%s.mat', ORIGINS{oIdx}, CKPT_SUFFIX));
        if isfile(ckptMat)
            S = load(ckptMat, 'sta_rows_origin');
            rows_by_origin(ORIGINS{oIdx}) = S.sta_rows_origin;
        else
            rows_by_origin(ORIGINS{oIdx}) = {};
        end
    end

    % Cache: key 'origin|stage' -> aggregated+tested struct (permutation run ONCE)
    Acache = containers.Map('KeyType','char','ValueType','any');
    for oIdx = 1:numel(ORIGINS)
        origin   = ORIGINS{oIdx};
        rows_all = rows_by_origin(origin);
        if isempty(rows_all), continue; end
        for si = 1:numel(STAGES_ALL)
            st   = STAGES_ALL(si);
            sel  = cellfun(@(r) strcmp(r.Origin,origin) && r.Stage==st, rows_all);
            rows = rows_all(sel);
            if isempty(rows), continue; end
            a = aggregate_and_test(rows, CFG);
            if a.ok, a.origin = origin; Acache(sprintf('%s|%d',origin,st)) = a; end
        end
    end

    %% ---- Per-origin figures (from cache) ----
    for oIdx = 1:numel(ORIGINS)
        origin = ORIGINS{oIdx};
        make_origin_figures(origin, Acache, STAGES_ALL, STAGE_LABELS, ...
            STAGE_COLORS, OUT_BASE, SAVE_FIGURES, EXPORT_DPI, CFG);
        fprintf('  [FIGURES DONE] %s\n', origin);
    end

    %% ---- Combined figures (shared y-axis) + stats CSV (from cache) ----
    statRows = {};
    for si = 1:numel(STAGES_ALL)
        st = STAGES_ALL(si);

        % Collect available origins for this stage from the cache
        A = struct([]);
        for oIdx = 1:numel(ORIGINS)
            key = sprintf('%s|%d', ORIGINS{oIdx}, st);
            if ~isKey(Acache, key), continue; end
            a = Acache(key);
            if isempty(A), A = a; else, A(end+1) = a; end %#ok<AGROW>

            if isempty(a.sig_windows), sw1=NaN; sw2=NaN; else, sw1=a.sig_windows(1,1); sw2=a.sig_windows(1,2); end
            statRows(end+1,:) = { a.origin, strtrim(STAGE_LABELS(st)), a.nC, a.nExcl, ...
                a.totSpk, a.totCtr, PERM_WINDOW_SEC(1), PERM_WINDOW_SEC(2), ...
                a.trough_t, a.trough_amp, a.n_sig_clusters, a.min_cluster_p, ...
                sw1, sw2, a.reliab_med, a.reliab_iqr }; %#ok<AGROW>
        end
        if isempty(A), continue; end

        % Shared y-limit
        ylo=inf; yhi=-inf;
        for k=1:numel(A)
            ylo=min([ylo, A(k).m_sta-A(k).se_sta, A(k).m_ctr-A(k).se_ctr]);
            yhi=max([yhi, A(k).m_sta+A(k).se_sta, A(k).m_ctr+A(k).se_ctr]);
        end
        pad=0.08*(yhi-ylo); ylo=ylo-pad; yhi=yhi+pad;

        fig = figure('Color','w','Visible','off','Position',[30 30 1500 440]);
        tl  = tiledlayout(fig,1,numel(A),'TileSpacing','compact','Padding','compact');
        c   = STAGE_COLORS(st);
        for k=1:numel(A)
            ax = nexttile(tl); hold(ax,'on');
            [hS, hC] = draw_sta_panel(ax, A(k), c, [ylo yhi], PERM_WINDOW_SEC, (k==1), NORMALIZE_MODE);
            title(ax, sprintf('%s  (%d contacts%s, %d spikes, SD=%.2f)', ...
                A(k).origin, A(k).nC, excl_str(A(k).nExcl), A(k).totSpk, A(k).reliab_med), 'FontSize',12);
            if k==numel(A)
                legend(ax, [hS hC], {'Spike-triggered','Random epochs'}, ...
                    'Location','northeast','Box','off','FontSize',10);
            end
        end
        title(tl, sprintf('Spike-triggered SO average | %s   (pre-spike test window %.1f to %.1f s)', ...
            strtrim(STAGE_LABELS(st)), PERM_WINDOW_SEC(1), PERM_WINDOW_SEC(2)), ...
            'FontWeight','bold','FontSize',14);

        base = sprintf('STA_COMBINED_%s', strtrim(STAGE_LABELS(st)));
        exportgraphics(fig, fullfile(OUT_BASE,[base '.png']), 'Resolution',EXPORT_DPI);
        set(fig,'Renderer','painters');
        exportgraphics(fig, fullfile(OUT_BASE,[base '.emf']), 'ContentType','vector');
        close(fig);
        fprintf('  Combined fig: %s\n', base);
    end

    statT = cell2table(statRows, 'VariableNames', { ...
        'Origin','Stage','nContacts','nExcludedContacts','nSpikes','nControl', ...
        'PreSpikeWin_start_s','PreSpikeWin_end_s', ...
        'PreSpikeTrough_time_s','PreSpikeTrough_amp_z', ...
        'nSigClusters','MinCluster_p','SigWin_start_s','SigWin_end_s', ...
        'Reliability_medianTrialSD','Reliability_iqrTrialSD'});
    csvPath = fullfile(OUT_BASE, 'STA_summary_stats.csv');
    writetable(statT, csvPath);
    fprintf('\nWrote stats -> %s (%d rows)\n', csvPath, height(statT));
    disp(statT);

    % Combined results file
    sta_rows = {};
    for oIdx = 1:numel(ORIGINS)
        sta_rows = [sta_rows, rows_by_origin(ORIGINS{oIdx})]; %#ok<AGROW>
    end
    save(fullfile(OUT_BASE, 'STA_results.mat'), 'sta_rows', 'STAGES_ALL', 'ORIGINS', 'VERSION', '-v7.3');
    fprintf('Done.\n');

    %% =========================================================================
    %% LOCAL FUNCTIONS
    %% =========================================================================
end

function pfc_channel_subset_average(cfg)
    %% ================= CONFIG (edit here) =================
    OUT_BASE = fullfile(cfg.dirs.analysis, 'IIS_triggered_SO_average');   % Part A output
    CKPT     = fullfile(OUT_BASE, 'STA_rows_PFC.mat');

    TARGET_STAGE = 23;  STAGE_NAME = 'NREM';  ORIGIN_NAME = 'PFC';

    % ---- Step 1: discovery ----
    LIST_CHANNELS_ONLY = false;   % true = just print available channels and STOP

    % ---- Step 2: selection ----
    CHANNEL_MODE = 'include';    % 'all' = every PFC channel
                                 % 'include' -> keep ONLY channels in KEEP_CHANNELS
                                 % 'exclude' -> keep everything EXCEPT DROP_CHANNELS
    KEEP_CHANNELS = {'Fp2','Fp1','Fz','F4','F3'};   % prefrontal/frontal channels without the lateral frontal F7-F10
    DROP_CHANNELS = {'F8','F7','F3'};           % used when CHANNEL_MODE = 'exclude'
    CASE_INSENSITIVE = true;                 % match channel names ignoring case

    % ---- test / style ----
    PERM_WINDOW_SEC = [-1.0 0.0];
    N_PERM = 1000;  PERM_ALPHA = 0.05;
    EXPORT_DPI = 300;  STA_COLOR = [0.13 0.55 0.13];

    OUT_DIR = fullfile(OUT_BASE, 'PFC_NREM_ChannelSelect');
    if ~exist(OUT_DIR,'dir'), mkdir(OUT_DIR); end

    %% ================= LOAD + FILTER =================
    assert(isfile(CKPT),'Checkpoint not found: %s', CKPT);
    S = load(CKPT,'sta_rows_origin'); rows_all = S.sta_rows_origin;
    sel = cellfun(@(r) r.Stage==TARGET_STAGE, rows_all);
    rows = rows_all(sel);
    assert(~isempty(rows),'No %s rows found.', STAGE_NAME);

    chan_of = @(c) local_channel_name(c);
    chan_labels = cellfun(@(r) chan_of(r.Contact), rows, 'UniformOutput', false);

    % Available channels + contact counts
    [uch,~,ic] = unique(chan_labels,'stable');
    counts = accumarray(ic,1);

    fprintf('=== Available %s scalp channels in %s (%d total) ===\n', ...
        ORIGIN_NAME, STAGE_NAME, numel(uch));
    for i=1:numel(uch)
        fprintf('   %-10s : %d contacts\n', uch{i}, counts(i));
    end

    % Write the available list to a file too (handy reference)
    Tavail = table(uch(:), counts(:), 'VariableNames', {'Channel','nContacts'});
    writetable(Tavail, fullfile(OUT_DIR,'available_channels.csv'));

    if LIST_CHANNELS_ONLY
        fprintf('\nLIST_CHANNELS_ONLY = true -> stopping. Set it false to plot.\n');
        return;
    end

    %% ================= APPLY SELECTION =================
    if CASE_INSENSITIVE
        norm = @(s) upper(strtrim(s));
    else
        norm = @(s) strtrim(s);
    end
    chan_norm = cellfun(norm, chan_labels, 'UniformOutput', false);

    switch lower(CHANNEL_MODE)
        case 'all'
            keepMask = true(size(rows));
            modeTag  = 'all';
        case 'include'
            wl = cellfun(norm, KEEP_CHANNELS, 'UniformOutput', false);
            keepMask = ismember(chan_norm, wl);
            modeTag  = 'include';
        case 'exclude'
            bl = cellfun(norm, DROP_CHANNELS, 'UniformOutput', false);
            keepMask = ~ismember(chan_norm, bl);
            modeTag  = 'exclude';
        otherwise
            error('CHANNEL_MODE must be all | include | exclude');
    end

    rowsK   = rows(keepMask);
    labelsK = chan_labels(keepMask);
    assert(~isempty(rowsK),'Selection removed all channels — nothing to average.');

    usedCh = unique(labelsK,'stable');
    fprintf('\nCHANNEL_MODE = %s -> keeping %d channel(s), %d contacts.\n', ...
        modeTag, numel(usedCh), numel(rowsK));
    fprintf('   kept: %s\n', strjoin(usedCh, ', '));

    %% ================= POOL + TEST =================
    lens = cellfun(@(r) numel(r.lags), rowsK);
    modeLen = mode(lens); ref = find(lens==modeLen,1);
    lags = rowsK{ref}.lags; nLag = modeLen;

    STA = nan(numel(rowsK),nLag); CTR = nan(numel(rowsK),nLag);
    for k=1:numel(rowsK)
        s=rowsK{k}.mean_sta(:).'; c0=rowsK{k}.mean_ctrl(:).';
        if numel(s)==nLag,  STA(k,:)=s;  end
        if numel(c0)==nLag, CTR(k,:)=c0; end
    end
    keep = any(isfinite(STA),2);
    STA=STA(keep,:); CTR=CTR(keep,:); rowsKK=rowsK(keep);
    nC = size(STA,1);

    m_sta=mean(STA,1,'omitnan'); m_ctr=mean(CTR,1,'omitnan');
    se_sta=std(STA,0,1,'omitnan')./sqrt(max(1,sum(isfinite(STA),1)));
    se_ctr=std(CTR,0,1,'omitnan')./sqrt(max(1,sum(isfinite(CTR),1)));

    win=find(lags>=PERM_WINDOW_SEC(1)&lags<=PERM_WINDOW_SEC(2));
    [tr_amp,iT]=min(m_sta(win)); tr_t=lags(win(iT));
    sig_windows=[]; min_p=NaN;
    DIFFw=STA(:,win)-CTR(:,win); good=all(isfinite(DIFFw),2); DIFFw=DIFFw(good,:);
    if size(DIFFw,1)>=3
        [sm,min_p]=cluster_perm_signflip_B(DIFFw,N_PERM,PERM_ALPHA);
        full=false(1,nLag); full(win)=sm; sig_windows=mask_to_windows_B(full,lags);
    end
    reliab=median(cellfun(@(r) r.trialSD,rowsKK),'omitnan');
    totSpk=sum(cellfun(@(r) r.nSpk,rowsKK));

    %% ================= PLOT =================
    yl=[min([m_sta-se_sta m_ctr-se_ctr]) max([m_sta+se_sta m_ctr+se_ctr])];
    pad=0.10*(yl(2)-yl(1)); yl=yl+[-pad pad];

    fig=figure('Color','w','Visible','off','Position',[40 40 760 470]);
    ax=axes('Parent',fig); hold(ax,'on');
    fill(ax,[PERM_WINDOW_SEC(1) PERM_WINDOW_SEC(2) PERM_WINDOW_SEC(2) PERM_WINDOW_SEC(1)], ...
        [yl(1) yl(1) yl(2) yl(2)],[0.95 0.95 0.80],'EdgeColor','none','FaceAlpha',0.35);
    fill_band_B(ax,lags,m_ctr,se_ctr,[0.5 0.5 0.5]);
    fill_band_B(ax,lags,m_sta,se_sta,STA_COLOR);
    hC=plot(ax,lags,m_ctr,'--','Color',[0.4 0.4 0.4],'LineWidth',1.6);
    hS=plot(ax,lags,m_sta,'-','Color',STA_COLOR,'LineWidth',2.2);
    xline(ax,0,':','Color',[0.2 0.2 0.2],'LineWidth',1.1);
    yline(ax,0,'-','Color',[0.85 0.85 0.85],'LineWidth',0.8);
    ybar=yl(1)+0.04*(yl(2)-yl(1));
    for w=1:size(sig_windows,1)
        plot(ax,sig_windows(w,:),[ybar ybar],'-','Color',[0 0 0],'LineWidth',5);
    end
    ylim(ax,yl); xlim(ax,[lags(1) lags(end)]); box(ax,'on'); grid(ax,'on');
    xlabel(ax,'Time relative to spike (s)','FontSize',12);
    ylabel(ax,'Averaged SO signal (baseline z)','FontSize',12);
    legend(ax,[hS hC],{'Spike-triggered','Random epochs'},'Location','northeast','Box','off','FontSize',11);
    sigtxt=''; if ~isnan(min_p)&&min_p<PERM_ALPHA, sigtxt=sprintf(', cluster p=%.3f',min_p); end
    title(ax,sprintf('%s | %s | %s channels (%d ch, %d contacts, %d spikes, SD=%.2f%s)', ...
        ORIGIN_NAME, STAGE_NAME, modeTag, numel(usedCh), nC, totSpk, reliab, sigtxt), ...
        'FontSize',12,'FontWeight','bold');

    base=sprintf('STA_%s_%s_pooled_%s',ORIGIN_NAME,STAGE_NAME,modeTag);
    exportgraphics(fig,fullfile(OUT_DIR,[base '.png']),'Resolution',EXPORT_DPI);
    set(fig,'Renderer','painters');
    exportgraphics(fig,fullfile(OUT_DIR,[base '.emf']),'ContentType','vector');
    close(fig);

    % Manifest: which channels were used
    [uu,~,iu]=unique(labelsK,'stable'); cc=accumarray(iu,1);
    Tman=table(uu(:),cc(:),'VariableNames',{'Channel_used','nContacts'});
    writetable(Tman,fullfile(OUT_DIR,[base '_channels.csv']));

    fprintf('\nSaved: %s(.png/.emf)\n', base);
    fprintf('Pre-spike trough %.3f z at %.3f s | min cluster p=%.3f\n', tr_amp, tr_t, min_p);
    fprintf('Done. Folder: %s\n', OUT_DIR);

    %% ================= LOCAL FUNCTIONS =================
end

%% =======================================================================
%% Local functions
%% =======================================================================

function s = excl_str(nExcl)
    if nExcl > 0, s = sprintf(', %d excl', nExcl); else, s = ''; end
end

% -------------------------------------------------------------------------
function A = aggregate_and_test(rows, CFG)
% Clean contacts, build grand mean/SEM, run pre-spike cluster permutation.
    A = struct('ok',false);

    lens    = cellfun(@(r) numel(r.lags), rows);
    modeLen = mode(lens);
    refIdx  = find(lens == modeLen, 1);
    lags    = rows{refIdx}.lags;
    nLag    = modeLen;

    STA = nan(numel(rows), nLag);
    CTR = nan(numel(rows), nLag);
    for rr = 1:numel(rows)
        s  = rows{rr}.mean_sta(:).';
        c0 = rows{rr}.mean_ctrl(:).';
        if numel(s)  == nLag, STA(rr,:) = s;  end
        if numel(c0) == nLag, CTR(rr,:) = c0; end
    end
    keep0 = any(isfinite(STA), 2);
    STA = STA(keep0,:); CTR = CTR(keep0,:);
    keptRows = rows(keep0);
    if isempty(STA), return; end

    % (B) Robust contact-level outlier rejection
    peakAbs = max(abs(STA), [], 2);
    med = median(peakAbs, 'omitnan');
    madv = 1.4826 * median(abs(peakAbs - med), 'omitnan');   % scaled MAD
    if ~isfinite(madv) || madv==0, madv = eps; end
    is_outlier = peakAbs > (med + CFG.CONTACT_OUTLIER_K * madv) | ~isfinite(peakAbs);
    nExcl = sum(is_outlier);
    STA = STA(~is_outlier,:); CTR = CTR(~is_outlier,:);
    keptRows = keptRows(~is_outlier);
    if isempty(STA), return; end
    nC = size(STA,1);

    m_sta  = mean(STA, 1, 'omitnan');
    m_ctr  = mean(CTR, 1, 'omitnan');
    se_sta = std(STA, 0, 1, 'omitnan') ./ sqrt(max(1, sum(isfinite(STA),1)));
    se_ctr = std(CTR, 0, 1, 'omitnan') ./ sqrt(max(1, sum(isfinite(CTR),1)));

    % Pre-spike window
    win_idx = find(lags >= CFG.PERM_WINDOW_SEC(1) & lags <= CFG.PERM_WINDOW_SEC(2));
    [trough_amp, iT] = min(m_sta(win_idx));
    trough_t = lags(win_idx(iT));

    % (C) Cluster permutation on per-contact difference wave, pre-spike only
    DIFFw = STA(:,win_idx) - CTR(:,win_idx);
    goodC = all(isfinite(DIFFw), 2);
    DIFFw = DIFFw(goodC,:);
    sig_mask_full = false(1,nLag);
    n_sig=0; min_p=1;
    if size(DIFFw,1) >= 3
        [sig_win_mask, min_p, clusters] = cluster_perm_signflip(DIFFw, CFG.N_PERM, CFG.PERM_ALPHA);
        sig_mask_full(win_idx) = sig_win_mask;
        n_sig = sum(arrayfun(@(c) c.p < CFG.PERM_ALPHA, clusters));
    end
    sig_windows = mask_to_windows(sig_mask_full, lags);

    A = struct('ok',true, 'lags',lags, 'STA',STA, 'CTR',CTR, ...
        'm_sta',m_sta, 'm_ctr',m_ctr, 'se_sta',se_sta, 'se_ctr',se_ctr, ...
        'nC',nC, 'nExcl',nExcl, ...
        'totSpk',sum(cellfun(@(r) r.nSpk,keptRows)), ...
        'totCtr',sum(cellfun(@(r) r.nCtrl,keptRows)), ...
        'reliab_med',median(cellfun(@(r) r.trialSD,keptRows),'omitnan'), ...
        'reliab_iqr',iqr(cellfun(@(r) r.trialSD,keptRows)), ...
        'trough_t',trough_t, 'trough_amp',trough_amp, ...
        'sig_mask',sig_mask_full, 'sig_windows',sig_windows, ...
        'n_sig_clusters',n_sig, 'min_cluster_p',min_p);
end

% -------------------------------------------------------------------------
function make_origin_figures(origin, Acache, STAGES_ALL, STAGE_LABELS, ...
    STAGE_COLORS, OUT_BASE, SAVE_FIGURES, EXPORT_DPI, CFG)
    figDir = fullfile(OUT_BASE, origin);
    if ~exist(figDir,'dir'), mkdir(figDir); end

    for si = 1:numel(STAGES_ALL)
        st  = STAGES_ALL(si);
        key = sprintf('%s|%d', origin, st);
        if ~isKey(Acache, key), continue; end
        A = Acache(key);                     % already aggregated + tested (once)

        c = STAGE_COLORS(st);
        yl = [min([A.m_sta-A.se_sta A.m_ctr-A.se_ctr]) max([A.m_sta+A.se_sta A.m_ctr+A.se_ctr])];
        pad = 0.10*(yl(2)-yl(1)); yl = yl + [-pad pad];

        fig = figure('Color','w','Visible','off','Position',[40 40 760 470]);
        ax  = axes('Parent',fig); hold(ax,'on');
        [hS, hC] = draw_sta_panel(ax, A, c, yl, CFG.PERM_WINDOW_SEC, true, CFG.NORMALIZE_MODE);
        legend(ax, [hS hC], {'Spike-triggered','Random epochs'}, ...
            'Location','northeast','Box','off','FontSize',11);
        sigtxt = ''; if A.min_cluster_p < CFG.PERM_ALPHA, sigtxt = sprintf(', cluster p=%.3f', A.min_cluster_p); end
        title(ax, sprintf('%s | %s | %d contacts%s, %d spikes | SD=%.2f%s', ...
            origin, strtrim(STAGE_LABELS(st)), A.nC, excl_str(A.nExcl), A.totSpk, A.reliab_med, sigtxt), ...
            'FontSize',12,'FontWeight','bold');

        if SAVE_FIGURES
            base = sprintf('STA_%s_%s', origin, strtrim(STAGE_LABELS(st)));
            exportgraphics(fig, fullfile(figDir,[base '.png']), 'Resolution',EXPORT_DPI);
            set(fig,'Renderer','painters');
            exportgraphics(fig, fullfile(figDir,[base '.emf']), 'ContentType','vector');
        end
        close(fig);
        fprintf('    Fig: %s %-4s (%d contacts, %d spikes, min cluster p=%.3f)\n', ...
            origin, strtrim(STAGE_LABELS(st)), A.nC, A.totSpk, A.min_cluster_p);
    end
end

% -------------------------------------------------------------------------
function [hSTA, hCTR] = draw_sta_panel(ax, A, c, yl, permWin, isLeft, NORMALIZE_MODE)
% Draws one STA panel: pre-spike window shading, bands, lines, sig bar.
% Returns the STA/control line handles for the legend.
    L = A.lags;
    % pre-spike test-window shading (subtle)
    fill(ax, [permWin(1) permWin(2) permWin(2) permWin(1)], [yl(1) yl(1) yl(2) yl(2)], ...
        [0.95 0.95 0.80], 'EdgeColor','none', 'FaceAlpha',0.35);
    % bands
    fill_band(ax, L, A.m_ctr, A.se_ctr, [0.5 0.5 0.5]);
    fill_band(ax, L, A.m_sta, A.se_sta, c);
    hCTR = plot(ax, L, A.m_ctr, '--', 'Color',[0.4 0.4 0.4], 'LineWidth',1.6);
    hSTA = plot(ax, L, A.m_sta, '-',  'Color',c,             'LineWidth',2.2);
    xline(ax,0,':','Color',[0.2 0.2 0.2],'LineWidth',1.1);
    yline(ax,0,'-','Color',[0.85 0.85 0.85],'LineWidth',0.8);

    % significant cluster bar near bottom
    ybar = yl(1) + 0.04*(yl(2)-yl(1));
    for w = 1:size(A.sig_windows,1)
        plot(ax, A.sig_windows(w,:), [ybar ybar], '-', 'Color',[0 0 0], 'LineWidth',5);
    end

    ylim(ax, yl); xlim(ax,[L(1) L(end)]); box(ax,'on'); grid(ax,'on');
    xlabel(ax,'Time relative to spike (s)','FontSize',12);
    if isLeft
        if strcmp(NORMALIZE_MODE,'baseline_z')
            ylabel(ax,'Averaged SO signal (baseline z)','FontSize',12);
        else
            ylabel(ax,'Averaged SO signal (\muV)','FontSize',12);
        end
    else
        set(ax,'YTickLabel',[]);
    end
end

% -------------------------------------------------------------------------
function [sig_win_mask, min_p, clusters] = cluster_perm_signflip(DIFF, nPerm, alpha)
% One-sample cluster-based permutation (sign-flip) of DIFF (nC x nT) vs 0.
% Vectorized: all nPerm sign-flips computed as matrix ops; only the (cheap)
% cluster scan over time is looped per permutation.
    [nC, nT] = size(DIFF);
    df    = nC - 1;
    tcrit = tinv(1 - alpha/2, df);

    % --- Observed ---
    tobs = tstat_col(DIFF);
    [obs_clusters, obs_mass] = find_clusters(tobs, tcrit);

    % --- Null: build all sign-flips at once (nC x nPerm), one big matmul ---
    % t = mean/se per column; with sign flips per contact this is:
    %   sums over contacts of (signs .* DIFF).  Compute mean & var directly.
    S = (randi(2, nC, nPerm)*2 - 3);        % nC x nPerm of +/-1
    isf = isfinite(DIFF);                    % nC x nT (usually all true)
    n   = sum(isf, 1);                       % 1 x nT valid contacts per time

    null_max = zeros(nPerm,1);
    Dz = DIFF; Dz(~isf) = 0;                  % zero-out NaNs for the products
    Tperm = zeros(nT, nPerm);
    for tcol = 1:nT
        % vector of length nPerm: t-stat at time tcol across all perms
        d  = Dz(:, tcol);                     % nC x 1
        sp = (d.' * S);                       % 1 x nPerm : sum over contacts (signed)
        % sum of squares is invariant to sign flip -> same every perm
        ss = sum(d.^2);
        m  = sp / n(tcol);                    % perm means
        v  = (ss - n(tcol)*m.^2) / (n(tcol)-1);
        se = sqrt(v / n(tcol));
        Tperm(tcol,:) = m ./ se;              % nT x nPerm
    end
    Tperm(~isfinite(Tperm)) = 0;

    % max cluster mass per permutation
    for p = 1:nPerm
        [~, mass_p] = find_clusters(Tperm(:,p).', tcrit);
        if isempty(mass_p), null_max(p) = 0; else, null_max(p) = max(abs(mass_p)); end
    end

    % --- p-value per observed cluster ---
    sig_win_mask = false(1,nT);
    clusters = struct('idx',{},'mass',{},'p',{});
    min_p = 1;
    for k = 1:numel(obs_clusters)
        cm = abs(obs_mass(k));
        pk = (1 + sum(null_max >= cm)) / (nPerm + 1);
        clusters(k) = struct('idx',obs_clusters{k},'mass',obs_mass(k),'p',pk);
        if pk < alpha, sig_win_mask(obs_clusters{k}) = true; end
        min_p = min(min_p, pk);
    end
end

function t = tstat_col(X)
    mu = mean(X,1,'omitnan');
    sd = std(X,0,1,'omitnan');
    se = sd ./ sqrt(sum(isfinite(X),1));
    t  = mu ./ se;
    t(~isfinite(t)) = 0;
end

function [clusters, masses] = find_clusters(tvec, tcrit)
    supra = abs(tvec) > tcrit;
    d = diff([0 supra 0]);
    starts = find(d==1); ends = find(d==-1)-1;
    nCl = numel(starts);
    clusters = cell(1,nCl); masses = zeros(1,nCl);
    for i=1:nCl
        idx = starts(i):ends(i);
        clusters{i} = idx;
        masses(i)   = sum(tvec(idx));
    end
end

function wins = mask_to_windows(mask, lags)
    wins = [];
    d = diff([0 mask 0]);
    s = find(d==1); e = find(d==-1)-1;
    for i=1:numel(s), wins(end+1,:) = [lags(s(i)) lags(e(i))]; end %#ok<AGROW>
end

% -------------------------------------------------------------------------
function [Mep, nUsed] = build_epochs_vec(x, times, Fs, half, Nsamp, base_m, norm_mode, z_cap)
% Vectorized epoch extraction with an epoch-level quality guard.
    x     = x(:);                                  % force column so x(idx) keeps idx shape
    times = double(times(:));
    idx0  = round(times * Fs) + 1;                 % nUsed x 1
    good  = (idx0 - half >= 1) & (idx0 + half <= Nsamp);
    idx0  = idx0(good);
    nLag  = 2*half + 1;
    if isempty(idx0), Mep = zeros(0,nLag); nUsed = 0; return; end

    offsets = (-half : half);                      % 1 x nLag
    idxMat  = idx0 + offsets;                       % nUsed x nLag (implicit expansion)
    Mep     = reshape(x(idxMat), numel(idx0), nLag);% guarantee nUsed x nLag even if nUsed==1

    bad = any(~isfinite(Mep), 2);                  % drop non-finite raw epochs

    if strcmp(norm_mode, 'baseline_z')
        base_vals            = Mep;
        base_vals(:, ~base_m) = NaN;               % mask non-baseline cols (no repmat alloc)
        mu = mean(base_vals, 2, 'omitnan');        % nUsed x 1
        sd = std( base_vals, 0, 2, 'omitnan');     % nUsed x 1
        degenerate = ~isfinite(sd) | (sd == 0);    % DROP, do not rescue with sd=1
        sd(degenerate) = NaN;
        Mep = (Mep - mu) ./ sd;                    % nUsed x 1 broadcasts over nLag cols
        bad = bad | degenerate | any(~isfinite(Mep),2) | (max(abs(Mep),[],2) > z_cap);
    end

    Mep   = Mep(~bad, :);
    nUsed = size(Mep,1);
end

% -------------------------------------------------------------------------
function fill_band(ax, x, m, se, col)
    x=x(:)'; m=m(:)'; se=se(:)';
    ok=isfinite(m)&isfinite(se);
    if ~any(ok), return; end
    x=x(ok); m=m(ok); se=se(ok);
    fill(ax,[x fliplr(x)],[m+se fliplr(m-se)],col,'FaceAlpha',0.18,'EdgeColor','none');
end

% -------------------------------------------------------------------------
function SO = pick_origin_SO_table(M, origin)
    switch origin
        case 'PFC',  SO = M.SO_PFC;
        case 'Thal', SO = M.SO_Thal;
        case 'SOZ',  SO = M.SO_SOZ;
        otherwise,   error('Unknown origin: %s', origin);
    end
    if ~istable(SO), SO = table(); end
end

% -------------------------------------------------------------------------
function mask = is_in_stage_fast(times, stage_ivs, stage_codes)
    times = double(times(:));
    rows  = stage_ivs(ismember(double(stage_ivs.Stage), stage_codes), :);
    if isempty(rows) || height(rows) == 0, mask = false(numel(times),1); return; end
    starts = double(rows.SegStartSec(:));
    ends   = double(rows.SegEndSec(:));
    nI     = numel(starts);
    breaks = [starts(:); ends(:)];
    types  = [ones(nI,1); -ones(nI,1)];
    [breaks, ord] = sort(breaks); types = types(ord);
    cumind = cumsum(types);
    [~, bin]   = histc(times, [-inf; breaks; inf]); %#ok<HISTC>
    inside_bin = max(bin - 1, 0);
    cumind_pad = [0; cumind(:)];
    mask = cumind_pad(inside_bin + 1) > 0;
end

% -------------------------------------------------------------------------
function ctrl_times = sample_event_free_windows(stage_rows, W, excl_sec, ...
    all_so_sorted, all_iis_sorted, N_target, base_step, max_iters)
    ctrl_times = [];
    if isempty(stage_rows) || height(stage_rows) == 0, return; end
    step = base_step;
    for it = 1:max_iters
        candidates = [];
        for r = 1:height(stage_rows)
            a = double(stage_rows.SegStartSec(r)) + W + excl_sec;
            b = double(stage_rows.SegEndSec(r))   - W - excl_sec;
            if b <= a, continue; end
            c = (a + rand()*step) : step : b;
            candidates = [candidates, c]; %#ok<AGROW>
        end
        if isempty(candidates), step = step/2; continue; end
        candidates = candidates(:);
        if numel(candidates) > N_target
            candidates = candidates(randperm(numel(candidates), N_target));
        end
        keep = ~any_in_range_vec(candidates, all_so_sorted,  excl_sec) & ...
               ~any_in_range_vec(candidates, all_iis_sorted, excl_sec);
        candidates = candidates(keep);
        if isempty(candidates), step = step/2; continue; end
        ctrl_times = candidates(:);
        return;
    end
end

% -------------------------------------------------------------------------
function flag = any_in_range_vec(query_pts, sorted_ref, radius)
    query_pts = double(query_pts(:));
    flag      = false(numel(query_pts), 1);
    if isempty(sorted_ref) || isempty(query_pts), return; end
    lo_vals = query_pts - radius; hi_vals = query_pts + radius;
    [~, bin]  = histc(lo_vals, [-inf; sorted_ref(:); inf]); %#ok<HISTC>
    first_idx = min(max(bin, 1), numel(sorted_ref));
    cand_vals = sorted_ref(first_idx);
    flag = (cand_vals >= lo_vals) & (cand_vals <= hi_vals);
end

% -------------------------------------------------------------------------
function x = extract_channel_signal(D, origin, grpName, chName)
    x = [];
    if strcmp(origin, 'PFC')
        if ~isfield(D,'EEGChannelsData') || ~isfield(D,'EEGChannelsName'), return; end
        idx = find(strcmpi(string(D.EEGChannelsName), chName), 1);
        if isempty(idx), return; end
        x = D.EEGChannelsData(:, idx); return;
    end
    fns = fieldnames(D);
    dfs = fns(endsWith(fns,'ChannelsData'));
    dfs = setdiff(dfs, {'EEGChannelsData'}, 'stable');
    for i = 1:numel(dfs)
        if strcmpi(erase(string(dfs{i}),"ChannelsData"), string(grpName))
            nf = strrep(dfs{i},'Data','Name');
            if ~isfield(D, nf), continue; end
            idx = find(strcmpi(string(D.(nf)), chName), 1);
            if isempty(idx), continue; end
            x = D.(dfs{i})(:, idx); return;
        end
    end
end

function nm=local_channel_name(contact)
    contact=char(contact); p=strfind(contact,'::');
    if isempty(p), nm=contact; else, nm=contact(p(1)+2:end); end
end
function fill_band_B(ax,x,m,se,col)
    x=x(:)'; m=m(:)'; se=se(:)'; ok=isfinite(m)&isfinite(se);
    if ~any(ok), return; end
    x=x(ok); m=m(ok); se=se(ok);
    fill(ax,[x fliplr(x)],[m+se fliplr(m-se)],col,'FaceAlpha',0.18,'EdgeColor','none');
end
function [sig_mask,min_p]=cluster_perm_signflip_B(DIFF,nPerm,alpha)
    [nC,nT]=size(DIFF); tcrit=tinv(1-alpha/2,nC-1);
    tobs=tstat_col_B(DIFF); [oc,om]=find_clusters_B(tobs,tcrit);
    Sg=(randi(2,nC,nPerm)*2-3); isf=isfinite(DIFF); n=sum(isf,1);
    Dz=DIFF; Dz(~isf)=0; Tp=zeros(nT,nPerm);
    for tc=1:nT
        d=Dz(:,tc); sp=d.'*Sg; ss=sum(d.^2);
        m=sp/n(tc); v=(ss-n(tc)*m.^2)/(n(tc)-1); se=sqrt(v/n(tc));
        Tp(tc,:)=m./se;
    end
    Tp(~isfinite(Tp))=0; nullmax=zeros(nPerm,1);
    for p=1:nPerm
        [~,mp]=find_clusters_B(Tp(:,p).',tcrit);
        if isempty(mp), nullmax(p)=0; else, nullmax(p)=max(abs(mp)); end
    end
    sig_mask=false(1,nT); min_p=1;
    for k=1:numel(oc)
        pk=(1+sum(nullmax>=abs(om(k))))/(nPerm+1);
        if pk<alpha, sig_mask(oc{k})=true; end
        min_p=min(min_p,pk);
    end
end
function t=tstat_col_B(X)
    mu=mean(X,1,'omitnan'); sd=std(X,0,1,'omitnan'); se=sd./sqrt(sum(isfinite(X),1));
    t=mu./se; t(~isfinite(t))=0;
end
function [cl,ms]=find_clusters_B(tv,tc)
    supra=abs(tv)>tc; d=diff([0 supra 0]); s=find(d==1); e=find(d==-1)-1; nCl=numel(s);
    cl=cell(1,nCl); ms=zeros(1,nCl);
    for i=1:nCl, cl{i}=s(i):e(i); ms(i)=sum(tv(s(i):e(i))); end
end
function w=mask_to_windows_B(mask,lags)
    w=[]; d=diff([0 mask 0]); s=find(d==1); e=find(d==-1)-1;
    for i=1:numel(s), w(end+1,:)=[lags(s(i)) lags(e(i))]; end %#ok<AGROW>
end
