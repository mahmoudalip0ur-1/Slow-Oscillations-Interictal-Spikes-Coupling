%% S05_SO_IIS_Coupling.m
% =========================================================================
% Step 5 of 10 - SO-IIS coupling at the origin level (PFC, thalamus, SOZ)
%
% WHAT IT DOES
%   Part A  For each origin, vigilance state (Wake, N2, N3, NREM = N2+N3)
%           and SO population (all SOs; gamma-validated SOs):
%             * SO quality: SOs with waveform kurtosis > 5 are removed;
%             * gamma validation: SOs with an IIS within +/-1 s of the
%               trough are kept only if up-state gamma power exceeds
%               down-state gamma power (half-wave intervals, so_gamma_valid);
%             * peri-event histograms of SOZ IIS aligned to the SO trough
%               (50-ms bins, +/-1 s) per contact-day, against stage-matched
%               event-free control epochs (no SO or IIS within 3 s); group
%               statistics with cluster-based sign-flip permutation
%               (1000 iterations, cluster-forming p < 0.05);
%             * SO phase of IIS within +/-0.5 s of the trough (0.5-1.5 Hz
%               Hilbert phase), mean vector length and Rayleigh test;
%             * linear mixed-effects models, Coupling ~ Origin + Stage +
%               (1|Subject);
%             * Spearman correlations between SO morphology (trough and
%               peak-to-peak amplitude, up- and down-slope, duration;
%               trough amplitude and down-slope are negative-valued) and the IIS rate within +/-1 s of the trough, per
%               contact-day (FDR across the five features within a contact;
%               FDR across contacts is applied in S07).
%   Part B  SO counts, proportion of SOs near an IIS and excluded by gamma
%           validation, criterion behaviour in IIS-free SOs (> 3 s from any
%           IIS), SO density per state and kurtosis-threshold sensitivity.
%
% MANUSCRIPT  Methods 2.3, 2.5, 2.6, 2.8; Results 3.2, 3.4;
%             Figures 3 and 5; Supplementary Figures S2, S3, S8-S10;
%             Supplementary Table S3
%
% INPUT   cfg.dirs.tables (S04), cfg.dirs.preproc (signals for phase and
%         gamma validation)
% OUTPUT  cfg.dirs.analysis/SO_IIS_coupling/<origin>/results_<origin>.mat,
%         CSV tables and figures; cross-origin LME tables
%         cfg.dirs.analysis/Gamma_validation_and_SO_counts/
% REQUIRES  MATLAB R2021a or later, Signal Processing and Statistics and
%           Machine Learning Toolboxes
% =========================================================================

cfg = config_study();
set(groot, 'defaultTextFontName', cfg.fig.font, 'defaultAxesFontName', cfg.fig.font, 'defaultLegendFontName', cfg.fig.font);

origin_level_coupling(cfg);   % Part A
gamma_validation_counts(cfg); % Part B (uses the recording list of Part A)

%% =======================================================================
%% Analysis steps
%% =======================================================================

function origin_level_coupling(cfg)
    %% =========================================================================
    %% USER CONFIGURATION
    %% =========================================================================

    VERSION  = '1.0';

    MASTER_DIR  = cfg.dirs.tables;
    PREPROC_DIR = cfg.dirs.preproc;
    OUT_BASE    = fullfile(cfg.dirs.analysis, 'SO_IIS_coupling');

    ORIGINS = {'PFC', 'Thal', 'SOZ'};

    %% --- Stages ---
    STAGES_ALL = [0, 2, 3, 23];
    STAGES_RAW = [0, 2, 3];
    STAGE_LABELS = containers.Map('KeyType','double','ValueType','char');
    STAGE_LABELS(0)  = 'Wake';
    STAGE_LABELS(2)  = 'N2';
    STAGE_LABELS(3)  = 'N3';
    STAGE_LABELS(23) = 'NREM';

    %% --- Windows ---
    HIST_WINDOWS_SEC  = 1.0;   % ±W for histogram analysis
    PHASE_WINDOWS_SEC = 0.5;    % ±W for phase + SO-prop analysis

    BIN_SEC = 0.050;                  % 50 ms bins

    %% --- Event-free null control ---
    EF_EXCL_SEC        = 3.0;
    CTRL_OVERSAMPLE    = 8.0;
    CTRL_CAND_STEP_SEC = 0.25;
    CTRL_MAX_ITERS     = 6;

    %% --- Inclusion criteria per contact-unit ---
    MIN_SO_PER_UNIT   = 10;
    MIN_CTRL_PER_UNIT = 10;

    %% --- Normalisation ---
    MIN_BASELINE_RATE = 0.01;  % spk/s floor

    %% --- Group permutation test ---
    Nperm = 1000;
    ALPHA = 0.05;

    %% --- Phase analysis ---
    SO_BAND_HZ     = [0.5, 1.5];   % SO filter band for Hilbert phase
    SO_FILT_ORDER  = 2;
    N_PHASE_BINS   = 12;

    %% --- Gamma validation ---
    GAMMA_VALIDATE_PFC  = true;
    GAMMA_VALIDATE_Thal = true;
    GAMMA_VALIDATE_SOZ  = true;
    GAMMA_BAND_HZ       = [30, 80];
    GAMMA_FILT_ORDER    = 4;
    POST_IIS_EXCL_SEC   = 1.0;     % for GVfiltered (after IIS)

    %% --- GV levels ---
    % AllSO = all detected SOs; GVfiltered2 = gamma-validated SOs (main analysis)
    GV_LEVELS = {'AllSO', 'GVfiltered2'};
    %% --- Figures ---
    SAVE_FIGURES = true;
    EXPORT_DPI   = 300;

    %% --- SO quality exclusion ---
    MAX_SO_KURTOSIS        = 5;
    EXCLUDE_IF_KURTOSIS_NAN = true;

    %% --- Resumability ---
    FORCE_REBUILD = false;

    %% =========================================================================
    %% SETUP
    %% =========================================================================

    if ~exist(OUT_BASE, 'dir'), mkdir(OUT_BASE); end

    PARAMS = struct('VERSION',VERSION, 'BIN_SEC',BIN_SEC, ...
        'HIST_WINDOWS_SEC',HIST_WINDOWS_SEC, 'PHASE_WINDOWS_SEC',PHASE_WINDOWS_SEC, ...
        'EF_EXCL_SEC',EF_EXCL_SEC, 'MIN_SO_PER_UNIT',MIN_SO_PER_UNIT, ...
        'MIN_CTRL_PER_UNIT',MIN_CTRL_PER_UNIT, 'Nperm',Nperm, 'ALPHA',ALPHA, ...
        'SO_BAND_HZ',SO_BAND_HZ, 'N_PHASE_BINS',N_PHASE_BINS, ...
        'GV_LEVELS',{GV_LEVELS}, 'STAGES_ALL',STAGES_ALL, ...
        'GAMMA_BAND_HZ',GAMMA_BAND_HZ, 'POST_IIS_EXCL_SEC',POST_IIS_EXCL_SEC);

    masterFiles = dir(fullfile(MASTER_DIR, 'session_master_Sub*_*.mat'));
    assert(~isempty(masterFiles), 'No master files found in %s. Run S04 first.', MASTER_DIR);
    fprintf('Found %d master session file(s).\n\n', numel(masterFiles));

    REQUIRED_FIELDS = {'meta','stage_intervals','IIS_SOZ','SO_PFC','SO_Thal','SO_SOZ'};
    valid = true(numel(masterFiles),1);
    for iS = 1:numel(masterFiles)
        info = whos('-file', fullfile(masterFiles(iS).folder, masterFiles(iS).name));
        if ~all(ismember(REQUIRED_FIELDS, {info.name}))
            fprintf('  [WARN] Session %d missing fields — will skip.\n', iS);
            valid(iS) = false;
        end
    end
    masterFiles = masterFiles(valid);
    fprintf('  %d/%d sessions passed pre-flight.\n\n', sum(valid), numel(valid));
    assert(~isempty(masterFiles), 'No valid master files after pre-flight.');

    %% =========================================================================
    %% PRE-COMPUTE FILTER COEFFICIENTS (once, not per channel)
    %% =========================================================================
    [z_so, p_so, k_so]  = butter(SO_FILT_ORDER, SO_BAND_HZ/(256/2), 'bandpass');
    [SOS_SO, G_SO]      = zp2sos(z_so, p_so, k_so);
    [z_gm, p_gm, k_gm]  = butter(GAMMA_FILT_ORDER, GAMMA_BAND_HZ/(256/2), 'bandpass');
    [SOS_GM, G_GM]      = zp2sos(z_gm, p_gm, k_gm);

    %% =========================================================================
    %% MAIN LOOP OVER ORIGINS
    %% =========================================================================

    xo_hist_rows  = containers.Map(GV_LEVELS, repmat({{}}, 1, numel(GV_LEVELS)));
    xo_phase_rows = containers.Map(GV_LEVELS, repmat({{}}, 1, numel(GV_LEVELS)));
    xo_prop_rows  = containers.Map(GV_LEVELS, repmat({{}}, 1, numel(GV_LEVELS)));

    for oIdx = 1:numel(ORIGINS)

        origin  = ORIGINS{oIdx};
        outDir  = fullfile(OUT_BASE, origin);
        figDir  = fullfile(outDir, 'figures');
        ckptDir = fullfile(outDir, 'checkpoints');
        if ~exist(outDir,  'dir'), mkdir(outDir);  end
        if ~exist(figDir,  'dir'), mkdir(figDir);  end
        if ~exist(ckptDir, 'dir'), mkdir(ckptDir); end

        originMat = fullfile(outDir, sprintf('results_%s.mat', origin));

        fprintf('\n=============================================================\n');
        fprintf('ORIGIN: %s\n', origin);
        fprintf('=============================================================\n');

        if isfile(originMat) && ~FORCE_REBUILD
            fprintf('  Origin result found — loading for stats+figures.\n');
            R = load(originMat, 'hist_rows_all', 'phase_rows_all', 'prop_rows_all', ...
                'raw_prop_rows_all');
            hist_rows_all  = R.hist_rows_all;
            phase_rows_all = R.phase_rows_all;
            if isfield(R, 'prop_rows_all')
                prop_rows_all = R.prop_rows_all;
            else
                prop_rows_all = {};
            end
            if isfield(R, 'raw_prop_rows_all')
                raw_prop_rows_all = R.raw_prop_rows_all;
            else
                raw_prop_rows_all = {};
            end
        else
            hist_rows_all      = {};
            phase_rows_all     = {};
            prop_rows_all      = {};
            raw_prop_rows_all  = {};

            for iS = 1:numel(masterFiles)

                ckptFile = fullfile(ckptDir, sprintf('ckpt_sess_%02d.mat', iS));

                if isfile(ckptFile) && ~FORCE_REBUILD
                    fprintf('  [CKPT] Session %d — loading.\n', iS);
                    C = load(ckptFile, 'hist_rows_s', 'phase_rows_s', 'prop_rows_s', 'raw_prop_rows_s');
                    hist_rows_all  = [hist_rows_all,  C.hist_rows_s];  %#ok<AGROW>
                    phase_rows_all = [phase_rows_all, C.phase_rows_s]; %#ok<AGROW>
                    if isfield(C, 'prop_rows_s')
                        prop_rows_all = [prop_rows_all, C.prop_rows_s]; %#ok<AGROW>
                    end
                    if isfield(C, 'raw_prop_rows_s')
                        raw_prop_rows_all = [raw_prop_rows_all, C.raw_prop_rows_s]; %#ok<AGROW>
                    end
                    continue;
                end

                hist_rows_s      = {};
                phase_rows_s     = {};
                prop_rows_s      = {};
                raw_prop_rows_s  = {};

                Mpath = fullfile(masterFiles(iS).folder, masterFiles(iS).name);
                M     = load(Mpath, REQUIRED_FIELDS{:});
                subj    = char(M.meta.Subject(1));
                dateTag = char(M.meta.DateTag(1));
                Fs      = double(M.meta.Fs(1));
                fprintf('  Session %d/%d: Sub%s %s  Fs=%g\n', ...
                    iS, numel(masterFiles), subj, dateTag, Fs);

                SO        = pick_origin_SO_table(M, origin);
                IIS       = M.IIS_SOZ;
                stage_ivs = M.stage_intervals;

                if isempty(SO) || height(SO) == 0
                    fprintf('    [SKIP] No SO_%s.\n', origin);
                    save(ckptFile, 'hist_rows_s', 'phase_rows_s', '-v7.3');
                    continue;
                end
                if isempty(IIS) || height(IIS) == 0
                    fprintf('    [SKIP] No IIS.\n');
                    save(ckptFile, 'hist_rows_s', 'phase_rows_s', '-v7.3');
                    continue;
                end
                if ~ismember('ChannelName', SO.Properties.VariableNames)
                    error('SO table missing ChannelName for Sub%s %s.', subj, dateTag);
                end

                SO  = SO( ismember(double(SO.Stage),  STAGES_RAW), :);
                IIS = IIS(ismember(double(IIS.Stage), STAGES_RAW), :);
                if height(SO) == 0 || height(IIS) == 0
                    fprintf('    [SKIP] Empty after REM exclusion.\n');
                    save(ckptFile, 'hist_rows_s', 'phase_rows_s', '-v7.3');
                    continue;
                end

                if ismember('Waveform_Kurtosis', SO.Properties.VariableNames)
                    k_vals = double(SO.Waveform_Kurtosis);
                    if EXCLUDE_IF_KURTOSIS_NAN
                        badK = ~isfinite(k_vals) | (k_vals > MAX_SO_KURTOSIS);
                    else
                        badK = isfinite(k_vals) & (k_vals > MAX_SO_KURTOSIS);
                    end
                    if any(badK)
                        fprintf('    [QA] Excluding SOs: %d / %d (kurtosis > %g or NaN)\n', ...
                                sum(badK), numel(badK), MAX_SO_KURTOSIS);
                        SO(badK, :) = [];
                    end
                end
                if height(SO) == 0
                    fprintf('    [SKIP] Empty after kurtosis exclusion.\n');
                    save(ckptFile, 'hist_rows_s', 'phase_rows_s', '-v7.3');
                    continue;
                end

                iis_times_all = double(IIS.SpikeTimeSec);
                so_times_all  = double(SO.Trough_Time_sec);
                so_stage_all  = double(SO.Stage);
                all_so_sorted  = sort(so_times_all(:));
                all_iis_sorted = sort(iis_times_all(:));

                if ismember('GroupName', SO.Properties.VariableNames)
                    contact_key_all = strcat(string(SO.GroupName), "::", string(SO.ChannelName));
                else
                    contact_key_all = string(SO.ChannelName);
                end
                contacts = unique(contact_key_all);

                data_file = fullfile(PREPROC_DIR, sprintf( ...
                    'Data_Sub%s_%s%s', subj, dateTag, cfg.files.preproc_suffix));
                signal_available = isfile(data_file);
                if signal_available
                    D = load(data_file);
                    if abs(Fs - 256) > 1e-3
                        [z_so,p_so,k_so] = butter(SO_FILT_ORDER,SO_BAND_HZ/(Fs/2),'bandpass');
                        [SOS_SO,G_SO]    = zp2sos(z_so,p_so,k_so);
                        [z_gm,p_gm,k_gm] = butter(GAMMA_FILT_ORDER,GAMMA_BAND_HZ/(Fs/2),'bandpass');
                        [SOS_GM,G_GM]    = zp2sos(z_gm,p_gm,k_gm);
                    end
                else
                    fprintf('    [WARN] Signal file not found — phase + GV skipped.\n');
                    D = struct();
                end

                switch origin
                    case 'PFC',  apply_gv = GAMMA_VALIDATE_PFC;
                    case 'Thal', apply_gv = GAMMA_VALIDATE_Thal;
                    case 'SOZ',  apply_gv = GAMMA_VALIDATE_SOZ;
                    otherwise,   apply_gv = false;
                end

                [so_gv_mask_after, so_gv_mask_pm1] = gamma_validate_SOs_dual( ...
                    SO, iis_times_all, D, origin, Fs, SOS_GM, G_GM, ...
                    POST_IIS_EXCL_SEC, 1.0, apply_gv && signal_available);

                phase_cache = containers.Map('KeyType','char','ValueType','any');

                if signal_available
                    unique_contacts_SO = unique(contact_key_all);
                    for ci = 1:numel(unique_contacts_SO)
                        ck_tmp = unique_contacts_SO(ci);
                        idx1   = find(contact_key_all == ck_tmp, 1);
                        ch_name_tmp  = char(SO.ChannelName(idx1));
                        grp_name_tmp = char(SO.GroupName(idx1));
                        ckey = [grp_name_tmp '::' ch_name_tmp];
                        if isKey(phase_cache, ckey), continue; end
                        x = extract_channel_signal(D, origin, grp_name_tmp, ch_name_tmp);
                        if isempty(x)
                            phase_cache(ckey) = [];
                        else
                            x = double(x(:));
                            x(~isfinite(x)) = 0;
                            x_filt = filtfilt(SOS_SO, G_SO, x);
                            phase_cache(ckey) = angle(hilbert(x_filt));
                        end
                    end
                end

                stage_data = struct();
                for si = 1:numel(STAGES_ALL)
                    st = STAGES_ALL(si);
                    if st == 23
                        iis_smask = is_in_stage(iis_times_all, stage_ivs, [2 3]);
                        so_smask  = ismember(so_stage_all, [2 3]);
                        stg_rows  = stage_ivs(ismember(stage_ivs.Stage, [2 3]), :);
                    else
                        iis_smask = is_in_stage(iis_times_all, stage_ivs, st);
                        so_smask  = (so_stage_all == st);
                        stg_rows  = stage_ivs(stage_ivs.Stage == st, :);
                    end
                    stage_data(si).st        = st;
                    stage_data(si).iis_times = iis_times_all(iis_smask);
                    stage_data(si).so_smask  = so_smask;
                    stage_data(si).stg_rows  = stg_rows;
                end

                for gi = 1:numel(GV_LEVELS)
                    gv = GV_LEVELS{gi};

                    if strcmp(gv,'GVfiltered')
                        so_active = so_gv_mask_after;
                    elseif strcmp(gv,'GVfiltered2')
                        so_active = so_gv_mask_pm1;
                    else
                        so_active = true(height(SO),1);
                    end

                    for si = 1:numel(STAGES_ALL)
                        st       = stage_data(si).st;
                        iis_st   = stage_data(si).iis_times;
                        so_smask = stage_data(si).so_smask;
                        stg_rows = stage_data(si).stg_rows;

                        so_mask_sg = so_smask & so_active;
                        if sum(so_mask_sg) < MIN_SO_PER_UNIT, continue; end

                        for wi = 1:numel(HIST_WINDOWS_SEC)
                            W = HIST_WINDOWS_SEC(wi);
                            edges   = (-W : BIN_SEC : W);
                            centers = edges(1:end-1) + BIN_SEC/2;

                            N_pool    = max(1, round(sum(so_mask_sg) * CTRL_OVERSAMPLE));
                            ctrl_pool = sample_event_free_windows( ...
                                stg_rows, W, EF_EXCL_SEC, ...
                                all_so_sorted, all_iis_sorted, ...
                                N_pool, CTRL_CAND_STEP_SEC, CTRL_MAX_ITERS);

                            for ci = 1:numel(contacts)
                                ck        = contacts(ci);
                                unit_mask = so_mask_sg & (contact_key_all == ck);
                                so_times_u = so_times_all(unit_mask);
                                if numel(so_times_u) < MIN_SO_PER_UNIT, continue; end
                                N_so_u = numel(so_times_u);

                                obs_counts = peri_event_counts_fast(so_times_u, iis_st, edges);
                                obs_prob   = 100 * obs_counts / N_so_u;
                                obs_rate   = obs_counts / (N_so_u * BIN_SEC);
                                [obs_norm, ~] = normalise_rate_floored(obs_rate, centers, W, MIN_BASELINE_RATE);

                                ctrl_times_u = subsample_ctrl_pool(ctrl_pool, N_so_u);
                                if numel(ctrl_times_u) >= MIN_CTRL_PER_UNIT
                                    ctrl_counts = peri_event_counts_fast(ctrl_times_u, iis_st, edges);
                                    ctrl_prob   = 100 * ctrl_counts / numel(ctrl_times_u);
                                    ctrl_rate   = ctrl_counts / (numel(ctrl_times_u) * BIN_SEC);
                                    [ctrl_norm, ~] = normalise_rate_floored(ctrl_rate, centers, W, MIN_BASELINE_RATE);
                                else
                                    ctrl_prob = nan(size(obs_prob));
                                    ctrl_norm = nan(size(obs_norm));
                                    fprintf('    [WARN] Short ctrl: %s %s %s W=%.2g s contact=%s N=%d\n', ...
                                        gv, origin, STAGE_LABELS(st), W, char(ck), numel(ctrl_times_u));
                                end

                                hr = struct('Subject',subj,'DateTag',dateTag,'Origin',origin, ...
                                    'Stage',st,'StageLbl',STAGE_LABELS(st),'Window_sec',W, ...
                                    'GV_Filter',gv,'ContactKey',char(ck),'N_SO',N_so_u, ...
                                    'N_CtrlWin',numel(ctrl_times_u), ...
                                    'BinCenters',centers(:)', ...
                                    'OccProb_obs',obs_prob(:)', 'OccProb_ctrl',ctrl_prob(:)', ...
                                    'NormRate_obs',obs_norm(:)', 'NormRate_ctrl',ctrl_norm(:)', ...
                                    'PeakRate', max(obs_prob,[],'omitnan'));
                                hist_rows_s{end+1} = hr; %#ok<AGROW>
                            end
                        end

                        if signal_available
                            for wi = 1:numel(PHASE_WINDOWS_SEC)
                                W_ph = PHASE_WINDOWS_SEC(wi);

                                for ci = 1:numel(contacts)
                                    ck        = contacts(ci);
                                    unit_mask = so_mask_sg & (contact_key_all == ck);
                                    so_times_u = so_times_all(unit_mask);
                                    if numel(so_times_u) < MIN_SO_PER_UNIT, continue; end
                                    N_so_u = numel(so_times_u);

                                    idx1 = find(unit_mask, 1);
                                    ch_name_u  = char(SO.ChannelName(idx1));
                                    grp_name_u = char(SO.GroupName(idx1));
                                    ckey = [grp_name_u '::' ch_name_u];
                                    if ~isKey(phase_cache, ckey), continue; end
                                    ph_signal = phase_cache(ckey);
                                    if isempty(ph_signal), continue; end

                                    if isempty(iis_st), continue; end
                                    dt_mat  = abs(bsxfun(@minus, iis_st(:), so_times_u(:)'));
                                    linked  = any(dt_mat <= W_ph, 2);
                                    iis_linked = iis_st(linked);

                                    if numel(iis_linked) < 3, continue; end

                                    samps = max(1, min(numel(ph_signal), ...
                                        round(iis_linked * Fs) + 1));
                                    phases_unit = ph_signal(samps);
                                    phases_unit = phases_unit(isfinite(phases_unit));

                                    if numel(phases_unit) < 3, continue; end

                                    [mvl, pref_rad, rayleigh_p, rayleigh_z] = rayleigh_test(phases_unit);

                                    ph_edges   = linspace(-pi, pi, N_PHASE_BINS+1);
                                    ph_centers = ph_edges(1:end-1) + diff(ph_edges(1:2))/2;
                                    ph_counts  = histcounts(phases_unit, ph_edges)';
                                    ph_rate    = ph_counts / (N_so_u * diff(ph_edges(1:2)));

                                    pr = struct('Subject',subj,'DateTag',dateTag,'Origin',origin, ...
                                        'Stage',st,'StageLbl',STAGE_LABELS(st), ...
                                        'Window_sec',W_ph,'GV_Filter',gv,'ContactKey',char(ck), ...
                                        'N_SO',N_so_u,'N_Phases',numel(phases_unit), ...
                                        'MVL',mvl,'PreferredPhase_rad',pref_rad, ...
                                        'PreferredPhase_deg',rad2deg(pref_rad), ...
                                        'Rayleigh_Z',rayleigh_z,'Rayleigh_P',rayleigh_p, ...
                                        'PhaseBinCenters',ph_centers(:)', ...
                                        'PhaseRate',ph_rate(:)');
                                    phase_rows_s{end+1} = pr; %#ok<AGROW>
                                end
                            end
                        end

                        for wi = 1:numel(PHASE_WINDOWS_SEC)
                            W_pr = PHASE_WINDOWS_SEC(wi);

                            for ci = 1:numel(contacts)
                                ck        = contacts(ci);
                                unit_mask = so_mask_sg & (contact_key_all == ck);
                                so_times_u = so_times_all(unit_mask);
                                if numel(so_times_u) < MIN_SO_PER_UNIT, continue; end

                                so_idx_u = find(unit_mask);

                                % trough amplitude and down-slope are negative-valued: negative rho = larger/steeper SOs with more IIS
                                trough_amp = double(SO.Trough_Amplitude_uV(so_idx_u));
                                p2p        = double(SO.Peak_to_Peak_uV(so_idx_u));
                                dur        = double(SO.Duration_sec(so_idx_u));
                                t_start    = double(SO.Start_Time_sec(so_idx_u));
                                t_trough   = double(SO.Trough_Time_sec(so_idx_u));
                                t_peak     = double(SO.Peak_Time_sec(so_idx_u));

                                down_dt    = t_trough - t_start;
                                down_slope = trough_amp ./ down_dt;   % trough / (trough - onset), negative

                                up_dt      = t_peak - t_trough;
                                up_slope   = p2p ./ up_dt;

                                if isempty(iis_st)
                                    iis_rate_per_so = zeros(numel(so_times_u), 1);
                                else
                                    dt_pr = abs(bsxfun(@minus, so_times_u(:), iis_st(:)'));
                                    iis_count_per_so = sum(dt_pr <= W_pr, 2);
                                    iis_rate_per_so  = iis_count_per_so / (2 * W_pr);
                                end

                                features = [trough_amp, p2p, dur, down_slope, up_slope];
                                valid_rows = all(isfinite(features), 2) & isfinite(iis_rate_per_so);
                                if sum(valid_rows) < MIN_SO_PER_UNIT, continue; end

                                feat_v = features(valid_rows, :);
                                rate_v = iis_rate_per_so(valid_rows);

                                rho_vals = nan(1, 5);
                                p_vals   = nan(1, 5);
                                for fi = 1:5
                                    [rho_vals(fi), p_vals(fi)] = corr( ...
                                        feat_v(:,fi), rate_v, ...
                                        'Type','Spearman','Rows','complete');
                                end

                                p_fdr = mafdr_bh(p_vals(:))';

                                pr2 = struct( ...
                                    'Subject',   subj, ...
                                    'DateTag',   dateTag, ...
                                    'Origin',    origin, ...
                                    'GV_Filter', gv, ...
                                    'Stage',     st, ...
                                    'StageLbl',  STAGE_LABELS(st), ...
                                    'Window_sec',W_pr, ...
                                    'ContactKey',char(ck), ...
                                    'N_SO',      sum(valid_rows), ...
                                    'Rho_TroughAmp',   rho_vals(1), ...
                                    'P_TroughAmp',     p_vals(1), ...
                                    'P_TroughAmp_FDR', p_fdr(1), ...
                                    'Rho_PeakToPeak',  rho_vals(2), ...
                                    'P_PeakToPeak',    p_vals(2), ...
                                    'P_PeakToPeak_FDR', p_fdr(2), ...
                                    'Rho_Duration',    rho_vals(3), ...
                                    'P_Duration',      p_vals(3), ...
                                    'P_Duration_FDR',  p_fdr(3), ...
                                    'Rho_DownSlope',   rho_vals(4), ...
                                    'P_DownSlope',     p_vals(4), ...
                                    'P_DownSlope_FDR', p_fdr(4), ...
                                    'Rho_UpSlope',     rho_vals(5), ...
                                    'P_UpSlope',       p_vals(5), ...
                                    'P_UpSlope_FDR',   p_fdr(5));
                                prop_rows_s{end+1} = pr2; %#ok<AGROW>

                                raw_r = struct( ...
                                    'Subject',    subj, ...
                                    'Origin',     origin, ...
                                    'GV_Filter',  gv, ...
                                    'Stage',      st, ...
                                    'Window_sec', W_pr, ...
                                    'ContactKey', char(ck), ...
                                    'Mean_TroughAmp',  mean(feat_v(:,1),'omitnan'), ...
                                    'Mean_PeakToPeak', mean(feat_v(:,2),'omitnan'), ...
                                    'Mean_Duration',   mean(feat_v(:,3),'omitnan'), ...
                                    'Mean_DownSlope',  mean(feat_v(:,4),'omitnan'), ...
                                    'Mean_UpSlope',    mean(feat_v(:,5),'omitnan'), ...
                                    'Mean_IIS_Rate',   mean(rate_v,     'omitnan'), ...
                                    'N_SO',            sum(valid_rows));
                                raw_prop_rows_s{end+1} = raw_r; %#ok<AGROW>
                            end
                        end
                    end
                end

                save(ckptFile, 'hist_rows_s', 'phase_rows_s', 'prop_rows_s', ...
                    'raw_prop_rows_s', '-v7.3');
                fprintf('    Checkpoint saved (hist=%d  phase=%d  prop=%d  raw=%d rows).\n', ...
                    numel(hist_rows_s), numel(phase_rows_s), numel(prop_rows_s), ...
                    numel(raw_prop_rows_s));

                hist_rows_all      = [hist_rows_all,      hist_rows_s];      %#ok<AGROW>
                phase_rows_all     = [phase_rows_all,     phase_rows_s];     %#ok<AGROW>
                prop_rows_all      = [prop_rows_all,      prop_rows_s];      %#ok<AGROW>
                raw_prop_rows_all  = [raw_prop_rows_all,  raw_prop_rows_s];  %#ok<AGROW>

            end

            save(originMat, 'hist_rows_all', 'phase_rows_all', 'prop_rows_all', ...
                'raw_prop_rows_all', 'PARAMS', '-v7.3');
            fprintf('  Origin MAT saved: %s\n', originMat);

            ck_list = dir(fullfile(ckptDir, 'ckpt_sess_*.mat'));
            for kk = 1:numel(ck_list)
                delete(fullfile(ckptDir, ck_list(kk).name));
            end
            fprintf('  Per-session checkpoints deleted.\n');
        end

        fprintf('  Computing group statistics for %s...\n', origin);

        for gi = 1:numel(GV_LEVELS)
            gv = GV_LEVELS{gi};
            fprintf('    GV = %s\n', gv);

            hist_unit_tbl  = hist_rows_to_table(hist_rows_all, origin, gv);
            write_csv_safe(hist_unit_tbl, outDir, sprintf('ef_hist_rows_%s_%s.csv', origin, gv));

            hist_group_rows = compute_hist_group_stats( ...
                hist_rows_all, origin, gv, STAGES_ALL, HIST_WINDOWS_SEC, ...
                ALPHA, Nperm, MIN_CTRL_PER_UNIT, STAGE_LABELS);
            write_csv_safe(rows_to_table(hist_group_rows), outDir, ...
                sprintf('ef_hist_group_%s_%s.csv', origin, gv));

            phase_unit_tbl = phase_rows_to_table(phase_rows_all, origin, gv);
            write_csv_safe(phase_unit_tbl, outDir, sprintf('ef_phase_rows_%s_%s.csv', origin, gv));

            phase_group_rows = compute_phase_group_stats( ...
                phase_rows_all, origin, gv, STAGES_ALL, PHASE_WINDOWS_SEC, STAGE_LABELS);
            write_csv_safe(rows_to_table(phase_group_rows), outDir, ...
                sprintf('ef_phase_group_%s_%s.csv', origin, gv));

            lme_rows = run_lme_analysis( ...
                phase_rows_all, hist_rows_all, origin, gv, STAGES_ALL, ...
                HIST_WINDOWS_SEC, STAGE_LABELS);
            write_csv_safe(rows_to_table(lme_rows), outDir, ...
                sprintf('ef_lme_%s_%s.csv', origin, gv));

            prop_unit_tbl = prop_rows_to_table(prop_rows_all, origin, gv);
            write_csv_safe(prop_unit_tbl, outDir, ...
                sprintf('so_prop_vs_iis_rate_%s_%s.csv', origin, gv));

            xo_hist_rows(gv)  = [xo_hist_rows(gv),  hist_rows_all];
            xo_phase_rows(gv) = [xo_phase_rows(gv), phase_rows_all];
            xo_prop_rows(gv)  = [xo_prop_rows(gv),  prop_rows_all];

            if SAVE_FIGURES
                plot_hist_schreiner(hist_group_rows, origin, gv, ...
                    STAGES_ALL, HIST_WINDOWS_SEC, STAGE_LABELS, figDir, EXPORT_DPI, BIN_SEC);

                plot_phase_schreiner(phase_rows_all, phase_group_rows, origin, gv, ...
                    STAGES_ALL, PHASE_WINDOWS_SEC, N_PHASE_BINS, STAGE_LABELS, figDir, EXPORT_DPI);

                plot_so_prop_manuscript_panels_AB(prop_rows_all, origin, gv, ...
                    STAGES_ALL, PHASE_WINDOWS_SEC, STAGE_LABELS, figDir, EXPORT_DPI, ALPHA);
            end
        end

        fprintf('  Origin %s complete.\n', origin);
    end

    fprintf('\n=============================================================\n');
    fprintf('CROSS-ORIGIN LMEs\n');
    fprintf('=============================================================\n');

    for gi = 1:numel(GV_LEVELS)
        gv = GV_LEVELS{gi};
        fprintf('  GV = %s\n', gv);
        xo_lme_rows = run_cross_origin_lme( ...
            xo_phase_rows(gv), xo_hist_rows(gv), gv, HIST_WINDOWS_SEC);
        write_csv_safe(rows_to_table(xo_lme_rows), OUT_BASE, ...
            sprintf('ef_lme_CrossOrigin_%s.csv', gv));
        fprintf('    Saved: ef_lme_CrossOrigin_%s.csv (%d rows)\n', gv, numel(xo_lme_rows));
    end

    fprintf('\n=============================================================\n');
    fprintf('All origins complete. Results in:\n  %s\n', OUT_BASE);
    fprintf('=============================================================\n');

    %% =========================================================================
    %% LOCAL FUNCTIONS
    %% =========================================================================
end

function gamma_validation_counts(cfg)
    %% ============================ CONFIGURATION ============================
    MASTER_DIR  = cfg.dirs.tables;
    PREPROC_DIR = cfg.dirs.preproc;
    RES_SOZ     = fullfile(cfg.dirs.analysis, 'SO_IIS_coupling', 'SOZ', 'results_SOZ.mat');
    OUT_DIR     = fullfile(cfg.dirs.analysis, 'Gamma_validation_and_SO_counts');
    ORIGINS     = {'PFC','Thal','SOZ'};
    STAGES_RAW  = [0 2 3];
    MAX_SO_KURTOSIS = 5; KURT_TEST = [4 5 6];
    NEAR_SEC = 1.0;           % SOs with an IIS within +/-1 s of the trough are checked
    CLEAN_SEC = 3.0;          % "clean" SO: no IIS within +/-3 s
    GAMMA_BAND = [30 80]; GAMMA_ORDER = 4;
    PROF_WIN = 1.0;           % profile +/-1 s around trough
    PROF_MAX_PER_CAT = 150;   % max SOs per contact-day and category for profiles
    Fs_expected = 256;
    if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end
    rng(1);

    %% ============================== DAYS ===================================
    mfiles = dir(fullfile(MASTER_DIR, 'session_master_Sub*_*.mat'));
    dayKeys = manuscript_days(RES_SOZ, mfiles);
    [z, p, k] = butter(GAMMA_ORDER, GAMMA_BAND / (Fs_expected/2), 'bandpass'); [SOS_GM, G_GM] = zp2sos(z, p, k);
    nP = round(PROF_WIN * Fs_expected); tProf = (-nP:nP) / Fs_expected;
    CATS = {'Clean (no IIS within 3 s)','Near IIS - passed','Near IIS - failed'};
    PROF = struct();  % PROF.(origin).(state).sum(cat,:), .n(cat)
    for o = ORIGINS, for s = {'Wake','NREM'}, PROF.(o{1}).(s{1}).sum = zeros(3, numel(tProf)); PROF.(o{1}).(s{1}).n = zeros(3,1); end, end

    ROWS = {}; DENS = {}; KUR = {};
    for kf = 1:numel(mfiles)
        M = load(fullfile(mfiles(kf).folder, mfiles(kf).name));
        subj = char(string(M.meta.Subject(1))); dateTag = char(string(M.meta.DateTag(1)));
        if ~ismember(sprintf('%s|%s', subj, dateTag), dayKeys), continue; end
        pid = regexp(subj, '^[^_]+', 'match', 'once');
        tDay = tic;
        si = M.stage_intervals; dur = double(si.SegEndSec) - double(si.SegStartSec); stc = double(si.Stage);
        stMin = containers.Map({0,2,3,23}, {sum(dur(stc==0))/60, sum(dur(stc==2))/60, sum(dur(stc==3))/60, sum(dur(ismember(stc,[2 3])))/60});
        I = M.IIS_SOZ;
        if istable(I) && height(I) > 0
            I = I(ismember(double(I.Stage), STAGES_RAW), :);
            iisT = sort(double(I.SpikeTimeSec(:))); iisCh = string(I.ChannelName); iisTall = double(I.SpikeTimeSec);
        else
            iisT = zeros(0,1); iisCh = strings(0,1); iisTall = zeros(0,1);
        end
        f = fullfile(PREPROC_DIR, sprintf('Data_Sub%s_%s%s', subj, dateTag, cfg.files.preproc_suffix));
        if ~isfile(f), fprintf('[%s %s] 256 Hz file missing -> skipped\n', subj, dateTag); continue; end
        D = load(f);
        Fs = double(M.meta.Fs(1)); assert(abs(Fs - Fs_expected) < 1e-6, 'Unexpected Fs %g', Fs);

        for o = 1:numel(ORIGINS)
            origin = ORIGINS{o};
            SO = pick(M, origin);
            if ~istable(SO) || height(SO) == 0, continue; end
            SO = SO(ismember(double(SO.Stage), STAGES_RAW), :);
            if height(SO) == 0, continue; end
            kur = double(SO.Waveform_Kurtosis);
            for kt = KURT_TEST
                KUR(end+1, :) = {pid, dateTag, origin, kt, height(SO), sum(~isfinite(kur) | kur > kt)}; %#ok<SAGROW>
            end
            SO = SO(isfinite(kur) & kur <= MAX_SO_KURTOSIS, :);
            if height(SO) == 0, continue; end
            tT = double(SO.Trough_Time_sec); tPk = double(SO.Peak_Time_sec); st = double(SO.Stage);
            tOn = double(SO.Start_Time_sec); tZc = double(SO.ZeroCross_Time_sec); tEnd = double(SO.End_Time_sec);
            dmin = min_dist(tT, iisT);
            near = dmin <= NEAR_SEC; clean = dmin > CLEAN_SEC;
            same = false(size(tT));
            if strcmp(origin, 'SOZ') && ~isempty(iisTall)
                ch = string(SO.ChannelName);
                for c = unique(ch)'
                    m = ch == c; tc = sort(iisTall(iisCh == c));
                    if ~isempty(tc), same(m) = min_dist(tT(m), tc) <= NEAR_SEC; end
                end
            end
            valid = nan(size(tT));
            key = string(SO.GroupName) + "::" + string(SO.ChannelName);
            for c = unique(key)'
                m = find(key == c);
                parts = split(c, "::");
                x = extract_channel_signal(D, origin, char(parts(1)), char(parts(2)));
                if isempty(x), continue; end
                x = double(x(:)); x(~isfinite(x)) = 0;
                gp = filtfilt(SOS_GM, G_GM, x).^2; n = numel(gp);
                lg = log10(gp + eps); mu = mean(lg); sd = std(lg);
                ti = max(1, min(n, round(tT(m) * Fs) + 1));
                % same criterion as the analyses: up-state vs down-state half-wave
                valid(m) = so_gamma_valid([0; cumsum(gp)], tOn(m), tZc(m), tEnd(m), Fs);
                % profiles
                for sg = {'Wake','NREM'}
                    if strcmp(sg{1}, 'Wake'), ms = st(m) == 0; else, ms = ismember(st(m), [2 3]); end
                    catIdx = {find(ms & clean(m)), find(ms & near(m) & valid(m) == 1), find(ms & near(m) & valid(m) == 0)};
                    for cc = 1:3
                        ii = catIdx{cc};
                        if numel(ii) > PROF_MAX_PER_CAT, ii = ii(randperm(numel(ii), PROF_MAX_PER_CAT)); end
                        for j = ii(:)'
                            a = ti(j) - nP; b = ti(j) + nP;
                            if a < 1 || b > n, continue; end
                            PROF.(origin).(sg{1}).sum(cc, :) = PROF.(origin).(sg{1}).sum(cc, :) + ((lg(a:b) - mu) / sd)';
                            PROF.(origin).(sg{1}).n(cc) = PROF.(origin).(sg{1}).n(cc) + 1;
                        end
                    end
                end
            end
            peakFirst = tPk < tT;
            for sc = [0 2 3 23]
                if sc == 23, ms = ismember(st, [2 3]); else, ms = st == sc; end
                if ~any(ms), continue; end
                ROWS(end+1, :) = {pid, dateTag, origin, sc, sum(ms), sum(ms & near), sum(ms & near & valid == 0), ...
                    sum(ms & clean), sum(ms & clean & valid == 1), sum(ms & clean & isfinite(valid)), ...
                    sum(ms & near & valid == 1), sum(ms & near & isfinite(valid)), sum(ms & peakFirst), sum(ms & same), ...
                    sum(ms & same & valid == 0)}; %#ok<SAGROW>
                % density per contact-day
                ch = key(ms); uc = unique(ch);
                for c = uc'
                    DENS(end+1, :) = {pid, dateTag, origin, sc, char(c), sum(ch == c), stMin(sc)}; %#ok<SAGROW>
                end
            end
        end
        clear D
        fprintf('[%s %s] done in %.1f min\n', subj, dateTag, toc(tDay)/60);
    end
    assert(~isempty(ROWS), 'No days processed.');

    %% ============================== TABLES =================================
    T = cell2table(ROWS, 'VariableNames', {'Patient','Day','Origin','StageCode','N_SO','N_NearIIS','N_GammaRejected', ...
        'N_Clean','N_Clean_Pass','N_Clean_Eval','N_Near_Pass','N_Near_Eval','N_PeakBeforeTrough','N_SameContactIIS','N_SameContact_Rejected'});
    lbl = containers.Map({0,2,3,23}, {'Wake','N2','N3','NREM'});
    G = {};
    for o = ORIGINS
        for sc = [0 2 3 23]
            q = strcmp(T.Origin, o{1}) & T.StageCode == sc;
            if ~any(q), continue; end
            s = varfun(@sum, T(q, 5:end));
            a = s{1,:};
            G(end+1, :) = {o{1}, lbl(sc), a(1), a(2), 100*a(2)/a(1), a(3), 100*a(3)/max(a(2),1), 100*a(3)/a(1), ...
                100*a(5)/max(a(6),1), 100*a(7)/max(a(8),1), 100*a(9)/a(1), a(10), a(11)}; %#ok<SAGROW>
        end
    end
    TG = cell2table(G, 'VariableNames', {'Origin','Stage','N_SO','N_NearIIS','Pct_NearIIS','N_Excluded_GammaValidation', ...
        'Pct_Excluded_of_Near','Pct_Excluded_of_All','Pct_CleanSOs_Passing','Pct_NearSOs_Passing','Pct_PeakBeforeTrough', ...
        'N_SameContactIIS','N_SameContact_Excluded'});
    writetable(TG, fullfile(OUT_DIR, 'GammaValidation_Counts.csv'));

    TD = cell2table(DENS, 'VariableNames', {'Patient','Day','Origin','StageCode','Contact','N_SO','StageMinutes'});
    TD.SO_per_min = TD.N_SO ./ TD.StageMinutes;
    DS = {};
    for o = ORIGINS
        for sc = [0 2 3 23]
            q = strcmp(TD.Origin, o{1}) & TD.StageCode == sc & TD.StageMinutes > 0;
            if ~any(q), continue; end
            DS(end+1, :) = {o{1}, lbl(sc), sum(q), sum(TD.N_SO(q)), mean(TD.SO_per_min(q)), std(TD.SO_per_min(q)), ...
                median(TD.SO_per_min(q))}; %#ok<SAGROW>
        end
    end
    TDS = cell2table(DS, 'VariableNames', {'Origin','Stage','N_ContactDays','N_SO_Total','Mean_SO_per_min','SD_SO_per_min','Median_SO_per_min'});
    writetable(TDS, fullfile(OUT_DIR, 'SO_Density_byState.csv'));

    TK = cell2table(KUR, 'VariableNames', {'Patient','Day','Origin','KurtosisThreshold','N_SO_Candidates','N_Excluded'});
    KS = {};
    for o = ORIGINS
        for kt = KURT_TEST
            q = strcmp(TK.Origin, o{1}) & TK.KurtosisThreshold == kt;
            if any(q), KS(end+1, :) = {o{1}, kt, sum(TK.N_SO_Candidates(q)), sum(TK.N_Excluded(q)), 100*sum(TK.N_Excluded(q))/sum(TK.N_SO_Candidates(q))}; end %#ok<SAGROW>
        end
    end
    TKS = cell2table(KS, 'VariableNames', {'Origin','KurtosisThreshold','N_Candidates','N_Excluded','Pct_Excluded'});
    writetable(TKS, fullfile(OUT_DIR, 'Kurtosis_Sensitivity.csv'));

    %% ============================== PROFILES ===============================
    PR = {};
    fig = figure('Color','w','Visible','off','Position',[50 50 1100 600]);
    tl = tiledlayout(fig, 2, 3, 'TileSpacing','compact','Padding','compact');
    cols = [0.2 0.2 0.2; 0.1 0.45 0.8; 0.85 0.3 0.1];
    for sgi = 1:2
        sg = {'Wake','NREM'}; sg = sg{sgi};
        for o = 1:3
            ax = nexttile(tl, (sgi-1)*3 + o); hold(ax, 'on');
            if strcmp(ORIGINS{o}, 'PFC') && strcmp(sg, 'Wake'), title(ax, 'PFC | Wake (not analysed)'); axis(ax,'off'); continue; end
            P = PROF.(ORIGINS{o}).(sg); h = gobjects(0); lab = {};
            for cc = 1:3
                if P.n(cc) == 0, continue; end
                y = P.sum(cc,:) / P.n(cc);
                h(end+1) = plot(ax, tProf, y, 'Color', cols(cc,:), 'LineWidth', 1.6); %#ok<SAGROW>
                lab{end+1} = sprintf('%s (n=%d)', CATS{cc}, P.n(cc)); %#ok<SAGROW>
                for t = 1:numel(tProf), PR(end+1, :) = {ORIGINS{o}, sg, CATS{cc}, tProf(t), y(t), P.n(cc)}; end %#ok<SAGROW>
            end
            xline(ax, 0, ':'); grid(ax, 'on'); box(ax, 'on');
            xlabel(ax, 'Time from SO trough (s)'); ylabel(ax, 'gamma power (z, log)');
            title(ax, sprintf('%s | %s', ORIGINS{o}, sg));
            if ~isempty(h), legend(ax, h, lab, 'Location', 'southoutside', 'Box', 'off', 'FontSize', 8); end
        end
    end
    title(tl, 'Trough-locked 30-80 Hz power: gamma minimum at the down-state and recovery in the up-state in IIS-free SOs');
    exportgraphics(fig, fullfile(OUT_DIR, 'GammaProfiles.png'), 'Resolution', 300); close(fig);
    if ~isempty(PR)
        writetable(cell2table(PR, 'VariableNames', {'Origin','State','Category','Time_s','MeanZ','N_SO'}), fullfile(OUT_DIR, 'GammaProfiles.csv'));
    end

    %% ============================== REPORT =================================
    L = {sprintf('Gamma validation and SO counts  (%s)', char(datetime('now'))), repmat('=',1,70)};
    for i = 1:height(TG)
        L{end+1} = sprintf(['%-4s %-4s SOs %7d | near IIS %6d (%4.1f%%) | gamma-excluded %5d (%4.1f%% of near, %4.1f%% of all) | ' ...
            'clean SOs passing %4.1f%% vs near SOs %4.1f%% | up-state before trough %4.1f%%'], TG.Origin{i}, TG.Stage{i}, TG.N_SO(i), ...
            TG.N_NearIIS(i), TG.Pct_NearIIS(i), TG.N_Excluded_GammaValidation(i), TG.Pct_Excluded_of_Near(i), ...
            TG.Pct_Excluded_of_All(i), TG.Pct_CleanSOs_Passing(i), TG.Pct_NearSOs_Passing(i), TG.Pct_PeakBeforeTrough(i)); %#ok<SAGROW>
    end
    L{end+1} = '';
    for i = 1:height(TDS)
        L{end+1} = sprintf('Density %-4s %-4s: %.2f +/- %.2f SOs/min per contact-day (n=%d contact-days, %d SOs)', TDS.Origin{i}, ...
            TDS.Stage{i}, TDS.Mean_SO_per_min(i), TDS.SD_SO_per_min(i), TDS.N_ContactDays(i), TDS.N_SO_Total(i)); %#ok<SAGROW>
    end
    L{end+1} = '';
    for i = 1:height(TKS)
        L{end+1} = sprintf('Kurtosis > %d excludes %.1f%% of %s SO candidates', TKS.KurtosisThreshold(i), TKS.Pct_Excluded(i), TKS.Origin{i}); %#ok<SAGROW>
    end
    q = strcmp(TG.Origin, 'SOZ');
    L{end+1} = sprintf('SOZ SOs with an IIS on the SAME contact within +/-1 s: %d, of which gamma-excluded %d', ...
        sum(TG.N_SameContactIIS(q & ismember(TG.Stage, {'Wake','NREM'}))), sum(TG.N_SameContact_Excluded(q & ismember(TG.Stage, {'Wake','NREM'}))));
    fid = fopen(fullfile(OUT_DIR, 'Gamma_validation_report.txt'), 'w'); fprintf(fid, '%s\n', L{:}); fclose(fid);
    fprintf('%s\n', L{:});

    %% ========================================================================
end

%% =======================================================================
%% Local functions
%% =======================================================================

function SO = pick_origin_SO_table(M, origin)
    switch origin
        case 'PFC',  SO = M.SO_PFC;
        case 'Thal', SO = M.SO_Thal;
        case 'SOZ',  SO = M.SO_SOZ;
        otherwise,   error('Unknown origin: %s', origin);
    end
    if ~istable(SO), SO = table(); end
end

function mask = is_in_stage(times, stage_ivs, stage_codes)
    times = double(times(:));
    rows  = stage_ivs(ismember(stage_ivs.Stage, stage_codes), :);
    if isempty(rows) || height(rows) == 0
        mask = false(numel(times),1); return;
    end
    starts = double(rows.SegStartSec(:))';
    ends   = double(rows.SegEndSec(:))';
    mask = any(bsxfun(@ge, times, starts) & bsxfun(@le, times, ends), 2);
end

function counts = peri_event_counts_fast(event_times, spike_times, edges)
    nB     = numel(edges) - 1;
    counts = zeros(nB, 1);
    if isempty(event_times) || isempty(spike_times), return; end
    event_times = double(event_times(:))';
    spike_times = double(spike_times(:));
    dt = bsxfun(@minus, spike_times, event_times);
    counts = histcounts(dt(:), edges)';
end

function [norm_rate, baseline] = normalise_rate_floored(rate, centers, W, min_bl)
    outer = abs(centers) > 0.75 * W;
    if any(outer)
        baseline = mean(rate(outer), 'omitnan');
    else
        baseline = mean(rate, 'omitnan');
    end
    if ~isfinite(baseline) || baseline < min_bl
        norm_rate = nan(size(rate));
    else
        norm_rate = (rate - baseline) ./ baseline;
    end
end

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
        keep = ~any_in_range_vec(candidates, all_so_sorted, excl_sec) & ...
               ~any_in_range_vec(candidates, all_iis_sorted, excl_sec);
        candidates = candidates(keep);
        if isempty(candidates), step = step/2; continue; end
        ctrl_times = candidates(:);
        return;
    end
end

function flag = any_in_range_vec(query_pts, sorted_ref, radius)
    flag = false(numel(query_pts), 1);
    if isempty(sorted_ref), return; end
    for i = 1:numel(query_pts)
        lo = query_pts(i) - radius;
        hi = query_pts(i) + radius;
        i1 = lower_bound(sorted_ref, lo);
        flag(i) = (i1 <= numel(sorted_ref)) && (sorted_ref(i1) <= hi);
    end
end

function idx = lower_bound(x_sorted, v)
    lo = 1; hi = numel(x_sorted)+1;
    while lo < hi
        mid = floor((lo+hi)/2);
        if mid > numel(x_sorted), hi = mid;
        elseif x_sorted(mid) < v, lo = mid+1;
        else, hi = mid;
        end
    end
    idx = lo;
end

function ctrl_times = subsample_ctrl_pool(ctrl_pool, N_target)
    if isempty(ctrl_pool), ctrl_times = []; return; end
    if numel(ctrl_pool) <= N_target
        ctrl_times = ctrl_pool(:);
    else
        ctrl_times = ctrl_pool(randperm(numel(ctrl_pool), N_target));
    end
end

function x = extract_channel_signal(D, origin, grpName, chName)
    x = [];
    if strcmp(origin, 'PFC')
        if ~isfield(D,'EEGChannelsData') || ~isfield(D,'EEGChannelsName'), return; end
        idx = find(strcmpi(string(D.EEGChannelsName), chName), 1);
        if isempty(idx), return; end
        x = D.EEGChannelsData(:, idx);
        return;
    end
    fns = fieldnames(D);
    dfs = fns(endsWith(fns,'ChannelsData'));
    dfs = setdiff(dfs, {'EEGChannelsData'}, 'stable');
    for i = 1:numel(dfs)
        if strcmpi(erase(string(dfs{i}),"ChannelsData"), string(grpName))
            nf  = strrep(dfs{i},'Data','Name');
            if ~isfield(D, nf), continue; end
            idx = find(strcmpi(string(D.(nf)), chName), 1);
            if isempty(idx), continue; end
            x = D.(dfs{i})(:, idx);
            return;
        end
    end
end

function [so_valid_mask_after, so_valid_mask_pm1] = gamma_validate_SOs_dual( ...
    SO, iis_times, D, origin, Fs, SOS_GM, G_GM, ...
    post_win_sec, pm1_win_sec, apply_flag)
% Gamma validation (Methods 2.3). SOs whose trough lies after an IIS
% (within post_win_sec) or within +/-pm1_win_sec of an IIS are checked; an SO
% passes when mean gamma power (30-80 Hz, squared band-passed signal) in its
% up-state half-wave exceeds that in its down-state half-wave
% (so_gamma_valid). All other SOs are retained without a check.
% so_valid_mask_pm1 defines the gamma-validated population of the manuscript.
    n_so                 = height(SO);
    so_valid_mask_after  = true(n_so, 1);
    so_valid_mask_pm1    = true(n_so, 1);
    if ~apply_flag || n_so == 0 || isempty(fieldnames(D)), return; end

    so_trough_t = double(SO.Trough_Time_sec);
    so_peak_t   = double(SO.Peak_Time_sec);

    iis_vec  = double(iis_times(:))';
    CHUNK_SO = 5000;
    post_mask = false(n_so, 1);
    near_mask = false(n_so, 1);
    for c_start = 1 : CHUNK_SO : n_so
        c_end    = min(c_start + CHUNK_SO - 1, n_so);
        dt_chunk = bsxfun(@minus, so_trough_t(c_start:c_end), iis_vec);
        post_mask(c_start:c_end) = any(dt_chunk > 0 & dt_chunk <= post_win_sec, 2);
        near_mask(c_start:c_end) = any(abs(dt_chunk) <= pm1_win_sec, 2);
    end

    check_mask = post_mask | near_mask;
    if ~any(check_mask), return; end

    assert(ismember('ZeroCross_Time_sec', SO.Properties.VariableNames), ...
        'SO table lacks ZeroCross_Time_sec: rerun S02 and S04.');
    so_start = double(SO.Start_Time_sec);
    so_zc    = double(SO.ZeroCross_Time_sec);
    so_end   = double(SO.End_Time_sec);
    cache  = containers.Map('KeyType','char','ValueType','any');
    for i = 1:n_so
        if ~check_mask(i), continue; end
        ch_name  = char(string(SO.ChannelName(i)));
        grp_name = char(string(SO.GroupName(i)));
        key      = [grp_name '::' ch_name];
        if ~isKey(cache, key)
            x = extract_channel_signal(D, origin, grp_name, ch_name);
            if isempty(x)
                cache(key) = [];
            else
                x = double(x(:)); x(~isfinite(x)) = 0;
                x_g        = filtfilt(SOS_GM, G_GM, x);
                cache(key) = [0; cumsum(x_g.^2)];      % cumulative gamma power
            end
        end
        gp_cs = cache(key);
        if isempty(gp_cs), continue; end
        is_valid = so_gamma_valid(gp_cs, so_start(i), so_zc(i), so_end(i), Fs);
        if ~is_valid
            if post_mask(i), so_valid_mask_after(i) = false; end
            if near_mask(i), so_valid_mask_pm1(i)   = false; end
        end
    end

    n_chk_after = sum(post_mask);
    n_rej_after = sum(~so_valid_mask_after & post_mask);
    fprintf('    GV(after) [%s]: %d checked, %d rejected (%.1f%%)\n', ...
        origin, n_chk_after, n_rej_after, 100*n_rej_after/max(n_chk_after,1));

    n_chk_pm1 = sum(near_mask);
    n_rej_pm1 = sum(~so_valid_mask_pm1 & near_mask);
    fprintf('    GV(±%.1gs) [%s]: %d checked, %d rejected (%.1f%%)\n', ...
        pm1_win_sec, origin, n_chk_pm1, n_rej_pm1, 100*n_rej_pm1/max(n_chk_pm1,1));
end

function [mvl, pref, p, z] = rayleigh_test(theta)
    theta = double(theta(:));
    n = numel(theta);
    C = mean(cos(theta)); S = mean(sin(theta));
    R = sqrt(C^2 + S^2);
    mvl = R; pref = atan2(S,C);
    z = n * R^2;
    p = exp(-z) * (1 + (2*z-z^2)/(4*n) - ...
        (24*z-132*z^2+76*z^3-9*z^4)/(288*n^2));
    p = max(min(p,1),0);
end

function sem = circ_sem(angles)
    angles = angles(isfinite(angles)); n = numel(angles);
    if n < 2, sem = NaN; return; end
    R = sqrt(mean(cos(angles))^2 + mean(sin(angles))^2);
    sem = sqrt(-2*log(max(R,1e-10))) / sqrt(n);
end

function [masses, idx_cells] = find_clusters_mass(sig_mask, weight_vals)
    masses = []; idx_cells = {};
    if ~any(sig_mask), return; end
    d = diff([0; sig_mask(:); 0]);
    starts = find(d==1); ends = find(d==-1)-1;
    for c = 1:numel(starts)
        idx = starts(c):ends(c);
        masses(end+1)    = sum(weight_vals(idx),'omitnan'); %#ok<AGROW>
        idx_cells{end+1} = idx; %#ok<AGROW>
    end
end

function group_rows = compute_hist_group_stats( ...
    hist_rows_all, origin, gv, stages_all, windows_sec, alpha, nperm, ...
    min_ctrl, stage_labels)
    group_rows = {};
    for si = 1:numel(stages_all)
        st = stages_all(si);
        for wi = 1:numel(windows_sec)
            W = windows_sec(wi);

            obs_mat  = [];  ctrl_mat = [];  centers = [];
            for ri = 1:numel(hist_rows_all)
                r = hist_rows_all{ri};
                if ~strcmp(r.Origin,origin)||~strcmp(r.GV_Filter,gv)||...
                   r.Stage~=st||r.Window_sec~=W||r.N_CtrlWin<min_ctrl, continue; end
                obs_mat  = [obs_mat;  r.OccProb_obs(:)'];  %#ok<AGROW>
                ctrl_mat = [ctrl_mat; r.OccProb_ctrl(:)']; %#ok<AGROW>
                centers  = r.BinCenters;
            end
            if size(obs_mat,1) < 3, continue; end

            diff_mat = obs_mat - ctrl_mat;
            nUnits   = size(diff_mat,1);
            nBins    = size(diff_mat,2);

            mean_obs  = mean(obs_mat,  1, 'omitnan')';
            sem_obs   = std(obs_mat,  0, 1, 'omitnan')' / sqrt(nUnits);
            mean_ctrl = mean(ctrl_mat, 1, 'omitnan')';
            sem_ctrl  = std(ctrl_mat, 0, 1, 'omitnan')' / sqrt(nUnits);

            d_mean  = mean(diff_mat, 1, 'omitnan')';
            d_std   = std(diff_mat,  0, 1, 'omitnan')';
            n_valid = sum(isfinite(diff_mat), 1)';
            t_obs   = d_mean ./ (d_std ./ sqrt(n_valid));
            t_obs(n_valid < 3) = NaN;

            p_bin = 2 * (1 - tcdf(abs(t_obs), max(n_valid-1,1)));
            p_bin(~isfinite(t_obs)) = 1;

            t_thr   = tinv(1 - alpha/2, nUnits-1);
            sig_obs = isfinite(t_obs) & (abs(t_obs) > t_thr);
            [obs_mass, obs_idx] = find_clusters_mass(sig_obs, abs(t_obs));

            clust_p = ones(nBins,1);
            if ~isempty(obs_mass)
                null_max = zeros(nperm,1);
                for k = 1:nperm
                    sgn  = sign(randn(nUnits,1));
                    dm   = diff_mat .* sgn;
                    dm_mean = mean(dm,1,'omitnan')';
                    dm_std  = std(dm,0,1,'omitnan')';
                    nv      = sum(isfinite(dm),1)';
                    t_p     = dm_mean ./ (dm_std ./ sqrt(max(nv,1)));
                    t_p(nv < 3) = NaN;
                    sig_k   = isfinite(t_p) & (abs(t_p) > t_thr);
                    masses  = find_clusters_mass(sig_k, abs(t_p));
                    if ~isempty(masses), null_max(k) = max(masses); end
                end
                for c = 1:numel(obs_mass)
                    p_c = mean(null_max >= obs_mass(c));
                    clust_p(obs_idx{c}) = p_c;
                end
            end

            for b = 1:nBins
                row = struct('Origin',origin,'GV_Filter',gv,'Stage',st, ...
                    'StageLbl',stage_labels(st),'Window_sec',W, ...
                    'BinCenter_s',centers(b),'N_Units',nUnits, ...
                    'Mean_obs',mean_obs(b),'SEM_obs',sem_obs(b), ...
                    'Mean_ctrl',mean_ctrl(b),'SEM_ctrl',sem_ctrl(b), ...
                    'T_stat',t_obs(b),'P_val',p_bin(b), ...
                    'ClustP',clust_p(b),'Sig',double(clust_p(b)<alpha));
                group_rows{end+1} = row; %#ok<AGROW>
            end
        end
    end
end

function group_rows = compute_phase_group_stats( ...
    phase_rows_all, origin, gv, stages_all, windows_sec, stage_labels)
    group_rows = {};
    for si = 1:numel(stages_all)
        st = stages_all(si);
        for wi = 1:numel(windows_sec)
            W = windows_sec(wi);
            pref = []; mvls = []; n_ph = []; n_u = 0;
            for ri = 1:numel(phase_rows_all)
                r = phase_rows_all{ri};
                if ~strcmp(r.Origin,origin)||~strcmp(r.GV_Filter,gv)||...
                   r.Stage~=st||r.Window_sec~=W, continue; end
                pref(end+1) = r.PreferredPhase_rad; %#ok<AGROW>
                mvls(end+1) = r.MVL;                 %#ok<AGROW>
                n_ph(end+1) = r.N_Phases;            %#ok<AGROW>
                n_u = n_u + 1;
            end
            if n_u < 3, continue; end
            [grp_mvl, grp_pref, grp_p, grp_z] = rayleigh_test(pref);
            row = struct('Origin',origin,'GV_Filter',gv,'Stage',st, ...
                'StageLbl',stage_labels(st),'Window_sec',W,'N_Units',n_u, ...
                'N_Phases_Total',sum(n_ph),'Mean_MVL',mean(mvls,'omitnan'), ...
                'SEM_MVL',std(mvls,'omitnan')/sqrt(n_u), ...
                'Group_MVL',grp_mvl,'MeanDirection_rad',grp_pref, ...
                'MeanDirection_deg',rad2deg(grp_pref), ...
                'CircSEM_rad',circ_sem(pref(:)), ...
                'Group_RayleighZ',grp_z,'Group_RayleighP',grp_p);
            group_rows{end+1} = row; %#ok<AGROW>
        end
    end
end

function lme_rows = run_lme_analysis( ...
    phase_rows_all, hist_rows_all, origin, gv, stages_all, windows_sec, stage_labels) %#ok<INUSL>
    lme_rows = {};
    for wi = 1:numel(windows_sec)
        W = windows_sec(wi);
        subj_p = {}; stage_p = []; mvl_p = [];
        for ri = 1:numel(phase_rows_all)
            r = phase_rows_all{ri};
            if ~strcmp(r.Origin,origin)||~strcmp(r.GV_Filter,gv)||r.Window_sec~=W, continue; end
            subj_p{end+1}  = r.Subject;  %#ok<AGROW>
            stage_p(end+1) = r.Stage;    %#ok<AGROW>
            mvl_p(end+1)   = r.MVL;      %#ok<AGROW>
        end
        subj_h = {}; stage_h = []; pkdiff_h = [];
        for ri = 1:numel(hist_rows_all)
            r = hist_rows_all{ri};
            if ~strcmp(r.Origin,origin)||~strcmp(r.GV_Filter,gv)||r.Window_sec~=W, continue; end
            subj_h{end+1}   = r.Subject; %#ok<AGROW>
            stage_h(end+1)  = r.Stage;   %#ok<AGROW>
            pkdiff_h(end+1) = max(r.OccProb_obs - r.OccProb_ctrl,[],'omitnan'); %#ok<AGROW>
        end

        lme_rows = [lme_rows, fit_one_lme(subj_p,stage_p,mvl_p, ...
            origin,gv,W,'MVL~Stage+(1|Subject)')]; %#ok<AGROW>
        lme_rows = [lme_rows, fit_one_lme(subj_h,stage_h,pkdiff_h, ...
            origin,gv,W,'PeakDiff~Stage+(1|Subject)')]; %#ok<AGROW>
    end
end

function rows = fit_one_lme(subjs, stages, vals, origin, gv, W, model_name)
    rows = {};
    keep = ismember(stages, [0 2 3]) & isfinite(vals);
    if sum(keep) < 5, return; end
    tbl = table(vals(keep)', stages(keep)', categorical(string(subjs(keep)')), ...
        'VariableNames', {'Y','Stage','Subject'});
    tbl.Stage = categorical(tbl.Stage);
    dep_var = extractBefore(model_name,'~');
    formula = sprintf('%s ~ Stage + (1|Subject)', dep_var);
    tbl.Properties.VariableNames{1} = dep_var;
    mdl = fitlme(tbl, formula);
    fe  = dataset2table(mdl.Coefficients);
    p   = mafdr_bh(fe.pValue);
    for k = 1:height(fe)
        rows{end+1} = struct('Origin',origin,'GV_Filter',gv,'Window_sec',W, ...
            'Model',model_name,'Term',char(fe.Name(k)), ...
            'Estimate',fe.Estimate(k),'SE',fe.SE(k), ...
            'tStat',fe.tStat(k),'pValue',fe.pValue(k),'pValue_FDR',p(k)); %#ok<AGROW>
    end
end

function lme_rows = run_cross_origin_lme(phase_rows_all, hist_rows_all, gv, windows_sec)
    lme_rows = {};
    for wi = 1:numel(windows_sec)
        W = windows_sec(wi);

        subj_h   = {};
        stage_h  = [];
        origin_h = {};
        pkrate_h = [];
        pkdiff_h = [];

        for ri = 1:numel(hist_rows_all)
            r = hist_rows_all{ri};
            if ~strcmp(r.GV_Filter, gv) || r.Window_sec ~= W, continue; end
            subj_h{end+1}   = r.Subject;                                       %#ok<AGROW>
            stage_h(end+1)  = r.Stage;                                         %#ok<AGROW>
            origin_h{end+1} = r.Origin;                                        %#ok<AGROW>
            pkrate_h(end+1) = r.PeakRate;                                      %#ok<AGROW>
            pkdiff_h(end+1) = max(r.OccProb_obs - r.OccProb_ctrl, [], 'omitnan'); %#ok<AGROW>
        end

        subj_p   = {};
        stage_p  = [];
        origin_p = {};
        mvl_p    = [];

        for ri = 1:numel(phase_rows_all)
            r = phase_rows_all{ri};
            if ~strcmp(r.GV_Filter, gv) || r.Window_sec ~= W, continue; end
            subj_p{end+1}   = r.Subject; %#ok<AGROW>
            stage_p(end+1)  = r.Stage;   %#ok<AGROW>
            origin_p{end+1} = r.Origin;  %#ok<AGROW>
            mvl_p(end+1)    = r.MVL;     %#ok<AGROW>
        end

        lme_rows = [lme_rows, fit_one_lme_cross_origin( ...
            subj_h, stage_h, origin_h, pkrate_h, gv, W, 'PeakRate~Origin+Stage+(1|Subject)')]; %#ok<AGROW>
        lme_rows = [lme_rows, fit_one_lme_cross_origin( ...
            subj_h, stage_h, origin_h, pkdiff_h, gv, W, 'PeakDiff~Origin+Stage+(1|Subject)')]; %#ok<AGROW>
        lme_rows = [lme_rows, fit_one_lme_cross_origin( ...
            subj_p, stage_p, origin_p, mvl_p,    gv, W, 'MVL~Origin+Stage+(1|Subject)')];      %#ok<AGROW>
    end
end

function rows = fit_one_lme_cross_origin(subjs, stages, origins, vals, gv, W, model_name)
    rows = {};
    keep = ismember(stages, [0 2 3]) & isfinite(vals);
    if sum(keep) < 5, return; end

    dep_var = strtrim(extractBefore(model_name, '~'));

    tbl = table( ...
        vals(keep)',                            ...
        categorical(string(origins(keep)')),    ...
        categorical(string(stages(keep)')),     ...
        categorical(string(subjs(keep)')),      ...
        'VariableNames', {dep_var, 'Origin', 'Stage', 'Subject'});

    if numel(unique(tbl.Origin)) < 2 || numel(unique(tbl.Stage)) < 2
        return;
    end

    formula = sprintf('%s ~ Origin + Stage + (1|Subject)', dep_var);
    try
        mdl = fitlme(tbl, formula);
    catch ME
        fprintf('    [WARN] Cross-origin LME failed (%s W=%.2g s): %s\n', ...
                model_name, W, ME.message);
        return;
    end

    fe  = dataset2table(mdl.Coefficients);
    p   = mafdr_bh(fe.pValue);
    for k = 1:height(fe)
        rows{end+1} = struct( ...
            'GV_Filter',  gv,                   ...
            'Window_sec', W,                     ...
            'Model',      model_name,            ...
            'Term',       char(fe.Name(k)),      ...
            'Estimate',   fe.Estimate(k),        ...
            'SE',         fe.SE(k),              ...
            'tStat',      fe.tStat(k),           ...
            'pValue',     fe.pValue(k),          ...
            'pValue_FDR', p(k));                 %#ok<AGROW>
    end
end

function p_fdr = mafdr_bh(p)
    p = p(:); n = numel(p);
    [ps, idx] = sort(p);
    pf = min(1, ps .* n ./ (1:n)');
    for k = n-1:-1:1, pf(k) = min(pf(k),pf(k+1)); end
    p_fdr = nan(n,1); p_fdr(idx) = pf;
end

function T = hist_rows_to_table(hist_rows_all, origin, gv)
    rows = select_rows(hist_rows_all, origin, gv);
    if isempty(rows), T = table(); return; end
    n = numel(rows);
    Subject=strings(n,1);DateTag=strings(n,1);Origin=strings(n,1);
    GV=strings(n,1);Contact=strings(n,1);Stage=nan(n,1);
    StageLbl=strings(n,1);W=nan(n,1);N_SO=nan(n,1);N_Ctrl=nan(n,1);
    BinC=strings(n,1);OccObs=strings(n,1);OccCtrl=strings(n,1);
    NrmObs=strings(n,1);NrmCtrl=strings(n,1);
    for i=1:n
        r=rows{i};
        Subject(i)=string(r.Subject);DateTag(i)=string(r.DateTag);
        Origin(i)=string(r.Origin);GV(i)=string(r.GV_Filter);
        Contact(i)=string(r.ContactKey);Stage(i)=r.Stage;
        StageLbl(i)=string(r.StageLbl);W(i)=r.Window_sec;
        N_SO(i)=r.N_SO;N_Ctrl(i)=r.N_CtrlWin;
        BinC(i)=vec2str(r.BinCenters);OccObs(i)=vec2str(r.OccProb_obs);
        OccCtrl(i)=vec2str(r.OccProb_ctrl);NrmObs(i)=vec2str(r.NormRate_obs);
        NrmCtrl(i)=vec2str(r.NormRate_ctrl);
    end
    T=table(Subject,DateTag,Origin,GV,Contact,Stage,StageLbl,W,...
        N_SO,N_Ctrl,BinC,OccObs,OccCtrl,NrmObs,NrmCtrl,...
        'VariableNames',{'Subject','DateTag','Origin','GV_Filter',...
        'ContactKey','Stage','StageLbl','Window_sec','N_SO','N_CtrlWin',...
        'BinCenters','OccProb_obs','OccProb_ctrl','NormRate_obs','NormRate_ctrl'});
end

function T = phase_rows_to_table(phase_rows_all, origin, gv)
    rows = select_rows(phase_rows_all, origin, gv);
    if isempty(rows), T = table(); return; end
    n = numel(rows);
    Subject=strings(n,1);DateTag=strings(n,1);Origin=strings(n,1);
    GV=strings(n,1);Contact=strings(n,1);Stage=nan(n,1);
    StageLbl=strings(n,1);W=nan(n,1);NSO=nan(n,1);NPh=nan(n,1);
    MVL=nan(n,1);PrefR=nan(n,1);PrefD=nan(n,1);RZ=nan(n,1);RP=nan(n,1);
    PhBin=strings(n,1);PhRate=strings(n,1);
    for i=1:n
        r=rows{i};
        Subject(i)=string(r.Subject);DateTag(i)=string(r.DateTag);
        Origin(i)=string(r.Origin);GV(i)=string(r.GV_Filter);
        Contact(i)=string(r.ContactKey);Stage(i)=r.Stage;
        StageLbl(i)=string(r.StageLbl);W(i)=r.Window_sec;
        NSO(i)=r.N_SO;NPh(i)=r.N_Phases;MVL(i)=r.MVL;
        PrefR(i)=r.PreferredPhase_rad;PrefD(i)=r.PreferredPhase_deg;
        RZ(i)=r.Rayleigh_Z;RP(i)=r.Rayleigh_P;
        PhBin(i)=vec2str(r.PhaseBinCenters);PhRate(i)=vec2str(r.PhaseRate);
    end
    T=table(Subject,DateTag,Origin,GV,Contact,Stage,StageLbl,W,...
        NSO,NPh,MVL,PrefR,PrefD,RZ,RP,PhBin,PhRate,...
        'VariableNames',{'Subject','DateTag','Origin','GV_Filter',...
        'ContactKey','Stage','StageLbl','Window_sec','N_SO','N_Phases',...
        'MVL','PreferredPhase_rad','PreferredPhase_deg','Rayleigh_Z',...
        'Rayleigh_P','PhaseBinCenters','PhaseRate'});
end

function rows = select_rows(all_rows, origin, gv)
    rows = {};
    for i = 1:numel(all_rows)
        r = all_rows{i};
        if strcmp(r.Origin,origin) && strcmp(r.GV_Filter,gv)
            rows{end+1} = r; %#ok<AGROW>
        end
    end
end

function s = vec2str(v)
    if isempty(v)||all(~isfinite(v(:))), s="[]"; return; end
    parts = compose('%.6g', double(v(:)'));
    s = "[" + strjoin(parts,",") + "]";
end

function T = rows_to_table(rows)
    if isempty(rows), T = table(); return; end
    T = struct2table(vertcat(rows{:}));
end

function T = prop_rows_to_table(prop_rows_all, origin, gv)
    rows = {};
    for i = 1:numel(prop_rows_all)
        r = prop_rows_all{i};
        if strcmp(r.Origin, origin) && strcmp(r.GV_Filter, gv)
            rows{end+1} = r; %#ok<AGROW>
        end
    end
    if isempty(rows), T = table(); return; end
    n = numel(rows);
    Subject        = strings(n,1);  DateTag        = strings(n,1);
    Origin_        = strings(n,1);  GV             = strings(n,1);
    Contact        = strings(n,1);  Stage          = nan(n,1);
    StageLbl       = strings(n,1);  W              = nan(n,1);
    N_SO           = nan(n,1);
    Rho_TA         = nan(n,1);  P_TA    = nan(n,1);  P_TA_FDR  = nan(n,1);
    Rho_P2P        = nan(n,1);  P_P2P   = nan(n,1);  P_P2P_FDR = nan(n,1);
    Rho_Dur        = nan(n,1);  P_Dur   = nan(n,1);  P_Dur_FDR = nan(n,1);
    Rho_DS         = nan(n,1);  P_DS    = nan(n,1);  P_DS_FDR  = nan(n,1);
    Rho_US         = nan(n,1);  P_US    = nan(n,1);  P_US_FDR  = nan(n,1);
    for i = 1:n
        r = rows{i};
        Subject(i)  = string(r.Subject);   DateTag(i)  = string(r.DateTag);
        Origin_(i)  = string(r.Origin);    GV(i)       = string(r.GV_Filter);
        Contact(i)  = string(r.ContactKey);Stage(i)    = r.Stage;
        StageLbl(i) = string(r.StageLbl);  W(i)        = r.Window_sec;
        N_SO(i)     = r.N_SO;
        Rho_TA(i)   = r.Rho_TroughAmp;    P_TA(i)     = r.P_TroughAmp;
        P_TA_FDR(i) = r.P_TroughAmp_FDR;
        Rho_P2P(i)  = r.Rho_PeakToPeak;   P_P2P(i)    = r.P_PeakToPeak;
        P_P2P_FDR(i)= r.P_PeakToPeak_FDR;
        Rho_Dur(i)  = r.Rho_Duration;     P_Dur(i)    = r.P_Duration;
        P_Dur_FDR(i)= r.P_Duration_FDR;
        Rho_DS(i)   = r.Rho_DownSlope;    P_DS(i)     = r.P_DownSlope;
        P_DS_FDR(i) = r.P_DownSlope_FDR;
        Rho_US(i)   = r.Rho_UpSlope;      P_US(i)     = r.P_UpSlope;
        P_US_FDR(i) = r.P_UpSlope_FDR;
    end
    T = table(Subject, DateTag, Origin_, GV, Contact, Stage, StageLbl, W, N_SO, ...
        Rho_TA, P_TA, P_TA_FDR, ...
        Rho_P2P, P_P2P, P_P2P_FDR, ...
        Rho_Dur, P_Dur, P_Dur_FDR, ...
        Rho_DS,  P_DS,  P_DS_FDR, ...
        Rho_US,  P_US,  P_US_FDR, ...
        'VariableNames', { ...
        'Subject','DateTag','Origin','GV_Filter','ContactKey','Stage','StageLbl', ...
        'Window_sec','N_SO', ...
        'Rho_TroughAmp',   'P_TroughAmp',   'P_TroughAmp_FDR', ...
        'Rho_PeakToPeak',  'P_PeakToPeak',  'P_PeakToPeak_FDR', ...
        'Rho_Duration',    'P_Duration',    'P_Duration_FDR', ...
        'Rho_DownSlope',   'P_DownSlope',   'P_DownSlope_FDR', ...
        'Rho_UpSlope',     'P_UpSlope',     'P_UpSlope_FDR'});
end

function write_csv_safe(T, dir_path, filename)
    if isempty(T)||~istable(T)||height(T)==0, return; end
    writetable(T, fullfile(dir_path, filename));
    fprintf('    CSV: %s\n', filename);
end

%% =========================================================================
%% FIGURE FUNCTIONS (EMF export)
%% =========================================================================

function plot_hist_schreiner(group_rows, origin, gv, stages_all, windows_sec, ...
    stage_labels, figDir, dpi, BIN_SEC)
    if isempty(group_rows), return; end
    T = struct2table(vertcat(group_rows{:}));

    c_obs_bar  = [0.20 0.45 0.72];
    c_obs_sem  = [0.20 0.45 0.72];
    c_ctrl_sem = [0.65 0.65 0.65];
    c_ctrl_ln  = [0.40 0.40 0.40];
    c_sig      = [0.80 0.08 0.08];

    for wi = 1:numel(windows_sec)
        W = windows_sec(wi);

        fig = figure('Color','w','Visible','off', ...
            'Position',[50 50 300*numel(stages_all) 400]);
        tl = tiledlayout(1, numel(stages_all), ...
            'Padding','compact','TileSpacing','compact');
        title(tl, sprintf('SO→IIS occurrence probability | %s | %s | ±%.2g s', ...
            origin, gv, W), 'FontWeight','bold','FontSize',10);

        for si = 1:numel(stages_all)
            st  = stages_all(si);
            ax  = nexttile(tl);
            sel = (T.Stage == st) & (T.Window_sec == W);
            Ts  = T(sel, :);
            if height(Ts) == 0
                axis(ax,'off'); continue;
            end

            x      = Ts.BinCenter_s;
            y_obs  = Ts.Mean_obs;
            y_ctrl = Ts.Mean_ctrl;
            e_obs  = Ts.SEM_obs;
            e_ctrl = Ts.SEM_ctrl;
            sig    = Ts.ClustP < 0.05;

            hold(ax,'on');

            fill(ax, [x; flipud(x)], [y_ctrl+e_ctrl; flipud(y_ctrl-e_ctrl)], ...
                c_ctrl_sem, 'EdgeColor','none','FaceAlpha',0.45);
            plot(ax, x, y_ctrl, '-', 'Color',c_ctrl_ln, 'LineWidth',1.0);

            bar(ax, x, y_obs, 1.0, 'FaceColor',c_obs_bar, 'EdgeColor','none', 'FaceAlpha',0.85);

            if any(sig)
                y_sig = y_obs; y_sig(~sig) = 0;
                bar(ax, x, y_sig, 1.0, 'FaceColor',c_sig, 'EdgeColor','none','FaceAlpha',0.70);
            end

            fill(ax, [x; flipud(x)], [y_obs+e_obs; flipud(y_obs-e_obs)], ...
                c_obs_sem, 'EdgeColor','none','FaceAlpha',0.25);

            xline(ax, 0, 'k--', 'LineWidth',1);
            grid(ax,'on'); box(ax,'on');
            xlim(ax, [-W W]);

            ylim_cur = ylim(ax);
            if ylim_cur(1) > 0, ylim(ax, [0, ylim_cur(2)]); end

            xlabel(ax, 'Time from SO trough (s)', 'FontSize',8);
            ylabel(ax, 'SO–IIS coupling (%)',      'FontSize',8);
            title(ax, sprintf('%s | N=%d units', stage_labels(st), Ts.N_Units(1)), ...
                'FontSize',9);
        end

        fname = sprintf('Hist_%s_%s_W%ss.emf', origin, gv, strrep(num2str(W),'.','p'));
        set(fig, 'Renderer', 'painters');
        exportgraphics(fig, fullfile(figDir, fname), 'ContentType','vector', 'Resolution', dpi);
        
        fname_png = sprintf('Hist_%s_%s_W%ss.png', origin, gv, strrep(num2str(W),'.','p'));
        exportgraphics(fig, fullfile(figDir, fname_png), 'ContentType','image', 'Resolution', dpi);
        
        close(fig);

        fprintf('    Fig: %s\n', fname);
    end
end

function plot_phase_schreiner(phase_rows_all, phase_group_rows, origin, gv, ...
    stages_all, windows_sec, n_phase_bins, stage_labels, figDir, dpi)
    ph_edges   = linspace(-pi, pi, n_phase_bins+1);
    ph_centers = ph_edges(1:end-1) + diff(ph_edges(1:2))/2;

    if ~isempty(phase_group_rows)
        T_grp = struct2table(vertcat(phase_group_rows{:}));
    else
        T_grp = table();
    end

    nStages = numel(stages_all);

    for wi = 1:numel(windows_sec)
        W = windows_sec(wi);

        fig = figure('Color','w','Visible','off', ...
            'Position',[50 50 290*nStages 360]);

        annotation(fig,'textbox',[0 0.93 1 0.06], ...
            'String', sprintf('IIS phase relative to SO trough | %s | %s | ±%.2g s', origin, gv, W), ...
            'HorizontalAlignment','center','VerticalAlignment','middle', ...
            'FontWeight','bold','FontSize',10,'EdgeColor','none');

        left_margin  = 0.04;
        right_margin = 0.04;
        top_margin   = 0.12;
        bot_margin   = 0.05;
        h_gap        = 0.02;

        tile_w = (1 - left_margin - right_margin - (nStages-1)*h_gap) / nStages;
        tile_h = 1 - top_margin - bot_margin;

        for si = 1:nStages
            st = stages_all(si);

            tile_left = left_margin + (si-1)*(tile_w + h_gap);
            ax_pos    = [tile_left, bot_margin, tile_w, tile_h];

            ax = polaraxes(fig, 'Position', ax_pos);

            rate_mat = [];
            for ri = 1:numel(phase_rows_all)
                r = phase_rows_all{ri};
                if ~strcmp(r.Origin,origin)||~strcmp(r.GV_Filter,gv)||...
                   r.Stage~=st||r.Window_sec~=W, continue; end
                if numel(r.PhaseRate)==n_phase_bins
                    rate_mat = [rate_mat; r.PhaseRate]; %#ok<AGROW>
                end
            end

            if isempty(rate_mat)
                title(ax, sprintf('%s\n(no data)', stage_labels(st)), 'FontSize',8);
                continue;
            end

            mean_rate = mean(rate_mat, 1, 'omitnan');
            half_bw   = diff(ph_edges(1:2))/2;
            pol_edges = [ph_centers(:)' - half_bw, ph_centers(end)+half_bw];

            hold(ax,'on');
            polarhistogram(ax, 'BinEdges', pol_edges, ...
                'BinCounts', mean_rate(:)', ...
                'FaceColor',[0.20 0.45 0.72], 'FaceAlpha',0.75, 'EdgeColor','w');

            grp_p=NaN; grp_dir=NaN; grp_mvl=NaN; n_u=0;
            if ~isempty(T_grp) && height(T_grp)>0
                sel = (T_grp.Stage==st)&(T_grp.Window_sec==W);
                if any(sel)
                    idx1    = find(sel,1);
                    grp_p   = T_grp.Group_RayleighP(idx1);
                    grp_dir = T_grp.MeanDirection_rad(idx1);
                    grp_mvl = T_grp.Group_MVL(idx1);
                    n_u     = T_grp.N_Units(idx1);
                end
            end

            if isfinite(grp_mvl) && isfinite(grp_dir)
                arrow_r = grp_mvl * max(mean_rate) * 2.5;
                polarplot(ax, [grp_dir grp_dir], [0 arrow_r], 'r-', 'LineWidth',3);
            end

            r_max = max(mean_rate)*1.15;
            polarplot(ax, [-pi -pi], [0 r_max], 'k--', 'LineWidth',1);
            polarplot(ax, [ pi  pi], [0 r_max], 'k--', 'LineWidth',1);

            ax.ThetaZeroLocation = 'top';
            ax.ThetaDir          = 'clockwise';

            if isfinite(grp_p)
                title(ax, sprintf('%s | N=%d\nMVL=%.2f  p=%.3g', ...
                    stage_labels(st), n_u, grp_mvl, grp_p), 'FontSize',8);
            else
                title(ax, sprintf('%s\n(no data)', stage_labels(st)), 'FontSize',8);
            end
        end

        fname = sprintf('Phase_%s_%s_W%ss.emf', origin, gv, strrep(num2str(W),'.','p'));
        set(fig, 'Renderer', 'painters');
        exportgraphics(fig, fullfile(figDir, fname), 'ContentType','vector', 'Resolution', dpi);      

        fname_png = sprintf('Phase_%s_%s_W%ss.png', origin, gv, strrep(num2str(W),'.','p'));
        exportgraphics(fig, fullfile(figDir, fname_png), 'ContentType','image', 'Resolution', dpi);
        close(fig);

        fprintf('    Fig: %s\n', fname);
    end
end

function plot_so_prop_manuscript_panels_AB(prop_rows_all, origin, gv, ...
    stages_all, windows_sec, stage_labels, figDir, dpi, alpha_sig)

    PROPS      = {'TroughAmp','PeakToPeak','Duration','DownSlope','UpSlope'};
    PROP_XLBLS = {'Trough Amp','Peak-to-Peak','Duration','Down Slope','Up Slope'};
    RHO_FIELDS = {'Rho_TroughAmp','Rho_PeakToPeak','Rho_Duration','Rho_DownSlope','Rho_UpSlope'};
    P_FIELDS   = {'P_TroughAmp',  'P_PeakToPeak',  'P_Duration',  'P_DownSlope',  'P_UpSlope'};

    STAGE_COLORS = containers.Map('KeyType','double','ValueType','any');
    STAGE_COLORS(0)  = [0.50 0.50 0.50];
    STAGE_COLORS(2)  = [0.13 0.47 0.71];
    STAGE_COLORS(3)  = [0.17 0.63 0.17];
    STAGE_COLORS(23) = [0.84 0.15 0.16];

    nProps  = numel(PROPS);
    nStages = numel(stages_all);

    for wi = 1:numel(windows_sec)
        W = windows_sec(wi);

        rho_all = cell(nProps, nStages);
        p_all   = cell(nProps, nStages);

        for ri = 1:numel(prop_rows_all)
            r = prop_rows_all{ri};
            if ~strcmp(r.Origin, origin),    continue; end
            if ~strcmp(r.GV_Filter, gv),     continue; end
            if abs(r.Window_sec - W) > 1e-9, continue; end

            st = r.Stage;
            si = find(stages_all == st, 1);
            if isempty(si), continue; end

            for pi = 1:nProps
                rv = r.(RHO_FIELDS{pi});
                pv = r.(P_FIELDS{pi});
                if isfinite(rv) && isfinite(pv)
                    rho_all{pi,si}(end+1) = rv; %#ok<AGROW>
                    p_all{pi,si}(end+1)   = pv; %#ok<AGROW>
                end
            end
        end

        pct_sig = zeros(nProps, nStages);
        for pi = 1:nProps
            for si = 1:nStages
                if ~isempty(p_all{pi,si})
                    pct_sig(pi,si) = 100 * mean(p_all{pi,si}(:) < alpha_sig);
                end
            end
        end

        all_rho_flat = cellfun(@(x) x(:)', rho_all, 'UniformOutput', false);
        all_rho_flat = [all_rho_flat{:}];
        if ~isempty(all_rho_flat)
            y_ann_top = max(all_rho_flat) * 1.05 + 0.02;
        else
            y_ann_top = 0.45;
        end

        fig = figure('Color','w','Visible','off','Position',[30 30 1200 380]);
        set(fig, 'Renderer', 'painters');

        lm = 0.06; rm = 0.02; tm = 0.16; bm = 0.18; gap = 0.06;
        wA = 0.34; wB = 0.58;
        xA = lm;
        xB = xA + wA + gap;
        hP = 1 - tm - bm;

        ax_A = axes('Position',[xA bm wA hP]);
        ax_B = axes('Position',[xB bm wB hP]);

        axes(ax_A); hold(ax_A,'on');

        bw  = 0.7 / nStages;
        off = linspace(-(nStages-1)/2, (nStages-1)/2, nStages) * bw;

        for si = 1:nStages
            st = stages_all(si);
            c = STAGE_COLORS(st);
            xpos = (1:nProps) + off(si);
            bar(ax_A, xpos, pct_sig(:,si)', bw, ...
                'FaceColor',c,'EdgeColor',c*0.6,'FaceAlpha',0.82);
        end

        yline(ax_A, 5, '--k', 'LineWidth',1.2,'Alpha',0.55);
        text(ax_A, nProps+0.45, 5.5, 'chance', ...
            'FontSize',12, 'Color',[0.3 0.3 0.3],'VerticalAlignment','bottom');

        set(ax_A,'XTick',1:nProps,'XTickLabel',PROP_XLBLS, ...
            'XTickLabelRotation',32,'FontSize',12);
        ylabel(ax_A,'Units significant (%)', 'FontSize',13);
        ylim(ax_A,[0, min(100, max(pct_sig(:))*1.3 + 6)]);
        xlim(ax_A,[0.4 nProps+0.7]);
        box(ax_A,'on'); grid(ax_A,'on');
        ax_A.YGrid='on'; ax_A.XGrid='off';

        leg_h = gobjects(nStages,1);
        for si = 1:nStages
            st = stages_all(si);
            c = STAGE_COLORS(st);
            leg_h(si) = patch(ax_A,NaN,NaN,c,'EdgeColor',c*0.6,'FaceAlpha',0.82);
        end
        leg_lbls = arrayfun(@(s) stage_labels(s), stages_all, 'UniformOutput',false);
        legend(ax_A, leg_h, leg_lbls, 'Location','northeast', ...
            'FontSize',11,'Box','off');

        text(ax_A, -0.12, 1.04, 'A', 'Units','normalized', ...
            'FontWeight','bold','FontSize',18);

        axes(ax_B); hold(ax_B,'on');
        yline(ax_B, 0, '-','Color',[0.75 0.75 0.75],'LineWidth',0.9);

        % Increased within-group spacing to avoid overlap:
        % Use larger offset and smaller violin width.
        off_v = linspace(-(nStages-1)/2,(nStages-1)/2,nStages) * 0.18;
        vw    = 0.07;

        for si = 1:nStages
            st = stages_all(si);
            c = STAGE_COLORS(st);
            for pi = 1:nProps
                xc   = pi + off_v(si);
                vals = rho_all{pi,si}(:);

                % Ensure UpSlope isn't silently skipped: only skip if <2
                if numel(vals) < 2, continue; end

                % KDE; if ksdensity fails (degenerate), fall back to tiny violin
                try
                    [f, xi] = ksdensity(vals, 'NumPoints', 80);
                    if all(~isfinite(f)) || max(f) <= 0
                        error('bad ksdensity');
                    end
                catch
                    xi = linspace(min(vals), max(vals), 10);
                    if ~isfinite(xi(1)) || ~isfinite(xi(end)) || xi(1)==xi(end)
                        xi = [-0.01 0.01];
                    end
                    f = ones(size(xi));
                end

                f_norm  = f / max(f) * vw;

                in_range = xi >= min(vals) & xi <= max(vals);
                if ~any(in_range), in_range = true(size(xi)); end
                xi_v = xi(in_range); f_v = f_norm(in_range);

                % Solid (no alpha) to keep EMF editable
                fill(ax_B, [xc + f_v, xc - fliplr(f_v)], ...
                    [xi_v, fliplr(xi_v)], c, ...
                    'FaceAlpha',1.0,'EdgeColor',c*0.65,'LineWidth',0.8);

                med_v = median(vals);
                q1_v  = quantile(vals, 0.25);
                q3_v  = quantile(vals, 0.75);

                f_med = interp1(xi, f_norm, med_v, 'linear', 0);
                plot(ax_B, [xc - f_med, xc + f_med], [med_v med_v], ...
                    '-','Color',c*0.35,'LineWidth',2.0);

                f_q1 = interp1(xi, f_norm, q1_v, 'linear', 0) * 0.55;
                f_q3 = interp1(xi, f_norm, q3_v, 'linear', 0) * 0.55;
                patch(ax_B, [xc-f_q1, xc+f_q1, xc+f_q3, xc-f_q3, xc-f_q1], ...
                    [q1_v, q1_v, q3_v, q3_v, q1_v], c, ...
                    'FaceAlpha',0.0,'EdgeColor',c*0.55,'LineWidth',1.2);
            end
        end

        ref_si = find(stages_all == 23, 1);
        if isempty(ref_si), ref_si = nStages; end

        for pi = 1:nProps
            vals = rho_all{pi, ref_si}(:);
            if isempty(vals), continue; end
            if median(vals) < 0
                pct_dir = 100 * mean(vals < 0);
                dir_str = sprintf('%.0f%%−', pct_dir);
            else
                pct_dir = 100 * mean(vals > 0);
                dir_str = sprintf('%.0f%%+', pct_dir);
            end
            text(ax_B, pi, y_ann_top, dir_str, ...
                'HorizontalAlignment','center', ...
                'FontSize',10, ...
                'Color',[0.25 0.25 0.25],'VerticalAlignment','bottom');
        end

        set(ax_B,'XTick',1:nProps,'XTickLabel',PROP_XLBLS, ...
            'XTickLabelRotation',32,'FontSize',12);
        ylabel(ax_B,'Spearman \rho  (per unit)', 'FontSize',13);
        % xlim(ax_B,[0.4 nProps+0.6]);
        max_off = max(abs(off_v));
        xlim(ax_B, [0.4, nProps + 0.6 + max_off + vw]);
        yl_B_lo = min(-0.15, min(all_rho_flat)*1.1);
        yl_B_hi = y_ann_top + 0.06;
        ylim(ax_B,[yl_B_lo, yl_B_hi]);
        box(ax_B,'on'); grid(ax_B,'on');
        ax_B.YGrid='on'; ax_B.XGrid='off';

        text(ax_B, -0.05, 1.04, 'B', 'Units','normalized', ...
            'FontWeight','bold','FontSize',18);

        sgtitle(fig, sprintf('SO morphological properties vs IIS rate  |  %s  |  %s  |  \\pm%.2g s', ...
            origin, gv, W), 'FontWeight','bold', 'FontSize',16);

        fname = sprintf('SOProp_ManuscriptPanelsAB_%s_%s_W%ss.emf', origin, gv, strrep(num2str(W),'.','p'));
        set(fig, 'Renderer', 'painters');
        exportgraphics(fig, fullfile(figDir, fname), 'ContentType','vector', 'Resolution', dpi);

        fname_png = sprintf('SOProp_ManuscriptPanelsAB_%s_%s_W%ss.png', origin, gv, strrep(num2str(W),'.','p'));
        exportgraphics(fig, fullfile(figDir, fname_png), 'ContentType','image', 'Resolution', dpi);

        close(fig);
        fprintf('    Fig: %s\n', fname);
    end
end

function keys = manuscript_days(resSOZ, mfiles)
    keys = {};
    if isfile(resSOZ)
        S = load(resSOZ, 'hist_rows_all');
        if isfield(S, 'hist_rows_all') && ~isempty(S.hist_rows_all)
            keys = unique(cellfun(@(r) sprintf('%s|%s', char(string(r.Subject)), char(string(r.DateTag))), S.hist_rows_all, 'UniformOutput', false));
            return;
        end
    end
    for k = 1:numel(mfiles)
        M = load(fullfile(mfiles(k).folder, mfiles(k).name), 'meta', 'SO_PFC');
        if isfield(M, 'SO_PFC') && istable(M.SO_PFC) && height(M.SO_PFC) > 0
            keys{end+1} = sprintf('%s|%s', char(string(M.meta.Subject(1))), char(string(M.meta.DateTag(1)))); %#ok<AGROW>
        end
    end
end

function SO = pick(M, origin)
    switch origin, case 'PFC', SO = M.SO_PFC; case 'Thal', SO = M.SO_Thal; case 'SOZ', SO = M.SO_SOZ; end
end

function d = min_dist(t, ref)
% distance from each t to the nearest element of sorted ref (Inf if empty)
    d = inf(size(t));
    if isempty(ref), return; end
    ref = sort(ref(:));
    idx = discretize_safe(t, ref);
    for j = 1:numel(t)
        c = idx(j);
        cand = ref(max(1, c):min(numel(ref), c + 1));
        d(j) = min(abs(cand - t(j)));
    end
end

function idx = discretize_safe(t, ref)
% index of the last ref <= t (0 if none), via binary search
    idx = zeros(size(t));
    for j = 1:numel(t)
        lo = 1; hi = numel(ref); r = 0;
        while lo <= hi
            mid = floor((lo + hi) / 2);
            if ref(mid) <= t(j), r = mid; lo = mid + 1; else, hi = mid - 1; end
        end
        idx(j) = r;
    end
end

