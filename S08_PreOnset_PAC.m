%% S08_PreOnset_PAC.m
% =========================================================================
% Step 8 of 10 - Pre-onset phase-amplitude coupling (PAC): permissive vs
% non-permissive SOs, origin level
%
% WHAT IT DOES
%   Part A  For each origin (PFC, thalamus, SOZ) and SO:
%             * SO quality (kurtosis <= 5) and gamma validation (as in S05);
%             * class: permissive = at least one SOZ IIS between SO onset and
%               SO end; non-permissive otherwise;
%             * PAC in the pre-onset window (2 s before the trough to SO
%               onset) minus PAC in the baseline window (3-2 s before the
%               trough): mean vector length |mean(A(t) e^{i phi(t)})| for 15
%               phase -> amplitude pairs (phase delta/theta/alpha; amplitude
%               up to high gamma; Hilbert transform after band-pass);
%             * paired t-tests (permissive - non-permissive) with the
%               recording day as the unit, Benjamini-Hochberg FDR across
%               pairs and states within each origin; t-value heat maps.
%   Part B  Robustness of Part A (gamma-validated SOs): PAC recomputed
%           keeping pre-onset and baseline MVL separately; tests of the
%           baseline-corrected measure, the raw pre-onset MVL, the baseline
%           MVL alone, and the baseline-corrected measure in SOs without any
%           SOZ IIS between 3 s before the trough and SO onset. The
%           recomputed baseline-corrected values are checked against Part A.
%
% MANUSCRIPT  Methods 2.7; Results 3.5; Figure 6;
%             Supplementary Figures S11 and S12
%
% INPUT   cfg.dirs.tables (S04), cfg.dirs.preproc
% OUTPUT  cfg.dirs.analysis/PreOnset_PAC/<origin>/results_permissiveSO_<origin>.mat
%         (per-SO PAC tables, statistics, heat maps)
%         cfg.dirs.analysis/PreOnset_PAC_robustness/
% REQUIRES  MATLAB R2021a or later, Signal Processing and Statistics and
%           Machine Learning Toolboxes (Parallel Computing Toolbox optional)
% =========================================================================

cfg = config_study();
set(groot, 'defaultTextFontName', cfg.fig.font, 'defaultAxesFontName', cfg.fig.font);

preonset_pac(cfg);              % Part A
preonset_pac_robustness(cfg);   % Part B

%% =======================================================================
%% Analysis steps
%% =======================================================================

function preonset_pac(cfg)
    VERSION  = '1.0';

    %% --- Directories ---
    MASTER_DIR  = cfg.dirs.tables;
    PREPROC_DIR = cfg.dirs.preproc;
    OUT_BASE    = fullfile(cfg.dirs.analysis, 'PreOnset_PAC');

    %% --- Origins ---
    ORIGINS = {'PFC', 'Thal', 'SOZ'};

    %% --- Sampling rate ---
    Fs = 256;

    %% --- Stage convention ---
    %   0 = Wake | 2 = N2 | 3 = N3 | 23 = NREM (N2+N3 synthetic)
    %   REM excluded.
    STAGES_RAW = [0, 2, 3];
    STAGES_ALL = [0, 2, 3, 23];
    STAGE_LABELS = containers.Map('KeyType','double','ValueType','char');
    STAGE_LABELS(0)  = 'Wake';
    STAGE_LABELS(2)  = 'N2';
    STAGE_LABELS(3)  = 'N3';
    STAGE_LABELS(23) = 'NREM';

    %% --- Minimum cell size (N per class per session×stage) ---
    MIN_N_PER_CLASS = 5;

    %% --- Kurtosis exclusion (from S04 master SO tables) ---
    KURTOSIS_MAX = 5.0;
    EXCLUDE_IF_KURTOSIS_NAN = true;  % SOs with missing kurtosis are excluded

    %% --- Pre-onset and baseline windows (relative to SO trough) ---
    %   Pre-onset window  : [SO_trough_time − 2 s,  SO_start_time]
    %   Baseline window   : [SO trough − 3 s,       SO trough − 2 s]
    PRE_ONSET_BEFORE_START_SEC = 2.0;
    BASELINE_START_SEC         = -3.0;
    BASELINE_END_SEC           = -2.0;

    %% --- Feature A: frequency bands (Hz) ---
    BANDS = struct();
    BANDS.delta  = [0.5,  4.0];
    BANDS.theta  = [4.0,  8.0];
    BANDS.alpha  = [8.0,  12.0];
    BANDS.sigma  = [12.0, 16.0];
    BANDS.beta   = [16.0, 30.0];
    BANDS.lgamma = [30.0, 59.0];    % low gamma, below the 60 Hz line frequency
    BANDS.hgamma = [61.0, 119.0];   % high gamma, between the 60 and 120 Hz line harmonics
    BAND_NAMES   = fieldnames(BANDS);
    N_BANDS      = numel(BAND_NAMES);

    FILT_ORDER      = 2;
    SMOOTH_WIN_SEC  = 0.500;
    SMOOTH_STEP_SEC = 0.050;

    %% --- Feature B: PAC pairs (phase_band → amplitude_band) ---
    PAC_PAIRS = {};
    for pi = 1:N_BANDS-1
        for ai = pi+1:N_BANDS
            ph_name = BAND_NAMES{pi};
            am_name = BAND_NAMES{ai};
            if ismember(ph_name, {'delta','theta','alpha'})
                PAC_PAIRS{end+1} = {ph_name, am_name}; %#ok<AGROW>
            end
        end
    end
    N_PAC = numel(PAC_PAIRS);

    %% --- Gamma validation parameters (mirrors S05) ---
    GAMMA_VALIDATE_PFC  = true;
    GAMMA_VALIDATE_Thal = true;
    GAMMA_VALIDATE_SOZ  = true;
    GAMMA_BAND_HZ       = [30, 80];
    GAMMA_FILT_ORDER    = 4;
    POST_IIS_EXCL_SEC   = 1.0;    % one-sided (+) window for GVfiltered
    STATE_WIN_SEC       = [];     % not used: gamma validation compares the down- and up-state half-waves

    % GVfiltered2 (two-sided ±1s around trough) -- S05 pm1s style
    GV2_PM1S_WIN_SEC    = 1.0;    % ±1.0 s window around SO trough for GVfiltered2

    %% --- Resumability ---
    FORCE_RECOMPUTE = false;  % if true: recompute everything, overwrite

    %% --- SO loop progress reporting ---
    SO_PROGRESS_INTERVAL = 2000;   % print a line every this many SOs

    %% --- OPTIONAL PARALLEL EXECUTION (CONSERVATIVE MEMORY-SAFE DEFAULTS) ---
    ENABLE_PARFOR       = false;
    PARFOR_MAX_WORKERS  = 2;
    PARFOR_USE_THREADS  = false;

    %% --- Heatmap plotting + EMF export (merged from complementary script) ---
    PLOT_ENABLE        = true;     % set false to skip figure generation
    PLOT_DIRNAME       = 'figures';

    % Stages to plot in heatmaps
    % default: [2,3,23] (skip Wake because PFC often has no SOs in Wake)
    STAGES_TO_PLOT     = [0, 2, 3, 23];

    % Populations to plot (all 3)
    GV_FILTERS_TO_PLOT = {'AllSO','GVfiltered2'};

    % Significance thresholds
    ALPHA_FDR    = 0.05;
    ALPHA_UNCORR = 0.05;   % set equal to ALPHA_FDR to show only FDR stars

    % Color axis limits (t-statistic)
    CLIM_SYMMETRIC = true;
    CLIM_MAX        = 6;

    % Figure appearance
    FIG_FONT           = 'Times New Roman';
    TICKLABEL_FONTSIZE = 13;
    AXISLABEL_FONTSIZE = 14;
    TITLE_FONTSIZE     = 15;
    CBAR_FONTSIZE      = 12;
    CBAR_LABEL_FONTSIZE= 13;
    MARKER_FONTSIZE_FDR  = 22;
    MARKER_FONTSIZE_UNC  = 16;
    CBAR_LABEL = 't-statistic  (permissive - non-permissive)';

    % Colormap
    COLORMAP_CHOICE = 'redblue';

    % Export format: EMF ONLY (vector-editable)
    EXPORT_EMF = true;
    EXPORT_DPI = 300; %#ok<NASGU>

    %% =========================================================================
    %% SETUP
    %% =========================================================================

    if ~exist(OUT_BASE, 'dir'), mkdir(OUT_BASE); end

    PARAMS = struct();
    PARAMS.VERSION              = VERSION;
    PARAMS.Fs                   = Fs;
    PARAMS.STAGES_ALL           = STAGES_ALL;
    PARAMS.MIN_N_PER_CLASS      = MIN_N_PER_CLASS;
    PARAMS.KURTOSIS_MAX         = KURTOSIS_MAX;
    PARAMS.EXCLUDE_IF_KURTOSIS_NAN = EXCLUDE_IF_KURTOSIS_NAN;
    PARAMS.PRE_ONSET_BEFORE_START_SEC = PRE_ONSET_BEFORE_START_SEC;
    PARAMS.BASELINE_START_SEC   = BASELINE_START_SEC;
    PARAMS.BASELINE_END_SEC     = BASELINE_END_SEC;
    PARAMS.BANDS                = BANDS;
    PARAMS.BAND_NAMES           = BAND_NAMES;
    PARAMS.FILT_ORDER           = FILT_ORDER;
    PARAMS.SMOOTH_WIN_SEC       = SMOOTH_WIN_SEC;
    PARAMS.SMOOTH_STEP_SEC      = SMOOTH_STEP_SEC;
    PARAMS.PAC_PAIRS            = PAC_PAIRS;
    PARAMS.GAMMA_BAND_HZ        = GAMMA_BAND_HZ;
    PARAMS.POST_IIS_EXCL_SEC    = POST_IIS_EXCL_SEC;
    PARAMS.STATE_WIN_SEC        = STATE_WIN_SEC;
    PARAMS.GV2_PM1S_WIN_SEC     = GV2_PM1S_WIN_SEC;
    PARAMS.ENABLE_PARFOR        = ENABLE_PARFOR;
    PARAMS.PARFOR_MAX_WORKERS   = PARFOR_MAX_WORKERS;
    PARAMS.PARFOR_USE_THREADS   = PARFOR_USE_THREADS;

    %% --- Load and validate master files ---
    masterFiles = dir(fullfile(MASTER_DIR, 'session_master_Sub*_*.mat'));
    if isempty(masterFiles)
        error('No master files found in %s\nRun S04 first.', MASTER_DIR);
    end
    fprintf('Found %d master session file(s).\n\n', numel(masterFiles));

    fprintf('Pre-flight validation...\n');
    valid_sessions = true(numel(masterFiles), 1);
    required_fields = {'meta','stage_intervals','IIS_SOZ','SO_PFC','SO_Thal','SO_SOZ'};
    for iS = 1:numel(masterFiles)
        mpath = fullfile(masterFiles(iS).folder, masterFiles(iS).name);
        if ~isfile(mpath)
            fprintf('  [WARNING] Not found: %s\n', masterFiles(iS).name);
            valid_sessions(iS) = false;
            continue;
        end
        info    = whos('-file', mpath);
        present = {info.name};
        missing = required_fields(~ismember(required_fields, present));
        if ~isempty(missing)
            fprintf('  [WARNING] %s missing: %s\n', masterFiles(iS).name, strjoin(missing,', '));
            valid_sessions(iS) = false;
        end
    end
    masterFiles = masterFiles(valid_sessions);
    fprintf('  %d/%d sessions passed.\n\n', sum(valid_sessions), numel(valid_sessions));

    if isempty(masterFiles)
        error('No valid master files.');
    end

    %% --- Parpool management (optional) ---
    if ENABLE_PARFOR
        ensure_parpool_local(PARFOR_MAX_WORKERS, PARFOR_USE_THREADS);
    end

    t_global = tic;

    %% =========================================================================
    %% MAIN: PER-ORIGIN LOOP
    %% =========================================================================

    for o = 1:numel(ORIGINS)

        origin = ORIGINS{o};
        fprintf('============================================================\n');
        fprintf('ORIGIN: %s\n', origin);
        fprintf('============================================================\n');

        outDir   = fullfile(OUT_BASE, origin);
        ckptDir  = fullfile(outDir, 'checkpoints');
        figDir   = fullfile(outDir, PLOT_DIRNAME);
        if ~exist(outDir,  'dir'), mkdir(outDir);  end
        if ~exist(ckptDir, 'dir'), mkdir(ckptDir); end
        if ~exist(figDir,  'dir'), mkdir(figDir);  end

        outMat   = fullfile(outDir, sprintf('results_permissiveSO_%s.mat', origin));

        diary_file = fullfile(outDir, sprintf('run_log_permissiveSO_%s.txt', origin));
        diary(diary_file); diary on;
        fprintf('[%s] Pre-onset PAC | Origin=%s | %s\n', ...
                datestr(now,'HH:MM:SS'), origin, VERSION);

        %% ======================================================================
        %% RESUME / LOAD EXISTING (SAFE "A")
        %% ======================================================================

        loaded_existing = false;

        perSO_allSO    = table();
        perSO_gvf      = table();
        perSO_gvf2     = table(); % GVfiltered2
        label_summary  = table();
        stats_A_power  = table();
        stats_B_PAC    = table();
        stats_C_preIIS = table(); % placeholder (no feature C)

        if isfile(outMat) && ~FORCE_RECOMPUTE
            fprintf('  [RESUME] Found existing results MAT. Loading...\n');
            S = load(outMat);
            loaded_existing = true;

            if isfield(S,'PARAMS'), PARAMS = S.PARAMS; end %#ok<NASGU>
            if isfield(S,'perSO_allSO'),   perSO_allSO   = S.perSO_allSO; end
            if isfield(S,'perSO_gvf'),     perSO_gvf     = S.perSO_gvf; end
            if isfield(S,'perSO_gvf2'),    perSO_gvf2    = S.perSO_gvf2; end
            if isfield(S,'label_summary'), label_summary = S.label_summary; end
            if isfield(S,'stats_A_power'), stats_A_power = S.stats_A_power; end
            if isfield(S,'stats_B_PAC'),   stats_B_PAC   = S.stats_B_PAC; end
            if isfield(S,'stats_C_preIIS'),stats_C_preIIS= S.stats_C_preIIS; end
        end

        need_compute_all  = FORCE_RECOMPUTE || ~loaded_existing;
        need_compute_gvf2 = FORCE_RECOMPUTE || ~istable(perSO_gvf2) || height(perSO_gvf2) == 0;

        %% ======================================================================
        %% COMPUTE (FULL OR PARTIAL)
        %% ======================================================================

        if need_compute_all
            fprintf('  [COMPUTE] Full recompute required.\n');
        elseif need_compute_gvf2
            fprintf('  [COMPUTE] GVfiltered2 missing/empty — computing GVfiltered2 only.\n');
        else
            fprintf('  [OK] All populations present. Will only ensure CSVs + EMF figures.\n');
        end

        if need_compute_all || need_compute_gvf2

            % ---- Accumulators (session tables) ----
            so_feat_rows_allSO = {};
            so_feat_rows_gvf   = {};
            so_feat_rows_gvf2  = {};
            label_rows         = {};

            %% PER-SESSION LOOP (serial or parallel)
            if ~ENABLE_PARFOR
                for iS = 1:numel(masterFiles)
                    [so_feat_rows_allSO, so_feat_rows_gvf, so_feat_rows_gvf2, label_rows] = ...
                        process_one_session_serial_resume( ...
                            iS, masterFiles, origin, ...
                            so_feat_rows_allSO, so_feat_rows_gvf, so_feat_rows_gvf2, label_rows, ...
                            ckptDir, FORCE_RECOMPUTE, ...
                            PREPROC_DIR, Fs, ...
                            STAGES_RAW, STAGES_ALL, STAGE_LABELS, ...
                            KURTOSIS_MAX, EXCLUDE_IF_KURTOSIS_NAN, ...
                            PRE_ONSET_BEFORE_START_SEC, BASELINE_START_SEC, BASELINE_END_SEC, ...
                            BANDS, BAND_NAMES, N_BANDS, FILT_ORDER, ...
                            SMOOTH_WIN_SEC, SMOOTH_STEP_SEC, ...
                            PAC_PAIRS, N_PAC, ...
                            GAMMA_VALIDATE_PFC, GAMMA_VALIDATE_Thal, GAMMA_VALIDATE_SOZ, ...
                            GAMMA_BAND_HZ, GAMMA_FILT_ORDER, POST_IIS_EXCL_SEC, STATE_WIN_SEC, ...
                            GV2_PM1S_WIN_SEC, ...
                            SO_PROGRESS_INTERVAL, t_global, ...
                            need_compute_all, need_compute_gvf2);
                end
            else
                fprintf('  [PARFOR] Enabled. Checkpoints are NOT used in parfor mode.\n');

                nSess = numel(masterFiles);
                perSess_allSO = cell(nSess, 1);
                perSess_gvf   = cell(nSess, 1);
                perSess_gvf2  = cell(nSess, 1);
                perSess_label = cell(nSess, 1);

                parfor iS = 1:nSess
                    [Ta, Tg, Tg2, Tl] = process_one_session_core_resume( ...
                        iS, masterFiles, origin, ...
                        PREPROC_DIR, Fs, ...
                        STAGES_RAW, STAGES_ALL, STAGE_LABELS, ...
                        KURTOSIS_MAX, EXCLUDE_IF_KURTOSIS_NAN, ...
                        PRE_ONSET_BEFORE_START_SEC, BASELINE_START_SEC, BASELINE_END_SEC, ...
                        BANDS, BAND_NAMES, N_BANDS, FILT_ORDER, ...
                        SMOOTH_WIN_SEC, SMOOTH_STEP_SEC, ...
                        PAC_PAIRS, N_PAC, ...
                        GAMMA_VALIDATE_PFC, GAMMA_VALIDATE_Thal, GAMMA_VALIDATE_SOZ, ...
                        GAMMA_BAND_HZ, GAMMA_FILT_ORDER, POST_IIS_EXCL_SEC, STATE_WIN_SEC, ...
                        GV2_PM1S_WIN_SEC, ...
                        2000, false, [], ...
                        need_compute_all, need_compute_gvf2); %#ok<PFBNS>
                    perSess_allSO{iS} = Ta;
                    perSess_gvf{iS}   = Tg;
                    perSess_gvf2{iS}  = Tg2;
                    perSess_label{iS} = Tl;
                end

                so_feat_rows_allSO = perSess_allSO(:)';
                so_feat_rows_gvf   = perSess_gvf(:)';
                so_feat_rows_gvf2  = perSess_gvf2(:)';
                label_rows         = perSess_label(:)';
            end

            %% CONCATENATE TABLES
            T_allSO_new   = vcat_or_empty(so_feat_rows_allSO);
            T_gvf_new     = vcat_or_empty(so_feat_rows_gvf);
            T_gvf2_new    = vcat_or_empty(so_feat_rows_gvf2);
            T_label_new   = vcat_or_empty(label_rows);

            % Merge into existing structures (safe A behavior)
            if need_compute_all
                perSO_allSO   = T_allSO_new;
                perSO_gvf     = T_gvf_new;
                perSO_gvf2    = T_gvf2_new;
                label_summary = T_label_new;
            else
                % only the gamma-validated population was computed in this run
                if istable(T_gvf2_new) && height(T_gvf2_new) > 0
                    perSO_gvf2 = T_gvf2_new;
                end
                % Label summary: recompute (or keep existing if present)
                if istable(T_label_new) && height(T_label_new) > 0
                    label_summary = T_label_new;
                end
            end

            %% STATISTICS (compute per population from its own table)
            fprintf('\n  Computing statistics for %s...\n', origin);

            featA_cols = cellfun(@(b) sprintf('FeatA_Power_%s', b), BAND_NAMES, 'UniformOutput', false);
            pac_cols   = cellfun(@(p) sprintf('FeatB_PAC_%s_to_%s', p{1}, p{2}), PAC_PAIRS, 'UniformOutput', false);

            stats_A_allSO = run_feature_stats_from_population_table( ...
                perSO_allSO, featA_cols, "FeatureA_Power", STAGE_LABELS, STAGES_ALL, MIN_N_PER_CLASS, "AllSO");
            stats_A_gvf   = run_feature_stats_from_population_table( ...
                perSO_gvf,   featA_cols, "FeatureA_Power", STAGE_LABELS, STAGES_ALL, MIN_N_PER_CLASS, "GVfiltered");
            stats_A_gvf2  = run_feature_stats_from_population_table( ...
                perSO_gvf2,  featA_cols, "FeatureA_Power", STAGE_LABELS, STAGES_ALL, MIN_N_PER_CLASS, "GVfiltered2");
            stats_A_power = vcat_or_empty({stats_A_allSO, stats_A_gvf, stats_A_gvf2});

            stats_B_allSO = run_feature_stats_from_population_table( ...
                perSO_allSO, pac_cols, "FeatureB_PAC", STAGE_LABELS, STAGES_ALL, MIN_N_PER_CLASS, "AllSO");
            stats_B_gvf   = run_feature_stats_from_population_table( ...
                perSO_gvf,   pac_cols, "FeatureB_PAC", STAGE_LABELS, STAGES_ALL, MIN_N_PER_CLASS, "GVfiltered");
            stats_B_gvf2  = run_feature_stats_from_population_table( ...
                perSO_gvf2,  pac_cols, "FeatureB_PAC", STAGE_LABELS, STAGES_ALL, MIN_N_PER_CLASS, "GVfiltered2");
            stats_B_PAC   = vcat_or_empty({stats_B_allSO, stats_B_gvf, stats_B_gvf2});

            stats_C_preIIS = table(); % placeholder (no feature C)

            %% SAVE MAT
            save(outMat, ...
                 'PARAMS', ...
                 'perSO_allSO', 'perSO_gvf', 'perSO_gvf2', ...
                 'label_summary', ...
                 'stats_A_power', 'stats_B_PAC', 'stats_C_preIIS', ...
                 '-v7.3');
            fprintf('  Saved: %s\n', outMat);

            % Clean up checkpoints (serial mode only)
            if ~ENABLE_PARFOR
                ckpt_list = dir(fullfile(ckptDir, 'ckpt_*.mat'));
                for kk = 1:numel(ckpt_list)
                    delete(fullfile(ckptDir, ckpt_list(kk).name));
                end
            end
        end

        %% ======================================================================
        %% ENSURE CSVs (WRITE IF MISSING)
        %% ======================================================================

        ensure_csv(perSO_allSO,   outDir, sprintf('per_SO_features_AllSO_%s.csv',      origin));
        ensure_csv(perSO_gvf,     outDir, sprintf('per_SO_features_GVfiltered_%s.csv', origin));
        ensure_csv(perSO_gvf2,    outDir, sprintf('per_SO_features_GVfiltered2_%s.csv',origin));
        ensure_csv(label_summary, outDir, sprintf('label_summary_%s.csv',              origin));
        ensure_csv(stats_A_power, outDir, sprintf('stats_featureA_power_%s.csv',       origin));
        ensure_csv(stats_B_PAC,   outDir, sprintf('stats_featureB_PAC_%s.csv',         origin));

        if isempty(stats_A_power) || ~istable(stats_A_power) || height(stats_A_power) == 0
            fprintf('  [WARNING] stats_A_power is empty for %s. Check MIN_N_PER_CLASS and available SOs after filtering.\n', origin);
        end

        %% ======================================================================
        %% PLOT PAC HEATMAPS (EMF ONLY) — per origin in its own figures folder
        %% ======================================================================

        if PLOT_ENABLE
            try
                plot_pac_heatmaps_from_stats( ...
                    stats_B_PAC, figDir, origin, ...
                    STAGES_TO_PLOT, STAGE_LABELS, ...
                    GV_FILTERS_TO_PLOT, ...
                    PAC_PAIRS, BAND_NAMES, ...
                    ALPHA_FDR, ALPHA_UNCORR, ...
                    CLIM_MAX, CLIM_SYMMETRIC, ...
                    FIG_FONT, ...
                    TICKLABEL_FONTSIZE, AXISLABEL_FONTSIZE, TITLE_FONTSIZE, ...
                    CBAR_FONTSIZE, CBAR_LABEL_FONTSIZE, ...
                    MARKER_FONTSIZE_FDR, MARKER_FONTSIZE_UNC, ...
                    CBAR_LABEL, COLORMAP_CHOICE, ...
                    EXPORT_EMF);
            catch ME
                fprintf('  [WARNING] Plotting failed for %s: %s\n', origin, ME.message);
            end
        end

        diary off;

    end % origin loop

    fprintf('\nDone (%s). Total elapsed: %.1f min\n', VERSION, toc(t_global)/60);

    %% =========================================================================
    %% LOCAL FUNCTIONS
    %% =========================================================================

    % -------------------------------------------------------------------------
end

function preonset_pac_robustness(cfg)
    %% ============================ CONFIGURATION ============================
    PAC_DIR     = fullfile(cfg.dirs.analysis, 'PreOnset_PAC');            % Part A output
    MASTER_DIR  = cfg.dirs.tables;
    PREPROC_DIR = cfg.dirs.preproc;
    OUT_DIR     = fullfile(cfg.dirs.analysis, 'PreOnset_PAC_robustness');
    ORIGINS     = {'PFC','Thal','SOZ'};
    POP_FIELD   = 'perSO_gvf2';            % gamma-validated population (main analysis)
    MAX_PER_CELL = 0;                     % SOs per day x stage x class (0 = all)
    STAGES_RAW = [0 2 3]; STAGES_ALL = [0 2 3 23]; SNAME = containers.Map({0,2,3,23}, {'Wake','N2','N3','NREM'});
    MIN_N_PER_CLASS = 5;
    Fs = 256; FILT_ORDER = 2; FILTER_PAD_SEC = 4.0;
    SMOOTH_WIN_SEC = 0.5; SMOOTH_STEP_SEC = 0.05;
    BANDS = {'delta',[0.5 4]; 'theta',[4 8]; 'alpha',[8 12]; 'sigma',[12 16]; 'beta',[16 30]; 'lgamma',[30 59]; 'hgamma',[61 119]};
    KEY_SCALE = 1e6;

    % ---- speed / progress settings (do not affect results) ----
    USE_PARALLEL       = true;   % parfor over channel chunks if Parallel Computing Toolbox is available
    N_WORKERS          = [];     % [] = MATLAB default pool size
    BATCH              = 256;    % epochs filtered together (lower it if you run out of memory)
    JOB_SIZE           = 4000;   % max SOs per parallel job (one channel is split into chunks of this size)
    PROGRESS_EVERY_SEC = 30;     % how often the progress line is printed
    RESUME             = true;   % reuse per-day checkpoints from an interrupted run

    if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end
    CK_DIR = fullfile(OUT_DIR, 'checkpoints'); if ~exist(CK_DIR, 'dir'), mkdir(CK_DIR); end
    FINGERPRINT = sprintf('v1.2|%s|%d|%g|%g|%g|%g|%d', POP_FIELD, MAX_PER_CELL, Fs, FILTER_PAD_SEC, SMOOTH_WIN_SEC, SMOOTH_STEP_SEC, FILT_ORDER);
    rng(11);

    % PAC pairs exactly as Part A: phase in delta/theta/alpha, amplitude in any higher band
    PAIRS = zeros(0, 2);
    for i = 1:size(BANDS,1)-1
        for j = i+1:size(BANDS,1)
            if ismember(BANDS{i,1}, {'delta','theta','alpha'}), PAIRS(end+1, :) = [i j]; end %#ok<SAGROW>
        end
    end
    PAIR_NAMES = arrayfun(@(k) sprintf('FeatB_PAC_%s_to_%s', BANDS{PAIRS(k,1),1}, BANDS{PAIRS(k,2),1}), 1:size(PAIRS,1), 'UniformOutput', false);
    nPair = size(PAIRS, 1); nBand = size(BANDS, 1);
    SOS = cell(nBand,1); GG = SOS; nyq = Fs/2;
    for b = 1:nBand
        bf = BANDS{b,2}; if bf(2) >= nyq, bf(2) = nyq * 0.99; end
        [z, p, k] = butter(FILT_ORDER, bf / nyq, 'bandpass'); [SOS{b}, GG{b}] = zp2sos(z, p, k);
    end
    min_epoch_samp = 3 * (2 * FILT_ORDER + 1);

    % constants passed to the PAC worker function
    C = struct('Fs', Fs, 'pad', FILTER_PAD_SEC, 'SOS', {SOS}, 'GG', {GG}, 'PAIRS', PAIRS, ...
               'minEp', min_epoch_samp, 'smWin', SMOOTH_WIN_SEC, 'smStep', SMOOTH_STEP_SEC, 'batch', BATCH);
    C.isPhase = false(1, nBand); C.isPhase(unique(PAIRS(:,1))) = true;   % bands used as phase
    C.isAmp   = false(1, nBand); C.isAmp(unique(PAIRS(:,2)))   = true;   % bands used as amplitude
    C.usedBands = find(C.isPhase | C.isAmp);

    %% ======================= SELECT SOs (per origin) ========================
    SEL = struct(); SELA = struct();
    for o = 1:numel(ORIGINS)
        org = ORIGINS{o};
        f = fullfile(PAC_DIR, org, sprintf('results_permissiveSO_%s.mat', org));
        if ~isfile(f), fprintf('[%s] missing %s\n', org, f); continue; end
        A = load(f, POP_FIELD); T = A.(POP_FIELD); clear A
        T.Subject = string(T.Subject); T.DateTag = string(T.DateTag); T.Stage = double(T.Stage); T.Label = double(T.Permissive_Label);
        nAll = height(T);
        if MAX_PER_CELL > 0      % fixed random draw (same group order and randperm calls)
            [~, ~, j] = unique(T(:, {'Subject','DateTag','Stage','Label'}), 'rows');
            grpRows = accumarray(j, (1:nAll)', [], @(v) {sort(v)});
            keep = false(nAll, 1);
            for u = 1:numel(grpRows)
                ii = grpRows{u};
                if numel(ii) > MAX_PER_CELL, ii = ii(randperm(numel(ii), MAX_PER_CELL)); end
                keep(ii) = true;
            end
            T = T(keep, :);
        end
        SEL.(org) = T;
        dk = T.Subject + "|" + T.DateTag; [uk, ~, jd] = unique(dk);
        SELA.(org) = struct('TR', double(T.SO_TroughTimeSec), 'ST', double(T.SO_StartTimeSec), 'PUB', T{:, PAIR_NAMES}, 'dayKeys', uk, ...
                            'dayRows', {accumarray(jd, (1:height(T))', [numel(uk) 1], @(v) {sort(v)})});
        fprintf('[%s] %s of %s gamma-validated SOs selected\n', org, fmtn(height(T)), fmtn(nAll));
    end
    assert(~isempty(fieldnames(SEL)), 'No PAC result files found.');
    ORG = fieldnames(SEL)';

    % preallocated result arrays
    R = struct(); DIAG = struct();
    for o = ORG
        N = height(SEL.(o{1}));
        R.(o{1}) = struct('PRE', nan(N, nPair), 'BASE', nan(N, nPair), 'NI', zeros(N, 1), 'DONE', false(N, 1), 'ERR', inf(N, 1));
        DIAG.(o{1}) = struct('nAmb', 0, 'nAmbMatched', 0);   % SOs whose trough time is shared by >1 contact
    end

    %% ====================== LIST RECORDING DAYS TO DO =======================
    mfiles = dir(fullfile(MASTER_DIR, 'session_master_Sub*_*.mat'));
    dayList = struct('file', {}, 'subj', {}, 'date', {}, 'rows', {}, 'nSO', {});
    for kf = 1:numel(mfiles)
        mf = fullfile(mfiles(kf).folder, mfiles(kf).name);
        Mm = load(mf, 'meta');
        subj = string(Mm.meta.Subject(1)); dateTag = string(Mm.meta.DateTag(1)); key = subj + "|" + dateTag;
        rows = struct(); nSO = 0;
        for o = ORG
            [tf, loc] = ismember(key, SELA.(o{1}).dayKeys);
            if tf, rows.(o{1}) = SELA.(o{1}).dayRows{loc}; else, rows.(o{1}) = zeros(0, 1); end
            nSO = nSO + numel(rows.(o{1}));
        end
        if nSO > 0, dayList(end+1) = struct('file', mf, 'subj', subj, 'date', dateTag, 'rows', rows, 'nSO', nSO); end %#ok<SAGROW>
    end
    nTot = sum([dayList.nSO]); nDays = numel(dayList);
    fprintf('\n%s SOs to process on %d recording days\n', fmtn(nTot), nDays);

    %% ========================= PARALLEL POOL (optional) =====================
    useParallel = false; q = [];
    if USE_PARALLEL
        try
            pool = gcp('nocreate');
            if isempty(pool)
                if isempty(N_WORKERS), pool = parpool; else, pool = parpool(N_WORKERS); end
            end
            q = parallel.pool.DataQueue; afterEach(q, @progress_tick);
            useParallel = true;
            fprintf('Parallel pool with %d workers\n', pool.NumWorkers);
        catch ME
            fprintf('Parallel pool not available (%s) -> running serially\n', ME.message);
        end
    end
    fprintf('Progress is printed every %d s. Checkpoints: %s\n\n', PROGRESS_EVERY_SEC, CK_DIR);

    %% ============================ DAY LOOP =================================
    progress_tick('init', nTot, PROGRESS_EVERY_SEC);
    tAll = tic;
    for d = 1:nDays
        DL = dayList(d); subj = DL.subj; dateTag = DL.date; tDay = tic;
        ckFile = fullfile(CK_DIR, sprintf('ck_%s_%s.mat', subj, dateTag));

        % ---- resume from checkpoint ----
        if RESUME && isfile(ckFile)
            CK = load(ckFile);
            if isfield(CK, 'fingerprint') && strcmp(CK.fingerprint, FINGERPRINT) && ck_matches(CK, DL.rows, ORG)
                for o = ORG
                    org = o{1}; rr = CK.res.(org).rows;
                    R.(org).PRE(rr, :) = CK.res.(org).pre; R.(org).BASE(rr, :) = CK.res.(org).base;
                    R.(org).NI(rr) = CK.res.(org).ni;      R.(org).DONE(rr) = CK.res.(org).done;
                    DIAG.(org).nAmb = DIAG.(org).nAmb + CK.ckdiag.(org).nAmb; DIAG.(org).nAmbMatched = DIAG.(org).nAmbMatched + CK.ckdiag.(org).nAmbMatched;
                end
                progress_tick('skip', DL.nSO);
                fprintf('[day %d/%d] %s %s: %s SOs taken from checkpoint\n', d, nDays, subj, dateTag, fmtn(DL.nSO));
                continue
            end
        end

        f256 = fullfile(PREPROC_DIR, sprintf('Data_Sub%s_%s%s', subj, dateTag, cfg.files.preproc_suffix));
        if ~isfile(f256)
            fprintf('[day %d/%d] %s %s: 256 Hz file missing -> skipped\n', d, nDays, subj, dateTag);
            progress_tick('skip', DL.nSO); continue
        end
        fprintf('[day %d/%d] %s %s: %s SOs | loading data ...\n', d, nDays, subj, dateTag, fmtn(DL.nSO));

        % ---- master table: only what is needed ----
        orgDay = ORG(cellfun(@(o) ~isempty(DL.rows.(o)), ORG));
        soVars = cellfun(@(o) ['SO_' o], orgDay, 'UniformOutput', false);
        M = load(DL.file, 'IIS_SOZ', soVars{:});
        I = M.IIS_SOZ; I = I(ismember(double(I.Stage), STAGES_RAW), :); iis = sort(double(I.SpikeTimeSec(:)));

        % ---- IIS count + trough -> channel candidates (vectorised) ----
        % Several contacts can have an SO at the same (sample-quantised) trough
        % time, so every contact with a matching trough time becomes a candidate.
        MAP = struct(); nUnmapped = 0; nExtra = 0; AMBROWS = struct();
        for o = orgDay
            org = o{1}; rows = DL.rows.(org); AMBROWS.(org) = zeros(0, 1);
            tr = SELA.(org).TR(rows); st = SELA.(org).ST(rows);
            R.(org).NI(rows) = count_in_vec(iis, tr - 3, st);
            SO = M.(['SO_' org]);
            TK = int64(round(double(SO.Trough_Time_sec) * KEY_SCALE));
            chM = string(SO.GroupName) + "::" + string(SO.ChannelName);
            [uK, ~, jK] = unique(TK); cntK = accumarray(jK, 1);
            [~, ordM] = sort(jK);                                  % stable: master order within a key
            startK = cumsum([1; cntK(1:end-1)]);
            [tf, locU] = ismember(int64(round(tr * KEY_SCALE)), uK);
            nUnmapped = nUnmapped + sum(~tf);
            if ~any(tf), continue; end
            iSel = find(tf); nc = cntK(locU(iSel));
            w = (1:sum(nc))' - repelem(cumsum([0; nc(1:end-1)]), nc);   % 1..nc within each SO
            candM = ordM(repelem(startK(locU(iSel)), nc) + w - 1);
            candR = repelem(rows(iSel), nc);
            [~, ~, gch] = unique(chM(candM));
            [~, keepC] = unique([candR(:), gch(:)], 'rows', 'stable');  % one candidate per SO x contact
            candM = candM(keepC); candR = candR(keepC);
            [uR, ~, jr] = unique(candR); cntR = accumarray(jr, 1);
            AMBROWS.(org) = uR(cntR > 1);
            nExtra = nExtra + numel(candR) - numel(uR);
            gN = string(SO.GroupName(candM)); cN = string(SO.ChannelName(candM));
            [~, ~, jk] = unique(gN + "::" + cN);
            first = accumarray(jk, (1:numel(jk))', [], @min);
            MAP.(org) = struct('grp', gN(first), 'ch', cN(first), 'rows', {accumarray(jk, candR(:), [], @(v) {v})});
        end
        clear M I SO
        if nUnmapped > 0, progress_tick('skip', nUnmapped); end
        if nExtra > 0, progress_tick('total', nExtra); end      % extra PAC computations for shared trough times

        % ---- 256 Hz file: load only the channel groups that are needed ----
        fileVars = who('-file', f256); needV = {};
        for o = fieldnames(MAP)'
            if strcmp(o{1}, 'PFC')
                needV = [needV, {'EEGChannelsData', 'EEGChannelsName'}]; %#ok<AGROW>
            else
                cand = fileVars(endsWith(fileVars, 'ChannelsData') & ~strcmp(fileVars, 'EEGChannelsData'));
                hit = cand(ismember(lower(erase(cand, 'ChannelsData')), cellstr(lower(unique(MAP.(o{1}).grp)))));
                needV = [needV, hit(:)', strrep(hit(:)', 'Data', 'Name')]; %#ok<AGROW>
            end
        end
        needV = fileVars(ismember(fileVars, needV));
        if isempty(needV), D = struct(); else, D = load(f256, needV{:}); end
        tLoad = toc(tDay);

        % ---- build jobs: one channel, split into time-ordered chunks of JOB_SIZE SOs ----
        Jorg = zeros(1, 0); Jrows = {}; Jx = {}; Joff = zeros(1, 0); Jn = zeros(1, 0); Jtr = {}; Jst = {}; nNoSig = 0;
        for o = fieldnames(MAP)'
            org = o{1}; oi = find(strcmp(ORG, org)); Mp = MAP.(org);
            for c = 1:numel(Mp.grp)
                rr = Mp.rows{c};
                x = extract_channel_signal_B(D, org, char(Mp.grp(c)), char(Mp.ch(c)));
                if isempty(x), nNoSig = nNoSig + numel(rr); continue; end
                x = double(x(:)); n = numel(x);
                [trc, ordr] = sort(SELA.(org).TR(rr)); rr = rr(ordr); stc = SELA.(org).ST(rr);
                for s0 = 1:JOB_SIZE:numel(rr)
                    s = s0:min(s0 + JOB_SIZE - 1, numel(rr));
                    % segment covering all epochs of this chunk (same arithmetic as the epoch limits)
                    lo = max(1, round((min(trc(s)) - 3 - FILTER_PAD_SEC) * Fs) + 1);
                    hi = min(n, round((max(stc(s)) + FILTER_PAD_SEC) * Fs) + 1);
                    if ~(isfinite(lo) && isfinite(hi)) || hi < lo, lo = 1; hi = 0; end
                    Jorg(end+1) = oi; Jrows{end+1} = rr(s); Jx{end+1} = x(lo:hi); Joff(end+1) = lo - 1; %#ok<SAGROW>
                    Jn(end+1) = n; Jtr{end+1} = trc(s); Jst{end+1} = stc(s); %#ok<SAGROW>
                end
            end
        end
        clear D x
        if nNoSig > 0, progress_tick('skip', nNoSig); end

        % largest jobs first (better load balance in parfor)
        [~, ordJ] = sort(cellfun(@numel, Jrows), 'descend');
        Jorg = Jorg(ordJ); Jrows = Jrows(ordJ); Jx = Jx(ordJ); Joff = Joff(ordJ); Jn = Jn(ordJ); Jtr = Jtr(ordJ); Jst = Jst(ordJ);
        nJ = numel(Jrows); PREc = cell(1, nJ); BASEc = cell(1, nJ);
        fprintf('    data loaded in %.1f min | %s SOs on %d channel chunks -> computing PAC ...\n', ...
            tLoad/60, fmtn(sum(cellfun(@numel, Jrows))), nJ);

        % ---- PAC ----
        ranPar = false;
        if useParallel && nJ > 1
            try
                parfor j = 1:nJ
                    [PREc{j}, BASEc{j}] = pac_chunk(Jx{j}, Joff(j), Jn(j), Jtr{j}, Jst{j}, C, q);
                end
                ranPar = true;
            catch ME
                fprintf('    parfor failed (%s) -> switching to serial for the rest of the run\n', ME.message);
                useParallel = false;
            end
        end
        if ~ranPar
            for j = 1:nJ
                [PREc{j}, BASEc{j}] = pac_chunk(Jx{j}, Joff(j), Jn(j), Jtr{j}, Jst{j}, C, []);
            end
        end
        clear Jx

        % ---- store + checkpoint ----
        % for SOs with several candidate contacts keep the one that reproduces the published values
        for j = 1:nJ
            org = ORG{Jorg(j)}; rr = Jrows{j};
            err = cand_err(PREc{j} - BASEc{j}, SELA.(org).PUB(rr, :));
            take = ~R.(org).DONE(rr) | err < R.(org).ERR(rr);
            rt = rr(take);
            R.(org).PRE(rt, :) = PREc{j}(take, :); R.(org).BASE(rt, :) = BASEc{j}(take, :);
            R.(org).DONE(rt) = true; R.(org).ERR(rt) = err(take);
        end
        res = struct(); diagDay = struct();
        for o = ORG
            org = o{1}; diagDay.(org) = struct('nAmb', 0, 'nAmbMatched', 0);
            if isfield(AMBROWS, org) && ~isempty(AMBROWS.(org))
                diagDay.(org).nAmb = numel(AMBROWS.(org));
                diagDay.(org).nAmbMatched = sum(R.(org).ERR(AMBROWS.(org)) < 1e-9);
                DIAG.(org).nAmb = DIAG.(org).nAmb + diagDay.(org).nAmb;
                DIAG.(org).nAmbMatched = DIAG.(org).nAmbMatched + diagDay.(org).nAmbMatched;
            end
        end
        for o = ORG
            org = o{1}; rr = DL.rows.(org);
            res.(org) = struct('rows', rr, 'done', R.(org).DONE(rr), 'pre', R.(org).PRE(rr, :), ...
                               'base', R.(org).BASE(rr, :), 'ni', R.(org).NI(rr));
        end
        ckdiag = diagDay; fingerprint = FINGERPRINT; save(ckFile, 'res', 'ckdiag', 'fingerprint', '-v7');
        fprintf('[day %d/%d] %s %s done in %.1f min (load %.1f, PAC %.1f) | total elapsed %s\n', d, nDays, subj, dateTag, ...
            toc(tDay)/60, tLoad/60, (toc(tDay) - tLoad)/60, fmt_dur(toc(tAll)));
        progress_tick('force');
    end
    fprintf('\nPAC computation finished in %s\n\n', fmt_dur(toc(tAll)));

    %% ======================== ASSEMBLE + STATISTICS ========================
    fprintf('Statistics ...\n');
    STATS = {}; SUMR = {}; VAL = {};
    ANALYSES = {'A0_published_pre_minus_base','A1_recomputed_pre_minus_base','A2_raw_preonset_MVL', ...
                'A3_baseline_MVL_only','A4_IISfree_pre_minus_base','A5_IISfree_raw_preonset_MVL'};
    for o = ORG
        origin = o{1}; idx = find(R.(origin).DONE);
        if isempty(idx), continue; end
        Tt = SEL.(origin)(idx, :);
        PRE = R.(origin).PRE(idx, :); BASE = R.(origin).BASE(idx, :); NI = R.(origin).NI(idx);
        PUB = Tt{:, PAIR_NAMES};
        DIF = PRE - BASE;
        ok = isfinite(DIF) & isfinite(PUB);
        VAL(end+1, :) = {origin, sum(ok(:)), corr(DIF(ok), PUB(ok)), max(abs(DIF(ok) - PUB(ok))), 100*mean(abs(DIF(ok) - PUB(ok)) < 1e-9)}; %#ok<SAGROW>
        free = NI == 0;
        fprintf('  saving per-SO file for %s (%s SOs) ...\n', origin, fmtn(numel(idx)));
        save(fullfile(OUT_DIR, sprintf('perSO_PAC_%s.mat', origin)), 'Tt', 'PRE', 'BASE', 'NI', 'PAIR_NAMES', '-v7.3', '-nocompression');
        allT = true(size(free));
        data = {PUB, DIF, PRE, BASE, DIF, PRE}; subset = {allT, allT, allT, allT, free, free};
        for a = 1:numel(ANALYSES)
            S = feature_stats(Tt(subset{a}, :), data{a}(subset{a}, :), PAIR_NAMES, STAGES_ALL, MIN_N_PER_CLASS);
            for i = 1:size(S, 1)
                STATS(end+1, :) = [{origin, ANALYSES{a}, SNAME(S{i,1})}, S(i, 2:end)]; %#ok<SAGROW>
            end
        end
        SUMR(end+1, :) = {origin, numel(free), sum(free), 100*mean(free), sum(Tt.Label == 1 & ~free), sum(Tt.Label == 0 & ~free)}; %#ok<SAGROW>
    end
    TS = cell2table(STATS, 'VariableNames', {'Origin','Analysis','Stage','PAC_Feature','N_Days','MeanDiff','T','df','P','Q_FDR','CohensD'});
    writetable(TS, fullfile(OUT_DIR, 'OriginLevel_Stats.csv'));
    TV = cell2table(VAL, 'VariableNames', {'Origin','N_Values','Corr_Recomputed_vs_Published','MaxAbsDiff','Pct_Identical'});
    TSU = cell2table(SUMR, 'VariableNames', {'Origin','N_SOs','N_IISfree','Pct_IISfree','N_Permissive_withIIS','N_NonPermissive_withIIS'});
    writetable(TV, fullfile(OUT_DIR, 'Validation.csv')); writetable(TSU, fullfile(OUT_DIR, 'Summary.csv'));

    %% ============================== FIGURES ================================
    fprintf('Figures ...\n');
    showA = {'A1_recomputed_pre_minus_base','A2_raw_preonset_MVL','A3_baseline_MVL_only','A4_IISfree_pre_minus_base'};
    showT = {'Baseline-corrected (manuscript)','Raw pre-onset MVL','Baseline MVL only','IIS-free SOs, baseline-corrected'};
    ph = {'delta','theta','alpha'}; am = BANDS(:,1)';
    for o = ORG
        fig = figure('Color','w','Visible','off','Position',[50 50 1300 620]);
        tl = tiledlayout(fig, 2, numel(showA), 'TileSpacing','compact','Padding','compact');
        for sgi = 1:2
            sg = {'NREM','Wake'}; sg = sg{sgi};
            for a = 1:numel(showA)
                ax = nexttile(tl); qq = strcmp(TS.Origin, o{1}) & strcmp(TS.Analysis, showA{a}) & strcmp(TS.Stage, sg);
                Mx = nan(3, numel(am)); Sx = false(3, numel(am));
                for i = find(qq)'
                    nm = erase(TS.PAC_Feature{i}, 'FeatB_PAC_'); pp = split(nm, '_to_');
                    r = find(strcmp(ph, pp{1})); c = find(strcmp(am, pp{2}));
                    if ~isempty(r) && ~isempty(c), Mx(r,c) = TS.T(i); Sx(r,c) = TS.Q_FDR(i) < 0.05; end
                end
                imagesc(ax, Mx, 'AlphaData', isfinite(Mx)); caxis(ax, [-6 6]); colormap(ax, redblue(256)); set(ax, 'YDir', 'normal');
                [rr, cc] = find(Sx); text(ax, cc, rr, '*', 'HorizontalAlignment', 'center', 'FontSize', 16, 'Color', 'k');
                set(ax, 'XTick', 1:numel(am), 'XTickLabel', am, 'YTick', 1:3, 'YTickLabel', ph);
                title(ax, sprintf('%s | %s', sg, showT{a}), 'FontSize', 9);
            end
        end
        cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = 't (permissive - non-permissive, day level)';
        title(tl, sprintf('%s: pre-onset PAC robustness (gamma-validated SOs; * FDR < 0.05)', o{1}));
        exportgraphics(fig, fullfile(OUT_DIR, sprintf('Heatmaps_%s.png', o{1})), 'Resolution', 300);
        print(fig, fullfile(OUT_DIR, sprintf('Heatmaps_%s.svg', o{1})), '-dsvg', '-vector'); close(fig);
    end

    %% ============================== REPORT =================================
    L = {sprintf('Pre-onset PAC robustness  (%s)', char(datetime('now'))), repmat('=',1,70)};
    for i = 1:height(TV)
        L{end+1} = sprintf('VALIDATION %s: recomputed vs published r = %.6f, max |diff| = %.3g, identical %.1f%% of %d values', ...
            TV.Origin{i}, TV.Corr_Recomputed_vs_Published(i), TV.MaxAbsDiff(i), TV.Pct_Identical(i), TV.N_Values(i)); %#ok<SAGROW>
    end
    for o = ORG
        L{end+1} = sprintf('CHANNEL ASSIGNMENT %s: %d SOs had a trough time shared by >1 contact; %d of them matched the published values exactly after choosing the contact', ...
            o{1}, DIAG.(o{1}).nAmb, DIAG.(o{1}).nAmbMatched); %#ok<SAGROW>
    end
    for i = 1:height(TSU)
        L{end+1} = sprintf('%s: %d SOs analysed, %d (%.1f%%) IIS-free in baseline+pre-onset windows', TSU.Origin{i}, TSU.N_SOs(i), ...
            TSU.N_IISfree(i), TSU.Pct_IISfree(i)); %#ok<SAGROW>
    end
    L{end+1} = sprintf('Number of FDR-significant PAC features (of %d) per origin x state x analysis:', nPair);
    for o = ORG
        for sg = {'Wake','N2','N3','NREM'}
            line = sprintf('  %-4s %-4s', o{1}, sg{1});
            for a = 1:numel(ANALYSES)
                qq = strcmp(TS.Origin, o{1}) & strcmp(TS.Stage, sg{1}) & strcmp(TS.Analysis, ANALYSES{a});
                line = [line sprintf(' | %s %2d', strrep(ANALYSES{a}(1:2), '_', ''), sum(TS.Q_FDR(qq) < 0.05))]; %#ok<AGROW>
            end
            L{end+1} = line; %#ok<SAGROW>
        end
    end
    fid = fopen(fullfile(OUT_DIR, 'PAC_robustness_report.txt'), 'w'); fprintf(fid, '%s\n', L{:}); fclose(fid);
    fprintf('%s\n', L{:});

    %% ========================================================================
end

%% =======================================================================
%% Local functions
%% =======================================================================

function ensure_parpool_local(maxWorkers, useThreads)
    if maxWorkers < 1
        return;
    end
    p = gcp('nocreate');
    if isempty(p)
        if useThreads
            try
                parpool('threads', maxWorkers);
            catch
                parpool('local', maxWorkers);
            end
        else
            parpool('local', maxWorkers);
        end
    else
        if p.NumWorkers > maxWorkers
            fprintf('  [PARFOR] Pool already open with %d workers; cap requested=%d. Consider restarting MATLAB.\n', ...
                p.NumWorkers, maxWorkers);
        end
    end
end

% -------------------------------------------------------------------------
function ensure_csv(T, dir_path, filename)
% Write CSV only if missing; preserves existing outputs during resume.
    outPath = fullfile(dir_path, filename);
    if isfile(outPath)
        return;
    end
    if isempty(T) || ~istable(T) || height(T) == 0
        return;
    end
    writetable(T, outPath);
    fprintf('  CSV written: %s\n', outPath);
end

% -------------------------------------------------------------------------
function [so_feat_rows_allSO, so_feat_rows_gvf, so_feat_rows_gvf2, label_rows] = ...
    process_one_session_serial_resume( ...
    iS, masterFiles, origin, ...
    so_feat_rows_allSO, so_feat_rows_gvf, so_feat_rows_gvf2, label_rows, ...
    ckptDir, FORCE_RECOMPUTE, ...
    PREPROC_DIR, Fs, ...
    STAGES_RAW, STAGES_ALL, STAGE_LABELS, ...
    KURTOSIS_MAX, EXCLUDE_IF_KURTOSIS_NAN, ...
    PRE_ONSET_BEFORE_START_SEC, BASELINE_START_SEC, BASELINE_END_SEC, ...
    BANDS, BAND_NAMES, N_BANDS, FILT_ORDER, ...
    SMOOTH_WIN_SEC, SMOOTH_STEP_SEC, ...
    PAC_PAIRS, N_PAC, ...
    GAMMA_VALIDATE_PFC, GAMMA_VALIDATE_Thal, GAMMA_VALIDATE_SOZ, ...
    GAMMA_BAND_HZ, GAMMA_FILT_ORDER, POST_IIS_EXCL_SEC, STATE_WIN_SEC, ...
    GV2_PM1S_WIN_SEC, ...
    SO_PROGRESS_INTERVAL, t_global, ...
    need_compute_all, need_compute_gvf2)

    ckpt_file = fullfile(ckptDir, sprintf('ckpt_%02d.mat', iS));
    if isfile(ckpt_file) && ~FORCE_RECOMPUTE
        fprintf('  [CKPT] Session %d: loading checkpoint.\n', iS);
        C = load(ckpt_file);
        if isfield(C,'feat_rows_allSO_s')
            so_feat_rows_allSO = [so_feat_rows_allSO, C.feat_rows_allSO_s]; %#ok<AGROW>
        end
        if isfield(C,'feat_rows_gvf_s')
            so_feat_rows_gvf   = [so_feat_rows_gvf,   C.feat_rows_gvf_s];   %#ok<AGROW>
        end
        if isfield(C,'feat_rows_gvf2_s')
            so_feat_rows_gvf2  = [so_feat_rows_gvf2,  C.feat_rows_gvf2_s];  %#ok<AGROW>
        end
        if isfield(C,'label_rows_s')
            label_rows         = [label_rows,          C.label_rows_s];      %#ok<AGROW>
        end
        return;
    end

    [Ta, Tg, Tg2, Tl] = process_one_session_core_resume( ...
        iS, masterFiles, origin, ...
        PREPROC_DIR, Fs, ...
        STAGES_RAW, STAGES_ALL, STAGE_LABELS, ...
        KURTOSIS_MAX, EXCLUDE_IF_KURTOSIS_NAN, ...
        PRE_ONSET_BEFORE_START_SEC, BASELINE_START_SEC, BASELINE_END_SEC, ...
        BANDS, BAND_NAMES, N_BANDS, FILT_ORDER, ...
        SMOOTH_WIN_SEC, SMOOTH_STEP_SEC, ...
        PAC_PAIRS, N_PAC, ...
        GAMMA_VALIDATE_PFC, GAMMA_VALIDATE_Thal, GAMMA_VALIDATE_SOZ, ...
        GAMMA_BAND_HZ, GAMMA_FILT_ORDER, POST_IIS_EXCL_SEC, STATE_WIN_SEC, ...
        GV2_PM1S_WIN_SEC, ...
        SO_PROGRESS_INTERVAL, true, t_global, ...
        need_compute_all, need_compute_gvf2);

    feat_rows_allSO_s = {};
    feat_rows_gvf_s   = {};
    feat_rows_gvf2_s  = {};
    label_rows_s      = {};

    if need_compute_all
        if istable(Ta) && height(Ta)>0, feat_rows_allSO_s{end+1} = Ta; end %#ok<AGROW>
        if istable(Tg) && height(Tg)>0, feat_rows_gvf_s{end+1}   = Tg; end %#ok<AGROW>
    end
    if need_compute_gvf2
        if istable(Tg2) && height(Tg2)>0, feat_rows_gvf2_s{end+1} = Tg2; end %#ok<AGROW>
    end
    if istable(Tl) && height(Tl)>0, label_rows_s{end+1} = Tl; end %#ok<AGROW>

    save_checkpoint_resume(ckpt_file, feat_rows_allSO_s, feat_rows_gvf_s, feat_rows_gvf2_s, label_rows_s);

    so_feat_rows_allSO = [so_feat_rows_allSO, feat_rows_allSO_s]; %#ok<AGROW>
    so_feat_rows_gvf   = [so_feat_rows_gvf,   feat_rows_gvf_s];   %#ok<AGROW>
    so_feat_rows_gvf2  = [so_feat_rows_gvf2,  feat_rows_gvf2_s];  %#ok<AGROW>
    label_rows         = [label_rows,          label_rows_s];      %#ok<AGROW>
end

% -------------------------------------------------------------------------
function [T_allSO, T_gvf, T_gvf2, T_label] = process_one_session_core_resume( ...
    iS, masterFiles, origin, ...
    PREPROC_DIR, Fs, ...
    STAGES_RAW, STAGES_ALL, STAGE_LABELS, ...
    KURTOSIS_MAX, EXCLUDE_IF_KURTOSIS_NAN, ...
    PRE_ONSET_BEFORE_START_SEC, BASELINE_START_SEC, BASELINE_END_SEC, ...
    BANDS, BAND_NAMES, N_BANDS, FILT_ORDER, ...
    SMOOTH_WIN_SEC, SMOOTH_STEP_SEC, ...
    PAC_PAIRS, N_PAC, ...
    GAMMA_VALIDATE_PFC, GAMMA_VALIDATE_Thal, GAMMA_VALIDATE_SOZ, ...
    GAMMA_BAND_HZ, GAMMA_FILT_ORDER, POST_IIS_EXCL_SEC, STATE_WIN_SEC, ...
    GV2_PM1S_WIN_SEC, ...
    SO_PROGRESS_INTERVAL, do_print, t_global, ...
    need_compute_all, need_compute_gvf2)

    T_allSO = table();
    T_gvf   = table();
    T_gvf2  = table();
    T_label = table();

    %% ---- Load master file ----
    Mpath = fullfile(masterFiles(iS).folder, masterFiles(iS).name);
    M = load(Mpath, 'meta','stage_intervals','IIS_SOZ','SO_PFC','SO_Thal','SO_SOZ');

    subj    = char(M.meta.Subject(1));
    dateTag = char(M.meta.DateTag(1));

    if do_print && ~isempty(t_global)
        fprintf('\n[%s] Session %d/%d | Sub%s %s | %.1f min elapsed\n', ...
            datestr(now,'HH:MM:SS'), iS, numel(masterFiles), ...
            subj, dateTag, toc(t_global)/60);
    end

    %% ---- Extract SO and IIS tables for this origin ----
    SO  = pick_origin_SO_table(M, origin);
    IIS = M.IIS_SOZ;

    %% ---- Validate required SO fields ----
    required_SO_cols = {'Start_Time_sec','End_Time_sec','Trough_Time_sec','ZeroCross_Time_sec', ...
                        'Peak_Time_sec','Duration_sec','Stage', ...
                        'Peak_to_Peak_uV','ChannelName','GroupName','Waveform_Kurtosis'};
    if isempty(SO) || height(SO) == 0
        if do_print, fprintf('  [SKIP] SO_%s empty.\n', origin); end
        return;
    end
    missing_cols = required_SO_cols(~ismember(required_SO_cols, SO.Properties.VariableNames));
    if ~isempty(missing_cols)
        if do_print
            fprintf('  [SKIP] SO_%s missing columns: %s\n', origin, strjoin(missing_cols,', '));
        end
        return;
    end
    if isempty(IIS) || height(IIS) == 0
        if do_print, fprintf('  [SKIP] IIS_SOZ empty.\n'); end
        return;
    end

    %% ---- Restrict to analysis stages (exclude REM) ----
    SO  = SO( ismember(double(SO.Stage),  STAGES_RAW), :);
    IIS = IIS(ismember(double(IIS.Stage), STAGES_RAW), :);

    if height(SO) == 0 || height(IIS) == 0
        if do_print, fprintf('  [SKIP] No events after REM exclusion.\n'); end
        return;
    end

    %% ---- Kurtosis exclusion ----
    k = double(SO.Waveform_Kurtosis);
    if EXCLUDE_IF_KURTOSIS_NAN
        k_mask = isfinite(k) & (k <= KURTOSIS_MAX);
    else
        k_mask = (~isfinite(k)) | (k <= KURTOSIS_MAX);
    end
    n_before = height(SO);
    SO = SO(k_mask, :);
    if do_print
        fprintf('  Kurtosis filter: kept %d/%d SOs (max=%.2f, NaN_exclude=%d)\n', ...
            height(SO), n_before, KURTOSIS_MAX, EXCLUDE_IF_KURTOSIS_NAN);
    end
    if height(SO) == 0
        if do_print, fprintf('  [SKIP] No SOs after kurtosis exclusion.\n'); end
        return;
    end

    %% ---- IIS times sorted once ----
    iis_times_all = double(IIS.SpikeTimeSec(:));
    if ~issorted(iis_times_all)
        iis_times_all = sort(iis_times_all);
    end

    %% ---- Check data file availability (load ONCE for both GV and features) ----
    % The signal file is loaded once for gamma validation and PAC.
    cfgNames  = config_study();     % file naming
    data_file = fullfile(PREPROC_DIR, sprintf('Data_Sub%s_%s%s', ...
        subj, dateTag, cfgNames.files.preproc_suffix));
    data_available = isfile(data_file);

    if data_available
        if do_print, fprintf('  Loading data file...\n'); end
        D = load(data_file);
    else
        if do_print
            fprintf('  [WARNING] Preprocessed data not found — Features A/B + GV skipped.\n');
        end
        D = struct();
    end

    %% ---- Gamma validation masks (one-sided + two-sided) ----
    switch origin
        case 'PFC',  apply_gv = GAMMA_VALIDATE_PFC;
        case 'Thal', apply_gv = GAMMA_VALIDATE_Thal;
        case 'SOZ',  apply_gv = GAMMA_VALIDATE_SOZ;
        otherwise,   apply_gv = false;
    end

    % Gamma-power cache shared by both validators (key: group::channel).
    gamma_cache = containers.Map('KeyType','char','ValueType','any');

    % GVfiltered (one-sided after IIS) -- only needed if computing all
    if need_compute_all
        [so_gv_mask_after, ~] = gamma_validate_SOs_local_after( ...
            D, origin, SO, iis_times_all, ...
            Fs, GAMMA_BAND_HZ, GAMMA_FILT_ORDER, ...
            POST_IIS_EXCL_SEC, STATE_WIN_SEC, apply_gv && data_available, gamma_cache);
    else
        so_gv_mask_after = true(height(SO),1);
    end

    % GVfiltered2 (two-sided ±1s) -- only needed if computing gvf2
    if need_compute_gvf2
        [so_gv_mask_pm1s, ~] = gamma_validate_SOs_local_pm1s( ...
            D, origin, SO, iis_times_all, ...
            Fs, GAMMA_BAND_HZ, GAMMA_FILT_ORDER, ...
            GV2_PM1S_WIN_SEC, STATE_WIN_SEC, apply_gv && data_available, gamma_cache);
    else
        so_gv_mask_pm1s = true(height(SO),1);
    end

    % D is kept alive here — reused below for feature extraction

    %% ---- Build per-SO label arrays (fast pass, no signal needed) ----
    n_SO = height(SO);

    feat_A_all       = nan(n_SO, N_BANDS);
    feat_B_all       = nan(n_SO, N_PAC);

    perm_label_allSO = nan(n_SO, 1);
    perm_label_gvf   = nan(n_SO, 1);
    perm_label_gvf2  = nan(n_SO, 1);

    smooth_win_samp  = max(round(SMOOTH_WIN_SEC  * Fs), 1);
    smooth_step_samp = max(round(SMOOTH_STEP_SEC * Fs), 1);
    FILTER_PAD_SEC   = 4.0;

    % Pre-pass: labelling (uses only IIS times, no signal)
    so_start_all = double(SO.Start_Time_sec);
    so_end_all   = double(SO.End_Time_sec);

    for iSO = 1:n_SO
        n_iis_in_so = count_in_interval_sorted( ...
            iis_times_all, so_start_all(iSO), so_end_all(iSO), true, true);

        perm_label_allSO(iSO) = double(n_iis_in_so >= 1);

        if need_compute_all
            if so_gv_mask_after(iSO)
                perm_label_gvf(iSO) = perm_label_allSO(iSO);
            else
                perm_label_gvf(iSO) = NaN;
            end
        end

        if need_compute_gvf2
            if so_gv_mask_pm1s(iSO)
                perm_label_gvf2(iSO) = perm_label_allSO(iSO);
            else
                perm_label_gvf2(iSO) = NaN;
            end
        end
    end

    if do_print
        fprintf('  Labels done. Starting feature extraction for %d SOs...\n', n_SO);
    end

    %% ---- Feature extraction: grouped by channel (free per channel) ----
    if data_available && (need_compute_all || need_compute_gvf2)

        % Band-pass filter coefficients, computed once per session.
        band_sos = cell(N_BANDS, 1);
        band_g   = cell(N_BANDS, 1);
        nyq = Fs / 2;
        for ib = 1:N_BANDS
            bfreq = BANDS.(BAND_NAMES{ib});
            bfreq_safe = bfreq;
            if bfreq_safe(2) >= nyq,     bfreq_safe(2) = nyq * 0.99; end
            if bfreq_safe(1) >= bfreq_safe(2)
                band_sos{ib} = [];
                band_g{ib}   = [];
            else
                min_len = 3 * (2 * FILT_ORDER + 1);
                if min_len > 0  % placeholder check; actual check per SO epoch below
                    [z, p_b, kb]   = butter(FILT_ORDER, bfreq_safe / nyq, 'bandpass');
                    [s, gval]      = zp2sos(z, p_b, kb);
                    band_sos{ib}   = s;
                    band_g{ib}     = gval;
                end
            end
        end
        min_epoch_samp = 3 * (2 * FILT_ORDER + 1);  % same threshold used in bandpass_filtfilt

        % PAC pair indices and required bands, computed once per session.
        pac_phase_idx = zeros(N_PAC, 1);
        pac_amp_idx   = zeros(N_PAC, 1);
        for ip = 1:N_PAC
            pac_phase_idx(ip) = find(strcmp(BAND_NAMES, PAC_PAIRS{ip}{1}), 1);
            pac_amp_idx(ip)   = find(strcmp(BAND_NAMES, PAC_PAIRS{ip}{2}), 1);
        end
        phase_needed = false(N_BANDS, 1);
        amp_needed   = false(N_BANDS, 1);
        for ip = 1:N_PAC
            phase_needed(pac_phase_idx(ip)) = true;
            amp_needed(pac_amp_idx(ip))     = true;
        end

        ch_names_so  = string(SO.ChannelName);
        grp_names_so = string(SO.GroupName);
        cache_keys   = strcat(grp_names_so, '::', ch_names_so);
        unique_keys  = unique(cache_keys, 'stable');

        n_processed = 0;   % progress print counter

        for uk = 1:numel(unique_keys)
            ck = unique_keys(uk);
            so_idx_ch = find(cache_keys == ck);

            parts    = strsplit(char(ck), '::');
            grp_name = char(parts{1});
            ch_name  = char(parts{2});
            x_full = extract_channel_signal(D, origin, grp_name, ch_name);
            if isempty(x_full)
                n_processed = n_processed + numel(so_idx_ch);
                continue;
            end
            x_full  = double(x_full(:));
            n_samp  = numel(x_full);

            for ki = 1:numel(so_idx_ch)
                iSO = so_idx_ch(ki);

                so_start  = so_start_all(iSO);
                so_trough = double(SO.Trough_Time_sec(iSO));

                pre_win_start_sec  = so_trough + BASELINE_END_SEC;   % trough -2 s
                pre_win_end_sec    = so_start;
                
                base_win_start_sec = so_trough + BASELINE_START_SEC; % trough -3 s
                base_win_end_sec   = so_trough + BASELINE_END_SEC;   % trough -2 s

                if pre_win_start_sec < 0 || base_win_start_sec < 0
                    continue;
                end

                pre_s1  = max(1, round(pre_win_start_sec  * Fs) + 1);
                pre_s2  = min(n_samp, round(pre_win_end_sec    * Fs) + 1);
                base_s1 = max(1, round(base_win_start_sec * Fs) + 1);
                base_s2 = min(n_samp, round(base_win_end_sec   * Fs) + 1);

                epoch_s1 = max(1, round((base_win_start_sec - FILTER_PAD_SEC) * Fs) + 1);
                epoch_s2 = min(n_samp, round((pre_win_end_sec   + FILTER_PAD_SEC) * Fs) + 1);

                if (epoch_s2 - epoch_s1) < round(2 * Fs)
                    continue;
                end

                x_epoch = x_full(epoch_s1 : epoch_s2);
                x_epoch(~isfinite(x_epoch)) = 0;

                pre_loc1  = pre_s1  - epoch_s1 + 1;
                pre_loc2  = pre_s2  - epoch_s1 + 1;
                base_loc1 = base_s1 - epoch_s1 + 1;
                base_loc2 = base_s2 - epoch_s1 + 1;

                if pre_loc1 < 1  || pre_loc2 > numel(x_epoch) || ...
                   base_loc1 < 1 || base_loc2 > numel(x_epoch) || ...
                   pre_loc1 >= pre_loc2 || base_loc1 >= base_loc2
                    continue;
                end

                n_epoch = numel(x_epoch);
                starts  = 1 : smooth_step_samp : (n_epoch - smooth_win_samp + 1);
                if isempty(starts)
                    n_smooth = 1;
                else
                    n_smooth = numel(starts);
                end
                t_smooth = linspace(0, n_epoch/Fs, n_smooth);

                t_pre1  = (pre_loc1  - 1) / Fs;
                t_pre2  = (pre_loc2  - 1) / Fs;
                t_base1 = (base_loc1 - 1) / Fs;
                t_base2 = (base_loc2 - 1) / Fs;

                pre_idx  = t_smooth >= t_pre1  & t_smooth <= t_pre2;
                base_idx = t_smooth >= t_base1 & t_smooth <= t_base2;

                %% Feature A + shared band filtering for Feature B
                % One Hilbert transform per band gives the power (Feature A), the PAC
                % phase (angle) and the PAC amplitude (abs); the phase phasor is
                % precomputed per phase band.
                band_cphase = cell(N_BANDS, 1);   % exp(1i*phase) for phase bands
                band_amp    = cell(N_BANDS, 1);   % abs(analytic) for amp bands

                for ib = 1:N_BANDS
                    if isempty(band_sos{ib}) || n_epoch < min_epoch_samp
                        continue;
                    end
                    x_filt = filtfilt(band_sos{ib}, band_g{ib}, x_epoch);

                    h     = hilbert(x_filt);   % single analytic signal
                    abs_h = abs(h);            % reused by Feature A and PAC amp

                    %% Feature A (band power ratio, pre vs baseline)
                    env        = abs_h .^ 2;
                    env_smooth = sliding_mean(env, smooth_win_samp, smooth_step_samp);

                    if ~any(pre_idx) || ~any(base_idx), continue; end

                    base_mean = mean(env_smooth(base_idx), 'omitnan');
                    if ~isfinite(base_mean) || base_mean <= 0, continue; end

                    pre_mean = mean(env_smooth(pre_idx), 'omitnan');
                    feat_A_all(iSO, ib) = 100 * (pre_mean - base_mean) / base_mean;

                    %% PAC phase / amplitude from the SAME analytic signal
                    if phase_needed(ib)
                        % phase phasor exp(1i*angle(h))
                        band_cphase{ib} = exp(1i * angle(h));
                    end
                    if amp_needed(ib)
                        band_amp{ib} = abs_h;
                    end
                end

                %% Feature B (PAC: MVL pre vs baseline)
                % Use precomputed pac_phase_idx / pac_amp_idx arrays.
                % Use precomputed complex phasor band_cphase (no per-pair exp).
                for ip = 1:N_PAC
                    ph_i = pac_phase_idx(ip);
                    am_i = pac_amp_idx(ip);
                    cph_sig = band_cphase{ph_i};
                    am_sig  = band_amp{am_i};
                    if isempty(cph_sig) || isempty(am_sig), continue; end

                    mvl_pre  = abs(mean(am_sig(pre_loc1:pre_loc2)  .* cph_sig(pre_loc1:pre_loc2),  'omitnan'));
                    mvl_base = abs(mean(am_sig(base_loc1:base_loc2) .* cph_sig(base_loc1:base_loc2), 'omitnan'));
                    feat_B_all(iSO, ip) = mvl_pre - mvl_base;
                end

                %% Progress print
                n_processed = n_processed + 1;
                if do_print && ~isempty(t_global) && mod(n_processed, SO_PROGRESS_INTERVAL) == 0
                    fprintf('  [%s]   SO progress: %d / %d (%.1f%%) | %.1f min elapsed\n', ...
                        datestr(now,'HH:MM:SS'), n_processed, n_SO, ...
                        100*n_processed/n_SO, toc(t_global)/60);
                end

            end

            clear x_full; % free per channel (memory safe)
        end

        clear D;
    end

    if do_print
        fprintf('  Feature extraction done. %d / %d SOs processed.\n', ...
            sum(any(isfinite(feat_A_all), 2)), n_SO);
    end

    %% ---- Assemble per-SO rows (AllSO) ----
    if need_compute_all
        valid_allSO = isfinite(perm_label_allSO);
        if any(valid_allSO)
            T_allSO = build_perSO_table(subj, dateTag, origin, ...
                SO, perm_label_allSO, feat_A_all, feat_B_all, ...
                BAND_NAMES, PAC_PAIRS, valid_allSO, 'AllSO');
        end

        %% ---- Assemble per-SO rows (GVfiltered one-sided) ----
        valid_gvf = isfinite(perm_label_gvf);
        if any(valid_gvf)
            T_gvf = build_perSO_table(subj, dateTag, origin, ...
                SO, perm_label_gvf, feat_A_all, feat_B_all, ...
                BAND_NAMES, PAC_PAIRS, valid_gvf, 'GVfiltered');
        end
    end

    %% ---- Assemble per-SO rows (GVfiltered2 two-sided ±1s) ----
    if need_compute_gvf2
        valid_gvf2 = isfinite(perm_label_gvf2);
        if any(valid_gvf2)
            T_gvf2 = build_perSO_table(subj, dateTag, origin, ...
                SO, perm_label_gvf2, feat_A_all, feat_B_all, ...
                BAND_NAMES, PAC_PAIRS, valid_gvf2, 'GVfiltered2');
        end
    end

    %% ---- Label summary table (AllSO/GVfiltered/GVfiltered2) ----
    label_rows_s = cell(numel(STAGES_ALL), 1);
    for st_idx = 1:numel(STAGES_ALL)
        st = STAGES_ALL(st_idx);
        if st == 23
            st_mask = ismember(double(SO.Stage), [2 3]);
        else
            st_mask = (double(SO.Stage) == st);
        end
        stlbl = STAGE_LABELS(st);

        % AllSO
        valid_allSO = isfinite(perm_label_allSO);
        n_perm_all  = sum(st_mask & valid_allSO & (perm_label_allSO == 1));
        n_prot_all  = sum(st_mask & valid_allSO & (perm_label_allSO == 0));

        % GVfiltered
        valid_gvf = isfinite(perm_label_gvf);
        n_perm_gvf = sum(st_mask & valid_gvf   & (perm_label_gvf   == 1));
        n_prot_gvf = sum(st_mask & valid_gvf   & (perm_label_gvf   == 0));

        % GVfiltered2
        valid_gvf2 = isfinite(perm_label_gvf2);
        n_perm_gvf2 = sum(st_mask & valid_gvf2 & (perm_label_gvf2  == 1));
        n_prot_gvf2 = sum(st_mask & valid_gvf2 & (perm_label_gvf2  == 0));

        label_rows_s{st_idx} = table( ...
            string(subj), string(dateTag), string(origin), ...
            st, string(stlbl), ...
            n_perm_all, n_prot_all, ...
            n_perm_gvf, n_prot_gvf, ...
            n_perm_gvf2, n_prot_gvf2, ...
            'VariableNames', { ...
                'Subject','DateTag','Origin','Stage','Stage_Label', ...
                'N_Permissive_AllSO','N_Protective_AllSO', ...
                'N_Permissive_GVfiltered','N_Protective_GVfiltered', ...
                'N_Permissive_GVfiltered2','N_Protective_GVfiltered2'});
    end
    T_label = vertcat(label_rows_s{:});
end

% -------------------------------------------------------------------------
function SO = pick_origin_SO_table(M, origin)
    switch origin
        case 'PFC',  SO = M.SO_PFC;
        case 'Thal', SO = M.SO_Thal;
        case 'SOZ',  SO = M.SO_SOZ;
        otherwise,   SO = table();
    end
    if ~istable(SO), SO = table(); end
end

% -------------------------------------------------------------------------
function x_filt = bandpass_filtfilt(x, band_hz, order, Fs)
% Retained for use by gamma_validate functions which cannot use precomputed
% coefficients (gamma band is separate from the 7 feature bands).
    nyq = Fs / 2;
    if band_hz(2) >= nyq
        band_hz(2) = nyq * 0.99;
    end
    if band_hz(1) >= band_hz(2)
        x_filt = [];
        return;
    end
    min_len = 3 * (2 * order + 1);
    if numel(x) < min_len
        x_filt = [];
        return;
    end
    [z, p, k] = butter(order, band_hz / nyq, 'bandpass');
    [sos, g]  = zp2sos(z, p, k);
    x_filt    = filtfilt(sos, g, x);
end

% -------------------------------------------------------------------------
function out = sliding_mean(x, win_samp, step_samp)
    x      = x(:);
    n      = numel(x);
    starts = (1 : step_samp : (n - win_samp + 1))';
    if isempty(starts)
        out = mean(x, 'omitnan');
        return;
    end
    ends = min(starts + win_samp - 1, n);
    lens = ends - starts + 1;
    cs  = [0; cumsum(x)];
    out = (cs(ends + 1) - cs(starts)) ./ lens;
end

% -------------------------------------------------------------------------
function n = count_in_interval_sorted(ts_sorted, a, b, include_a, include_b)
    if isempty(ts_sorted) || ~isfinite(a) || ~isfinite(b) || b < a
        n = 0;
        return;
    end
    if include_a
        i1 = lower_bound(ts_sorted, a);
    else
        i1 = upper_bound(ts_sorted, a);
    end
    if include_b
        i2p1 = upper_bound(ts_sorted, b);
    else
        i2p1 = lower_bound(ts_sorted, b);
    end
    i2 = i2p1 - 1;
    if i1 > i2
        n = 0;
    else
        n = i2 - i1 + 1;
    end
end

% -------------------------------------------------------------------------
function idx = lower_bound(x, v)
    lo = 1;
    hi = numel(x) + 1;
    while lo < hi
        mid = floor((lo + hi) / 2);
        if mid <= numel(x) && x(mid) < v
            lo = mid + 1;
        else
            hi = mid;
        end
    end
    idx = lo;
end

% -------------------------------------------------------------------------
function idx = upper_bound(x, v)
    lo = 1;
    hi = numel(x) + 1;
    while lo < hi
        mid = floor((lo + hi) / 2);
        if mid <= numel(x) && x(mid) <= v
            lo = mid + 1;
        else
            hi = mid;
        end
    end
    idx = lo;
end

% -------------------------------------------------------------------------
function T = build_perSO_table(subj, dateTag, origin, SO, perm_label, ...
    feat_A, feat_B, band_names, pac_pairs, valid_mask, gv_label)

    idx  = find(valid_mask & isfinite(perm_label));
    n    = numel(idx);

    if n == 0
        T = table();
        return;
    end

    T = table();
    T.Subject    = repmat(string(subj),    n, 1);
    T.DateTag    = repmat(string(dateTag), n, 1);
    T.Origin     = repmat(string(origin),  n, 1);
    T.GV_Filter  = repmat(string(gv_label), n, 1);
    T.Stage      = double(SO.Stage(idx));
    T.Stage_Label = arrayfun(@(s) stage_label_str(s), T.Stage, 'UniformOutput', false);
    T.Stage_Label = string(T.Stage_Label);
    T.SO_TroughTimeSec = double(SO.Trough_Time_sec(idx));
    T.SO_StartTimeSec  = double(SO.Start_Time_sec(idx));
    T.SO_EndTimeSec    = double(SO.End_Time_sec(idx));
    T.SO_Duration_sec  = double(SO.Duration_sec(idx));
    T.SO_Amp_uV        = double(SO.Peak_to_Peak_uV(idx));
    T.SO_Waveform_Kurtosis = double(SO.Waveform_Kurtosis(idx));
    T.Permissive_Label = perm_label(idx);

    for ib = 1:numel(band_names)
        col_name = sprintf('FeatA_Power_%s', band_names{ib});
        T.(col_name) = feat_A(idx, ib);
    end

    for ip = 1:numel(pac_pairs)
        col_name = sprintf('FeatB_PAC_%s_to_%s', pac_pairs{ip}{1}, pac_pairs{ip}{2});
        T.(col_name) = feat_B(idx, ip);
    end
end

% -------------------------------------------------------------------------
function lbl = stage_label_str(st)
    switch st
        case 0,  lbl = 'Wake';
        case 2,  lbl = 'N2';
        case 3,  lbl = 'N3';
        case 23, lbl = 'NREM';
        otherwise, lbl = num2str(st);
    end
end

% -------------------------------------------------------------------------
function stats_tbl = run_feature_stats_from_population_table(perSO_tbl, feature_cols, feature_type, ...
                                                           stage_labels, stages_all, min_n, gv_label)
% Paired tests per stage, recording day and feature.
    stats_tbl = table();
    if isempty(perSO_tbl) || ~istable(perSO_tbl) || height(perSO_tbl) == 0
        return;
    end
    avail_cols = intersect(feature_cols, perSO_tbl.Properties.VariableNames, 'stable');
    if isempty(avail_cols)
        return;
    end

    n_stages = numel(stages_all);
    n_feats  = numel(avail_cols);

    % Pre-allocate output rows (max possible = n_stages × n_feats)
    max_rows = n_stages * n_feats;
    out_feat_type  = repmat("", max_rows, 1);
    out_gv         = repmat("", max_rows, 1);
    out_feat       = repmat("", max_rows, 1);
    out_stage      = zeros(max_rows, 1);
    out_stlbl      = repmat("", max_rows, 1);
    out_nsess      = zeros(max_rows, 1);
    out_meandiff   = nan(max_rows, 1);
    out_stddiff    = nan(max_rows, 1);
    out_tstat      = nan(max_rows, 1);
    out_pval       = nan(max_rows, 1);
    out_pfdr       = nan(max_rows, 1);
    out_cohend     = nan(max_rows, 1);
    row_ptr        = 0;

    for si = 1:n_stages
        st = stages_all(si);
        if st == 23
            st_mask = ismember(double(perSO_tbl.Stage), [2 3]);
        else
            st_mask = (double(perSO_tbl.Stage) == st);
        end

        if isKey(stage_labels, st)
            stlbl = stage_labels(st);
        else
            stlbl = num2str(st);
        end

        T_st = perSO_tbl(st_mask, :);
        if height(T_st) == 0
            continue;
        end

        sess_keys = unique(T_st(:, {'Subject','DateTag'}), 'rows');
        n_sess    = height(sess_keys);

        % Slice each session sub-table ONCE, reuse across all features.
        sess_tables = cell(n_sess, 1);
        for sk = 1:n_sess
            s_mask = (T_st.Subject == sess_keys.Subject(sk)) & ...
                     (T_st.DateTag  == sess_keys.DateTag(sk));
            sess_tables{sk} = T_st(s_mask, :);
        end

        % Pre-allocate diff vector; fill per feature.
        diffs = nan(n_sess, 1);

        for fc = 1:n_feats
            col = avail_cols{fc};

            for sk = 1:n_sess
                T_sess = sess_tables{sk};

                perm_vals = T_sess.(col)(T_sess.Permissive_Label == 1);
                prot_vals = T_sess.(col)(T_sess.Permissive_Label == 0);

                perm_vals = perm_vals(isfinite(perm_vals));
                prot_vals = prot_vals(isfinite(prot_vals));

                if numel(perm_vals) < min_n || numel(prot_vals) < min_n
                    diffs(sk) = NaN;
                    continue;
                end

                diffs(sk) = mean(perm_vals, 'omitnan') - mean(prot_vals, 'omitnan');
            end

            valid_d  = diffs(isfinite(diffs));
            n_valid  = numel(valid_d);

            if n_valid < 2
                t_stat = NaN; p_val = NaN; cohend = NaN;
            else
                [~, p_val, ~, stats_t] = ttest(valid_d);
                t_stat = stats_t.tstat;
                cohend = mean(valid_d) / (std(valid_d) + eps);
            end

            row_ptr = row_ptr + 1;
            out_feat_type(row_ptr) = string(feature_type);
            out_gv(row_ptr)        = string(gv_label);
            out_feat(row_ptr)      = string(col);
            out_stage(row_ptr)     = st;
            out_stlbl(row_ptr)     = string(stlbl);
            out_nsess(row_ptr)     = n_valid;
            out_meandiff(row_ptr)  = mean(valid_d, 'omitnan');
            out_stddiff(row_ptr)   = std(valid_d,  'omitnan');
            out_tstat(row_ptr)     = t_stat;
            out_pval(row_ptr)      = p_val;
            out_cohend(row_ptr)    = cohend;
            % out_pfdr filled after BH-FDR below
        end
    end

    if row_ptr == 0
        return;
    end

    % Trim to actual rows written
    keep = 1:row_ptr;
    stats_tbl = table( ...
        out_feat_type(keep), out_gv(keep), out_feat(keep), ...
        out_stage(keep), out_stlbl(keep), out_nsess(keep), ...
        out_meandiff(keep), out_stddiff(keep), ...
        out_tstat(keep), out_pval(keep), out_pfdr(keep), out_cohend(keep), ...
        'VariableNames', { ...
            'FeatureType','GV_Filter','Feature','Stage','Stage_Label', ...
            'N_Sessions','MeanDiff','StdDiff', ...
            'T_stat','P_value','P_FDR','CohensD'});

    % BH-FDR
    p_all   = stats_tbl.P_value;
    valid_p = isfinite(p_all);
    if sum(valid_p) >= 2
        p_fdr           = nan(height(stats_tbl), 1);
        p_fdr(valid_p)  = bh_fdr(p_all(valid_p));
        stats_tbl.P_FDR = p_fdr;
    end
end

% -------------------------------------------------------------------------
function p_fdr = bh_fdr(p_vals)
    p_vals = p_vals(:);
    n      = numel(p_vals);
    [sp, order] = sort(p_vals);
    p_fdr_sorted = min(1, sp .* n ./ (1:n)');
    for k = n-1:-1:1
        p_fdr_sorted(k) = min(p_fdr_sorted(k), p_fdr_sorted(k+1));
    end
    p_fdr = nan(n, 1);
    p_fdr(order) = p_fdr_sorted;
end

% -------------------------------------------------------------------------
function T = vcat_or_empty(rows)
    if iscell(rows)
        non_empty = cellfun(@(x) istable(x) && height(x) > 0, rows);
        if ~any(non_empty)
            T = table();
        elseif sum(non_empty) == 1
            T = rows{non_empty};
        else
            T = vertcat(rows{non_empty});
        end
    else
        T = table();
    end
end

% -------------------------------------------------------------------------
function save_checkpoint_resume(ckpt_file, feat_rows_allSO_s, feat_rows_gvf_s, feat_rows_gvf2_s, label_rows_s)
    save(ckpt_file, 'feat_rows_allSO_s', 'feat_rows_gvf_s', 'feat_rows_gvf2_s', 'label_rows_s', '-v7.3');
    if isfile(ckpt_file)
        d = dir(ckpt_file);
        fprintf('  [CKPT] Saved: %s  (%.1f MB)\n', ckpt_file, d.bytes/1e6);
    else
        fprintf('  [CKPT] WARNING: checkpoint file not found after save: %s\n', ckpt_file);
    end
end

% -------------------------------------------------------------------------
function x = extract_channel_signal(D, origin, grpName, chName)
    x = [];
    if strcmp(origin, 'PFC')
        if ~isfield(D,'EEGChannelsData') || ~isfield(D,'EEGChannelsName'), return; end
        names = string(D.EEGChannelsName);
        idx   = find(strcmpi(names, chName), 1);
        if isempty(idx), return; end
        x = D.EEGChannelsData(:, idx);
        return;
    end
    fns        = fieldnames(D);
    dataFields = fns(endsWith(fns, 'ChannelsData'));
    dataFields = setdiff(dataFields, {'EEGChannelsData'}, 'stable');
    foundField = '';
    for i = 1:numel(dataFields)
        stem = erase(string(dataFields{i}), "ChannelsData");
        if strcmpi(stem, string(grpName))
            foundField = dataFields{i};
            break;
        end
    end
    if isempty(foundField), return; end
    nameField = strrep(foundField, 'Data', 'Name');
    if ~isfield(D, nameField), return; end
    names = string(D.(nameField));
    idx   = find(strcmpi(names, chName), 1);
    if isempty(idx), return; end
    x = D.(foundField)(:, idx);
end

% -------------------------------------------------------------------------
% Gamma validation (one-sided: IIS within (0, +post_win_sec] relative to trough)
% -------------------------------------------------------------------------
function [so_valid_mask, summary_tbl] = gamma_validate_SOs_local_after( ...
    D, origin, SO, iis_times, ...
    Fs, gamma_band_hz, gamma_order, post_win_sec, state_win_sec, apply_flag, gamma_cache)

    n_so          = height(SO);
    so_valid_mask = true(n_so, 1);
    summary_tbl   = table();

    if nargin < 11 || isempty(gamma_cache)
        cache = containers.Map('KeyType','char','ValueType','any');
    else
        cache = gamma_cache;   % shared across GVfiltered / GVfiltered2
    end

    if ~apply_flag || n_so == 0
        return;
    end
    if ~isstruct(D) || isempty(fieldnames(D))
        return;
    end

    so_trough_t = double(SO.Trough_Time_sec);
    so_peak_t   = double(SO.Peak_Time_sec);
    iis_t       = double(iis_times(:));
    n_iis       = numel(iis_t);

    post_mask = false(n_so, 1);
    if n_iis == 0
        return;
    end

    MAX_CHUNK_BYTES = 256e6;
    chunk_sz = max(1, floor(MAX_CHUNK_BYTES / (n_iis * 8)));

    for i_s = 1:chunk_sz:n_so
        i_e     = min(i_s + chunk_sz - 1, n_so);
        D_chunk = so_trough_t(i_s:i_e) - iis_t.'; % [chunk × n_iis]
        post_mask(i_s:i_e) = any(D_chunk > 0 & D_chunk <= post_win_sec, 2);
    end

    if ~any(post_mask), return; end


    ch_names  = string(SO.ChannelName);
    grp_names = string(SO.GroupName);
    keys_all  = strcat(grp_names, '::', ch_names);

    unique_keys = unique(keys_all(post_mask));
    for ui = 1:numel(unique_keys)
        key = char(unique_keys(ui));
        if isKey(cache, key), continue; end   % reuse shared entry

        parts    = strsplit(key, '::');
        grp_name = char(parts{1});
        ch_name  = char(parts{2});

        x = extract_channel_signal(D, origin, grp_name, ch_name);
        if isempty(x)
            cache(key) = struct('gp', [], 'cs', []);
        else
            x = double(x(:));
            x(~isfinite(x)) = 0;
            [z, p_b, kb] = butter(gamma_order, gamma_band_hz/(Fs/2), 'bandpass');
            [sos, g_sos] = zp2sos(z, p_b, kb);
            x_g          = filtfilt(sos, g_sos, x);
            gp           = x_g.^2;            % gamma power: squared band-passed signal
            cache(key)   = struct('gp', gp, 'cs', [0; cumsum(gp)]);
        end
    end

    n_rej      = 0;
    n_checked  = 0;

    for ui = 1:numel(unique_keys)
        key   = char(unique_keys(ui));
        entry = cache(key);
        if isempty(entry.gp), continue; end

        gp = entry.gp;
        cs = entry.cs;
        N  = numel(gp);

        so_idx = find(post_mask & (keys_all == unique_keys(ui)));
        if isempty(so_idx), continue; end

        n_checked = n_checked + numel(so_idx);

        % up-state vs down-state half-wave (Methods 2.3)
        fail_mask = ~so_gamma_valid(cs, double(SO.Start_Time_sec(so_idx)), ...
            double(SO.ZeroCross_Time_sec(so_idx)), double(SO.End_Time_sec(so_idx)), Fs);
        so_valid_mask(so_idx(fail_mask)) = false;
        n_rej = n_rej + sum(fail_mask);
    end

    fprintf('    GV(after) [pre-onset PAC]: %d checked, %d rejected (%.1f%%) [%s]\n', ...
            n_checked, n_rej, 100*n_rej/max(n_checked,1), origin);
end

% -------------------------------------------------------------------------
% Gamma validation (two-sided: IIS within ±win_sec around trough) -> GVfiltered2
% -------------------------------------------------------------------------
function [so_valid_mask, summary_tbl] = gamma_validate_SOs_local_pm1s( ...
    D, origin, SO, iis_times, ...
    Fs, gamma_band_hz, gamma_order, win_sec, state_win_sec, apply_flag, gamma_cache)

    n_so          = height(SO);
    so_valid_mask = true(n_so, 1);
    summary_tbl   = table();

    if nargin < 11 || isempty(gamma_cache)
        cache = containers.Map('KeyType','char','ValueType','any');
    else
        cache = gamma_cache;   % shared across GVfiltered / GVfiltered2
    end

    if ~apply_flag || n_so == 0
        return;
    end
    if ~isstruct(D) || isempty(fieldnames(D))
        return;
    end

    so_trough_t = double(SO.Trough_Time_sec);
    so_peak_t   = double(SO.Peak_Time_sec);
    iis_t       = double(iis_times(:));
    n_iis       = numel(iis_t);

    near_mask = false(n_so, 1);
    if n_iis == 0
        return;
    end

    MAX_CHUNK_BYTES = 256e6;
    chunk_sz = max(1, floor(MAX_CHUNK_BYTES / (n_iis * 8)));

    for i_s = 1:chunk_sz:n_so
        i_e     = min(i_s + chunk_sz - 1, n_so);
        D_chunk = so_trough_t(i_s:i_e) - iis_t.'; % [chunk × n_iis]
        near_mask(i_s:i_e) = any(abs(D_chunk) <= win_sec, 2);
    end

    if ~any(near_mask), return; end


    ch_names  = string(SO.ChannelName);
    grp_names = string(SO.GroupName);
    keys_all  = strcat(grp_names, '::', ch_names);

    unique_keys = unique(keys_all(near_mask));
    for ui = 1:numel(unique_keys)
        key = char(unique_keys(ui));
        if isKey(cache, key), continue; end   % reuse shared entry

        parts    = strsplit(key, '::');
        grp_name = char(parts{1});
        ch_name  = char(parts{2});

        x = extract_channel_signal(D, origin, grp_name, ch_name);
        if isempty(x)
            cache(key) = struct('gp', [], 'cs', []);
        else
            x = double(x(:));
            x(~isfinite(x)) = 0;
            [z, p_b, kb] = butter(gamma_order, gamma_band_hz/(Fs/2), 'bandpass');
            [sos, g_sos] = zp2sos(z, p_b, kb);
            x_g          = filtfilt(sos, g_sos, x);
            gp           = x_g.^2;            % gamma power: squared band-passed signal
            cache(key)   = struct('gp', gp, 'cs', [0; cumsum(gp)]);
        end
    end

    n_rej      = 0;
    n_checked  = 0;

    for ui = 1:numel(unique_keys)
        key   = char(unique_keys(ui));
        entry = cache(key);
        if isempty(entry.gp), continue; end

        gp = entry.gp;
        cs = entry.cs;
        N  = numel(gp);

        so_idx = find(near_mask & (keys_all == unique_keys(ui)));
        if isempty(so_idx), continue; end

        n_checked = n_checked + numel(so_idx);

        % up-state vs down-state half-wave (Methods 2.3)
        fail_mask = ~so_gamma_valid(cs, double(SO.Start_Time_sec(so_idx)), ...
            double(SO.ZeroCross_Time_sec(so_idx)), double(SO.End_Time_sec(so_idx)), Fs);
        so_valid_mask(so_idx(fail_mask)) = false;
        n_rej = n_rej + sum(fail_mask);
    end

    fprintf('    GV(±%.1gs) [pre-onset PAC]: %d checked, %d rejected (%.1f%%) [%s]\n', ...
            win_sec, n_checked, n_rej, 100*n_rej/max(n_checked,1), origin);
end

% -------------------------------------------------------------------------
function plot_pac_heatmaps_from_stats( ...
    stats_B_PAC, figDir, origin, ...
    stages_to_plot, stage_labels_map, ...
    gv_filters_to_plot, ...
    pac_pairs, band_names, ...
    alpha_fdr, alpha_unc, ...
    clim_max, clim_sym, ...
    fig_font, ...
    tick_fs, axis_fs, title_fs, ...
    cbar_fs, cbar_lab_fs, ...
    marker_fs_fdr, marker_fs_unc, ...
    cbar_label, cmap_choice, export_emf)

    if isempty(stats_B_PAC) || ~istable(stats_B_PAC) || height(stats_B_PAC) == 0
        fprintf('  [PLOT] stats_B_PAC empty — skipping PAC heatmaps.\n');
        return;
    end

    required_cols = {'GV_Filter','Feature','Stage','Stage_Label','T_stat','P_value','P_FDR'};
    missing = required_cols(~ismember(required_cols, stats_B_PAC.Properties.VariableNames));
    if ~isempty(missing)
        fprintf('  [PLOT] Missing columns in stats_B_PAC: %s\n', strjoin(missing,', '));
        return;
    end

    % Derived bands for PAC display (must match S08)
    ALL_BANDS = band_names(:)'; % expects {'delta','theta',...}
    ALL_BAND_LABELS = make_band_labels(ALL_BANDS);

    PHASE_BANDS  = {'delta','theta','alpha'};
    PHASE_LABELS = {'\delta','\theta','\alpha'};
    AMP_BANDS    = ALL_BANDS;
    AMP_LABELS   = ALL_BAND_LABELS;

    N_PHASE = numel(PHASE_BANDS);
    N_AMP   = numel(AMP_BANDS);

    % colormap
    cmap = make_colormap(cmap_choice, 256);

    for gi = 1:numel(gv_filters_to_plot)
        gv = gv_filters_to_plot{gi};
        T_gv = stats_B_PAC(strcmp(string(stats_B_PAC.GV_Filter), gv), :);
        if isempty(T_gv), continue; end

        for si = 1:numel(stages_to_plot)
            st = stages_to_plot(si);
            if ~isKey(stage_labels_map, st)
                stlbl = num2str(st);
            else
                stlbl = stage_labels_map(st);
            end

            T_st = T_gv(double(T_gv.Stage) == st, :);
            if isempty(T_st)
                fprintf('  [PLOT] No data: %s | %s | Stage=%s\n', origin, gv, stlbl);
                continue;
            end

            [tmat, fdr_mat, unc_mat] = build_pac_matrix_from_stats( ...
                T_st, pac_pairs, ...
                PHASE_BANDS, AMP_BANDS, N_PHASE, N_AMP, ...
                alpha_fdr, alpha_unc);

            fig_title = sprintf('%s  |  %s  |  %s', origin, stlbl, gv);

            fig = plot_pac_heatmap_emf( ...
                tmat, fdr_mat, unc_mat, ...
                PHASE_LABELS, AMP_LABELS, fig_title, ...
                clim_max, clim_sym, cmap, ...
                cbar_label, fig_font, ...
                tick_fs, axis_fs, title_fs, cbar_fs, cbar_lab_fs, ...
                marker_fs_fdr, marker_fs_unc, alpha_fdr, alpha_unc);

            fname = sprintf('PAC_Heatmap_%s_%s_%s', origin, stlbl, gv);
            if export_emf
                save_emf_vector(fig, figDir, fname);
                fprintf('  [PLOT] EMF saved: %s\n', fullfile(figDir, [fname '.emf']));
            end
            close(fig);
        end
    end

    % Also generate summary multi-panel EMF per origin per GV_filter
    for gi = 1:numel(gv_filters_to_plot)
        gv = gv_filters_to_plot{gi};
        T_gv = stats_B_PAC(strcmp(string(stats_B_PAC.GV_Filter), gv), :);
        if isempty(T_gv), continue; end

        stages_avail = intersect(stages_to_plot, double(T_gv.Stage), 'stable');
        n_panels = numel(stages_avail);
        if n_panels == 0, continue; end

        fig_sum = figure('Color','w', ...
            'Units','inches', ...
            'Position',[1 1 4.5*n_panels 4.8]);
        set(fig_sum, 'Renderer', 'painters'); % S05-style vector friendliness

        tl = tiledlayout(1, n_panels, 'TileSpacing','compact', 'Padding','compact');
        title(tl, sprintf('PAC t-statistics: %s  |  %s', origin, gv), ...
            'FontName', fig_font, 'FontSize', title_fs+1, 'FontWeight','bold');

        shared_clim = [-clim_max, clim_max];

        for si = 1:n_panels
            st = stages_avail(si);
            if ~isKey(stage_labels_map, st), stlbl = num2str(st); else, stlbl = stage_labels_map(st); end
            T_st = T_gv(double(T_gv.Stage) == st, :);

            [tmat, fdr_mat, unc_mat] = build_pac_matrix_from_stats( ...
                T_st, pac_pairs, ...
                PHASE_BANDS, AMP_BANDS, N_PHASE, N_AMP, ...
                alpha_fdr, alpha_unc);

            ax = nexttile(tl);
            plot_pac_heatmap_inax(ax, tmat, fdr_mat, unc_mat, ...
                PHASE_LABELS, AMP_LABELS, stlbl, shared_clim, cmap, ...
                fig_font, tick_fs, axis_fs, title_fs, ...
                marker_fs_fdr, marker_fs_unc, ...
                alpha_fdr, alpha_unc);
        end

        cb = colorbar('eastoutside');
        cb.Layout.Tile = 'east';
        ylabel(cb, cbar_label, 'FontName', fig_font, 'FontSize', cbar_lab_fs);
        cb.FontName = fig_font;
        cb.FontSize = cbar_fs;

        colormap(fig_sum, cmap);
        clim(shared_clim);

        fname_sum = sprintf('PAC_Summary_%s_%s', origin, gv);
        if export_emf
            save_emf_vector(fig_sum, figDir, fname_sum);
            fprintf('  [PLOT] EMF saved: %s\n', fullfile(figDir, [fname_sum '.emf']));
        end
        close(fig_sum);
    end
end

% -------------------------------------------------------------------------
function labels = make_band_labels(all_bands)
    labels = cell(size(all_bands));
    for i = 1:numel(all_bands)
        b = all_bands{i};
        switch lower(b)
            case 'delta',  labels{i} = '\delta';
            case 'theta',  labels{i} = '\theta';
            case 'alpha',  labels{i} = '\alpha';
            case 'sigma',  labels{i} = '\sigma';
            case 'beta',   labels{i} = '\beta';
            case 'lgamma', labels{i} = 'L\Gamma';
            case 'hgamma', labels{i} = 'H\Gamma';
            otherwise,     labels{i} = b;
        end
    end
end

% -------------------------------------------------------------------------
function [tmat, fdr_mat, unc_mat] = build_pac_matrix_from_stats( ...
    T_st, pac_pairs, phase_bands, amp_bands, n_phase, n_amp, alpha_fdr, alpha_unc)

    tmat    = NaN(n_phase, n_amp);
    fdr_mat = false(n_phase, n_amp);
    unc_mat = false(n_phase, n_amp);

    for k = 1:numel(pac_pairs)
        ph_name = pac_pairs{k}{1};
        am_name = pac_pairs{k}{2};
        colname = sprintf('FeatB_PAC_%s_to_%s', ph_name, am_name);

        row = find(strcmp(phase_bands, ph_name), 1);
        col = find(strcmp(amp_bands,   am_name), 1);
        if isempty(row) || isempty(col), continue; end

        feat_mask = strcmp(string(T_st.Feature), colname);
        if ~any(feat_mask), continue; end

        % In this stats table, there should be exactly one row per feature per stage
        t_val = double(T_st.T_stat(feat_mask));
        p_val = double(T_st.P_value(feat_mask));
        p_fdr = double(T_st.P_FDR(feat_mask));

        if isempty(t_val) || ~isfinite(t_val), continue; end
        tmat(row, col) = t_val;

        if isfinite(p_fdr) && p_fdr < alpha_fdr
            fdr_mat(row, col) = true;
        elseif isfinite(p_val) && p_val < alpha_unc
            unc_mat(row, col) = true;
        end
    end
end

% -------------------------------------------------------------------------
function fig = plot_pac_heatmap_emf(tmat, fdr_mat, unc_mat, ...
    phase_labels, amp_labels, fig_title, clim_max, clim_sym, cmap, ...
    cbar_label, font_name, ...
    ticklabel_sz, axislabel_sz, title_sz, cbar_sz, cbar_label_sz, ...
    marker_sz_fdr, marker_sz_unc, alpha_fdr, alpha_unc)

    fig = figure('Color','w','Units','inches','Position',[1 1 6.0 5.0]);
    set(fig, 'Renderer', 'painters'); % S05-style vector-friendly renderer
    ax  = axes(fig);

    if clim_sym
        clim_vals = [-clim_max, clim_max];
    else
        clim_vals = [0, clim_max];
    end

    plot_pac_heatmap_inax(ax, tmat, fdr_mat, unc_mat, ...
        phase_labels, amp_labels, fig_title, clim_vals, cmap, ...
        font_name, ticklabel_sz, axislabel_sz, title_sz, ...
        marker_sz_fdr, marker_sz_unc, alpha_fdr, alpha_unc);

    colormap(fig, cmap);
    cb = colorbar(ax, 'eastoutside');
    ylabel(cb, cbar_label, 'FontName', font_name, 'FontSize', cbar_label_sz);
    cb.FontName = font_name;
    cb.FontSize = cbar_sz;
end

% -------------------------------------------------------------------------
function plot_pac_heatmap_inax(ax, tmat, fdr_mat, unc_mat, ...
    phase_labels, amp_labels, panel_title, clim_vals, cmap, ...
    font_name, ticklabel_sz, axislabel_sz, title_sz, ...
    marker_sz_fdr, marker_sz_unc, alpha_fdr, alpha_unc)

    n_phase = numel(phase_labels);
    n_amp   = numel(amp_labels);

    imagesc(ax, tmat, 'AlphaData', double(isfinite(tmat)));
    hold(ax, 'on');

    set(ax, 'Color', [0.88 0.88 0.88]);
    colormap(ax, cmap);
    clim(ax, clim_vals);

    MAGENTA = [0.85 0 0.85];

    [rr, cc] = find(fdr_mat);
    if ~isempty(rr)
        text(ax, cc, rr, repmat({'*'}, numel(rr), 1), ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment',   'middle', ...
            'FontSize',    marker_sz_fdr, ...
            'FontName',    font_name, ...
            'FontWeight',  'bold', ...
            'Color',       MAGENTA);
    end

    [rr2, cc2] = find(unc_mat);
    if ~isempty(rr2)
        text(ax, cc2, rr2, repmat({'*'}, numel(rr2), 1), ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment',   'middle', ...
            'FontSize',    marker_sz_unc, ...
            'FontName',    font_name, ...
            'FontWeight',  'normal', ...
            'Color',       MAGENTA);
    end

    for k = 0.5 : 1 : n_amp + 0.5
        line(ax, [k k], [0.5 n_phase+0.5], 'Color', [1 1 1 0.5], 'LineWidth', 0.5);
    end
    for k = 0.5 : 1 : n_phase + 0.5
        line(ax, [0.5 n_amp+0.5], [k k], 'Color', [1 1 1 0.5], 'LineWidth', 0.5);
    end

    set(ax, ...
        'XTick',        1:n_amp, ...
        'XTickLabel',   amp_labels, ...
        'YTick',        1:n_phase, ...
        'YTickLabel',   phase_labels, ...
        'TickDir',      'out', ...
        'FontName',     font_name, ...
        'FontSize',     ticklabel_sz, ...
        'Box',          'on', ...
        'XAxisLocation','bottom', ...
        'TickLength',   [0 0]);

    xlabel(ax, 'Amplitude frequency', 'FontName', font_name, 'FontSize', axislabel_sz);
    ylabel(ax, 'Phase frequency',     'FontName', font_name, 'FontSize', axislabel_sz);
    title(ax, panel_title, 'FontName', font_name, 'FontSize', title_sz, 'FontWeight', 'bold');

    ax.XTickLabelRotation = 0;
    ax.YDir = 'normal';
    axis(ax, 'tight');

    if alpha_fdr == alpha_unc
        legend_str = sprintf('*  p_{FDR} < %.2f', alpha_fdr);
    else
        legend_str = sprintf('* bold = p_{FDR} < %.2f    * = p_{unc} < %.2f', alpha_fdr, alpha_unc);
    end
    text(ax, 0, -0.18, legend_str, ...
        'Units',               'normalized', ...
        'HorizontalAlignment', 'left', ...
        'VerticalAlignment',   'top', ...
        'FontName',            font_name, ...
        'FontSize',            ticklabel_sz - 2, ...
        'Color',               MAGENTA, ...
        'Interpreter',         'tex', ...
        'Clipping',            'off');

    hold(ax, 'off');
end

% -------------------------------------------------------------------------
function save_emf_vector(fig, out_dir, fname)
% Save figure as editable vector EMF and high-resolution PNG.

    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end

    set(fig, 'Renderer', 'painters');

    emfFile = fullfile(out_dir, [fname '.emf']);
    pngFile = fullfile(out_dir, [fname '.png']);

    % ---------- Save EMF ----------
    try
        exportgraphics(fig, emfFile, ...
            'ContentType','vector', ...
            'BackgroundColor','white');
    catch
        print(fig, emfFile, '-dmeta');
    end

    % ---------- Save PNG ----------
    try
        exportgraphics(fig, pngFile, ...
            'Resolution',600, ...
            'BackgroundColor','white');
    catch
        print(fig, pngFile, '-dpng', '-r600');
    end
end

% -------------------------------------------------------------------------
function cmap = make_colormap(name, n)
    switch lower(name)
        case 'redblue'
            half  = round(n/2);
            blue_half = [linspace(0.1, 1, half)', linspace(0.3, 1, half)', ones(half, 1)];
            red_half  = [ones(n-half, 1), linspace(1, 0.3, n-half)', linspace(1, 0.1, n-half)'];
            cmap = [blue_half; red_half];
        case 'coolwarm'
            half  = round(n/2);
            blue_half = [linspace(0.17, 0.95, half)', ...
                         linspace(0.37, 0.95, half)', ...
                         linspace(0.60, 0.95, half)'];
            red_half  = [linspace(0.95, 0.70, n-half)', ...
                         linspace(0.95, 0.15, n-half)', ...
                         linspace(0.95, 0.10, n-half)'];
            cmap = [blue_half; red_half];
        otherwise
            fig_tmp = figure('Visible','off');
            colormap(fig_tmp, name);
            cmap = colormap(fig_tmp);
            cmap = interp1(linspace(0,1,size(cmap,1)), cmap, linspace(0,1,n));
            close(fig_tmp);
    end
    cmap = max(0, min(1, cmap));
end

function [PRE, BASE] = pac_chunk(xs, off, n, tr, st0, C, q)
% Pre-onset and baseline MVL for many SOs of one channel (same windows,
% filters and MVL as Part A). Epochs of equal length are filtered and
% Hilbert-transformed together as matrix columns.
%   xs  : signal segment, xs(i) = x(off + i) of the full channel x
%   n   : length of the full channel x (edge clamping)
%   tr, st0 : trough and SO-start times (s) of the SOs
    tr = tr(:); st0 = st0(:); m = numel(tr); nP = size(C.PAIRS, 1); Fs = C.Fs;
    PRE = nan(m, nP); BASE = nan(m, nP); nDone = 0;
    pre_a = tr - 2; pre_b = st0; base_a = tr - 3; base_b = tr - 2;
    p1 = max(1, round(pre_a*Fs)+1);  p2 = min(n, round(pre_b*Fs)+1);
    b1 = max(1, round(base_a*Fs)+1); b2 = min(n, round(base_b*Fs)+1);
    e1 = max(1, round((base_a - C.pad)*Fs)+1); e2 = min(n, round((pre_b + C.pad)*Fs)+1);
    ne = e2 - e1 + 1;
    lp1 = p1 - e1 + 1; lp2 = p2 - e1 + 1; lb1 = b1 - e1 + 1; lb2 = b2 - e1 + 1;
    % same early-exit rules as pac_one (those SOs keep NaN)
    ok = isfinite(tr) & isfinite(st0) & ~(pre_a < 0 | base_a < 0) & ~((e2 - e1) < round(2*Fs)) & ...
         ~(lp1 < 1 | lp2 > ne | lb1 < 1 | lb2 > ne | lp1 >= lp2 | lb1 >= lb2) & ~(ne < C.minEp);
    okIdx = find(ok);
    if isempty(okIdx), report_progress(q, m); return; end
    sw = max(round(C.smWin*Fs), 1); ss = max(round(C.smStep*Fs), 1);
    [uL, ~, jL] = unique(ne(okIdx));
    grp = accumarray(jL(:), okIdx(:), [numel(uL) 1], @(v) {v});
    for g = 1:numel(uL)
        L = uL(g); cols = grp{g};
        % S08 skips an SO when its smoothed pre/baseline index sets are empty
        starts = 1:ss:(L - sw + 1); if isempty(starts), ns = 1; else, ns = numel(starts); end
        tsm = linspace(0, L/Fs, ns).';
        hasPre  = any(tsm >= ((lp1(cols)-1)/Fs).' & tsm <= ((lp2(cols)-1)/Fs).', 1).';
        hasBase = any(tsm >= ((lb1(cols)-1)/Fs).' & tsm <= ((lb2(cols)-1)/Fs).', 1).';
        cols = cols(hasPre & hasBase);
        for c0 = 1:C.batch:numel(cols)
            cc = cols(c0:min(c0 + C.batch - 1, numel(cols)));
            X = xs(e1(cc).' - off + (0:L-1).');            % L x nEpochs
            X = reshape(X, L, numel(cc));
            X(~isfinite(X)) = 0;
            cph = cell(1, numel(C.SOS)); amp = cph;
            for b = C.usedBands
                h = hilbert(filtfilt(C.SOS{b}, C.GG{b}, X));
                if C.isPhase(b), cph{b} = exp(1i * angle(h)); end
                if C.isAmp(b),   amp{b} = abs(h); end
            end
            [Mp, rp] = win_mask(lp1(cc), lp2(cc)); [Mb, rb] = win_mask(lb1(cc), lb2(cc));
            for k = 1:nP
                Am = amp{C.PAIRS(k,2)}; Ph = cph{C.PAIRS(k,1)};
                PRE(cc, k)  = mvl(Am(rp, :), Ph(rp, :), Mp);
                BASE(cc, k) = mvl(Am(rb, :), Ph(rb, :), Mb);
            end
            nDone = nDone + numel(cc); report_progress(q, numel(cc));
        end
    end
    report_progress(q, m - nDone);                       % SOs skipped by the rules above
end

function [M, r] = win_mask(lo, hi)
% rows r = min(lo):max(hi); M(i,j) true where r(i) is inside [lo(j), hi(j)]
    r = (min(lo):max(hi)).'; M = r >= lo(:).' & r <= hi(:).';
end

function v = mvl(A, P, M)
% abs(mean(A.*P, 'omitnan')) over each column's window M (as pac_one)
    Z = A .* P; v = abs(sum(Z .* M, 1) ./ sum(M, 1)).';
    bad = ~isfinite(v);
    if any(bad)                                          % rare: exact 'omitnan' path
        Zb = Z(:, bad); Zb(~M(:, bad)) = NaN; v(bad) = abs(mean(Zb, 1, 'omitnan')).';
    end
end

function report_progress(q, k)
    if k <= 0, return; end
    if isempty(q), progress_tick(k); else, send(q, k); end
end

function progress_tick(n, varargin)
% progress_tick('init', total, everySec) | progress_tick(k) k SOs computed
% progress_tick('skip', k) k SOs skipped / from checkpoint | progress_tick('force')
    persistent total done skipped t0 tLast every
    force = false;
    if ischar(n) || isstring(n)
        switch char(n)
            case 'init'
                total = varargin{1}; every = varargin{2}; done = 0; skipped = 0; t0 = tic; tLast = min(15, every) - every; return
            case 'skip'
                done = done + varargin{1}; skipped = skipped + varargin{1};
            case 'force'
                force = true;
            case 'total'
                total = total + varargin{1}; return
        end
    else
        done = done + n;
    end
    if isempty(t0), return; end
    el = toc(t0);
    if ~(force || el - tLast >= every), return; end
    tLast = el;
    computed = done - skipped; rate = computed / max(el, eps); remaining = max(total - done, 0);
    if computed > 0
        eta = remaining / rate;
        etaStr = sprintf('%s (finish ~%s)', fmt_dur(eta), char(string(datetime('now') + seconds(eta), 'dd-MMM HH:mm')));
    else
        etaStr = 'estimating ...';
    end
    fprintf('  [progress] %s / %s SOs (%5.1f%%) | elapsed %s | %s SO/s | ETA %s\n', fmtn(done), fmtn(total), ...
        100*done/max(total, 1), fmt_dur(el), fmtn(round(rate)), etaStr);
end

function e = cand_err(D, P)
% mean absolute difference between recomputed (pre - base) and published values per SO
    e = mean(abs(D - P), 2, 'omitnan'); e(isnan(e)) = Inf;
end

function s = fmt_dur(sec)
    if sec < 3600, s = sprintf('%dm %02ds', floor(sec/60), floor(mod(sec, 60)));
    else, s = sprintf('%dh %02dm', floor(sec/3600), floor(mod(sec, 3600)/60)); end
end

function s = fmtn(x)
    s = regexprep(sprintf('%d', round(x)), '(\d)(?=(\d{3})+$)', '$1,');
end

function tf = ck_matches(CK, rows, ORG)
% checkpoint belongs to exactly the same selected SOs of this day
    tf = isfield(CK, 'res');
    for o = ORG
        if ~tf, return; end
        tf = isfield(CK.res, o{1}) && isequal(CK.res.(o{1}).rows(:), rows.(o{1})(:));
    end
end

function S = feature_stats(T, X, names, stages, minN)
% identical logic to run_feature_stats_from_population_table (S08):
% per recording day mean(permissive) - mean(non-permissive), one-sample
% t-test across days, Cohen's d, BH-FDR across all stages x features.
% (vectorised over days and features with sparse group sums)
    S = {}; stg = T.Stage; lab = T.Label; sub = T.Subject; dte = T.DateTag;
    for st = stages
        if st == 23, m = ismember(stg, [2 3]); else, m = stg == st; end
        if ~any(m), continue; end
        Xs = X(m, :); y = lab(m); j = findgroups(sub(m), dte(m)); G = max(j); nr = numel(j);
        F = isfinite(Xs); X0 = Xs; X0(~F) = 0;
        iA = find(y == 1); iB = find(y == 0);
        WA = sparse(j(iA), iA, 1, G, nr); WB = sparse(j(iB), iB, 1, G, nr);
        nA = full(WA * double(F)); nB = full(WB * double(F));
        Dm = full(WA * X0) ./ nA - full(WB * X0) ./ nB;
        Dm(nA < minN | nB < minN) = NaN;
        for f = 1:numel(names)
            d = Dm(:, f); d = d(isfinite(d));
            if numel(d) < 2, t = NaN; p = NaN; cd = NaN;
            else, [~, p, ~, s] = ttest(d); t = s.tstat; cd = mean(d) / (std(d) + eps); end
            S(end+1, :) = {st, names{f}, numel(d), mean(d), t, numel(d) - 1, p, NaN, cd}; %#ok<AGROW>
        end
    end
    if isempty(S), return; end
    p = cell2mat(S(:, 7)); v = isfinite(p); qv = nan(size(p)); qv(v) = bh(p(v));
    for i = 1:size(S,1), S{i, 8} = qv(i); end
end

function q = bh(p)
    p = p(:); n = numel(p); [ps, o] = sort(p);
    qs = ps .* n ./ (1:n)'; qs = flipud(cummin(flipud(qs))); qs = min(qs, 1);
    q = zeros(n, 1); q(o) = qs;
end

function c = count_in_vec(sortedT, a, b)
% vectorised count_in: c(i) = number of sortedT in [a(i), b(i)),
% identical to sum(sortedT >= a(i) & sortedT < b(i)) (0 if a or b is NaN)
    a = a(:); b = b(:); c = zeros(numel(a), 1);
    if isempty(sortedT) || isempty(a), return; end
    c = max(n_less(sortedT, b) - n_less(sortedT, a), 0);
    c(isnan(a) | isnan(b)) = 0;
end

function c = n_less(s, qv)
% c(i) = number of elements of s strictly smaller than qv(i)
    nq = numel(qv);
    [~, ord] = sortrows([[qv(:); s(:)], [zeros(nq, 1); ones(numel(s), 1)]]);  % ties: queries first
    isS = ord > nq; cs = cumsum(isS); pos = find(~isS);
    c = zeros(nq, 1); c(ord(pos)) = cs(pos);
end

function x = extract_channel_signal_B(D, origin, grpName, chName)
% (same as in S05)
    x = [];
    if strcmp(origin, 'PFC')
        if ~isfield(D,'EEGChannelsData') || ~isfield(D,'EEGChannelsName'), return; end
        idx = find(strcmpi(string(D.EEGChannelsName), chName), 1);
        if isempty(idx), return; end
        x = D.EEGChannelsData(:, idx); return;
    end
    fns = fieldnames(D); dfs = fns(endsWith(fns,'ChannelsData')); dfs = setdiff(dfs, {'EEGChannelsData'}, 'stable');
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

function cmap = redblue(m)
    b = [0.02 0.19 0.38]; w = [1 1 1]; r = [0.55 0 0]; h = floor(m/2);
    cmap = [[linspace(b(1),w(1),h)' linspace(b(2),w(2),h)' linspace(b(3),w(3),h)']; ...
            [linspace(w(1),r(1),m-h)' linspace(w(2),r(2),m-h)' linspace(w(3),r(3),m-h)']];
end
