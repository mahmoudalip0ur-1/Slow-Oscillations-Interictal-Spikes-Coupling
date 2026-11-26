%% S02_SO_Detection.m
% =========================================================================
% Step 2 of 10 - Slow-oscillation (SO) detection in scalp EEG and SEEG
%
% WHAT IT DOES
%   Part A  Scalp EEG candidates: 60/120 Hz notch (zero-phase Butterworth),
%           common-average reference (mastoids excluded), 0.1-4 Hz zero-phase
%           band-pass, zero-crossing detection of candidate SOs in nocturnal
%           sleep (negative half-wave 0.25-1.0 s, SO duration 0.5-5 s),
%           outside artefact and seizure epochs.
%   Part B  Scalp SO selection: N2/N3 SOs in the top 25% by |trough
%           amplitude| (threshold computed per patient over all scalp
%           channels and recordings); frontal SOs with |trough| > 500 uV are
%           rejected as artefacts. Saves the retained SOs and computes the regional SO
%           density and trough amplitude (frontal, central, parietal,
%           occipital, temporal; region-specific artefact limits are used
%           for this summary only).
%   Part C  SEEG SOs (thalamus and SOZ), per contact: notch, 0.1-4 Hz
%           band-pass, polarity from gamma power (30-80 Hz) - the half-wave
%           with lower gamma power over the top 25% of sleep candidates is the
%           down-state and the signal is flipped when needed - then
%           down-state-anchored detection in sleep and in wakefulness
%           (negative half-wave 0.25-1.0 s, SO duration 0.5-5 s) and
%           selection of the top 25% by |trough amplitude| per contact,
%           separately for sleep (N2+N3) and wakefulness.
%   Every SO is stored with onset, end, trough, positive peak, the
%   negative-to-positive zero crossing (end of the down-state half-wave),
%   trough and peak-to-peak amplitude, stage and waveform kurtosis.
%   The kurtosis criterion (< 5) and gamma validation are applied in the
%   analysis steps (S05 onward).
%
% MANUSCRIPT  Methods 2.2-2.3; Figure 1D; Supplementary Figure S1
%
% INPUT   cfg.dirs.preproc  (S01 output and hypnograms)
% OUTPUT  cfg.dirs.so_scalp_cand  SO_Sub<subj>_<session>_Channel_<ch>_Candidates.mat
%         cfg.dirs.so_scalp       same file names, retained scalp SOs
%         cfg.dirs.so_seeg        Sub<subj>_<session>_SEEG_SO_Filtered.mat
%         cfg.dirs.analysis/Scalp_SO_topography/  (Figure 1D, Supp. Figure S1)
%
% HYPNOGRAM FILE (one per recording; manual AASM scoring, 30-s epochs)
%   hypnogram_table (Stage_Num: 0 W, 1 N1, 2 N2, 3 N3, 4 REM; Time_sec),
%   analysis_epoch_labels (1 = wake period, 3 = nocturnal sleep period),
%   artifactual_epoch_mask, seizure_epoch_mask (5 min before to 30 min after
%   each seizure), epoch_sec, total_epochs
% REQUIRES  MATLAB R2021a or later, Signal Processing and Statistics Toolboxes
% =========================================================================

cfg = config_study();
set(groot, 'defaultTextFontName', cfg.fig.font, 'defaultAxesFontName', cfg.fig.font);

RUN_SCALP_CANDIDATES = true;   % Part A
RUN_SCALP_SELECTION  = true;   % Part B
RUN_SEEG_DETECTION   = true;   % Part C

if RUN_SCALP_CANDIDATES, scalp_candidates(cfg);  end
if RUN_SCALP_SELECTION,  scalp_selection(cfg);   end
if RUN_SEEG_DETECTION,   seeg_detection(cfg);    end

%% =======================================================================
%% Analysis steps
%% =======================================================================

function scalp_candidates(cfg)
    %% ---------------- folders and recordings
    PREPROC_DIR = cfg.dirs.preproc;
    OUT_BASE    = cfg.dirs.so_scalp_cand;
    if ~exist(OUT_BASE, 'dir'), mkdir(OUT_BASE); end

    % Channels skipped in detection and in the common average (mastoids)
    EXCLUDE_CHANNELS = cfg.scalp.exclude_channels;

    % {subject, {sessions}} from cfg.sessions.all
    subs = unique(cfg.sessions.all(:,1), 'stable');
    patients_config = cell(numel(subs), 2);
    for iS = 1:numel(subs)
        patients_config{iS,1} = subs{iS};
        patients_config{iS,2} = cfg.sessions.all(strcmp(cfg.sessions.all(:,1), subs{iS}), 2)';
    end

    %% ================= MAIN LOOP ====================
    for iP = 1:size(patients_config, 1)
        subj = patients_config{iP, 1};
        day_list = patients_config{iP, 2};

        for iD = 1:numel(day_list)
            date_tag = day_list{iD};
            fprintf('\n========================================================\n');
            fprintf('>>> Processing Subject %s | %s\n', subj, date_tag);

            %% 1. Check and Load Hypnogram Info
            hypno_filename = sprintf('Data_Sub%s_%s%s', subj, date_tag, cfg.files.hypno_suffix);
            hypno_path = fullfile(PREPROC_DIR, hypno_filename);

            if ~exist(hypno_path, 'file')
                warning('Hypnogram info not found: %s. Skipping this session.', hypno_filename);
                continue;
            end
            H = load(hypno_path);

            %% 2. Check and Load EEG Data
            eeg_filename = sprintf('Data_Sub%s_%s%s', subj, date_tag, cfg.files.preproc_suffix);
            eeg_path = fullfile(PREPROC_DIR, eeg_filename);

            if ~exist(eeg_path, 'file')
                warning('Preprocessed EEG not found: %s. Skipping this session.', eeg_filename);
                continue;
            end

            S = load(eeg_path, 'EEGChannelsData', 'EEGChannelsName', 'Fs');
            if ~isfield(S, 'EEGChannelsData')
                warning('Missing Scalp EEG data in %s. Skipping.', eeg_filename);
                continue;
            end

            % MUST cast to double for filter stability
            X = double(S.EEGChannelsData);
            ch_names = S.EEGChannelsName;
            Fs = double(S.Fs);
            N_samples = size(X, 1);

            %% 2.5 Apply Notch Filters (60 Hz & 120 Hz)
            fprintf('    Applying 60 Hz and 120 Hz notch filters...\n');
        
            % Clean non-finite values before filtering to prevent NaN blow-ups
            X(~isfinite(X)) = 0;
        
            [z,p,k] = butter(2, [59 61]/(Fs/2), 'stop');
            [sos60, g60] = zp2sos(z, p, k);
            [z,p,k] = butter(2, [119 121]/(Fs/2), 'stop');
            [sos120, g120] = zp2sos(z, p, k);
        
            nCh = size(X, 2);
            for c = 1:nCh
                X(:,c) = filtfilt(sos60, g60, X(:,c));
                X(:,c) = filtfilt(sos120, g120, X(:,c));
            end

            %% 3. Create Sample-Wise Valid Sleep Mask
            valid_epochs = (H.analysis_epoch_labels == 3) & ...
                (~H.artifactual_epoch_mask) & ...
                (~H.seizure_epoch_mask);

            epoch_samples = round(H.epoch_sec * Fs);
            valid_mask = repelem(valid_epochs(:), epoch_samples);

            if length(valid_mask) > N_samples
                valid_mask = valid_mask(1:N_samples);
            elseif length(valid_mask) < N_samples
                valid_mask(end+1 : N_samples) = false;
            end

            if sum(valid_mask) == 0
                fprintf('    No valid nocturnal sleep epochs found. Skipping detection.\n');
                continue;
            end

            %% 3.5 Create Sample-Wise Stage Array
            stage_samples = NaN(N_samples, 1);
            if isfield(H, 'hypnogram_table') && ~isempty(H.hypnogram_table)
                try
                    if ismember('Stage_Num', H.hypnogram_table.Properties.VariableNames)
                        epoch_stages = double(H.hypnogram_table.Stage_Num);
                    else
                        error('Could not find Stage_Num column in the table.');
                    end

                    num_epochs_to_map = min(length(epoch_stages), H.total_epochs);
                    epoch_stages = epoch_stages(1:num_epochs_to_map);

                    stage_temp = repelem(epoch_stages(:), epoch_samples);

                    if length(stage_temp) > N_samples
                        stage_samples = stage_temp(1:N_samples);
                    else
                        stage_samples(1:length(stage_temp)) = stage_temp;
                    end
                catch ME
                    warning(ME.identifier, '    Could not parse stages from hypnogram: %s', ME.message);
                end
            end

            %% 4. Prepare Referencing (case-insensitive exclusion)
            % Keep original channel names for saving filenames, but do matching on normalized names.
            ch_names_str = string(ch_names(:));
            ch_names_norm = upper(strtrim(ch_names_str));
            exclude_norm  = upper(strtrim(string(EXCLUDE_CHANNELS(:))));

            exclude_mask = ismember(ch_names_norm, exclude_norm);
            process_idx  = find(~exclude_mask);

            % Compute Common Average Reference (excluding mastoids/bad channels)
            CAR_signal = mean(X(:, process_idx), 2, 'omitnan');

            %% 5. Run Detection per Channel
            for ci = process_idx(:)'
                chanName = ch_names{ci};

                outName = sprintf('SO_Sub%s_%s_Channel_%s_Candidates.mat', subj, date_tag, chanName);
                OutFullName = fullfile(OUT_BASE, outName);
                if exist(OutFullName, 'file')
                    fprintf('    [SKIP] %s already exists. Skipping detection.\n', outName);
                    continue;
                end

                fprintf('    [%s] detecting candidates...\n', chanName);

                sig_orig = X(:, ci);
                sig_avg  = X(:, ci) - CAR_signal;

                try
                    SO_Orig = Detect_SO_Candidates(sig_orig, Fs, valid_mask, stage_samples);
                    SO_Avg  = Detect_SO_Candidates(sig_avg,  Fs, valid_mask, stage_samples);

                    save(OutFullName, 'SO_Orig', 'SO_Avg', 'chanName', 'subj', 'date_tag', '-v7');
                    fprintf('        Found %d (Orig) / %d (Avg) candidates.\n', height(SO_Orig), height(SO_Avg));
                catch ME
                    warning('        Detection failed on %s: %s', chanName, ME.message);
                end
            end
        end
    end

    fprintf('\nAll done. Candidate results are saved in: %s\n', OUT_BASE);
end

function scalp_selection(cfg)
    %% ---------------- folders and channel exclusions
    PREPROC_DIR  = cfg.dirs.preproc;
    RESULTS_DIR  = cfg.dirs.so_scalp_cand;          % candidates from part A
    FILTERED_DIR = cfg.dirs.so_scalp;               % retained scalp SOs
    if ~exist(FILTERED_DIR, 'dir'), mkdir(FILTERED_DIR); end

    EXCLUDE_CHANS           = cfg.scalp.exclude_channels;
    patients_config         = unique(cfg.sessions.all(:,1), 'stable')';
    PATIENT_EXCLUDE_CHANS   = cfg.scalp.patient_exclusions;
    RECORDING_EXCLUDE_CHANS = cfg.scalp.recording_exclusions;

    % --- Exclude Entire Recordings ---
    EXCLUDE_RECORDINGS = {};

    % --- Session type ---
    INCLUDE_SESSIONS = 'nocturnal'; % 'nocturnal' | 'nap' | 'both'

    % --- Run parameters ---
    curr_ref = 'Avg';
    p2p_mult = 1;
    cond     = struct('name','Perc75+', 'type','perc', 'val',[75 100]);

    sem = @(x) nanstd(x,0,1) ./ sqrt(sum(~isnan(x),1));

    %% ================= POOL_PARAMS =================
    % Used ONLY in Pre-pass 1 to build the clean amplitude pool for percentile
    % computation. Only kurtosis and MaxCap fields are needed here — AmpSD and
    % MinSO are irrelevant at this stage.
    %
    % Fields:
    %   MAX_TROUGH_AMP_N2      — exclude N2 SOs with |trough| > this (µV)
    %   MAX_TROUGH_AMP_N3      — exclude N3 SOs with |trough| > this (µV)
    %   EXCLUDE_OUTLIER_KURT   — true = apply kurtosis filter to pool
    %   KURT_THRESHOLD         — maximum allowed waveform kurtosis

    POOL_PARAMS = struct();

    POOL_PARAMS.FRONTAL = struct( ...
        'MAX_TROUGH_AMP_N2',    500,   ...
        'MAX_TROUGH_AMP_N3',    500,   ...
        'EXCLUDE_OUTLIER_KURT', false, ...
        'KURT_THRESHOLD',       5      ...
    );

    POOL_PARAMS.CENTRAL = struct( ...
        'MAX_TROUGH_AMP_N2',    500,   ...
        'MAX_TROUGH_AMP_N3',    500,   ...
        'EXCLUDE_OUTLIER_KURT', false, ...
        'KURT_THRESHOLD',       5      ...
    );

    POOL_PARAMS.PARIETAL = struct( ...
        'MAX_TROUGH_AMP_N2',    500,   ...
        'MAX_TROUGH_AMP_N3',    500,   ...
        'EXCLUDE_OUTLIER_KURT', false,  ...
        'KURT_THRESHOLD',       5      ...
    );

    POOL_PARAMS.OCCIPITAL = struct( ...
        'MAX_TROUGH_AMP_N2',    500,    ...
        'MAX_TROUGH_AMP_N3',    500,    ...
        'EXCLUDE_OUTLIER_KURT', false,  ...
        'KURT_THRESHOLD',       5      ...
    );

    POOL_PARAMS.TEMPORAL = struct( ...
        'MAX_TROUGH_AMP_N2',    500,   ...
        'MAX_TROUGH_AMP_N3',    500,   ...
        'EXCLUDE_OUTLIER_KURT', false,  ...
        'KURT_THRESHOLD',       5      ...
    );

    %% ================= FINAL_PARAMS =================
    % Used in Pre-pass 2 (AmpSD statistics) and the Main Filter Pass.
    % These parameters directly determine which SOs survive into the output.
    %
    % Fields:
    %   MAX_TROUGH_AMP_N2      — Stage 7: exclude N2 SOs with |trough| > this (µV)
    %   MAX_TROUGH_AMP_N3      — Stage 7: exclude N3 SOs with |trough| > this (µV)
    %   APPLY_MIN_SO_CHAN       — post-filter density gate: enforce minimum count
    %   MIN_SO_COUNT_CHAN       — minimum total (N2+N3) SO count per channel
    %   EXCLUDE_OUTLIER_KURT   — Stage 6: apply kurtosis filter in final pass
    %   KURT_THRESHOLD         — Stage 6: maximum allowed waveform kurtosis
    %   EXCLUDE_OUTLIER_AMP_SD — Stage 8: apply per-channel amplitude SD filter
    %   AMP_SD_MULTIPLIER      — Stage 8: cutoff = channel_mean + k × channel_SD

    FINAL_PARAMS = struct();

    FINAL_PARAMS.FRONTAL = struct( ...
        'MAX_TROUGH_AMP_N2',      500,   ...
        'MAX_TROUGH_AMP_N3',      500,   ...
        'APPLY_MIN_SO_CHAN',       true,  ...
        'MIN_SO_COUNT_CHAN',       11,    ...
        'EXCLUDE_OUTLIER_KURT',   false, ...
        'KURT_THRESHOLD',         5,     ...
        'EXCLUDE_OUTLIER_AMP_SD', false, ...
        'AMP_SD_MULTIPLIER',      4      ...
    );

    FINAL_PARAMS.CENTRAL = struct( ...
        'MAX_TROUGH_AMP_N2',      80,   ...
        'MAX_TROUGH_AMP_N3',      80,   ...
        'APPLY_MIN_SO_CHAN',       true,  ...
        'MIN_SO_COUNT_CHAN',       11,    ...
        'EXCLUDE_OUTLIER_KURT',   false, ...
        'KURT_THRESHOLD',         5,     ...
        'EXCLUDE_OUTLIER_AMP_SD', false, ...
        'AMP_SD_MULTIPLIER',      4      ...
    );

    FINAL_PARAMS.PARIETAL = struct( ...
        'MAX_TROUGH_AMP_N2',      80,   ...
        'MAX_TROUGH_AMP_N3',      80,   ...
        'APPLY_MIN_SO_CHAN',       false, ...
        'MIN_SO_COUNT_CHAN',       1,     ...
        'EXCLUDE_OUTLIER_KURT',   true,  ...
        'KURT_THRESHOLD',         3,     ...
        'EXCLUDE_OUTLIER_AMP_SD', true,  ...
        'AMP_SD_MULTIPLIER',      1      ...
    );

    FINAL_PARAMS.OCCIPITAL = struct( ...
        'MAX_TROUGH_AMP_N2',      50,    ...
        'MAX_TROUGH_AMP_N3',      50,    ...
        'APPLY_MIN_SO_CHAN',       false, ...
        'MIN_SO_COUNT_CHAN',       1,     ...
        'EXCLUDE_OUTLIER_KURT',   true,  ...
        'KURT_THRESHOLD',         3,     ...
        'EXCLUDE_OUTLIER_AMP_SD', true,  ...
        'AMP_SD_MULTIPLIER',      1   ...
    );

    FINAL_PARAMS.TEMPORAL = struct( ...
        'MAX_TROUGH_AMP_N2',      50,   ...
        'MAX_TROUGH_AMP_N3',      50,   ...
        'APPLY_MIN_SO_CHAN',       false,  ...
        'MIN_SO_COUNT_CHAN',       1,    ...
        'EXCLUDE_OUTLIER_KURT',   true,  ...
        'KURT_THRESHOLD',         3,     ...
        'EXCLUDE_OUTLIER_AMP_SD', false, ...
        'AMP_SD_MULTIPLIER',      1    ...
    );

    %% ================= REGION → CHANNEL MAPPING =================
    REGIONS = struct();
    REGIONS.FRONTAL   = {'FP1','FP2','FPZ','F11','F9','F7','F5','F3','F1','FZ','F2','F4','F6','F8','F10','F12'};
    REGIONS.CENTRAL   = {'FC5','FC3','FC1','FCZ','FC2','FC4','FC6','C5','C3','C1','CZ','C2','C4','C6','CP5','CP3','CP1','CPZ','CP2','CP4','CP6'};
    REGIONS.PARIETAL  = {'P5','P3','P1','PZ','P2','P4','P6','PO7','PO3','POZ','PO4','PO8','P7','P8'};
    REGIONS.OCCIPITAL = {'O1','O2','OZ'};
    REGIONS.TEMPORAL  = {'T7','T8','T9','T10','T3','T4','T5','T6','TP7','TP8','TP9','TP10'};

    region_order = {'FRONTAL','CENTRAL','PARIETAL','OCCIPITAL','TEMPORAL'};
    nRegions     = numel(region_order);

    % Build channel → region lookup
    CHAN_TO_REGION = containers.Map();
    for ri_map = 1:nRegions
        rn_map      = region_order{ri_map};
        ch_list_map = REGIONS.(rn_map);
        for ci_map = 1:numel(ch_list_map)
            CHAN_TO_REGION(upper(ch_list_map{ci_map})) = rn_map;
        end
    end
    clear ri_map rn_map ch_list_map ci_map;

    %% ================= PARAMETER SUMMARY + CONSISTENCY CHECK =================
    fprintf('\n%s\n', repmat('=',1,70));
    fprintf('FILTER ORDER: NREM → P2P → [POOL: Kurt+MaxCap] → Percentile → [FINAL: Kurt+MaxCap+AmpSD]\n');
    fprintf('%s\n', repmat('=',1,70));

    fprintf('\nPOOL_PARAMS (Pre-pass 1 — percentile pool):\n');
    fprintf('  %-12s  %13s  %13s  %12s  %5s\n', ...
        'Region','MaxCap_N2(µV)','MaxCap_N3(µV)','Kurt_Thresh','Kurt?');
    for ri = 1:nRegions
        pp = POOL_PARAMS.(region_order{ri});
        fprintf('  %-12s  %13g  %13g  %12g  %5d\n', region_order{ri}, ...
            pp.MAX_TROUGH_AMP_N2, pp.MAX_TROUGH_AMP_N3, ...
            pp.KURT_THRESHOLD, pp.EXCLUDE_OUTLIER_KURT);
    end

    fprintf('\nFINAL_PARAMS (Main pass — surviving SOs):\n');
    fprintf('  %-12s  %13s  %13s  %12s  %5s  %10s  %6s  %7s  %6s\n', ...
        'Region','MaxCap_N2(µV)','MaxCap_N3(µV)','Kurt_Thresh','Kurt?', ...
        'AmpSD_mult','AmpSD?','MinSO_n','MinSO?');
    for ri = 1:nRegions
        fp = FINAL_PARAMS.(region_order{ri});
        fprintf('  %-12s  %13g  %13g  %12g  %5d  %10.2f  %6d  %7d  %6d\n', ...
            region_order{ri}, fp.MAX_TROUGH_AMP_N2, fp.MAX_TROUGH_AMP_N3, ...
            fp.KURT_THRESHOLD, fp.EXCLUDE_OUTLIER_KURT, ...
            fp.AMP_SD_MULTIPLIER, fp.EXCLUDE_OUTLIER_AMP_SD, ...
            fp.MIN_SO_COUNT_CHAN, fp.APPLY_MIN_SO_CHAN);
    end

    fprintf('\nConsistency check (POOL vs FINAL MaxCap):\n');
    any_mismatch = false;
    for ri = 1:nRegions
        rn = region_order{ri};
        pp = POOL_PARAMS.(rn); fp = FINAL_PARAMS.(rn);
        if pp.MAX_TROUGH_AMP_N2 ~= fp.MAX_TROUGH_AMP_N2 || ...
           pp.MAX_TROUGH_AMP_N3 ~= fp.MAX_TROUGH_AMP_N3
            fprintf('  *** WARNING [%s]: MaxCap differs — POOL [N2=%g/N3=%g] vs FINAL [N2=%g/N3=%g] µV\n', ...
                rn, pp.MAX_TROUGH_AMP_N2, pp.MAX_TROUGH_AMP_N3, ...
                fp.MAX_TROUGH_AMP_N2, fp.MAX_TROUGH_AMP_N3);
            fprintf('      Percentile pool includes amplitudes outside the final pass range.\n');
            any_mismatch = true;
        end
        if pp.EXCLUDE_OUTLIER_KURT && fp.EXCLUDE_OUTLIER_KURT && ...
           pp.KURT_THRESHOLD ~= fp.KURT_THRESHOLD
            fprintf('  *** NOTE  [%s]: Kurt threshold differs — POOL=%g vs FINAL=%g\n', ...
                rn, pp.KURT_THRESHOLD, fp.KURT_THRESHOLD);
        end
    end
    if ~any_mismatch
        fprintf('  OK — POOL and FINAL MaxCap values are identical for all regions.\n');
    end
    fprintf('%s\n\n', repmat('=',1,70));

    %% =====================================================================
    %% STAGE 1: FILTER AND SAVE
    %% =====================================================================
    fprintf('%s\n', repmat('=',1,70));
    fprintf('STAGE 1: Filtering SOs and saving survivors to:\n  %s\n', FILTERED_DIR);
    fprintf('%s\n\n', repmat('=',1,70));

    for si = 1:numel(patients_config)
        subj = patients_config{si};
        fprintf('--- Subject %s ---\n', subj);

        excl_patient = EXCLUDE_CHANS;
        if isKey(PATIENT_EXCLUDE_CHANS, subj)
            excl_patient = [excl_patient, PATIENT_EXCLUDE_CHANS(subj)]; %#ok<AGROW>
        end
        excl_patient = unique(upper(string(excl_patient)));

        file_pattern = sprintf('SO_Sub%s_*_Candidates.mat', subj);
        files = dir(fullfile(RESULTS_DIR, file_pattern));
        if isempty(files)
            fprintf('  No files found, skipping.\n');
            continue;
        end

        % Session and recording filtering
        unique_days_all = unique(extractBetween({files.name}, ...
            sprintf('SO_Sub%s_', subj), '_Channel_'));
        unique_days = filter_days_by_session(unique_days_all, INCLUDE_SESSIONS);

        keep_day = true(size(unique_days));
        for d = 1:numel(unique_days)
            if ismember([subj, '__', unique_days{d}], EXCLUDE_RECORDINGS)
                keep_day(d) = false;
            end
        end
        unique_days = unique_days(keep_day);
        if isempty(unique_days)
            fprintf('  No matching sessions, skipping.\n');
            continue;
        end

        keep_file = false(size(files));
        for fi = 1:numel(files)
            for d = 1:numel(unique_days)
                if contains(files(fi).name, unique_days{d})
                    keep_file(fi) = true; break;
                end
            end
        end
        files = files(keep_file);
        if isempty(files), continue; end

        % ================================================================
        % PRE-PASS 1: Build clean amplitude pool for percentile computation.
        %
        % Uses POOL_PARAMS kurtosis + MaxCap BEFORE computing the percentile.
        % This ensures outlier waveforms and implausibly large amplitudes are
        % excluded from the pool, making the percentile threshold representative
        % of morphologically valid SOs only.
        % ================================================================
        clean_pool_amps = [];
        pp1_counts = struct(); % for reporting
        for ri = 1:nRegions
            pp1_counts.(region_order{ri}) = struct('nrem_p2p',0,'post_kurt',0,'post_cap',0);
        end

        for fi = 1:numel(files)
            ch_pp = upper(extractBetween(files(fi).name, '_Channel_', '_Candidates.mat'));
            if isempty(ch_pp), continue; end
            ch_pp = ch_pp{1};
            if ~isKey(CHAN_TO_REGION, ch_pp), continue; end

            day_pp  = char(extractBetween(files(fi).name, ...
                sprintf('SO_Sub%s_', subj), '_Channel_'));
            excl_pp = build_exclusion_list(subj, day_pp, ...
                EXCLUDE_CHANS, PATIENT_EXCLUDE_CHANS, RECORDING_EXCLUDE_CHANS);
            if ismember(ch_pp, excl_pp), continue; end

            F_pp = load(fullfile(files(fi).folder, files(fi).name));
            T_pp = F_pp.(sprintf('SO_%s', curr_ref));
            if height(T_pp) == 0, continue; end

            rn_pp      = CHAN_TO_REGION(ch_pp);
            pp_reg     = POOL_PARAMS.(rn_pp);
            abs_tr_pp  = abs(T_pp.Trough_Amplitude_uV);
            idx_N2_pp  = (T_pp.Stage == 2);
            idx_N3_pp  = (T_pp.Stage == 3);
            idx_nrem_pp = idx_N2_pp | idx_N3_pp;
            idx_p2p_pp  = T_pp.Peak_to_Peak_uV >= (p2p_mult * abs_tr_pp);

            mask_nrem_p2p = idx_nrem_pp & idx_p2p_pp;
            pp1_counts.(rn_pp).nrem_p2p = pp1_counts.(rn_pp).nrem_p2p + sum(mask_nrem_p2p);

            % POOL kurtosis
            if pp_reg.EXCLUDE_OUTLIER_KURT && ...
                    ismember('Waveform_Kurtosis', T_pp.Properties.VariableNames)
                mask_kurt = mask_nrem_p2p & (T_pp.Waveform_Kurtosis <= pp_reg.KURT_THRESHOLD);
            else
                mask_kurt = mask_nrem_p2p;
            end
            pp1_counts.(rn_pp).post_kurt = pp1_counts.(rn_pp).post_kurt + sum(mask_kurt);

            % POOL MaxCap
            idx_cap_pp = (~idx_N2_pp | (abs_tr_pp <= pp_reg.MAX_TROUGH_AMP_N2)) & ...
                         (~idx_N3_pp | (abs_tr_pp <= pp_reg.MAX_TROUGH_AMP_N3));
            mask_pool  = mask_kurt & idx_cap_pp;
            pp1_counts.(rn_pp).post_cap = pp1_counts.(rn_pp).post_cap + sum(mask_pool);

            clean_pool_amps = [clean_pool_amps; abs_tr_pp(mask_pool)]; %#ok<AGROW>
        end

        % Compute percentile threshold from the clean pool
        pt_thresh_low = 0; pt_thresh_high = inf;
        if strcmp(cond.type,'perc') && ~isempty(clean_pool_amps)
            pt_thresh_low  = prctile(clean_pool_amps, cond.val(1));
            pt_thresh_high = prctile(clean_pool_amps, cond.val(2));
        elseif strcmp(cond.type,'meansd') && ~isempty(clean_pool_amps)
            pt_thresh_low  = mean(clean_pool_amps,'omitnan') + ...
                             std(clean_pool_amps,0,'omitnan') * cond.val;
            pt_thresh_high = inf;
        elseif strcmp(cond.type,'abs')
            pt_thresh_low = cond.val;
        end

        % Pre-pass 1 report
        fprintf('  Pre-pass 1 (POOL_PARAMS — clean pool for percentile):\n');
        fprintf('    %-12s  %10s  %11s  %10s  %10s\n', ...
            'Region','NREM+P2P','AfterKurt','AfterCap','Removed_%');
        for ri = 1:nRegions
            rn = region_order{ri};
            n0 = pp1_counts.(rn).nrem_p2p;
            nk = pp1_counts.(rn).post_kurt;
            nc = pp1_counts.(rn).post_cap;
            fprintf('    %-12s  %10d  %11d  %10d  %9.1f%%\n', ...
                rn, n0, nk, nc, 100*(n0-nc)/max(n0,1));
        end
        fprintf('    Pool size: %d SOs  →  Percentile window: [%.2f, %.2f] µV\n\n', ...
            numel(clean_pool_amps), pt_thresh_low, pt_thresh_high);

        % ================================================================
        % PRE-PASS 2: Build per-channel amplitude mean and SD for AmpSD.
        %
        % Uses FINAL_PARAMS kurtosis + MaxCap + percentile threshold.
        % AmpSD statistics therefore describe the same bounded, clean amplitude
        % window that the final pass operates on — keeping thresholds consistent.
        % ================================================================
        chan_amp_mean = containers.Map();
        chan_amp_std  = containers.Map();
        chan_amp_pool = containers.Map();

        for fi = 1:numel(files)
            ch_pp2 = upper(extractBetween(files(fi).name, '_Channel_', '_Candidates.mat'));
            if isempty(ch_pp2), continue; end
            ch_pp2 = ch_pp2{1};
            if ~isKey(CHAN_TO_REGION, ch_pp2), continue; end

            day_pp2  = char(extractBetween(files(fi).name, ...
                sprintf('SO_Sub%s_', subj), '_Channel_'));
            excl_pp2 = build_exclusion_list(subj, day_pp2, ...
                EXCLUDE_CHANS, PATIENT_EXCLUDE_CHANS, RECORDING_EXCLUDE_CHANS);
            if ismember(ch_pp2, excl_pp2), continue; end

            F_pp2 = load(fullfile(files(fi).folder, files(fi).name));
            T_pp2 = F_pp2.(sprintf('SO_%s', curr_ref));
            if height(T_pp2) == 0, continue; end

            fp_reg       = FINAL_PARAMS.(CHAN_TO_REGION(ch_pp2));
            abs_tr_pp2   = abs(T_pp2.Trough_Amplitude_uV);
            idx_N2_pp2   = (T_pp2.Stage == 2);
            idx_N3_pp2   = (T_pp2.Stage == 3);
            idx_nrem_pp2 = idx_N2_pp2 | idx_N3_pp2;
            idx_p2p_pp2  = T_pp2.Peak_to_Peak_uV >= (p2p_mult * abs_tr_pp2);

            % FINAL kurtosis
            if fp_reg.EXCLUDE_OUTLIER_KURT && ...
                    ismember('Waveform_Kurtosis', T_pp2.Properties.VariableNames)
                idx_kurt_pp2 = T_pp2.Waveform_Kurtosis <= fp_reg.KURT_THRESHOLD;
            else
                idx_kurt_pp2 = true(height(T_pp2), 1);
            end

            % FINAL MaxCap
            idx_cap_pp2 = (~idx_N2_pp2 | (abs_tr_pp2 <= fp_reg.MAX_TROUGH_AMP_N2)) & ...
                          (~idx_N3_pp2 | (abs_tr_pp2 <= fp_reg.MAX_TROUGH_AMP_N3));

            % Percentile
            idx_perc_pp2 = (abs_tr_pp2 >= pt_thresh_low) & (abs_tr_pp2 <= pt_thresh_high);

            keep_pp2 = idx_nrem_pp2 & idx_p2p_pp2 & idx_kurt_pp2 & idx_cap_pp2 & idx_perc_pp2;
            amps_pp2 = abs_tr_pp2(keep_pp2);
            if isempty(amps_pp2), continue; end

            if isKey(chan_amp_pool, ch_pp2)
                chan_amp_pool(ch_pp2) = [chan_amp_pool(ch_pp2); amps_pp2];
            else
                chan_amp_pool(ch_pp2) = amps_pp2;
            end
        end

        pool_keys = keys(chan_amp_pool);
        for ki = 1:numel(pool_keys)
            ck = pool_keys{ki};
            v  = chan_amp_pool(ck);
            chan_amp_mean(ck) = mean(v, 'omitnan');
            chan_amp_std(ck)  = std(v,  0, 'omitnan');
        end
        fprintf('  Pre-pass 2 (FINAL_PARAMS + Percentile — AmpSD stats): %d channels\n', numel(pool_keys));

        % Print per-channel AmpSD cutoffs for regions where it is active
        for ri = 1:nRegions
            fp_ri = FINAL_PARAMS.(region_order{ri});
            if ~fp_ri.EXCLUDE_OUTLIER_AMP_SD, continue; end
            for ci = 1:numel(REGIONS.(region_order{ri}))
                c = REGIONS.(region_order{ri}){ci};
                if isKey(chan_amp_mean,c) && isKey(chan_amp_std,c)
                    cutoff_c = chan_amp_mean(c) + fp_ri.AMP_SD_MULTIPLIER * chan_amp_std(c);
                    fprintf('    [%s] %s: mean=%.1f  SD=%.1f  cutoff(x%.2f)=%.1f µV\n', ...
                        region_order{ri}, c, chan_amp_mean(c), chan_amp_std(c), ...
                        fp_ri.AMP_SD_MULTIPLIER, cutoff_c);
                end
            end
        end
        fprintf('\n');

        % ================================================================
        % MAIN FILTER PASS: Apply all 8 stages using POOL_PARAMS (stages 3-4)
        % and FINAL_PARAMS (stages 6-8). Save surviving rows to FILTERED_DIR.
        % ================================================================
        total_in = 0; total_out = 0;

        for fi = 1:numel(files)
            ch_name = upper(extractBetween(files(fi).name, '_Channel_', '_Candidates.mat'));
            if isempty(ch_name), continue; end
            ch_name = ch_name{1};

            if ~isKey(CHAN_TO_REGION, ch_name), continue; end
            pp_reg = POOL_PARAMS.(CHAN_TO_REGION(ch_name));
            fp_reg = FINAL_PARAMS.(CHAN_TO_REGION(ch_name));

            day_tag_fi = char(extractBetween(files(fi).name, ...
                sprintf('SO_Sub%s_', subj), '_Channel_'));
            excl_rec = build_exclusion_list(subj, day_tag_fi, ...
                EXCLUDE_CHANS, PATIENT_EXCLUDE_CHANS, RECORDING_EXCLUDE_CHANS);

            F        = load(fullfile(files(fi).folder, files(fi).name));
            var_name = sprintf('SO_%s', curr_ref);
            T        = F.(var_name);

            % Excluded channel or empty: save zero-row table to keep file
            % structure consistent and avoid missing-file errors in Stage 2.
            if ismember(ch_name, excl_rec) || height(T) == 0
                T_filt = T(false,:);
                S.(var_name) = T_filt; %#ok<STRNU>
                save(fullfile(FILTERED_DIR, files(fi).name), '-struct', 'S');
                clear S;
                continue;
            end

            abs_trough = abs(T.Trough_Amplitude_uV);
            idx_N2     = (T.Stage == 2);
            idx_N3     = (T.Stage == 3);
            idx_nrem   = idx_N2 | idx_N3;

            % Stage 1: NREM
            mask = idx_nrem;

            % Stage 2: P2P
            mask = mask & (T.Peak_to_Peak_uV >= (p2p_mult * abs_trough));

            % Stage 3: POOL kurtosis
            if pp_reg.EXCLUDE_OUTLIER_KURT && ...
                    ismember('Waveform_Kurtosis', T.Properties.VariableNames)
                mask = mask & (T.Waveform_Kurtosis <= pp_reg.KURT_THRESHOLD);
            end

            % Stage 4: POOL MaxCap
            mask = mask & ...
                (~idx_N2 | (abs_trough <= pp_reg.MAX_TROUGH_AMP_N2)) & ...
                (~idx_N3 | (abs_trough <= pp_reg.MAX_TROUGH_AMP_N3));

            % Stage 5: Percentile threshold (from clean pool)
            mask = mask & (abs_trough >= pt_thresh_low) & (abs_trough <= pt_thresh_high);

            % Stage 6: FINAL kurtosis
            if fp_reg.EXCLUDE_OUTLIER_KURT && ...
                    ismember('Waveform_Kurtosis', T.Properties.VariableNames)
                mask = mask & (T.Waveform_Kurtosis <= fp_reg.KURT_THRESHOLD);
            end

            % Stage 7: FINAL MaxCap
            mask = mask & ...
                (~idx_N2 | (abs_trough <= fp_reg.MAX_TROUGH_AMP_N2)) & ...
                (~idx_N3 | (abs_trough <= fp_reg.MAX_TROUGH_AMP_N3));

            % Stage 8: FINAL AmpSD
            if fp_reg.EXCLUDE_OUTLIER_AMP_SD && ...
                    isKey(chan_amp_mean, ch_name) && isKey(chan_amp_std, ch_name)
                ch_cutoff = chan_amp_mean(ch_name) + ...
                            fp_reg.AMP_SD_MULTIPLIER * chan_amp_std(ch_name);
                mask = mask & (abs_trough <= ch_cutoff);
            end

            n_in  = height(T);
            n_out = sum(mask);
            total_in  = total_in  + n_in;
            total_out = total_out + n_out;

            % Save surviving rows with the same variable name
            T_filt = T(mask, :);
            S.(var_name) = T_filt; %#ok<STRNU>
            save(fullfile(FILTERED_DIR, files(fi).name), '-struct', 'S');
            clear S;

            fprintf('  %s  →  %d / %d SOs kept\n', files(fi).name, n_out, n_in);
        end

        fprintf('  Sub%s total: %d / %d SOs kept (%.1f%%)\n\n', ...
            subj, total_out, total_in, 100*total_out/max(total_in,1));
    end

    fprintf('Stage 1 complete. Filtered files saved to:\n  %s\n\n', FILTERED_DIR);

    %% =====================================================================
    %% STAGE 2: LOAD FILTERED FILES AND PLOT
    %% (No re-filtering applied — files already contain only survivors)
    %% =====================================================================
    fprintf('%s\n', repmat('=',1,70));
    fprintf('STAGE 2: Loading filtered SOs and plotting density / amplitude\n');
    fprintf('%s\n\n', repmat('=',1,70));

    % Build master channel list from filtered folder
    all_chan_set = {};
    for si = 1:numel(patients_config)
        subj      = patients_config{si};
        files_tmp = dir(fullfile(FILTERED_DIR, sprintf('SO_Sub%s_*_Candidates.mat', subj)));
        for fi = 1:numel(files_tmp)
            ch = upper(extractBetween(files_tmp(fi).name, '_Channel_', '_Candidates.mat'));
            if ~isempty(ch) && ~ismember(ch{1}, EXCLUDE_CHANS)
                all_chan_set{end+1} = ch{1}; %#ok<SAGROW>
            end
        end
    end
    master_chan_list = unique(all_chan_set);
    sorted_chans = {};
    for ri = 1:nRegions
        matched      = intersect(REGIONS.(region_order{ri}), master_chan_list, 'stable');
        sorted_chans = [sorted_chans, matched]; %#ok<AGROW>
    end
    leftover         = setdiff(master_chan_list, sorted_chans);
    master_chan_list = [sorted_chans, sort(leftover)];
    nChans           = numel(master_chan_list);
    fprintf('Master channel list: %d channels\n', nChans);

    % Output matrices (subjects × regions)
    density_N2  = nan(numel(patients_config), nRegions);
    density_N3  = nan(numel(patients_config), nRegions);
    density_ALL = nan(numel(patients_config), nRegions);
    negamp_N2   = nan(numel(patients_config), nRegions);
    negamp_N3   = nan(numel(patients_config), nRegions);
    negamp_ALL  = nan(numel(patients_config), nRegions);

    for si = 1:numel(patients_config)
        subj = patients_config{si};
        fprintf('--- Subject %s ---\n', subj);

        excl_patient = EXCLUDE_CHANS;
        if isKey(PATIENT_EXCLUDE_CHANS, subj)
            excl_patient = [excl_patient, PATIENT_EXCLUDE_CHANS(subj)]; %#ok<AGROW>
        end
        excl_patient = unique(upper(string(excl_patient)));

        files = dir(fullfile(FILTERED_DIR, sprintf('SO_Sub%s_*_Candidates.mat', subj)));
        if isempty(files), continue; end

        % Session and recording filtering
        unique_days_all = unique(extractBetween({files.name}, ...
            sprintf('SO_Sub%s_', subj), '_Channel_'));
        unique_days = filter_days_by_session(unique_days_all, INCLUDE_SESSIONS);

        keep_day = true(size(unique_days));
        for d = 1:numel(unique_days)
            if ismember([subj, '__', unique_days{d}], EXCLUDE_RECORDINGS)
                keep_day(d) = false;
            end
        end
        unique_days = unique_days(keep_day);
        if isempty(unique_days), continue; end

        keep_file = false(size(files));
        for fi = 1:numel(files)
            for d = 1:numel(unique_days)
                if contains(files(fi).name, unique_days{d})
                    keep_file(fi) = true; break;
                end
            end
        end
        files = files(keep_file);
        if isempty(files), continue; end

        % Load hypnogram minutes
        mins_N2 = 0; mins_N3 = 0;
        for d = 1:numel(unique_days)
            hypno_path = fullfile(PREPROC_DIR, ...
                sprintf('Data_Sub%s_%s%s', subj, unique_days{d}, cfg.files.hypno_suffix));
            if exist(hypno_path,'file')
                H = load(hypno_path, 'hypnogram_table', 'epoch_sec');
                if isfield(H,'hypnogram_table')
                    mins_N2 = mins_N2 + sum(H.hypnogram_table.Stage_Num==2) * (H.epoch_sec/60);
                    mins_N3 = mins_N3 + sum(H.hypnogram_table.Stage_Num==3) * (H.epoch_sec/60);
                end
            end
        end
        mins_ALL = mins_N2 + mins_N3;
        if mins_ALL <= 0, continue; end

        % Initialise per-region channel accumulators
        region_chan_counts = cell(nRegions, 1);
        for ri = 1:nRegions
            nch = numel(REGIONS.(region_order{ri}));
            region_chan_counts{ri} = struct( ...
                'ch',      cell(nch,1), ...
                'cnt_N2',  num2cell(zeros(nch,1)), ...
                'cnt_N3',  num2cell(zeros(nch,1)), ...
                'cnt_ALL', num2cell(zeros(nch,1)), ...
                'amps_N2', cell(nch,1), ...
                'amps_N3', cell(nch,1), ...
                'amps_ALL',cell(nch,1));
            for ci = 1:nch
                region_chan_counts{ri}(ci).ch       = REGIONS.(region_order{ri}){ci};
                region_chan_counts{ri}(ci).amps_N2  = [];
                region_chan_counts{ri}(ci).amps_N3  = [];
                region_chan_counts{ri}(ci).amps_ALL = [];
            end
        end

        % Per-file accumulation — no re-filtering, files are already survivors
        for fi = 1:numel(files)
            ch_name = upper(extractBetween(files(fi).name, '_Channel_', '_Candidates.mat'));
            if isempty(ch_name), continue; end
            ch_name = ch_name{1};
            if ~isKey(CHAN_TO_REGION, ch_name), continue; end

            ch_region_name = CHAN_TO_REGION(ch_name);
            day_tag_fi     = char(extractBetween(files(fi).name, ...
                sprintf('SO_Sub%s_', subj), '_Channel_'));
            excl_rec = build_exclusion_list(subj, day_tag_fi, ...
                EXCLUDE_CHANS, PATIENT_EXCLUDE_CHANS, RECORDING_EXCLUDE_CHANS);
            if ismember(ch_name, excl_rec), continue; end

            F = load(fullfile(files(fi).folder, files(fi).name));
            T = F.(sprintf('SO_%s', curr_ref));
            if height(T) == 0, continue; end

            idx_N2     = (T.Stage == 2);
            idx_N3     = (T.Stage == 3);
            cnt_N2     = sum(idx_N2);
            cnt_N3     = sum(idx_N3);
            cnt_ALL    = cnt_N2 + cnt_N3;
            trough_raw = T.Trough_Amplitude_uV;

            ri_idx = find(strcmp(region_order, ch_region_name));
            ch_idx_in_region = find(strcmp({region_chan_counts{ri_idx}.ch}, ch_name));
            if ~isempty(ch_idx_in_region)
                ci_r = ch_idx_in_region(1);
                region_chan_counts{ri_idx}(ci_r).cnt_N2  = region_chan_counts{ri_idx}(ci_r).cnt_N2  + cnt_N2;
                region_chan_counts{ri_idx}(ci_r).cnt_N3  = region_chan_counts{ri_idx}(ci_r).cnt_N3  + cnt_N3;
                region_chan_counts{ri_idx}(ci_r).cnt_ALL = region_chan_counts{ri_idx}(ci_r).cnt_ALL + cnt_ALL;
                region_chan_counts{ri_idx}(ci_r).amps_N2  = [region_chan_counts{ri_idx}(ci_r).amps_N2;  trough_raw(idx_N2)];
                region_chan_counts{ri_idx}(ci_r).amps_N3  = [region_chan_counts{ri_idx}(ci_r).amps_N3;  trough_raw(idx_N3)];
                region_chan_counts{ri_idx}(ci_r).amps_ALL = [region_chan_counts{ri_idx}(ci_r).amps_ALL; trough_raw];
            end
        end

        % Regional density & amplitude — MIN_SO_COUNT_CHAN from FINAL_PARAMS
        for ri = 1:nRegions
            fp  = FINAL_PARAMS.(region_order{ri});   % <-- uses FINAL_PARAMS for MinSO gate
            rcc = region_chan_counts{ri};

            vals_dN2 = []; vals_dN3 = []; vals_dALL = [];
            vals_aN2 = []; vals_aN3 = []; vals_aALL = [];

            for ci = 1:numel(rcc)
                c = rcc(ci).ch;
                if ismember(c, excl_patient), continue; end

                % Min-SO gate (cross-recording total count)
                if fp.APPLY_MIN_SO_CHAN && rcc(ci).cnt_ALL < fp.MIN_SO_COUNT_CHAN
                    continue;
                end

                if rcc(ci).cnt_N2  > 0, vals_dN2(end+1)  = rcc(ci).cnt_N2  / max(mins_N2,  eps); end %#ok<AGROW>
                if rcc(ci).cnt_N3  > 0, vals_dN3(end+1)  = rcc(ci).cnt_N3  / max(mins_N3,  eps); end %#ok<AGROW>
                if rcc(ci).cnt_ALL > 0, vals_dALL(end+1) = rcc(ci).cnt_ALL / max(mins_ALL, eps); end %#ok<AGROW>

                if ~isempty(rcc(ci).amps_N2),  vals_aN2(end+1)  = mean(rcc(ci).amps_N2,  'omitnan'); end %#ok<AGROW>
                if ~isempty(rcc(ci).amps_N3),  vals_aN3(end+1)  = mean(rcc(ci).amps_N3,  'omitnan'); end %#ok<AGROW>
                if ~isempty(rcc(ci).amps_ALL), vals_aALL(end+1) = mean(rcc(ci).amps_ALL, 'omitnan'); end %#ok<AGROW>
            end

            density_N2(si,ri)  = mean(vals_dN2,  'omitnan');
            density_N3(si,ri)  = mean(vals_dN3,  'omitnan');
            density_ALL(si,ri) = mean(vals_dALL, 'omitnan');
            negamp_N2(si,ri)   = mean(vals_aN2,  'omitnan');
            negamp_N3(si,ri)   = mean(vals_aN3,  'omitnan');
            negamp_ALL(si,ri)  = mean(vals_aALL, 'omitnan');

            fprintf('  Sub%s %-10s: ALL=%d SOs | density=%.3f/min | nChans=%d\n', ...
                subj, region_order{ri}, sum([rcc.cnt_ALL]), density_ALL(si,ri), numel(vals_dALL));
        end
    end

    %% ---- Group statistics ----
    gd_N2  = nanmean(density_N2,1);   gs_N2  = sem(density_N2);
    ga_N2  = nanmean(negamp_N2,1);    gaS_N2 = sem(negamp_N2);
    gd_N3  = nanmean(density_N3,1);   gs_N3  = sem(density_N3);
    ga_N3  = nanmean(negamp_N3,1);    gaS_N3 = sem(negamp_N3);
    gd_ALL = nanmean(density_ALL,1);  gs_ALL = sem(density_ALL);
    ga_ALL = nanmean(negamp_ALL,1);   gaS_ALL= sem(negamp_ALL);

    %% ---- Figure: Regional Bar Plots (density + amplitude) ----
    fig_title = sprintf('Filtered SOs | %s | %s | P2P>%gx | %s ', ...
        curr_ref, cond.name, p2p_mult, INCLUDE_SESSIONS);

    nRows = 3;   % N2 / N3 / N2+N3
    nCols = 2;   % density | amplitude

    f1 = figure('Color','w','Name',fig_title,'Position',[100 100 900 900]);
    tl1 = tiledlayout(nRows, nCols, 'Padding','compact','TileSpacing','compact');

    xtick_cfg = @(ax) set(ax,'XTick',1:nRegions,'XTickLabel',region_order,'XTickLabelRotation',15);

    stage_grp_d  = {gd_N2,  gd_N3,  gd_ALL};
    stage_grp_gs = {gs_N2,  gs_N3,  gs_ALL};
    stage_grp_a  = {ga_N2,  ga_N3,  ga_ALL};
    stage_grp_as = {gaS_N2, gaS_N3, gaS_ALL};
    stage_labels_row = {'N2','N3','N2+N3'};

    for row = 1:nRows
        % Col 1: Density
        ax = nexttile(tl1);
        bar(stage_grp_d{row},'BarWidth',.5,'FaceColor',[.2 .6 .8]); hold on;
        errorbar(1:nRegions, stage_grp_d{row}, stage_grp_gs{row}, ...
            'k','LineStyle','none','LineWidth',1.2);
        title(sprintf('%s Density', stage_labels_row{row}));
        ylabel('events/min');
        xtick_cfg(ax);

        % Col 2: Amplitude
        ax = nexttile(tl1);
        bar(stage_grp_a{row},'BarWidth',.5,'FaceColor',[.8 .4 .4]); hold on;
        errorbar(1:nRegions, stage_grp_a{row}, stage_grp_as{row}, ...
            'k','LineStyle','none','LineWidth',1.2);
        title(sprintf('%s Trough Amplitude', stage_labels_row{row}));
        ylabel('µV');
        xtick_cfg(ax);
    end

    sgtitle(tl1, fig_title, 'FontWeight','bold','FontSize',13);

    % Figure 1D (NREM) and Supplementary Figure S1 (N2, N3): regional SO density and trough amplitude
    outFig = fullfile(cfg.dirs.analysis, 'Scalp_SO_topography');
    if ~exist(outFig, 'dir'), mkdir(outFig); end
    saveas(f1, fullfile(outFig, 'Scalp_SO_density_amplitude_by_region.png'));
    writetable(table(string(region_order(:)), gd_N2(:), gs_N2(:), ga_N2(:), gaS_N2(:), gd_N3(:), gs_N3(:), ga_N3(:), gaS_N3(:), gd_ALL(:), gs_ALL(:), ga_ALL(:), gaS_ALL(:), ...
        'VariableNames', {'Region','Density_N2','SEM_Density_N2','Amp_N2','SEM_Amp_N2','Density_N3','SEM_Density_N3','Amp_N3','SEM_Amp_N3','Density_NREM','SEM_Density_NREM','Amp_NREM','SEM_Amp_NREM'}), ...
        fullfile(outFig, 'Scalp_SO_density_amplitude_by_region.csv'));

    disp('Complete.');

    %% ================= HELPER FUNCTIONS =================
end

function seeg_detection(cfg)
    %% ---------------- folders
    PREPROC_DIR  = cfg.dirs.preproc;

    % Top percentage of SOs kept per channel, ranked by |trough amplitude|,
    % computed separately for sleep (N2+N3) and wakefulness (Methods 2.3)
    TOP_SO_PERCENT_SLEEP = 25;
    TOP_SO_PERCENT_WAKE  = 25;

    FILTERED_DIR = cfg.dirs.so_seeg;
    if ~exist(FILTERED_DIR, 'dir'); mkdir(FILTERED_DIR); end

    % Optional filters (leave empty to process all)
    SUBJECT_FILTER = {};      % e.g. {'001','029'}
    FILE_CONTAINS  = {};      % e.g. {'Feb'}

    % Resumable mode: if enabled, skip any session whose output .mat file
    % already exists in FILTERED_DIR (no recomputation). Default enabled.
    RESUME_SKIP_EXISTING = true;

    % Minimum polarity confidence . conf = higher/lower gamma ratio.
    MIN_POLARITY_CONFIDENCE = 1.0;

    % Process only thalamic groups? 
    ONLY_THALAMIC = false;

    % Channels excluded from detection 
    EXCLUDE_CHANNELS = {'M1','M2'};

    %% ================= DETECTION PARAMETERS  =================
    params = struct();

    params.so_band_hz         = [0.1 4.00];   % SO bandpass
    params.so_filter_order    = 2;            % butter order (4th-order bandpass after filtfilt)

    params.min_halfwave_sec   = 0.25;         % negative (down-state) half-wave duration limits (s),
    params.max_halfwave_sec   = 1.00;         % as for scalp EEG (Methods 2.3)
    params.min_fullwave_sec   = 0.50;
    params.max_fullwave_sec   = 5.00;
    params.require_full_event_in_valid_mask = true;

    params.gamma_band_hz      = [30 80];      % gamma for down-state polarity
    params.gamma_filter_order = 4;
    params.min_events_for_polarity = 2;
    params.polarity_top_pct   = 25;           % top 25% of sleep candidates by |trough| for the gamma decision (Methods 2.3)

    % Notch 
    params.apply_notch        = true;
    params.notch60_hz         = [59 61];
    params.notch120_hz        = [119 121];
    params.notch_filter_order = 4;

    params.verbose            = true;

    %% ================= FIND INPUT FILES =================
    filePattern = fullfile(PREPROC_DIR, ...
        ['Data_Sub*' cfg.files.preproc_suffix]);
    matFiles = dir(filePattern);
    if isempty(matFiles)
        error('No preprocessed SEEG files found in: %s', PREPROC_DIR);
    end
    fprintf('Found %d candidate preprocessed file(s).\n', numel(matFiles));

    grandSleep = 0; grandWake = 0; grandChanKept = 0; grandChanDrop = 0;

    %% ================= MAIN LOOP =================
    for iFile = 1:numel(matFiles)
        matName = matFiles(iFile).name;
        matPath = fullfile(matFiles(iFile).folder, matName);

        if ~passesFilenameFilters(matName, SUBJECT_FILTER, FILE_CONTAINS); continue; end

        [subjID, dateTag] = parseSubjectAndDateFromFilename(matName, cfg.files.preproc_suffix);
        if isempty(subjID)
            warning('Could not parse subject/date from: %s. Skipping.', matName); continue;
        end

        fprintf('\n============================================================\n');
        fprintf('Subject %s | %s\n', subjID, dateTag);

        % --- Resumable check: skip if output already exists (no recompute) ---
        outName = sprintf('Sub%s_%s_SEEG_SO_Filtered.mat', subjID, dateTag);
        outPath = fullfile(FILTERED_DIR, outName);
        if RESUME_SKIP_EXISTING && isfile(outPath)
            fprintf('  Output already exists, skipping (resume): %s\n', outName);
            continue;
        end

        hypnoPath = fullfile(PREPROC_DIR, sprintf('Data_Sub%s_%s%s', subjID, dateTag, cfg.files.hypno_suffix));
        if ~exist(hypnoPath, 'file')
            warning('Hypnogram info missing for %s. Skipping.', matName); continue;
        end

        S = load(matPath);
        H = load(hypnoPath);

        if ~isfield(S, 'Fs'); warning('Fs not found in %s. Skipping.', matName); continue; end
        Fs = double(S.Fs);

        % --- Notch filters (per session) ---
        if params.apply_notch
            d60 = designfilt('bandstopiir', 'FilterOrder', params.notch_filter_order, ...
                'HalfPowerFrequency1', params.notch60_hz(1),  'HalfPowerFrequency2', params.notch60_hz(2), ...
                'DesignMethod', 'butter', 'SampleRate', Fs);
            d120 = designfilt('bandstopiir', 'FilterOrder', params.notch_filter_order, ...
                'HalfPowerFrequency1', params.notch120_hz(1), 'HalfPowerFrequency2', params.notch120_hz(2), ...
                'DesignMethod', 'butter', 'SampleRate', Fs);
        end

        [vm_sleep_full, vm_wake_full, stage_full] = buildValidMasksAndStage(H, Fs, S);
        if isempty(vm_sleep_full)
            warning('Could not construct valid masks for %s. Skipping.', matName); continue;
        end

        groupInfo = listSEEGChannelSets(S, ONLY_THALAMIC, EXCLUDE_CHANNELS);
        if isempty(groupInfo)
            warning('No SEEG groups found in %s. Skipping.', matName); continue;
        end

        % --- SO bandpass design (per session) ---
        [zb,pb,kb] = butter(params.so_filter_order, params.so_band_hz/(Fs/2), 'bandpass');
        [sos_so, g_so] = zp2sos(zb,pb,kb);
        [zg,pg,kg] = butter(params.gamma_filter_order, params.gamma_band_hz/(Fs/2), 'bandpass');
        [sos_g, g_g] = zp2sos(zg,pg,kg);

        allEvents_Sleep = {};
        allEvents_Wake  = {};
        summaryRows     = {};
        sessSleep = 0; sessWake = 0; sessKept = 0; sessDrop = 0;

        for iGroup = 1:numel(groupInfo)
            groupName  = char(groupInfo(iGroup).GroupName);
            dataField  = char(groupInfo(iGroup).DataField);
            nameField  = char(groupInfo(iGroup).NameField);
            keepMask   = logical(groupInfo(iGroup).KeepMask(:)');

            X = double(S.(dataField));
            chNames = normalizeChannelNames(S.(nameField));

            nMin = min(size(X,2), numel(chNames));
            if nMin == 0; continue; end
            X = X(:,1:nMin); chNames = chNames(1:nMin); keepMask = keepMask(1:nMin);
            X = X(:, keepMask); chNames = chNames(keepMask);
            if isempty(chNames); continue; end

            % Align lengths to masks
            nT = min(size(X,1), numel(vm_sleep_full));
            X      = X(1:nT, :);
            vm_s   = vm_sleep_full(1:nT);
            vm_w   = vm_wake_full(1:nT);
            ss     = stage_full(1:nT);
            wake_ss = zeros(nT,1);   % wake events all labelled stage 0

            fprintf('  Group %-14s | %d channel(s)\n', groupName, size(X,2));

            for iCh = 1:size(X,2)
                chName = char(chNames{iCh});

                % --- Preprocess (notch + clean) ---
                x = double(X(:, iCh));
                x(~isfinite(x)) = 0;
                if params.apply_notch
                    x = filtfilt(d60, x);
                    x = filtfilt(d120, x);
                end

                % --- Filtered signals (computed ONCE) ---
                x_so   = filtfilt(sos_so, g_so, x);            % 0.1-4 Hz
                x_g    = filtfilt(sos_g,  g_g,  x);            % 30-80 Hz
                gpow   = (x_g).^2;                             % gamma power (squared band-passed signal)

                % ===== PASS 1: agnostic candidates in NREM (for polarity only) =====
                cand = detectAgnostic(x_so, Fs, vm_s, params);

                % ===== GAMMA POLARITY DECISION (sleep only) =====
                pol = estimatePolarity(x_so, gpow, cand, params);

                if strcmpi(char(pol.down_state_sign), 'undetermined')
                    summaryRows{end+1} = makeRow(chName, groupName, pol.n_cand, 0, 0, 0, NaN, NaN, false, ...
                        'dropped_undetermined_polarity'); %#ok<AGROW>
                    sessDrop = sessDrop + 1;
                    if params.verbose
                        fprintf('    %-16s polarity=undetermined - dropped\n', chName); end
                    continue;
                end
                if isfinite(pol.confidence_ratio) && pol.confidence_ratio < MIN_POLARITY_CONFIDENCE
                    summaryRows{end+1} = makeRow(chName, groupName, pol.n_cand, 0, 0, 0, NaN, NaN, false, ...
                        sprintf('dropped_low_confidence(%.2f)', pol.confidence_ratio)); %#ok<AGROW>
                    sessDrop = sessDrop + 1;
                    continue;
                end

                shouldFlip = logical(pol.should_flip);

                % ===== PASS 2: sign-corrected, down-state-anchored detection =====
                % filtfilt is linear and zero-phase, so a flipped channel is exactly
                % -x_so. The down state is now always the negative half-wave.
                if shouldFlip, x_corr = -x_so; else, x_corr = x_so; end

                Tsleep_raw = detectAnchored(x_corr, Fs, vm_s, ss,      params);
                Twake_raw  = detectAnchored(x_corr, Fs, vm_w, wake_ss, params);

                % ---- Sleep: stage gate (N2/N3) + amplitude gate (top X%) ----
                nFinalSleep = 0; pctThreshS = NaN; nCandSleep = height(Tsleep_raw);
                if nCandSleep > 0
                    sMask = (Tsleep_raw.StageMode == 2) | (Tsleep_raw.StageMode == 3);
                    candS = Tsleep_raw(sMask, :);
                    if height(candS) > 0
                        aTr        = abs(candS.Trough_Val);
                        pctThreshS = prctile(aTr, 100 - TOP_SO_PERCENT_SLEEP);
                        candS      = candS(aTr >= pctThreshS, :);
                        nFinalSleep = height(candS);
                        if nFinalSleep > 0
                            allEvents_Sleep{end+1} = buildSimplifiedTable(candS, chName, groupName, Fs); %#ok<AGROW>
                        end
                    end
                end

                % ---- Wake: stage gate (0) + amplitude gate (top X%) ----
                nFinalWake = 0; pctThreshW = NaN; nCandWake = height(Twake_raw);
                if nCandWake > 0
                    wMask = (Twake_raw.StageMode == 0);
                    candW = Twake_raw(wMask, :);
                    if height(candW) > 0
                        aTr        = abs(candW.Trough_Val);
                        pctThreshW = prctile(aTr, 100 - TOP_SO_PERCENT_WAKE);
                        candW      = candW(aTr >= pctThreshW, :);
                        nFinalWake = height(candW);
                        if nFinalWake > 0
                            allEvents_Wake{end+1} = buildSimplifiedTable(candW, chName, groupName, Fs); %#ok<AGROW>
                        end
                    end
                end

                if nFinalSleep == 0 && nFinalWake == 0
                    summaryRows{end+1} = makeRow(chName, groupName, nCandSleep, nCandWake, 0, 0, ...
                        pctThreshS, pctThreshW, shouldFlip, 'no_survivors'); %#ok<AGROW>
                    sessDrop = sessDrop + 1;
                else
                    summaryRows{end+1} = makeRow(chName, groupName, nCandSleep, nCandWake, ...
                        nFinalSleep, nFinalWake, pctThreshS, pctThreshW, shouldFlip, 'OK'); %#ok<AGROW>
                    sessSleep = sessSleep + nFinalSleep;
                    sessWake  = sessWake  + nFinalWake;
                    sessKept  = sessKept  + 1;
                end

                if params.verbose
                    fTag = ''; if shouldFlip, fTag = ' [flipped]'; end
                    fprintf('    %-16s sleep:%4d->%4d | wake:%4d->%4d%s\n', ...
                        chName, nCandSleep, nFinalSleep, nCandWake, nFinalWake, fTag);
                end
            end
        end

        % ---- Assemble session tables ----
        if isempty(allEvents_Sleep), SO_SEEG_Sleep = buildEmptyTable(); else, SO_SEEG_Sleep = vertcat(allEvents_Sleep{:}); end
        if isempty(allEvents_Wake),  SO_SEEG_Wake  = buildEmptyTable(); else, SO_SEEG_Wake  = vertcat(allEvents_Wake{:});  end

        % ---- Integrity guard: enforce clean morphology ----
        SO_SEEG_Sleep = enforceCleanMorphology(SO_SEEG_Sleep);
        SO_SEEG_Wake  = enforceCleanMorphology(SO_SEEG_Wake);

        summary = buildSummaryStruct(subjID, dateTag, summaryRows, ...
            TOP_SO_PERCENT_SLEEP, TOP_SO_PERCENT_WAKE);

        save(outPath, 'SO_SEEG_Sleep', 'SO_SEEG_Wake', 'summary', '-v7.3');

        nN2 = 0; nN3 = 0; nW = 0;
        if height(SO_SEEG_Sleep) > 0
            nN2 = sum(SO_SEEG_Sleep.Stage == 2); nN3 = sum(SO_SEEG_Sleep.Stage == 3);
        end
        if height(SO_SEEG_Wake) > 0, nW = sum(SO_SEEG_Wake.Stage == 0); end

        fprintf('  Saved %s | chans kept=%d drop=%d | sleep=%d (N2=%d N3=%d) wake=%d\n', ...
            outName, sessKept, sessDrop, sessSleep, nN2, nN3, nW);

        grandSleep = grandSleep + sessSleep; grandWake = grandWake + sessWake;
        grandChanKept = grandChanKept + sessKept; grandChanDrop = grandChanDrop + sessDrop;
    end

    fprintf('\n============================================================\n');
    fprintf('ALL SESSIONS COMPLETE\n');
    fprintf('  Channels kept    : %d\n', grandChanKept);
    fprintf('  Channels dropped : %d\n', grandChanDrop);
    fprintf('  Sleep SOs        : %d (top %d%%)\n', grandSleep, TOP_SO_PERCENT_SLEEP);
    fprintf('  Wake  SOs        : %d (top %d%%)\n', grandWake,  TOP_SO_PERCENT_WAKE);
    fprintf('  Output folder    : %s\n', FILTERED_DIR);
    fprintf('============================================================\n');


    %% ======================= LOCAL FUNCTIONS =======================
end

%% =======================================================================
%% Local functions
%% =======================================================================

function SO_events = Detect_SO_Candidates(eeg_signal, fs, valid_mask, stage_signal)
    % Detect_SO_Candidates - Detects slow oscillation candidates without amplitude thresholds.
    % 
    % Inputs:
    %   eeg_signal   : 1D array of the EEG channel data
    %   fs           : Sampling frequency
    %   valid_mask   : 1D boolean array indicating valid nocturnal sleep
    %   stage_signal : 1D numeric array indicating sleep stage per sample
    
    %% Filter Parameters
    low_cutoff = 0.1;       % Low-pass filter cutoff (Hz)
    high_cutoff = 4.0;      % High-pass filter cutoff (Hz)
    
    %% Morphological Duration Criteria (Seconds)
    min_neg_halfwave = 0.25; 
    max_neg_halfwave = 1.0;  
    min_SO_duration = 0.5;   
    max_SO_duration = 5.0;   
    
    %% **Detection Parameters**
    % 1. Handle ALL non-finite values (NaN, Inf, -Inf)
    eeg_signal(~isfinite(eeg_signal)) = 0; 
    
    % 2. Design the filter using Zero-Pole-Gain for numerical stability at low frequencies
    % Using order 2 here creates a 4th order bandpass overall (ideal for SO)
    [z, p, k] = butter(2, [low_cutoff high_cutoff]/(fs/2), 'bandpass');
    [sos, g] = zp2sos(z, p, k);
    eeg_filtered = filtfilt(sos, g, eeg_signal);
    
    %% Zero-Crossing Detection
    zero_idx = find(diff(sign(eeg_filtered)) ~= 0);
    
    crossing_dirs = zeros(size(zero_idx));
    for i = 1:length(zero_idx)
        if zero_idx(i) < length(eeg_filtered)
            if eeg_filtered(zero_idx(i)) >= 0 && eeg_filtered(zero_idx(i)+1) < 0
                crossing_dirs(i) = 1;  % Positive to negative
            elseif eeg_filtered(zero_idx(i)) <= 0 && eeg_filtered(zero_idx(i)+1) > 0
                crossing_dirs(i) = -1; % Negative to positive
            end
        end
    end
    
    pos_to_neg_idx = find(crossing_dirs == 1);
    
    %% Preallocate arrays
    num_candidates = length(pos_to_neg_idx);
    start_times = zeros(num_candidates, 1);
    end_times = zeros(num_candidates, 1);
    trough_times = zeros(num_candidates, 1);
    peak_times = zeros(num_candidates, 1);
    zc_times = zeros(num_candidates, 1);
    trough_amps = zeros(num_candidates, 1);
    p2p_amps = zeros(num_candidates, 1);
    stages = zeros(num_candidates, 1);
    kurt_vals = zeros(num_candidates, 1);
    
    valid_count = 0;
    
    %% Detection Loop
    for i = 1:length(pos_to_neg_idx)
        t1_idx = zero_idx(pos_to_neg_idx(i));
        
        % Check valid mask (Artifact / Seizure / Sleep Period rules)
        if ~valid_mask(t1_idx)
            continue; 
        end
        
        next_neg_pos_indices = find(crossing_dirs(pos_to_neg_idx(i)+1:end) == -1, 1);
        if isempty(next_neg_pos_indices), continue; end
        next_neg_to_pos = pos_to_neg_idx(i) + next_neg_pos_indices;
        t2_idx = zero_idx(next_neg_to_pos);
        
        % Check negative halfwave duration
        neg_halfwave_duration = (t2_idx - t1_idx) / fs;
        if neg_halfwave_duration < min_neg_halfwave || neg_halfwave_duration > max_neg_halfwave
            continue;
        end
        
        next_pos_neg_indices = find(crossing_dirs(next_neg_to_pos+1:end) == 1, 1);
        if isempty(next_pos_neg_indices), continue; end
        next_pos_to_neg = next_neg_to_pos + next_pos_neg_indices;
        t3_idx = zero_idx(next_pos_to_neg);
        
        % Check total duration
        total_duration = (t3_idx - t1_idx) / fs;
        if total_duration < min_SO_duration || total_duration > max_SO_duration
            continue;
        end
        
        valid_count = valid_count + 1;
        
        SO_segment = eeg_filtered(t1_idx:t3_idx);
        
        [neg_amp, neg_peak_offset] = min(SO_segment);
        neg_peak_idx = t1_idx + neg_peak_offset - 1;
        
        [pos_amp, pos_peak_offset] = max(SO_segment);
        pos_peak_idx = t1_idx + pos_peak_offset - 1;
        
        start_times(valid_count) = t1_idx / fs;
        end_times(valid_count) = t3_idx / fs;
        trough_times(valid_count) = neg_peak_idx / fs;
        peak_times(valid_count) = pos_peak_idx / fs;
        zc_times(valid_count) = t2_idx / fs;   % negative-to-positive zero crossing
        trough_amps(valid_count) = neg_amp;
        p2p_amps(valid_count) = pos_amp - neg_amp;
        stages(valid_count) = stage_signal(t1_idx);
        kurt_vals(valid_count) = kurtosis(SO_segment);
    end
    
    %% Create Output Table
    if valid_count > 0
        SO_events = table(...
            start_times(1:valid_count), ...
            end_times(1:valid_count), ...
            trough_times(1:valid_count), ...
            peak_times(1:valid_count), ...
            trough_amps(1:valid_count), ...
            p2p_amps(1:valid_count), ...
            stages(1:valid_count), ...
            kurt_vals(1:valid_count), ...
            zc_times(1:valid_count), ...
            'VariableNames', {'Start_Time_sec', 'End_Time_sec', 'Trough_Time_sec', 'Peak_Time_sec', 'Trough_Amplitude_uV', 'Peak_to_Peak_uV', 'Stage', 'Waveform_Kurtosis', 'ZeroCross_Time_sec'});
    else
        SO_events = table('Size', [0, 9], ...
            'VariableTypes', repmat({'double'}, 1, 9), ...
            'VariableNames', {'Start_Time_sec', 'End_Time_sec', 'Trough_Time_sec', 'Peak_Time_sec', 'Trough_Amplitude_uV', 'Peak_to_Peak_uV', 'Stage', 'Waveform_Kurtosis', 'ZeroCross_Time_sec'});
    end
end

function excl = build_exclusion_list(subj, day_tag, EXCLUDE_CHANS_in, ...
        PATIENT_EXCLUDE_CHANS_in, RECORDING_EXCLUDE_CHANS_in)
    excl    = EXCLUDE_CHANS_in;
    if isKey(PATIENT_EXCLUDE_CHANS_in, subj)
        excl = [excl, PATIENT_EXCLUDE_CHANS_in(subj)];
    end
    rec_key = [subj, '__', day_tag];
    if isKey(RECORDING_EXCLUDE_CHANS_in, rec_key)
        excl = [excl, RECORDING_EXCLUDE_CHANS_in(rec_key)];
    end
    excl = unique(upper(string(excl)));
end

function filtered_days = filter_days_by_session(all_days, session_type)
    switch lower(session_type)
        case 'nocturnal'
            is_nap        = cellfun(@(x) ~isempty(regexpi(x,'nap','once')), all_days);
            filtered_days = all_days(~is_nap);
        case 'nap'
            is_nap        = cellfun(@(x) ~isempty(regexpi(x,'nap','once')), all_days);
            filtered_days = all_days(is_nap);
        case 'both'
            filtered_days = all_days;
        otherwise
            warning('Unknown session type "%s". Using all sessions.', session_type);
            filtered_days = all_days;
    end
end

function c = detectAgnostic(x_so, fs, valid_mask, params)
% PASS 1: polarity-agnostic full-wave candidates (overlapping zero-crossing
% triplets). Returns only what the gamma decision needs.
    c = struct('Start_Idx',[], 'Mid1_Idx',[], 'End_Idx',[], 'Trough_Idx',[], 'Trough_Val',[]);
    N = numel(x_so);
    valid_mask = logical(valid_mask(:)); valid_mask = forceLength(valid_mask, N, false);

    sgn = sign(x_so);
    sgn = fillZeroSignsForward(sgn);
    zc = find(diff(sgn) ~= 0);
    if numel(zc) < 3, return; end

    nMax = numel(zc) - 2;
    Start_Idx = nan(nMax,1); Mid1_Idx = nan(nMax,1); End_Idx = nan(nMax,1);
    Trough_Idx = nan(nMax,1); Trough_Val = nan(nMax,1);
    nKeep = 0;

    for i = 1:(numel(zc)-2)
        t1 = zc(i)+1; t2 = zc(i+1)+1; t3 = zc(i+2)+1;
        if t3 > N, continue; end
        hw1 = (t2-t1)/fs; hw2 = (t3-t2)/fs; fw = (t3-t1)/fs;
        % polarity is not yet known, so the limits are applied to both half-waves
        if hw1 < params.min_halfwave_sec || hw1 > params.max_halfwave_sec, continue; end
        if hw2 < params.min_halfwave_sec || hw2 > params.max_halfwave_sec, continue; end
        if fw  < params.min_fullwave_sec || fw  > params.max_fullwave_sec, continue; end

        evIdx = t1:t3;
        if params.require_full_event_in_valid_mask
            if ~all(valid_mask(evIdx)), continue; end
        else
            if mean(valid_mask(evIdx)) <= 0, continue; end
        end

        seg = x_so(evIdx);
        if isempty(seg) || all(~isfinite(seg)), continue; end
        [trVal, trRel] = min(seg);

        nKeep = nKeep + 1;
        Start_Idx(nKeep) = t1; Mid1_Idx(nKeep) = t2; End_Idx(nKeep) = t3;
        Trough_Idx(nKeep) = t1 + trRel - 1; Trough_Val(nKeep) = trVal;
    end

    c.Start_Idx  = Start_Idx(1:nKeep);  c.Mid1_Idx = Mid1_Idx(1:nKeep);
    c.End_Idx    = End_Idx(1:nKeep);    c.Trough_Idx = Trough_Idx(1:nKeep);
    c.Trough_Val = Trough_Val(1:nKeep);
end


function pol = estimatePolarity(x_so, gpow, cand, params)
% GAMMA DECISION: down state = half-wave with lower gamma power.
% Uses top params.polarity_top_pct of candidates by |trough|.
    pol = struct('down_state_sign',"undetermined", 'should_flip',false, ...
                 'confidence_ratio',NaN, 'n_used',0, 'n_cand',numel(cand.Trough_Val));

    if numel(cand.Trough_Val) < params.min_events_for_polarity, return; end

    tStr = abs(cand.Trough_Val); ok = isfinite(tStr); idxAll = find(ok);
    if numel(idxAll) < params.min_events_for_polarity, return; end

    [~, ord] = sort(tStr(ok), 'descend'); idxSorted = idxAll(ord);
    nSel = max(params.min_events_for_polarity, ceil(numel(idxSorted)*(params.polarity_top_pct/100)));
    nSel = min(nSel, numel(idxSorted));
    idxUse = idxSorted(1:nSel);

    N = numel(x_so);
    negG = nan(nSel,1); posG = nan(nSel,1); nValid = 0;

    for kEv = 1:numel(idxUse)
        e = idxUse(kEv);
        idx1 = clampIdx(cand.Start_Idx(e), N);
        idx2 = clampIdx(cand.Mid1_Idx(e),  N);
        idx3 = clampIdx(cand.End_Idx(e),   N);
        trIdx = clampIdx(cand.Trough_Idx(e), N);
        if idx3 <= idx1 || idx2 <= idx1 || idx3 <= idx2, continue; end

        hw1 = idx1:idx2; hw2 = idx2:idx3;
        if numel(hw1) < 3 || numel(hw2) < 3, continue; end

        m1 = mean(x_so(hw1),'omitnan'); m2 = mean(x_so(hw2),'omitnan');
        g1 = mean(gpow(hw1), 'omitnan'); g2 = mean(gpow(hw2), 'omitnan');
        if ~isfinite(m1) || ~isfinite(m2) || ~isfinite(g1) || ~isfinite(g2), continue; end

        if     m1 < 0 && m2 > 0, gNeg = g1; gPos = g2;
        elseif m1 > 0 && m2 < 0, gNeg = g2; gPos = g1;
        else
            if trIdx <= idx2, gNeg = g1; gPos = g2; else, gNeg = g2; gPos = g1; end
        end
        nValid = nValid + 1; negG(nValid) = gNeg; posG(nValid) = gPos;
    end

    pol.n_used = nValid;
    if nValid < params.min_events_for_polarity, return; end

    mNeg = mean(negG(1:nValid),'omitnan'); mPos = mean(posG(1:nValid),'omitnan');
    if ~isfinite(mNeg) || ~isfinite(mPos), return; end

    if mNeg < mPos
        pol.down_state_sign = "negative"; pol.should_flip = false;
        pol.confidence_ratio = mPos / max(mNeg, eps);
    elseif mPos < mNeg
        pol.down_state_sign = "positive"; pol.should_flip = true;
        pol.confidence_ratio = mNeg / max(mPos, eps);
    else
        pol.down_state_sign = "undetermined"; pol.should_flip = false;
        pol.confidence_ratio = 1;
    end
end


function T = detectAnchored(x_corr, fs, valid_mask, stage_signal, params)
% PASS 2: down-state-anchored detector on the sign-corrected signal.
% Anchors on positive->negative crossings, so the negative (down-state)
% half-wave is always first. One SO per down state, non-overlapping.
    N = numel(x_corr);
    valid_mask  = logical(valid_mask(:));  valid_mask  = forceLength(valid_mask,  N, false);
    stage_signal = stage_signal(:);        stage_signal = forceLength(stage_signal, N, NaN);

    sgn = sign(x_corr);
    sgn = fillZeroSignsForward(sgn);
    zc = find(diff(sgn) ~= 0);

    if numel(zc) < 3
        T = emptyRawTable(); return;
    end

    isDown = sgn(zc) > 0;        % +->- crossing => start of negative down-state half-wave
    downPos = find(isDown);

    nMax = numel(downPos);
    Start_Idx = nan(nMax,1); End_Idx = nan(nMax,1); ZC_Idx = nan(nMax,1);
    Trough_Idx = nan(nMax,1); Peak_Idx = nan(nMax,1);
    Trough_Val = nan(nMax,1); PeakToPeak_Val = nan(nMax,1);
    StageMode = nan(nMax,1); Waveform_Kurtosis = nan(nMax,1);
    nKeep = 0;

    for q = 1:numel(downPos)
        k = downPos(q);
        if k+2 > numel(zc), continue; end     % need down -> up -> down
        t1 = zc(k)+1; t2 = zc(k+1)+1; t3 = zc(k+2)+1;
        if t3 > N, continue; end

        neghw = (t2-t1)/fs; total = (t3-t1)/fs;
        if neghw < params.min_halfwave_sec || neghw > params.max_halfwave_sec, continue; end
        if total < params.min_fullwave_sec || total > params.max_fullwave_sec, continue; end

        evIdx = t1:t3;
        if params.require_full_event_in_valid_mask
            if ~all(valid_mask(evIdx)), continue; end
        else
            if mean(valid_mask(evIdx)) <= 0, continue; end
        end

        seg = x_corr(evIdx);
        if isempty(seg) || all(~isfinite(seg)), continue; end

        [trVal, trRel] = min(seg);   % in negative half-wave (first) -> trVal < 0
        [pkVal, pkRel] = max(seg);   % in positive half-wave (second) -> pkVal > 0
        trIdx = t1 + trRel - 1;
        pkIdx = t1 + pkRel - 1;

        stg = stage_signal(evIdx); stg = stg(isfinite(stg));
        if isempty(stg), stgMode = NaN; else, stgMode = mode(stg); end

        nKeep = nKeep + 1;
        Start_Idx(nKeep) = t1; End_Idx(nKeep) = t3; ZC_Idx(nKeep) = t2;
        Trough_Idx(nKeep) = trIdx; Peak_Idx(nKeep) = pkIdx;
        Trough_Val(nKeep) = trVal; PeakToPeak_Val(nKeep) = pkVal - trVal;
        StageMode(nKeep) = stgMode; Waveform_Kurtosis(nKeep) = kurtosis(seg);
    end

    if nKeep == 0, T = emptyRawTable(); return; end

    T = table(Start_Idx(1:nKeep), End_Idx(1:nKeep), Trough_Idx(1:nKeep), Peak_Idx(1:nKeep), ...
        Trough_Val(1:nKeep), PeakToPeak_Val(1:nKeep), StageMode(1:nKeep), Waveform_Kurtosis(1:nKeep), ZC_Idx(1:nKeep), ...
        'VariableNames', {'Start_Idx','End_Idx','Trough_Idx','Peak_Idx', ...
        'Trough_Val','PeakToPeak_Val','StageMode','Waveform_Kurtosis','ZC_Idx'});
end


function simplified = buildSimplifiedTable(T, chName, grpName, fs)
% Convert raw indexed detections to the exact 10-column output contract.
    n = height(T);
    Start_Time_sec      = (T.Start_Idx  - 1) ./ fs;
    End_Time_sec        = (T.End_Idx    - 1) ./ fs;
    Trough_Time_sec     = (T.Trough_Idx - 1) ./ fs;
    Peak_Time_sec       = (T.Peak_Idx   - 1) ./ fs;
    Trough_Amplitude_uV = T.Trough_Val;
    Peak_to_Peak_uV     = T.PeakToPeak_Val;
    Stage               = T.StageMode;
    Waveform_Kurtosis   = T.Waveform_Kurtosis;
    ZeroCross_Time_sec  = (T.ZC_Idx     - 1) ./ fs;   % negative-to-positive zero crossing
    ChannelName         = repmat(string(chName),  n, 1);
    GroupName           = repmat(string(grpName), n, 1);

    simplified = table(Start_Time_sec, End_Time_sec, Trough_Time_sec, Peak_Time_sec, ...
        Trough_Amplitude_uV, Peak_to_Peak_uV, Stage, Waveform_Kurtosis, ChannelName, GroupName, ZeroCross_Time_sec);
end


function T = enforceCleanMorphology(T)
% Safety net: keep only physiologically clean SOs.
    if height(T) == 0, return; end
    good = (T.Trough_Amplitude_uV < 0) & (T.Peak_to_Peak_uV > 0) & ...
           (T.Trough_Time_sec < T.Peak_Time_sec);
    T = T(good, :);
end


function T = emptyRawTable()
    T = table('Size',[0 9], 'VariableTypes', repmat({'double'},1,9), ...
        'VariableNames', {'Start_Idx','End_Idx','Trough_Idx','Peak_Idx', ...
        'Trough_Val','PeakToPeak_Val','StageMode','Waveform_Kurtosis','ZC_Idx'});
end


function T = buildEmptyTable()
    varNames = {'Start_Time_sec','End_Time_sec','Trough_Time_sec','Peak_Time_sec', ...
                'Trough_Amplitude_uV','Peak_to_Peak_uV','Stage','Waveform_Kurtosis', ...
                'ChannelName','GroupName','ZeroCross_Time_sec'};
    varTypes = {'double','double','double','double','double','double','double','double','string','string','double'};
    T = table('Size',[0 numel(varNames)], 'VariableTypes', varTypes, 'VariableNames', varNames);
end


function row = makeRow(chName, grpName, nCandS, nCandW, nFinalS, nFinalW, pctS, pctW, flipped, status)
    row = struct('ChannelName',chName, 'GroupName',grpName, ...
        'N_Cand_Sleep',nCandS, 'N_Cand_Wake',nCandW, ...
        'N_Final_Sleep',nFinalS, 'N_Final_Wake',nFinalW, ...
        'PctThresh_Sleep_uV',pctS, 'PctThresh_Wake_uV',pctW, ...
        'Flipped',flipped, 'Status',status);
end


function summary = buildSummaryStruct(subjID, dateTag, rows, pctSleep, pctWake)
    summary.SubjectID            = subjID;
    summary.DateTag              = dateTag;
    summary.TOP_SO_PERCENT_SLEEP = pctSleep;
    summary.TOP_SO_PERCENT_WAKE  = pctWake;
    summary.Channels             = rows;
    summary.N_ChannelsKept       = sum(cellfun(@(r) strcmp(r.Status,'OK'), rows));
    summary.N_SO_Sleep           = sum(cellfun(@(r) r.N_Final_Sleep, rows));
    summary.N_SO_Wake            = sum(cellfun(@(r) r.N_Final_Wake,  rows));
end


function v = clampIdx(v, N)
    v = max(1, min(N, round(v)));
end


function sgn = fillZeroSignsForward(sgn)
% Forward-fill zero signs with the previous nonzero sign; a leading zero
% becomes +1.
    N = numel(sgn);
    firstWasZero = (sgn(1) == 0);
    nz  = sgn ~= 0;
    idx = zeros(size(sgn));
    idx(nz) = find(nz);
    idx = cummax(idx);                  % forward-fill index of last nonzero
    hasPrev = idx > 0;
    sgn(hasPrev) = sgn(idx(hasPrev));
    sgn(~hasPrev) = 0;
    if firstWasZero
        sgn(1) = 1;
    end
end


function tf = passesFilenameFilters(matName, subjectFilter, containsFilter)
    tf = true;
    if ~isempty(subjectFilter)
        tf = any(cellfun(@(s) contains(matName, ['Sub' s]), subjectFilter));
        if ~tf, return; end
    end
    if ~isempty(containsFilter)
        tf = all(cellfun(@(s) contains(matName, s), containsFilter));
    end
end


function [subjID, dateTag] = parseSubjectAndDateFromFilename(filename, suffix)
    subjID = ''; dateTag = '';
    tok = regexp(filename, ...
        ['^Data_Sub(\d+)_(.+)' regexptranslate('escape', suffix) '$'], ...
        'tokens', 'once');
    if isempty(tok), return; end
    subjID = tok{1}; dateTag = tok{2};
end


function [vm_sleep, vm_wake, stage_signal] = buildValidMasksAndStage(H, Fs, S)
% Sleep = nocturnal sleep (label 3) & clean; Wake = wake (label 1) & clean.
% stage_signal carries fine per-sample stage (0=W,1=N1,2=N2,3=N3,4=REM).
    vm_sleep = []; vm_wake = []; stage_signal = [];

    dataLength = inferSessionLength(S);
    if isempty(dataLength), return; end

    req = {'analysis_epoch_labels','artifactual_epoch_mask','seizure_epoch_mask','epoch_sec'};
    for i = 1:numel(req)
        if ~isfield(H, req{i}), warning('Hypnogram missing field: %s', req{i}); return; end
    end

    clean_epochs = (~H.artifactual_epoch_mask) & (~H.seizure_epoch_mask);
    sleep_epochs = (H.analysis_epoch_labels == 3) & clean_epochs;
    wake_epochs  = (H.analysis_epoch_labels == 1) & clean_epochs;

    epoch_samples = round(double(H.epoch_sec) * double(Fs));

    vm_sleep = forceLength(logical(repelem(sleep_epochs(:), epoch_samples)), dataLength, false);
    vm_wake  = forceLength(logical(repelem(wake_epochs(:),  epoch_samples)), dataLength, false);

    stage_signal = nan(dataLength,1);
    if isfield(H,'hypnogram_table') && ~isempty(H.hypnogram_table) && ...
       ismember('Stage_Num', H.hypnogram_table.Properties.VariableNames)
        epoch_stages = double(H.hypnogram_table.Stage_Num(:));
        stage_signal = forceLength(repelem(epoch_stages, epoch_samples), dataLength, NaN);
    else
        stage_signal(vm_sleep) = 3;
        stage_signal(vm_wake)  = 0;
    end
end


function n = inferSessionLength(S)
    n = [];
    f = fieldnames(S);
    for i = 1:numel(f)
        if endsWith(f{i},'ChannelsData') && isnumeric(S.(f{i})) && ~isempty(S.(f{i}))
            n = size(S.(f{i}),1); return;
        end
    end
end


function y = forceLength(x, targetLength, padValue)
    y = x(:);
    if numel(y) > targetLength
        y = y(1:targetLength);
    elseif numel(y) < targetLength
        y(end+1:targetLength,1) = padValue;
    end
end


function chNames = normalizeChannelNames(rawNames)
    if isstring(rawNames),      chNames = cellstr(rawNames(:));
    elseif ischar(rawNames),    chNames = cellstr(rawNames);
    elseif iscell(rawNames),    chNames = rawNames(:);
    else,                       chNames = {};
    end
    for i = 1:numel(chNames)
        if isstring(chNames{i}), chNames{i} = char(chNames{i}); end
        if isempty(chNames{i}),  chNames{i} = sprintf('Ch%03d', i); end
    end
end


function groupInfo = listSEEGChannelSets(S, onlyThalamic, excludeChannels)
    if nargin < 2 || isempty(onlyThalamic), onlyThalamic = false; end
    if nargin < 3 || isempty(excludeChannels), excludeChannels = {}; end

    fields = fieldnames(S);
    groupInfo = struct('GroupName',{}, 'DataField',{}, 'NameField',{}, 'TypeField',{}, 'KeepMask',{});

    for i = 1:numel(fields)
        dataField = fields{i};
        if ~endsWith(dataField,'ChannelsData'), continue; end
        if strcmpi(dataField,'EEGChannelsData'), continue; end
        if ~isnumeric(S.(dataField)) || isempty(S.(dataField)), continue; end

        stem      = erase(dataField,'ChannelsData');
        nameField = [stem 'ChannelsName'];
        typeField = [stem 'StructureType'];
        if ~isfield(S,nameField) || ~isfield(S,typeField), continue; end

        structureType = S.(typeField);
        if iscell(structureType)
            if isempty(structureType), structureType = "";
            else, structureType = string(structureType{1}); end
        else
            structureType = string(structureType);
        end
        if onlyThalamic && ~strcmpi(strtrim(char(structureType)),'Thalamic'), continue; end

        chNames = normalizeChannelNames(S.(nameField));
        if isempty(chNames), continue; end
        nMin = min(size(S.(dataField),2), numel(chNames));
        if nMin == 0, continue; end
        chNames = chNames(1:nMin);

        keepMask = true(1,nMin);
        for k = 1:nMin
            keepMask(k) = ~any(strcmpi(strtrim(chNames{k}), excludeChannels));
        end
        if ~any(keepMask), continue; end

        info = struct('GroupName',char(stem), 'DataField',char(dataField), ...
            'NameField',char(nameField), 'TypeField',char(typeField), 'KeepMask',logical(keepMask(:)'));
        groupInfo(end+1,1) = info; %#ok<AGROW>
    end
end
