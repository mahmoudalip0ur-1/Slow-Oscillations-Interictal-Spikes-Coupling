%% S04_Build_Event_Tables.m
% =========================================================================
% Step 4 of 10 - Event tables per recording, recording coverage and sleep
%
% WHAT IT DOES
%   Part A  For every analysed recording, combines in one table file:
%             * stage intervals from the hypnogram (Wake, N2, N3, REM);
%             * IIS detected in the SOZ (S03);
%             * SOs of the three origins: PFC (scalp prefrontal/frontal
%               channels, common-average reference), thalamus (SEEG groups
%               'iEEG<nucleus>') and SOZ (all other SEEG groups) (S02).
%           Recordings without scalp prefrontal SOs are not analysed.
%   Part B  Recording coverage by PFC channel, thalamic nucleus and SOZ
%           anatomical category (contact-days per patient).
%   Part C  Sleep outcomes of the nocturnal sleep period (mean +/- SEM
%           across patients of the per-patient means).
%
% MANUSCRIPT  Methods 2.1-2.2; Supplementary Tables S1 and S2
%
% INPUT   cfg.dirs.preproc, cfg.dirs.so_scalp, cfg.dirs.so_seeg, cfg.dirs.iis,
%         cfg.files.soz_category_map
% OUTPUT  cfg.dirs.tables/session_master_Sub<subj>_<session>.mat
%           (meta, stage_intervals, IIS_SOZ, SO_PFC, SO_Thal, SO_SOZ,
%            session_summary) + CSV copies and data_dictionary.csv
%         cfg.dirs.analysis/Coverage_and_sleep_tables/
%           Supplementary_Table_S1_Recording_Coverage.csv
%           Supplementary_Table_S2_Sleep_outcomes.csv
% REQUIRES  MATLAB R2021a or later
% =========================================================================

cfg = config_study();
build_event_tables(cfg);   % Part A
table_coverage(cfg);       % Part B  (Supplementary Table S1)
table_sleep(cfg);          % Part C  (Supplementary Table S2)

%% =======================================================================
%% Analysis steps
%% =======================================================================

function build_event_tables(cfg)
    VERSION       = '1.0';
    FORCE_REBUILD = false;

    % Input folders
    PREPROC_DIR  = cfg.dirs.preproc;
    SCALP_SO_DIR = cfg.dirs.so_scalp;
    SEEG_SO_DIR  = cfg.dirs.so_seeg;
    SPIKE_DIR    = cfg.dirs.iis;

    % Output folders
    OUT_DIR      = cfg.dirs.tables;
    OUT_DIR_CSV  = fullfile(OUT_DIR, 'CSV');

    % Expected sampling rate
    Fs_expected = 256;

    % Variable name for scalp SO tables inside the per-channel .mat files
    % (common-average referenced signal)
    SCALP_SO_VAR = 'SO_Avg';

    % Prefrontal/frontal scalp channels forming the PFC origin
    PFC_CHANNEL_WHITELIST = cfg.scalp.pfc_channels;

    % SEEG Thalamus group name prefix (case-sensitive)
    THAL_PREFIX = 'iEEG';

    % Required columns in SEEG SO filtered files
    SEEG_SO_REQUIRED_COLS = {'Start_Time_sec','End_Time_sec','Trough_Time_sec', ...
        'Peak_Time_sec','Trough_Amplitude_uV','Peak_to_Peak_uV', ...
        'Stage','Waveform_Kurtosis','ChannelName','GroupName','ZeroCross_Time_sec'};

    % Required columns in scalp SO files
    SCALP_SO_REQUIRED_COLS = {'Start_Time_sec','End_Time_sec','Trough_Time_sec', ...
        'Peak_Time_sec','Trough_Amplitude_uV','Peak_to_Peak_uV','Stage','ZeroCross_Time_sec'};

    %% =========================================================================
    %% SETUP
    %% =========================================================================

    if ~exist(OUT_DIR,     'dir'), mkdir(OUT_DIR);     end
    if ~exist(OUT_DIR_CSV, 'dir'), mkdir(OUT_DIR_CSV); end

    % Save all parameters into a struct for inclusion in output MAT files
    PARAMS = struct();
    PARAMS.VERSION           = VERSION;
    PARAMS.Fs_expected       = Fs_expected;
    PARAMS.SCALP_SO_VAR      = SCALP_SO_VAR;
    PARAMS.PFC_CHANNEL_WHITELIST = PFC_CHANNEL_WHITELIST;
    PARAMS.THAL_PREFIX       = THAL_PREFIX;

    %% =========================================================================
    %% DISCOVER SESSIONS FROM PREPROCESSED DATA
    %% =========================================================================

    dataFiles = dir(fullfile(PREPROC_DIR, ['Data_Sub*' cfg.files.preproc_suffix]));

    if isempty(dataFiles)
        error('No preprocessed session files found in:\n  %s', PREPROC_DIR);
    end
    fprintf('Found %d preprocessed session file(s).\n\n', numel(dataFiles));

    %% =========================================================================
    %% MAIN SESSION LOOP
    %% =========================================================================

    for iF = 1:numel(dataFiles)

        fname = dataFiles(iF).name;
        fprintf('============================================================\n');
        fprintf('[%d/%d] %s\n', iF, numel(dataFiles), fname);

        % --- Parse subject ID and date tag ---
        [subjID, dateTag] = parse_subj_date(fname, cfg.files.preproc_suffix);
        if isempty(subjID)
            fprintf('  [SKIP] Cannot parse SubjectID/DateTag from filename.\n');
            continue;
        end

        % --- Recordings analysed in the manuscript (Methods 2.1) ---
        if ~isempty(cfg.sessions.retained) && ~ismember(sprintf('Sub%s_%s', subjID, dateTag), cfg.sessions.retained)
            fprintf('  [SKIP] Recording not in cfg.sessions.retained.\n');
            continue;
        end

        % --- Resumability check ---
        outMat = fullfile(OUT_DIR, sprintf('session_master_Sub%s_%s.mat', subjID, dateTag));
        if isfile(outMat) && ~FORCE_REBUILD
            fprintf('  [SKIP] Master already exists (set FORCE_REBUILD=true to overwrite).\n');
            continue;
        end

        fprintf('  Building master: Sub%s | %s\n', subjID, dateTag);

        % ---------------------------------------------------------------
        % 1. Load hypnogram
        % ---------------------------------------------------------------
        hypFile = fullfile(PREPROC_DIR, ...
            sprintf('Data_Sub%s_%s%s', subjID, dateTag, cfg.files.hypno_suffix));

        if ~isfile(hypFile)
            fprintf('  [SKIP] Hypnogram file not found: %s\n', hypFile);
            continue;
        end
        H = load(hypFile);

        % Epoch duration
        if isfield(H, 'epoch_sec') && ~isempty(H.epoch_sec)
            epoch_sec = double(H.epoch_sec);
        else
            epoch_sec = 30;
        end

        % ---------------------------------------------------------------
        % 2. Load Fs from preprocessed data file
        % ---------------------------------------------------------------
        dataFile = fullfile(PREPROC_DIR, fname);
        D_meta   = load(dataFile, 'Fs');
        Fs       = Fs_expected;
        if isfield(D_meta, 'Fs') && ~isempty(D_meta.Fs)
            Fs = double(D_meta.Fs);
            if abs(Fs - Fs_expected) > 1e-6
                fprintf('  [WARNING] Fs mismatch: file=%g expected=%g. Using file value.\n', Fs, Fs_expected);
            end
        end

        % ---------------------------------------------------------------
        % 3. Build stage intervals (contiguous segments per stage)
        % ---------------------------------------------------------------
        stage_intervals = build_stage_intervals(H, epoch_sec);

        if height(stage_intervals) == 0
            fprintf('  [SKIP] Could not build stage intervals (hypnogram_table missing or empty).\n');
            continue;
        end

        % ---------------------------------------------------------------
        % 4. Load SEEG SO filtered file
        % ---------------------------------------------------------------
        seegSOFile = fullfile(SEEG_SO_DIR, ...
            sprintf('Sub%s_%s_SEEG_SO_Filtered.mat', subjID, dateTag));

        if ~isfile(seegSOFile)
            fprintf('  [SKIP] SEEG SO filtered file not found: %s\n', seegSOFile);
            continue;
        end
        SSO = load(seegSOFile, 'SO_SEEG_Sleep', 'SO_SEEG_Wake', 'summary');

        % ---------------------------------------------------------------
        % 5. Load IIS spike files (SOZ channels only)
        % ---------------------------------------------------------------
        spikeFiles = dir(fullfile(SPIKE_DIR, ...
            sprintf('Spikes_Sub%s_%s_*.mat', subjID, dateTag)));

        if isempty(spikeFiles)
            fprintf('  [SKIP] No spike files found for this session.\n');
            continue;
        end

        % ---------------------------------------------------------------
        % 6. Build individual tables
        % ---------------------------------------------------------------

        % IIS from SOZ structures (REM retained; Scripts 2/3 will filter)
        IIS_SOZ = build_IIS_table(spikeFiles, SPIKE_DIR, Fs_expected);

        if height(IIS_SOZ) == 0
            fprintf('  [SKIP] IIS_SOZ table is empty after extraction.\n');
            continue;
        end

        % SEEG SOs: split into Thalamus vs SOZ
        [SO_Thal, SO_SOZ] = split_SEEG_SO_tables(SSO, THAL_PREFIX, SEEG_SO_REQUIRED_COLS);

        % Scalp PFC SOs
        SO_PFC = build_scalp_PFC_SO_table(subjID, dateTag, SCALP_SO_DIR, ...
                                           SCALP_SO_VAR, PFC_CHANNEL_WHITELIST, ...
                                           SCALP_SO_REQUIRED_COLS);

        if height(SO_PFC) == 0
            % recordings without usable scalp EEG are not analysed (Methods 2.1)
            fprintf('  [SKIP] No scalp prefrontal SOs for this recording.\n');
            continue;
        end

        % ---------------------------------------------------------------
        % 7. Build session summary
        % ---------------------------------------------------------------
        session_summary = build_session_summary(subjID, dateTag, ...
            stage_intervals, epoch_sec, IIS_SOZ, SO_PFC, SO_Thal, SO_SOZ);

        % Print quick summary
        fprintf('  IIS_SOZ=%d  SO_PFC=%d  SO_Thal=%d  SO_SOZ=%d\n', ...
            height(IIS_SOZ), height(SO_PFC), height(SO_Thal), height(SO_SOZ));
        fprintf('  Wake=%.1f min  N2=%.1f min  N3=%.1f min  REM=%.1f min\n', ...
            session_summary.WakeMin, session_summary.N2Min, ...
            session_summary.N3Min,   session_summary.REMMin);

        % ---------------------------------------------------------------
        % 8. Assemble meta and save
        % ---------------------------------------------------------------
        meta = table(string(subjID), string(dateTag), epoch_sec, Fs, ...
            'VariableNames', {'Subject','DateTag','EpochSec','Fs'});

        % MAT file (read by S05-S10)
        save(outMat, 'meta', 'PARAMS', 'stage_intervals', ...
             'IIS_SOZ', 'SO_PFC', 'SO_Thal', 'SO_SOZ', ...
             'session_summary', '-v7.3');
        fprintf('  Saved MAT: %s\n', outMat);

        % ---------------------------------------------------------------
        % 9. Write CSV copies of the tables
        % ---------------------------------------------------------------
        tag = sprintf('Sub%s_%s', subjID, dateTag);

        write_csv(stage_intervals,  OUT_DIR_CSV, sprintf('StageIntervals_%s.csv',    tag));
        write_csv(IIS_SOZ,          OUT_DIR_CSV, sprintf('IIS_SOZ_%s.csv',           tag));
        write_csv(SO_PFC,           OUT_DIR_CSV, sprintf('SO_PFC_%s.csv',            tag));
        write_csv(SO_Thal,          OUT_DIR_CSV, sprintf('SO_Thal_%s.csv',           tag));
        write_csv(SO_SOZ,           OUT_DIR_CSV, sprintf('SO_SOZ_%s.csv',            tag));
        write_csv(session_summary,  OUT_DIR_CSV, sprintf('session_summary_%s.csv',   tag));
        fprintf('  CSVs written.\n');

    end % session loop

    %% =========================================================================
    %% WRITE GLOBAL DATA DICTIONARY (overwritten each run)
    %% =========================================================================
    write_data_dictionary(OUT_DIR);
    fprintf('\nData dictionary written: %s\n', fullfile(OUT_DIR, 'data_dictionary.csv'));

    fprintf('\nEvent tables done (%s).\n', VERSION);

    %% =========================================================================
    %% LOCAL FUNCTIONS
    %% =========================================================================

    % -------------------------------------------------------------------------
end

function table_coverage(cfg)
    MASTER_DIR = cfg.dirs.tables;
    OUT_DIR    = fullfile(cfg.dirs.analysis, 'Coverage_and_sleep_tables');

    % SOZ contacts are assigned to anatomical categories contact by contact
    % (AAL3; cfg.files.soz_category_map), as in all category-level analyses
    [CAT_KEYS, CAT_VALS] = load_soz_category_map(cfg.files.soz_category_map, ...
        {'MesialTemporal','TemporalNeocortical','Extratemporal'});
    CAT_LABEL = containers.Map({'MesialTemporal','TemporalNeocortical','Extratemporal'}, ...
        {'Mesial temporal','Temporal neocortical','Extratemporal'});

    if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end

    masterFiles = dir(fullfile(MASTER_DIR, 'session_master_Sub*_*.mat'));
    assert(~isempty(masterFiles), 'No master files found in: %s', MASTER_DIR);

    PATIENT_ORDER = string(unique(cfg.sessions.all(:,1), 'stable'))';

    pfcOrder     = ["FP1","FP2","F3","F4","F7","F8","F9","F10","FZ"];
    nucleusOrder = ["ANT","CL","CM","MD","Pf","PuA","PuL","PuM","VA","VL","VPL"];
    sozOrder     = ["Mesial temporal","Temporal neocortical","Extratemporal"];

    allRows = table();

    for iF = 1:numel(masterFiles)

        fpath = fullfile(masterFiles(iF).folder, masterFiles(iF).name);
        M = load(fpath, 'meta', 'SO_PFC', 'SO_Thal', 'SO_SOZ');

        sessionLabel = string(M.meta.Subject(1));
        dateTagRaw   = string(M.meta.DateTag(1));

        subj    = regexprep(sessionLabel, "_.*$", "");   % patient code
        dateTag = sessionLabel + "_" + dateTagRaw;

        %% PFC scalp EEG
        if isfield(M, 'SO_PFC') && ~isempty(M.SO_PFC) && height(M.SO_PFC) > 0

            T = M.SO_PFC;
            contactKeys = unique(upper(string(T.ChannelName)));

            for k = 1:numel(contactKeys)

                channelName = contactKeys(k);
                groupName   = "ScalpPFC";
                contactKey  = groupName + "::" + channelName;

                allRows = [allRows; table( ...
                    "PFC scalp EEG", channelName, subj, dateTag, groupName, channelName, contactKey, ...
                    'VariableNames', {'Origin','Structure','Subject','DateTag','GroupName','ChannelName','ContactKey'})]; %#ok<AGROW>
            end
        end

        %% Thalamus
        if isfield(M, 'SO_Thal') && ~isempty(M.SO_Thal) && height(M.SO_Thal) > 0

            T = M.SO_Thal;
            contactKeys = unique(string(T.GroupName) + "::" + string(T.ChannelName));

            for k = 1:numel(contactKeys)

                parts = split(contactKeys(k), "::");
                groupName   = parts(1);
                channelName = parts(2);

                nucleus = thal_group_to_nucleus(groupName);

                allRows = [allRows; table( ...
                    "Thalamus", nucleus, subj, dateTag, groupName, channelName, contactKeys(k), ...
                    'VariableNames', {'Origin','Structure','Subject','DateTag','GroupName','ChannelName','ContactKey'})]; %#ok<AGROW>
            end
        end

        %% SOZ
        if isfield(M, 'SO_SOZ') && ~isempty(M.SO_SOZ) && height(M.SO_SOZ) > 0

            T = M.SO_SOZ;
            contactKeys = unique(string(T.GroupName) + "::" + string(T.ChannelName));

            for k = 1:numel(contactKeys)

                parts = split(contactKeys(k), "::");
                groupName   = parts(1);
                channelName = parts(2);

                [isMapped, loc] = ismember(soz_subject_key(subj) + "::" + upper(strip(channelName)), CAT_KEYS);
                if ~isMapped, continue; end   % contact outside the three SOZ categories
                category = string(CAT_LABEL(char(CAT_VALS(loc))));

                allRows = [allRows; table( ...
                    "SOZ", category, subj, dateTag, groupName, channelName, contactKeys(k), ...
                    'VariableNames', {'Origin','Structure','Subject','DateTag','GroupName','ChannelName','ContactKey'})]; %#ok<AGROW>
            end
        end
    end

    %% Summarize
    SupPFC  = summarize_coverage(allRows(allRows.Origin=="PFC scalp EEG", :), pfcOrder, PATIENT_ORDER, "PFC scalp EEG");
    SupThal = summarize_coverage(allRows(allRows.Origin=="Thalamus", :), nucleusOrder, PATIENT_ORDER, "Thalamus");
    SupSOZ  = summarize_coverage(allRows(allRows.Origin=="SOZ", :), sozOrder, PATIENT_ORDER, "SOZ");

    SupTable = [SupPFC; SupThal; SupSOZ];

    disp(SupTable);

    outFile = fullfile(OUT_DIR, 'Supplementary_Table_S1_Recording_Coverage.csv');
    writetable(SupTable, outFile);

    fprintf('\nSaved:\n%s\n', outFile);

    %% ========================================================================
    % Local functions
    %% ========================================================================
end

function table_sleep(cfg)
    base_dir = cfg.dirs.preproc;
    out_dir  = fullfile(cfg.dirs.analysis, 'Coverage_and_sleep_tables');
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end

    mat_files = dir(fullfile(base_dir, ['Data_Sub*' cfg.files.hypno_suffix]));
    % analysed recordings only
    if ~isempty(cfg.sessions.retained)
        keep = ismember({mat_files.name}, strcat('Data_', cfg.sessions.retained, cfg.files.hypno_suffix));
        mat_files = mat_files(keep);
    end

    epoch_sec = 30;
    epoch_min = epoch_sec / 60;

    all_rows = [];

    for iF = 1:numel(mat_files)

        file_path = fullfile(mat_files(iF).folder, mat_files(iF).name);
        S = load(file_path);

        if ~isfield(S, 'hypnogram_table') || isempty(S.hypnogram_table)
            fprintf('Skipping %s: missing hypnogram_table\n', mat_files(iF).name);
            continue;
        end

        if ~isfield(S, 'analysis_epoch_labels')
            fprintf('Skipping %s: missing analysis_epoch_labels\n', mat_files(iF).name);
            continue;
        end

        T = S.hypnogram_table;
        labels = string(T.Stage_Label);

        % Only nocturnal sleep, not nap
        nocturnal_mask = S.analysis_epoch_labels == 3;

        % Exclude artifacts and seizure-affected epochs if available
        valid_mask = nocturnal_mask;

        if isfield(S, 'artifactual_epoch_mask')
            valid_mask = valid_mask & ~S.artifactual_epoch_mask;
        end

        if isfield(S, 'seizure_epoch_mask')
            valid_mask = valid_mask & ~S.seizure_epoch_mask;
        end

        labels_sleep = labels(valid_mask);

        n_W   = sum(labels_sleep == "W");
        n_N1  = sum(labels_sleep == "N1");
        n_N2  = sum(labels_sleep == "N2");
        n_N3  = sum(labels_sleep == "N3");
        n_REM = sum(labels_sleep == "REM");

        n_sleep = n_N1 + n_N2 + n_N3 + n_REM;

        % Sleep onset latency: first sleep epoch after start of nocturnal window
        nocturnal_idx = find(nocturnal_mask);
        sleep_onset_min = NaN;

        if ~isempty(nocturnal_idx)
            nocturnal_labels = labels(nocturnal_idx);
            first_sleep_rel = find(ismember(nocturnal_labels, ["N1","N2","N3","REM"]), 1, 'first');

            if ~isempty(first_sleep_rel)
                sleep_onset_min = (first_sleep_rel - 1) * epoch_min;
            end
        end

        total_sleep_time_min = n_sleep * epoch_min;
        N1_min  = n_N1  * epoch_min;
        N2_min  = n_N2  * epoch_min;
        SWS_min = n_N3  * epoch_min;
        REM_min = n_REM * epoch_min;

        % WASO: wake epochs after first sleep onset within nocturnal sleep window
        WASO_min = NaN;

        if ~isempty(nocturnal_idx)
            nocturnal_labels = labels(nocturnal_idx);
            first_sleep_rel = find(ismember(nocturnal_labels, ["N1","N2","N3","REM"]), 1, 'first');

            if ~isempty(first_sleep_rel)
                after_sleep_labels = nocturnal_labels(first_sleep_rel:end);
                WASO_min = sum(after_sleep_labels == "W") * epoch_min;
            end
        end

        row = table( ...
            string(S.patient_id), ...
            string(S.session_tag), ...
            total_sleep_time_min, ...
            N1_min, ...
            N2_min, ...
            SWS_min, ...
            REM_min, ...
            sleep_onset_min, ...
            WASO_min, ...
            'VariableNames', {'Patient','Session','TST','N1','N2','SWS','REM','SleepOnset','WASO'} ...
            );

        all_rows = [all_rows; row];

    end

    %% Patient-level averaging across nights
    patient_summary = groupsummary(all_rows, 'Patient', 'mean', ...
        {'TST','N1','N2','SWS','REM','SleepOnset','WASO'});

    %% Group mean ± SEM across patients
    metrics = {'TST','N1','N2','SWS','REM','SleepOnset','WASO'};
    pretty_names = {'Total Sleep Time','S1','S2','SWS','REM','Sleep Onset','WASO'};

    final_values = strings(numel(metrics),1);

    for iM = 1:numel(metrics)
        x = patient_summary.("mean_" + metrics{iM});
        x = x(~isnan(x));

        mu = mean(x);
        sem = std(x) / sqrt(numel(x));

        final_values(iM) = sprintf('%.2f ± %.2f', mu, sem);
    end

    final_table = table(pretty_names(:), final_values, ...
        'VariableNames', {'Sleep_Outcome','Mean_SEM_minutes'});

    disp(final_table);

    %% Save output
    out_csv = fullfile(out_dir, 'Supplementary_Table_S2_Sleep_outcomes.csv');
    writetable(final_table, out_csv);

    fprintf('\nSaved table:\n%s\n', out_csv);
end

%% =======================================================================
%% Local functions
%% =======================================================================

function [subjID, dateTag] = parse_subj_date(filename, suffix)
% Parse subject ID and session tag from a preprocessed file name.
    subjID  = '';
    dateTag = '';
    tok = regexp(filename, ...
        ['^Data_Sub([A-Za-z0-9]+)_(.+)' regexptranslate('escape', suffix) '$'], ...
        'tokens', 'once');
    if isempty(tok), return; end
    subjID  = tok{1};
    dateTag = tok{2};
end

% -------------------------------------------------------------------------
function stage_intervals = build_stage_intervals(H, epoch_sec)
% Build table of contiguous same-stage segments.
%
% OUTPUT columns:
%   Stage         (double) — 0=Wake, 2=N2, 3=N3, 4=REM
%   SegStartSec   (double) — segment start in seconds from recording start
%   SegEndSec     (double) — segment end in seconds (exclusive boundary)
%   Stage_Label   (string) — 'Wake','N2','N3','REM','Unknown'
%
% NOTE: NREM (N2+N3 combined) is handled in Scripts 2/3 via logical
%       combination; it is NOT added as a separate row here to avoid
%       double-counting when computing durations.

    empty_T = table('Size', [0 4], ...
        'VariableTypes', {'double','double','double','string'}, ...
        'VariableNames', {'Stage','SegStartSec','SegEndSec','Stage_Label'});
    stage_intervals = empty_T;

    if ~isfield(H, 'hypnogram_table') || isempty(H.hypnogram_table) || ...
       ~istable(H.hypnogram_table) || ...
       ~ismember('Stage_Num', H.hypnogram_table.Properties.VariableNames)
        return;
    end

    st = double(H.hypnogram_table.Stage_Num(:));
    if isempty(st), return; end

    stage_label_map = containers.Map([0 2 3 4], {'Wake','N2','N3','REM'});

    rows = {};
    k    = 1;
    n    = numel(st);

    while k <= n
        s  = st(k);
        k2 = k;
        while k2 <= n && st(k2) == s
            k2 = k2 + 1;
        end
        segStart = (k  - 1) * epoch_sec;
        segEnd   = (k2 - 1) * epoch_sec;

        if isKey(stage_label_map, s)
            lbl = stage_label_map(s);
        else
            lbl = 'Unknown';
        end

        rows{end+1} = table(s, segStart, segEnd, string(lbl), ...
            'VariableNames', {'Stage','SegStartSec','SegEndSec','Stage_Label'}); %#ok<AGROW>
        k = k2;
    end

    if ~isempty(rows)
        stage_intervals = vertcat(rows{:});
    end
end

% -------------------------------------------------------------------------
function IIS = build_IIS_table(spikeFiles, spikeDir, Fs_default)
% Build IIS table from all spike detection files for one session.
%
% Only SOZ structures are included (region_type == 'SOZ').
% REM spikes (stage 4) ARE included in the output — Scripts 2/3 will
% filter to {0,2,3} at analysis time.
%
% OUTPUT columns:
%   GroupName           (string)
%   ChannelName         (string)
%   SpikeTimeSec        (double) — peak time from recording start
%   Peak_Amplitude_uV   (double) — signed raw µV at spike peak (T3)
%   Stage               (double) — 0=Wake, 2=N2, 3=N3, 4=REM
%   Stage_Label         (string)

    empty_T = table('Size', [0 6], ...
        'VariableTypes', {'string','string','double','double','double','string'}, ...
        'VariableNames', {'GroupName','ChannelName','SpikeTimeSec', ...
                          'Peak_Amplitude_uV','Stage','Stage_Label'});
    IIS = empty_T;

    rows = {};

    for k = 1:numel(spikeFiles)
        fpath = fullfile(spikeDir, spikeFiles(k).name);
        if ~isfile(fpath)
            fprintf('    [WARNING] Spike file not found: %s\n', spikeFiles(k).name);
            continue;
        end

        L = load(fpath, 'group_results');
        if ~isfield(L, 'group_results') || isempty(L.group_results)
            continue;
        end
        gr = L.group_results;

        % Only SOZ structures
        if ~isfield(gr, 'region_type') || ~strcmpi(gr.region_type, 'SOZ')
            continue;
        end

        if ~isfield(gr, 'group_name')    || ...
           ~isfield(gr, 'channel_names') || ...
           ~isfield(gr, 'spikes')        || ...
           ~isfield(gr, 'spike_stages')
            fprintf('    [WARNING] group_results missing required fields: %s\n', spikeFiles(k).name);
            continue;
        end

        groupName    = string(gr.group_name);
        chNames      = gr.channel_names;
        hasAmplitude = isfield(gr, 'spike_amplitudes');

        Fs = Fs_default;
        if isfield(gr, 'Fs') && ~isempty(gr.Fs)
            Fs = double(gr.Fs);
        end

        for ci = 1:numel(chNames)
            sp = gr.spikes{ci};        % sample indices
            st = gr.spike_stages{ci};  % stage labels

            if isempty(sp) || isempty(st)
                continue;
            end

            spikeTimeSec = (double(sp(:)) - 1) ./ Fs;
            stage        = double(st(:));

            % Keep stages {0, 2, 3, 4}; discard NaN and unknowns
            keep  = ismember(stage, [0 2 3 4]);
            spikeTimeSec = spikeTimeSec(keep);
            stage        = stage(keep);

            if isempty(spikeTimeSec), continue; end

            % Peak amplitude (µV)
            if hasAmplitude && ~isempty(gr.spike_amplitudes{ci})
                amps_all = double(gr.spike_amplitudes{ci}(:));
                % trim to same length as spike list before keep filter
                n_sp = numel(gr.spikes{ci});
                if numel(amps_all) == n_sp
                    amps = amps_all(keep);
                else
                    fprintf('    [WARNING] Amplitude length mismatch ch %s — filling NaN.\n', chNames{ci});
                    amps = nan(sum(keep), 1);
                end
            else
                amps = nan(numel(spikeTimeSec), 1);
            end

            % Stage labels (vectorized)
            lbls = repmat("Unknown", numel(stage), 1);
            lbls(stage==0) = "Wake";
            lbls(stage==2) = "N2";
            lbls(stage==3) = "N3";
            lbls(stage==4) = "REM";

            T = table( ...
                repmat(groupName,          numel(spikeTimeSec), 1), ...
                repmat(string(chNames{ci}),numel(spikeTimeSec), 1), ...
                spikeTimeSec, amps, stage, lbls, ...
                'VariableNames', {'GroupName','ChannelName','SpikeTimeSec', ...
                                  'Peak_Amplitude_uV','Stage','Stage_Label'});
            rows{end+1} = T; %#ok<AGROW>
        end
    end

    if ~isempty(rows)
        IIS = vertcat(rows{:});
        IIS = sortrows(IIS, 'SpikeTimeSec');
    end
end

% -------------------------------------------------------------------------
function [SO_Thal, SO_SOZ] = split_SEEG_SO_tables(SSO, thal_prefix, required_cols)
% Split SEEG SO table into Thalamus and SOZ based on GroupName prefix.

    if isfield(SSO, 'SO_SEEG_Sleep') && ~isempty(SSO.SO_SEEG_Sleep) && ...
       height(SSO.SO_SEEG_Sleep) > 0
        T_sleep = SSO.SO_SEEG_Sleep;
    else
        T_sleep = table();
    end

    if isfield(SSO, 'SO_SEEG_Wake') && ~isempty(SSO.SO_SEEG_Wake) && ...
       height(SSO.SO_SEEG_Wake) > 0
        T_wake = SSO.SO_SEEG_Wake;
    else
        T_wake = table();
    end

    T = safe_vertcat(T_sleep, T_wake);

    if isempty(T) || height(T) == 0
        SO_Thal = build_empty_SO_table();
        SO_SOZ  = build_empty_SO_table();
        return;
    end

    % Check required columns
    missing = required_cols(~ismember(required_cols, T.Properties.VariableNames));
    if ~isempty(missing)
        fprintf('    [WARNING] SEEG SO table missing columns: %s. Returning empty.\n', ...
                strjoin(missing, ', '));
        SO_Thal = build_empty_SO_table();
        SO_SOZ  = build_empty_SO_table();
        return;
    end

    isThal = startsWith(string(T.GroupName), thal_prefix, 'IgnoreCase', false);
    SO_Thal = standardize_SO_table(T( isThal, :));
    SO_SOZ  = standardize_SO_table(T(~isThal, :));
end

% -------------------------------------------------------------------------
function SO_PFC = build_scalp_PFC_SO_table(subjID, dateTag, scalpDir, ...
                                            varName, whitelist, required_cols)
% Pool scalp SO detections from all PFC-whitelist channels for one session.
%
% File pattern: SO_Sub<ID>_<DateTag>_Channel_<CH>_Candidates.mat
% Variable inside: SO_Avg (table)

    pat   = sprintf('SO_Sub%s_%s_Channel_*_Candidates.mat', subjID, dateTag);
    files = dir(fullfile(scalpDir, pat));

    if isempty(files)
        SO_PFC = build_empty_SO_table();
        return;
    end

    rows = {};

    for k = 1:numel(files)
        % Extract channel name from filename
        tok = regexp(files(k).name, '_Channel_([^_]+)_Candidates\.mat$', 'tokens', 'once');
        if isempty(tok), continue; end
        ch = upper(strtrim(tok{1}));

        % Check against PFC whitelist (case-insensitive exact match)
        if ~any(strcmpi(ch, whitelist))
            continue;
        end

        fpath = fullfile(files(k).folder, files(k).name);
        if ~isfile(fpath), continue; end

        L = load(fpath, varName);
        if ~isfield(L, varName), continue; end

        T = L.(varName);
        if isempty(T) || height(T) == 0, continue; end

        % Check required columns
        missing = required_cols(~ismember(required_cols, T.Properties.VariableNames));
        if ~isempty(missing)
            fprintf('    [WARNING] Scalp SO file %s missing columns: %s. Skipping channel.\n', ...
                    files(k).name, strjoin(missing, ', '));
            continue;
        end

        if ~ismember('Waveform_Kurtosis', T.Properties.VariableNames)
            T.Waveform_Kurtosis = nan(height(T), 1);
        end

        ChannelName = repmat(string(ch),       height(T), 1);
        GroupName   = repmat("ScalpPFC",        height(T), 1);

        T2 = table( ...
            double(T.Start_Time_sec),       double(T.End_Time_sec), ...
            double(T.Trough_Time_sec),      double(T.Peak_Time_sec), ...
            double(T.Trough_Amplitude_uV),  double(T.Peak_to_Peak_uV), ...
            double(T.Stage),                double(T.Waveform_Kurtosis), ...
            ChannelName, GroupName, double(T.ZeroCross_Time_sec), ...
            'VariableNames', {'Start_Time_sec','End_Time_sec', ...
                              'Trough_Time_sec','Peak_Time_sec', ...
                              'Trough_Amplitude_uV','Peak_to_Peak_uV', ...
                              'Stage','Waveform_Kurtosis', ...
                              'ChannelName','GroupName','ZeroCross_Time_sec'});
        rows{end+1} = T2; %#ok<AGROW>
    end

    if isempty(rows)
        SO_PFC = build_empty_SO_table();
    else
        SO_PFC = standardize_SO_table(safe_vertcat(rows{:}));
    end
end

% -------------------------------------------------------------------------
function T = standardize_SO_table(T)
% Enforce column types, add Duration_sec, add Stage_Label, sort by trough time.
%
% OUTPUT columns (in order):
%   Start_Time_sec        (double)
%   End_Time_sec          (double)
%   Duration_sec          (double) — derived: End - Start
%   Trough_Time_sec       (double)
%   Peak_Time_sec         (double)
%   ZeroCross_Time_sec    (double) — negative-to-positive zero crossing
%   Trough_Amplitude_uV   (double)
%   Peak_to_Peak_uV       (double)
%   Stage                 (double) — 0=Wake, 2=N2, 3=N3, 4=REM
%   Stage_Label           (string)
%   Waveform_Kurtosis     (double)
%   ChannelName           (string)
%   GroupName             (string)

    if isempty(T) || height(T) == 0
        T = build_empty_SO_table();
        return;
    end

    % Type coercions
    T.Stage       = double(T.Stage);
    T.ChannelName = string(T.ChannelName);
    T.GroupName   = string(T.GroupName);

    % Derived: Duration
    T.Duration_sec = T.End_Time_sec - T.Start_Time_sec;

    % Derived: Stage_Label (vectorized)
    lbls = repmat("Unknown", height(T), 1);
    lbls(T.Stage==0) = "Wake";
    lbls(T.Stage==2) = "N2";
    lbls(T.Stage==3) = "N3";
    lbls(T.Stage==4) = "REM";
    T.Stage_Label = lbls;

    % Enforce desired column order (extra columns appended after)
    desired = {'Start_Time_sec','End_Time_sec','Duration_sec', ...
               'Trough_Time_sec','Peak_Time_sec','ZeroCross_Time_sec', ...
               'Trough_Amplitude_uV','Peak_to_Peak_uV', ...
               'Stage','Stage_Label','Waveform_Kurtosis', ...
               'ChannelName','GroupName'};
    existing = T.Properties.VariableNames;
    keep     = desired(ismember(desired, existing));
    rest     = setdiff(existing, keep, 'stable');
    T = T(:, [keep, rest]);

    % Sort by trough time
    if ismember('Trough_Time_sec', T.Properties.VariableNames)
        T = sortrows(T, 'Trough_Time_sec');
    end
end

% -------------------------------------------------------------------------
function T = build_empty_SO_table()
    varNames = {'Start_Time_sec','End_Time_sec','Duration_sec', ...
                'Trough_Time_sec','Peak_Time_sec','ZeroCross_Time_sec', ...
                'Trough_Amplitude_uV','Peak_to_Peak_uV', ...
                'Stage','Stage_Label','Waveform_Kurtosis', ...
                'ChannelName','GroupName'};
    varTypes = {'double','double','double', ...
                'double','double','double', ...
                'double','double', ...
                'double','string','double', ...
                'string','string'};
    T = table('Size', [0 numel(varNames)], ...
              'VariableTypes', varTypes, ...
              'VariableNames', varNames);
end

% -------------------------------------------------------------------------
function T_out = safe_vertcat(varargin)
% Vertically concatenate tables, ignoring empty inputs.
    parts = {};
    for k = 1:nargin
        v = varargin{k};
        if istable(v) && height(v) > 0
            parts{end+1} = v; %#ok<AGROW>
        end
    end
    if isempty(parts)
        T_out = table();
    elseif numel(parts) == 1
        T_out = parts{1};
    else
        T_out = vertcat(parts{:});
    end
end

% -------------------------------------------------------------------------
function summary = build_session_summary(subjID, dateTag, stage_intervals, ...
                                          epoch_sec, IIS_SOZ, SO_PFC, SO_Thal, SO_SOZ)
% Build one-row summary table for this session.
%
% OUTPUT columns:
%   Subject, DateTag, EpochSec,
%   TotalRecordingMin, WakeMin, N2Min, N3Min, REMMin, NREMMin,
%   N_IIS_Wake, N_IIS_N2, N_IIS_N3, N_IIS_REM, N_IIS_Total,
%   N_SO_PFC, N_SO_Thal, N_SO_SOZ,
%   PFC_Channels_Used (comma-separated string)

    % Stage durations from stage_intervals
    dur_fn = @(stg) sum(stage_intervals.SegEndSec(stage_intervals.Stage == stg) - ...
                        stage_intervals.SegStartSec(stage_intervals.Stage == stg)) / 60;

    wake_min = dur_fn(0);
    n2_min   = dur_fn(2);
    n3_min   = dur_fn(3);
    rem_min  = dur_fn(4);
    nrem_min = n2_min + n3_min;

    % Total recording = last epoch end
    if height(stage_intervals) > 0
        total_min = max(stage_intervals.SegEndSec) / 60;
    else
        total_min = 0;
    end

    % IIS counts per stage
    n_iis_wake  = sum(IIS_SOZ.Stage == 0);
    n_iis_n2    = sum(IIS_SOZ.Stage == 2);
    n_iis_n3    = sum(IIS_SOZ.Stage == 3);
    n_iis_rem   = sum(IIS_SOZ.Stage == 4);
    n_iis_total = height(IIS_SOZ);

    % PFC channels present in SO_PFC
    if height(SO_PFC) > 0
        pfc_chs = unique(SO_PFC.ChannelName);
        pfc_str = strjoin(sort(pfc_chs), ',');
    else
        pfc_str = "";
    end

    summary = table( ...
        string(subjID), string(dateTag), epoch_sec, ...
        total_min, wake_min, n2_min, n3_min, rem_min, nrem_min, ...
        n_iis_wake, n_iis_n2, n_iis_n3, n_iis_rem, n_iis_total, ...
        height(SO_PFC), height(SO_Thal), height(SO_SOZ), ...
        string(pfc_str), ...
        'VariableNames', { ...
            'Subject','DateTag','EpochSec', ...
            'TotalRecordingMin','WakeMin','N2Min','N3Min','REMMin','NREMMin', ...
            'N_IIS_Wake','N_IIS_N2','N_IIS_N3','N_IIS_REM','N_IIS_Total', ...
            'N_SO_PFC','N_SO_Thal','N_SO_SOZ', ...
            'PFC_Channels_Used'});
end

% -------------------------------------------------------------------------
function write_csv(T, dir_path, filename)
% Write table T to CSV; silently skip if T is empty.
    if isempty(T) || height(T) == 0, return; end
    fpath = fullfile(dir_path, filename);
    writetable(T, fpath);
end

% -------------------------------------------------------------------------
function write_data_dictionary(out_dir)
% Write a global data_dictionary.csv describing every output column.
% Overwritten on each run (content is static metadata).

    rows = {
        % StageIntervals
        'StageIntervals_SubXXX.csv', 'Stage',          'integer code',    '0=Wake 2=N2 3=N3 4=REM', '0,2,3,4';
        'StageIntervals_SubXXX.csv', 'SegStartSec',    'seconds',         'Segment start time from recording start', '[0 Inf)';
        'StageIntervals_SubXXX.csv', 'SegEndSec',      'seconds',         'Segment end time (exclusive boundary)',   '(0 Inf)';
        'StageIntervals_SubXXX.csv', 'Stage_Label',    'string',          'Human-readable stage name',               'Wake,N2,N3,REM,Unknown';

        % IIS_SOZ
        'IIS_SOZ_SubXXX.csv', 'GroupName',           'string',    'SEEG electrode group / structure name',       'any';
        'IIS_SOZ_SubXXX.csv', 'ChannelName',         'string',    'Individual SEEG channel name',                'any';
        'IIS_SOZ_SubXXX.csv', 'SpikeTimeSec',        'seconds',   'Time of IIS peak (T3) from recording start',  '[0 Inf)';
        'IIS_SOZ_SubXXX.csv', 'Peak_Amplitude_uV',   'µV',        'Raw signal amplitude at T3 (signed)',         'any';
        'IIS_SOZ_SubXXX.csv', 'Stage',               'integer',   '0=Wake 2=N2 3=N3 4=REM',                     '0,2,3,4';
        'IIS_SOZ_SubXXX.csv', 'Stage_Label',         'string',    'Human-readable stage name',                   'Wake,N2,N3,REM';

        % SO tables (PFC / Thal / SOZ share the same column schema)
        'SO_PFC/Thal/SOZ_SubXXX.csv', 'Start_Time_sec',       'seconds', 'SO event start time',                   '[0 Inf)';
        'SO_PFC/Thal/SOZ_SubXXX.csv', 'End_Time_sec',         'seconds', 'SO event end time',                     '[0 Inf)';
        'SO_PFC/Thal/SOZ_SubXXX.csv', 'Duration_sec',         'seconds', 'SO duration = End - Start',             '(0 Inf)';
        'SO_PFC/Thal/SOZ_SubXXX.csv', 'Trough_Time_sec',      'seconds', 'Time of SO trough (t = 0 of the peri-event analyses)', '[0 Inf)';
        'SO_PFC/Thal/SOZ_SubXXX.csv', 'Peak_Time_sec',        'seconds', 'Time of SO positive peak',              '[0 Inf)';
        'SO_PFC/Thal/SOZ_SubXXX.csv', 'ZeroCross_Time_sec',   'seconds', 'Negative-to-positive zero crossing (end of down-state half-wave)', '[0 Inf)';
        'SO_PFC/Thal/SOZ_SubXXX.csv', 'Trough_Amplitude_uV',  'µV',      'SO trough amplitude (signed, negative for normal SO)', 'any';
        'SO_PFC/Thal/SOZ_SubXXX.csv', 'Peak_to_Peak_uV',      'µV',      'SO peak-to-peak amplitude (positive)',  '(0 Inf)';
        'SO_PFC/Thal/SOZ_SubXXX.csv', 'Stage',                'integer', '0=Wake 2=N2 3=N3 4=REM',               '0,2,3,4';
        'SO_PFC/Thal/SOZ_SubXXX.csv', 'Stage_Label',          'string',  'Human-readable stage name',             'Wake,N2,N3,REM';
        'SO_PFC/Thal/SOZ_SubXXX.csv', 'Waveform_Kurtosis',    'unitless','Kurtosis of SO waveform (quality metric)', '(0 Inf)';
        'SO_PFC/Thal/SOZ_SubXXX.csv', 'ChannelName',          'string',  'EEG/SEEG channel name',                 'any';
        'SO_PFC/Thal/SOZ_SubXXX.csv', 'GroupName',            'string',  'iEEG*=Thalamus, ScalpPFC=scalp PFC, other=SOZ', 'any';

        % session_summary
        'session_summary_SubXXX.csv', 'Subject',             'string',  'Patient ID',                           'any';
        'session_summary_SubXXX.csv', 'DateTag',             'string',  'Recording session identifier',         'any';
        'session_summary_SubXXX.csv', 'EpochSec',            'seconds', 'Hypnogram epoch duration',             '30';
        'session_summary_SubXXX.csv', 'TotalRecordingMin',   'minutes', 'Total recording duration',             '(0 Inf)';
        'session_summary_SubXXX.csv', 'WakeMin',             'minutes', 'Total Wake duration',                  '[0 Inf)';
        'session_summary_SubXXX.csv', 'N2Min',               'minutes', 'Total N2 sleep duration',              '[0 Inf)';
        'session_summary_SubXXX.csv', 'N3Min',               'minutes', 'Total N3 sleep duration',              '[0 Inf)';
        'session_summary_SubXXX.csv', 'REMMin',              'minutes', 'Total REM duration',                   '[0 Inf)';
        'session_summary_SubXXX.csv', 'NREMMin',             'minutes', 'Total NREM (N2+N3) duration',          '[0 Inf)';
        'session_summary_SubXXX.csv', 'N_IIS_Wake',          'count',   'Number of IIS during Wake',            '[0 Inf)';
        'session_summary_SubXXX.csv', 'N_IIS_N2',            'count',   'Number of IIS during N2',              '[0 Inf)';
        'session_summary_SubXXX.csv', 'N_IIS_N3',            'count',   'Number of IIS during N3',              '[0 Inf)';
        'session_summary_SubXXX.csv', 'N_IIS_REM',           'count',   'Number of IIS during REM',             '[0 Inf)';
        'session_summary_SubXXX.csv', 'N_IIS_Total',         'count',   'Total IIS across all stages',          '[0 Inf)';
        'session_summary_SubXXX.csv', 'N_SO_PFC',            'count',   'Number of SOs from scalp PFC',         '[0 Inf)';
        'session_summary_SubXXX.csv', 'N_SO_Thal',           'count',   'Number of SOs from SEEG Thalamus',     '[0 Inf)';
        'session_summary_SubXXX.csv', 'N_SO_SOZ',            'count',   'Number of SOs from SEEG SOZ',          '[0 Inf)';
        'session_summary_SubXXX.csv', 'PFC_Channels_Used',   'string',  'Comma-separated list of PFC channels with SO detections', 'any';
    };

    T = cell2table(rows, 'VariableNames', ...
        {'FileName','ColumnName','Units','Description','ValidRange'});

    fpath = fullfile(out_dir, 'data_dictionary.csv');
    writetable(T, fpath);
% SEEG_SO_DIR  = fullfile(BASE_DIR, 'SO_SEEG_Filtered_Sleep25_Wake25');
end

function nucleus = thal_group_to_nucleus(groupName)

g = string(groupName);

if startsWith(g, "iEEGANT", 'IgnoreCase', true)
    nucleus = "ANT";
elseif startsWith(g, "iEEGCL", 'IgnoreCase', true)
    nucleus = "CL";
elseif startsWith(g, "iEEGCM", 'IgnoreCase', true)
    nucleus = "CM";
elseif startsWith(g, "iEEGMD", 'IgnoreCase', true)
    nucleus = "MD";
elseif startsWith(g, "iEEGPf", 'IgnoreCase', true)
    nucleus = "Pf";
elseif startsWith(g, "iEEGPuA", 'IgnoreCase', true)
    nucleus = "PuA";
elseif startsWith(g, "iEEGPuL", 'IgnoreCase', true)
    nucleus = "PuL";
elseif startsWith(g, "iEEGPuM", 'IgnoreCase', true)
    nucleus = "PuM";
elseif startsWith(g, "iEEGVA", 'IgnoreCase', true)
    nucleus = "VA";
elseif startsWith(g, "iEEGVL", 'IgnoreCase', true)
    nucleus = "VL";
elseif contains(g, "VPL", 'IgnoreCase', true)
    nucleus = "VPL";
else
    warning('Unknown thalamic group name: %s', g);
    nucleus = "Unknown";
end

end

function Out = summarize_coverage(T, rowOrder, patientOrder, originName)

nRows = numel(rowOrder);

Origin    = repmat(originName, nRows, 1);
Structure = rowOrder(:);
Patients  = zeros(nRows,1);
Nights    = zeros(nRows,1);
Contacts  = zeros(nRows,1);

patientCols = zeros(nRows, numel(patientOrder));

for r = 1:nRows

    idx = string(T.Structure) == rowOrder(r);

    Patients(r) = numel(unique(string(T.Subject(idx))));
    Nights(r)   = numel(unique(string(T.Subject(idx)) + "_" + string(T.DateTag(idx))));

    Contacts(r) = numel(unique( ...
        string(T.Subject(idx)) + "_" + ...
        string(T.DateTag(idx)) + "_" + ...
        string(T.ContactKey(idx))));

    for p = 1:numel(patientOrder)

        idxp = idx & string(T.Subject) == patientOrder(p);

        patientCols(r,p) = numel(unique( ...
            string(T.Subject(idxp)) + "_" + ...
            string(T.DateTag(idxp)) + "_" + ...
            string(T.ContactKey(idxp))));
    end
end

Out = table(Origin, Structure, Patients, Nights, Contacts);

for p = 1:numel(patientOrder)
    Out.("Patient_" + patientOrder(p)) = patientCols(:,p);
end

end


