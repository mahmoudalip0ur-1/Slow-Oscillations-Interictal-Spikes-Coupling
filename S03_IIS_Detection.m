%% S03_IIS_Detection.m
% =========================================================================
% Step 3 of 10 - Interictal epileptiform spike (IIS) detection in the SOZ
%
% WHAT IT DOES
%   Rule-based detector (no trained classifier) run on every SOZ contact of
%   every recording (256 Hz, Laplacian-referenced SEEG):
%     1. candidates: 10-80 Hz band (4th-order zero-phase Butterworth), local
%        adaptive amplitude thresholds; candidates closer than 20 samples
%        (~78 ms) are merged into one event;
%     2. morphology: spike duration 10-150 ms; the spike peak must be the
%        dominant local maximum within +/-500 ms;
%     3. scoring: broadband (0.5-80 Hz) amplitude gate, then points for beta
%        (13-30 Hz) and gamma (30-80 Hz) amplitude (vs +/-5 s background)
%        and power (vs +/-1 s background); a candidate is accepted when it
%        reaches the score threshold.
%   Detection is restricted to wake, N2, N3 and REM epochs without
%   artefact or seizure; later steps select the vigilance states analysed.
%
% MANUSCRIPT  Methods 2.4
%
% INPUT   cfg.dirs.preproc  (S01 output and hypnograms)
% OUTPUT  cfg.dirs.iis/Spikes_Sub<subj>_<session>_<group>.mat   (group_results)
%         cfg.dirs.iis/spike_structures_info.mat               (summary)
%         cfg.dirs.iis/work/<session>/                          (per-contact audit)
% REQUIRES  MATLAB R2021a or later, Signal Processing Toolbox
% =========================================================================

cfg = config_study();
detect_iis(cfg);

%% =======================================================================
%% Analysis steps
%% =======================================================================

function detect_iis(cfg)
    %% Settings
    PREPROC_DIR = cfg.dirs.preproc;
    OUT_BASE    = cfg.dirs.iis;
    SESSIONS    = {};     % e.g. {'Sub001_S01'}; empty = all recordings
    CONTACTS    = {};     % e.g. {'LAH1','LAH2'}; empty = all SOZ contacts
    DRY_RUN     = false;  % true = validate inputs only; nothing is detected or written
    OVERWRITE   = false;  % true = reprocess recordings that already have outputs

    %% Detection rules (calibrated on public annotated intracranial recordings, Methods 2.4)
    P = struct( ...
        'band_Hz', [10 80], 'candidate_background_seconds', [1 2 5 10], 'candidate_SD', [4 8], ...
        'group_gap_samples', 20, 'dedup_seconds', .08, 'local_seconds', 5, 'duration_seconds', [.01 .15], ...
        'amplitude_bands_Hz', [.5 80; 13 30; 30 80], ...
        'score_weights', [1 1 1 1], 'score_min', 3, 'power_background_seconds', 1, ...
        'spectrogram_window_seconds', .125, 'spectrogram_hop_samples', 4, 'nfft', 128, ...
        'power_background_exclude_seconds', .25, 'guard_seconds', 10, 'split_guard_period_seconds', 1800);

    %% Amplitude z-score and power-ratio thresholds (same for all patients)
    % amplitude_SD     = [broadband z, beta z, gamma z]  (broadband gates; all three score)
    % power_thresholds = [beta power ratio, gamma power ratio]
    THRESHOLDS = struct('amplitude_SD', [8 12 6], 'power_thresholds', [100 50]);

    %% Recordings
    DATA_SUFFIX  = cfg.files.preproc_suffix;
    HYPNO_SUFFIX = cfg.files.hypno_suffix;
    files    = dir(fullfile(PREPROC_DIR, ['Data_Sub*' DATA_SUFFIX]));
    sessions = arrayfun(@(f) f.name(numel('Data_')+1:end-numel(DATA_SUFFIX)), files, 'UniformOutput', false);
    if ~isempty(SESSIONS)
        keep = ismember(sessions, SESSIONS);
        files = files(keep);
        sessions = sessions(keep);
    end
    assert(~isempty(files), 'No matching preprocessed recordings in %s.', PREPROC_DIR);
    if ~DRY_RUN && ~isfolder(OUT_BASE), mkdir(OUT_BASE); end

    % Existing database: entries for recordings not processed in this run are kept.
    dbFile = fullfile(OUT_BASE, 'spike_structures_info.mat');
    dbEntries = {};
    if isfile(dbFile)
        previous = load(dbFile, 'structure_data');
        assert(isfield(previous, 'structure_data') && isfield(previous.structure_data, 'all_structures'), ...
            'Invalid existing database: %s', dbFile);
        dbEntries = previous.structure_data.all_structures;
    end

    %% Detection
    results  = {};   % database entries produced or reused in this run
    failures = {};
    for fi = 1:numel(files)
        session   = sessions{fi};
        tok = regexp(session, '^Sub([^_]+)_(.+)$', 'tokens', 'once');
        assert(~isempty(tok), 'Session name must look like Sub<ID>_<session>.');
        thresholds = THRESHOLDS;
        Pp = P;
        Pp.amplitude_SD     = thresholds.amplitude_SD;
        Pp.power_thresholds = thresholds.power_thresholds;

        dataFile  = fullfile(files(fi).folder, files(fi).name);
        hypnoName = ['Data_' session HYPNO_SUFFIX];
        hypnoFile = fullfile(PREPROC_DIR, hypnoName);
        if ~isfile(hypnoFile)
            fprintf('%s: no hypnogram, skipped.\n', session);
            continue
        end
        try
            % Skip when all outputs exist and were made from the same inputs and parameters.
            workDir   = fullfile(OUT_BASE, 'work', session);
            doneFile  = fullfile(workDir, 'complete.mat');
            hypnoInfo = dir(hypnoFile);
            signature = struct('data', dataFile, 'data_stat', [files(fi).bytes files(fi).datenum], ...
                'hypno_stat', [hypnoInfo.bytes hypnoInfo.datenum], 'parameters', Pp, 'contacts', {CONTACTS});
            if ~DRY_RUN && ~OVERWRITE && isfile(doneFile)
                done = load(doneFile);
                same = all(cellfun(@(f) isfield(done.signature, f) && isequaln(done.signature.(f), signature.(f)), ...
                    fieldnames(signature)));
                assert(same, 'Inputs or parameters changed since this recording was processed; set OVERWRITE = true or use a new OUT_BASE.');
                if all(cellfun(@(s) isfile(fullfile(OUT_BASE, s.result_file)), done.session_structures))
                    fprintf('%s: outputs found, skipped.\n', session);
                    results = [results done.session_structures]; %#ok<SAGROW>
                    continue
                end
            end

            M  = matfile(dataFile);
            Fs = double(M.Fs);
            assert(Fs == 256, 'Detector rules are validated at 256 Hz only.');

            % Hypnogram: valid epochs are wake/N2/N3/REM (0/2/3/4) without artifact or seizure.
            H = load(hypnoFile);
            assert(isfield(H, 'hypnogram_table') && istable(H.hypnogram_table), 'hypnogram_table required.');
            assert(isfield(H, 'epoch_sec'), 'epoch_sec missing.');
            assert(ismember('Time_sec', H.hypnogram_table.Properties.VariableNames), 'Time_sec required to check alignment.');
            assert(isfield(H, 'artifactual_epoch_mask') && isfield(H, 'seizure_epoch_mask'), 'Artifact and seizure masks required.');
            epochSec = double(H.epoch_sec);
            stages   = double(H.hypnogram_table.Stage_Num(:));
            nEpochs  = numel(stages);
            assert(all(abs(double(H.hypnogram_table.Time_sec(:)) - (0:nEpochs-1)'*epochSec) < 1/Fs), 'Hypnogram alignment mismatch.');
            assert(numel(H.artifactual_epoch_mask) == nEpochs && numel(H.seizure_epoch_mask) == nEpochs, ...
                'Mask lengths do not match the hypnogram.');
            validEpochs = ismember(stages, [0 2 3 4]) & ~logical(H.artifactual_epoch_mask(:)) & ~logical(H.seizure_epoch_mask(:));

            % SOZ channel groups: <X>ChannelsData with <X>StructureType == 'SOZ' and names in <X>ChannelsName.
            vars = who(M);
            groups = struct('name', {}, 'channels', {}, 'samples', {});
            for vi = 1:numel(vars)
                name    = vars{vi};
                typeVar = strrep(name, 'ChannelsData', 'StructureType');
                if ~endsWith(name, 'ChannelsData') || ~ismember(typeVar, vars) || ~strcmpi(string(M.(typeVar)), 'SOZ'), continue; end
                channels = cellstr(string(M.(strrep(name, 'Data', 'Name'))));
                channels = channels(:)';
                sz = size(M, name);
                assert(numel(channels) == sz(2), 'Channel name count mismatch in %s.', name);
                assert(all(cellfun(@isvarname, channels)), 'Channel names must be valid MATLAB field names.');
                groups(end+1) = struct('name', name, 'channels', {channels}, 'samples', sz(1)); %#ok<SAGROW>
            end
            assert(~isempty(groups), 'No SOZ groups found.');
            assert(isscalar(unique([groups.samples])), 'SOZ groups have unequal lengths.');
            nSamples = groups(1).samples;
            fprintf('%s: %d SOZ groups, %d contacts, %.2f hours\n', session, numel(groups), numel([groups.channels]), nSamples/Fs/3600);
            if DRY_RUN, continue; end

            % Sample-level valid mask
            samplesPerEpoch = Fs*epochSec;
            validEp = repelem(validEpochs, round(samplesPerEpoch));
            valid = false(nSamples, 1);
            n = min(nSamples, numel(validEp));
            valid(1:n) = validEp(1:n);

            if ~isfolder(workDir), mkdir(workDir); end
            detector_metadata = struct('detector', 'SimplePoints_ExcludeDuration_Beta100_Rules', 'parameters', Pp, ...
                'processed_contacts', {CONTACTS}, ...
                'scope', 'No trained classifier. Empty CONTACTS means all SOZ contacts; nonempty CONTACTS restricts evaluation.', ...
                'complete', true, ...
                'timing_note', 'Native 10-80Hz zero-crossing/flanking landmarks [T1 T2 T23 T3 T34 T4 T5]; no second bandpass for export.');
            session_structures = {};
            for gi = 1:numel(groups)
                g = groups(gi);
                C = numel(g.channels);
                spikes  = repmat({zeros(0,1)}, 1, C);
                stg     = spikes;
                amps    = spikes;
                timings = repmat({zeros(0,7)}, 1, C);
                for ci = 1:C
                    if ~isempty(CONTACTS) && ~ismember(g.channels{ci}, CONTACTS), continue; end
                    fprintf('  Detecting %s...\n', g.channels{ci});
                    x = double(M.(g.name)(:, ci));
                    [p, audit, native_timings] = detect_vector(x, Fs, valid, Pp);
                    save(fullfile(workDir, [g.channels{ci} '_audit.mat']), 'audit', 'native_timings');
                    e = floor((p-1)/samplesPerEpoch) + 1;
                    assert(all(diff(p) > 0) && all(validEpochs(e)), 'Detections must be sorted, unique, and inside valid epochs.');
                    spikes{ci}  = p;
                    timings{ci} = native_timings;
                    stg{ci}     = stages(e);
                    amps{ci}    = x(p);
                    clear x
                end

                group_results = struct('group_name', g.name, 'region_type', 'SOZ', 'channel_names', {g.channels}, ...
                    'num_channels', C, 'Fs', Fs, 'spikes', {spikes}, 'spike_timings', {timings}, ...
                    'spike_stages', {stg}, 'spike_amplitudes', {amps}, ...
                    'spike_counts', cellfun(@numel, spikes), ...
                    'wake_spike_counts', cellfun(@(s) sum(s == 0), stg), ...
                    'sleep_spike_counts', cellfun(@(s) sum(s == 2 | s == 3), stg), ...
                    'rem_spike_counts', cellfun(@(s) sum(s == 4), stg));
                resultFile = sprintf('Spikes_%s_%s.mat', session, g.name);
                save(fullfile(OUT_BASE, resultFile), 'group_results', 'detector_metadata', '-v7.3');
                fprintf('Saved %s: %d contact detections\n', g.name, sum(group_results.spike_counts));

                R = group_results;
                session_structures{end+1} = struct('subject', tok{1}, 'date_tag', tok{2}, 'region_type', 'SOZ', ...
                    'group_name', g.name, 'num_channels', C, ...
                    'total_spikes', sum(R.spike_counts), 'sleep_spikes', sum(R.sleep_spike_counts), ...
                    'rem_spikes', sum(R.rem_spike_counts), 'wake_spikes', sum(R.wake_spike_counts), ...
                    'spike_counts', R.spike_counts, 'sleep_spike_counts', R.sleep_spike_counts, ...
                    'rem_spike_counts', R.rem_spike_counts, 'wake_spike_counts', R.wake_spike_counts, ...
                    'channel_names', {g.channels}, 'result_file', resultFile, ...
                    'preprocessed_file', files(fi).name, 'hypnogram_file', hypnoName); %#ok<SAGROW>
            end
            save(doneFile, 'signature', 'session_structures');
            results = [results session_structures]; %#ok<SAGROW>
        catch ME
            failures{end+1} = sprintf('%s: %s', files(fi).name, ME.message); %#ok<SAGROW>
            warning('%s', failures{end});
        end
    end

    %% Database and summary
    if DRY_RUN
        fprintf('Preflight complete. Nothing was detected or written.\n');
    else
        % Merge by subject/date/group, then renumber ids.
        key = @(s) [s.subject '|' s.date_tag '|' s.group_name];
        dbKeys = cellfun(key, dbEntries, 'UniformOutput', false);
        for i = 1:numel(results)
            j = find(strcmp(dbKeys, key(results{i})), 1);
            if isempty(j)
                dbEntries{end+1} = results{i}; %#ok<SAGROW>
                dbKeys{end+1} = key(results{i}); %#ok<SAGROW>
            else
                dbEntries{j} = results{i};
            end
        end
        for i = 1:numel(dbEntries), dbEntries{i}.id = i; end

        total = @(f) sum(cellfun(@(s) s.(f), dbEntries));
        summary = struct('total_spikes', total('total_spikes'), 'total_channels', total('num_channels'), ...
            'sleep_spikes', total('sleep_spikes'), 'rem_spikes', total('rem_spikes'), 'wake_spikes', total('wake_spikes'), ...
            'subjects', {unique(cellfun(@(s) s.subject, dbEntries, 'UniformOutput', false))}, ...
            'thalamic_count', 0, 'soz_count', numel(dbEntries));
        structure_data = struct('all_structures', {dbEntries}, 'total_structures', numel(dbEntries), ...
            'results_path', OUT_BASE, 'preprocessed_path', PREPROC_DIR, 'creation_date', datestr(now), 'summary', summary);
        save(dbFile, 'structure_data', '-v7.3');
        fprintf('Saved %d SOZ group results. Total detections: %d. Failed recordings: %d.\n', ...
            numel(dbEntries), summary.total_spikes, numel(failures));
    end
    if ~isempty(failures)
        fprintf('Recordings with errors (not processed):\n');
        fprintf('  %s\n', failures{:});
    end

    %% Local functions
end

%% =======================================================================
%% Local functions
%% =======================================================================

function [peaks, audit, native_timings] = detect_vector(x, fs, valid, P)
% Spike detection on one contact.
% x: signal (column); valid: logical sample mask of the same length.
% peaks: accepted spike samples; native_timings: [T1 T2 T23 T3 T34 T4 T5] per
% accepted spike; audit: one row per candidate that passed morphology checks.
assert(all(isfinite(x)), 'Nonfinite samples require explicit exclusions.');
N     = numel(x);
guard = round(P.guard_seconds*fs);

% Eligible samples: valid, minus a guard at both ends of each valid run, around
% every split_guard_period_seconds boundary, and at the end of the recording.
edges  = diff([false; valid; false]);
starts = find(edges == 1);
ends   = find(edges == -1) - 1;
eligible = valid;
for s = 1:numel(starts)
    a = starts(s); b = ends(s);
    eligible(a:min(b, a+guard-1)) = false;
    eligible(max(a, b-guard+1):b) = false;
end
for a = 1:round(P.split_guard_period_seconds*fs):N
    eligible(max(1, a-guard):min(N, a+guard-1)) = false;
end
eligible(max(1, N-guard+1):N) = false;

[bf, af] = butter(2, P.band_Hz/(fs/2));
fb = cell(1, 3); fa = cell(1, 3);
for band = 1:3, [fb{band}, fa{band}] = butter(2, P.amplitude_bands_Hz(band,:)/(fs/2)); end
near   = round(.05*fs);   % +-50 ms
far    = round(.5*fs);    % +-500 ms
dedup  = round(P.dedup_seconds*fs);
hLocal = round(P.local_seconds*fs);
win    = round(P.spectrogram_window_seconds*fs);
hop    = P.spectrogram_hop_samples;
taper  = hann(win, 'periodic');

peaks = zeros(0,1); native_timings = zeros(0,7); rows = zeros(0,9);
for run = 1:numel(starts)
    a = starts(run); b = ends(run);
    raw = x(a:b); n = numel(raw);
    if n <= 2*guard, continue; end
    y  = filtfilt(bf, af, raw);
    ix = (1:n)';
    cs = [0; cumsum(y)]; cq = [0; cumsum(y.^2)];

    % 1) Candidates: groups of |y| above k x running SD (each window size and k);
    %    each group contributes its largest |raw| sample.
    pool = zeros(0,1);
    for w = P.candidate_background_seconds
        hw = round(w*fs);
        l = max(1, ix-hw); r = min(n, ix+hw); ct = r-l+1;
        sd = sqrt(max((cq(r+1)-cq(l)-(cs(r+1)-cs(l)).^2./ct)./max(ct-1,1), 1e-24));
        for k = P.candidate_SD
            temp = find(abs(y) > k*sd & ix > guard & ix <= n-guard);
            if isempty(temp), continue; end
            breaks = [0; find(diff(temp) > P.group_gap_samples); numel(temp)];
            p = zeros(numel(breaks)-1, 1);
            for j = 1:numel(p)
                v = temp(breaks(j)+1):temp(breaks(j+1));
                [~, m] = max(abs(raw(v)));
                p(j) = v(m);
            end
            pool = [pool; p]; %#ok<AGROW>
        end
    end
    pool = unique(pool);
    pool = pool(eligible(pool+a-1));

    % 2) Morphology: zero crossings T1 < T23 < t < T34 < T5 of y, local dominance
    %    of |raw|, flanking peaks T2/T4, and duration T4-T2.
    zc  = find(y(1:end-1).*y(2:end) < 0);
    loc = zeros(0,1); tm = zeros(0,7);
    for i = 1:numel(pool)
        t = pool(i);
        j = find(zc >= t, 1);
        if isempty(j) || j < 3 || j+1 > numel(zc), continue; end
        T1 = zc(j-2); T23 = zc(j-1); T34 = zc(j); T5 = zc(j+1);
        if ~(T23 < t && t < T34), continue; end
        if max(abs(raw(t-near:t+near))) < max(abs(raw(t-far:t+far))), continue; end
        op = 1; if y(t) >= 0, op = -1; end
        [~, left]  = findpeaks(op*y(T1:t));
        [~, right] = findpeaks(op*y(t:T5));
        if isempty(left) || isempty(right), continue; end
        T2 = T1 + left(end) - 1;
        T4 = t + right(end) - 1;
        if abs(raw(t)) < max(abs(raw([T1 T2 T23 T34 T4 T5]))), continue; end
        if ~((T4-T2)/fs > P.duration_seconds(1) && (T4-T2)/fs < P.duration_seconds(2)), continue; end
        loc(end+1,1) = t;                     %#ok<AGROW>
        tm(end+1,:)  = [T1 T2 T23 t T34 T4 T5]; %#ok<AGROW>
    end
    if isempty(loc), continue; end

    % 3) Keep the largest |y| detection within each dedup window.
    [~, order] = sort(abs(y(loc)), 'descend');
    used = false(size(loc)); keep = false(size(loc));
    for j = order(:)'
        if used(j), continue; end
        keep(j) = true;
        used(abs(loc-loc(j)) <= dedup) = true;
    end
    loc = loc(keep); tm = tm(keep,:);

    % 4) Amplitude z-scores against +-local_seconds in three bands; the
    %    broadband background excludes the spike itself (T2..T4).
    l = loc - hLocal; r = loc + hLocal; ct = 2*hLocal + 1;
    z = zeros(numel(loc), 3);
    for band = 1:3
        v  = filtfilt(fb{band}, fa{band}, raw);
        cs = [0; cumsum(v)]; cq = [0; cumsum(v.^2)];
        if band == 1
            count   = ct - (tm(:,6)-tm(:,2)+1);
            total   = cs(r+1)-cs(l) - (cs(tm(:,6)+1)-cs(tm(:,2)));
            squares = cq(r+1)-cq(l) - (cq(tm(:,6)+1)-cq(tm(:,2)));
            sd = sqrt(max((squares-total.^2./count)./(count-1), 1e-24));
        else
            sd = sqrt(max((cq(r+1)-cq(l)-(cs(r+1)-cs(l)).^2/ct)/(ct-1), 1e-24));
        end
        z(:,band) = abs(v(loc))./sd;
    end

    % 5) Points for candidates passing the broadband threshold: beta z, gamma z,
    %    and beta/gamma power at the spike relative to the surrounding window.
    ratio = nan(numel(loc), 2); points = nan(size(loc)); accepted = false(size(loc));
    for ii = find(z(:,1) >= P.amplitude_SD(1))'
        t  = loc(ii);
        lo = max(0, floor(((t-1)-(P.power_background_seconds+.5)*fs)/hop)*hop);
        hi = min(n, ceil((t-1)+(P.power_background_seconds+.5)*fs));
        [~, freq, tt, ps] = spectrogram(y(lo+1:hi), taper, win-hop, P.nfft, fs, 'psd');
        tt = tt + lo/fs;
        tc = (t-1)/fs;
        bp = [sum(ps(freq>=13 & freq<30,:),1); sum(ps(freq>=30 & freq<=80,:),1)] * (freq(2)-freq(1));
        dist   = abs(tt-tc);
        center = find(dist == min(dist), 1, 'last');
        bg     = dist <= P.power_background_seconds & dist > P.power_background_exclude_seconds;
        ratio(ii,:) = (bp(:,center)./max(mean(bp(:,bg),2), 1e-24))';
        flags = [z(ii,2) >= P.amplitude_SD(2), z(ii,3) >= P.amplitude_SD(3), ratio(ii,:) > P.power_thresholds];
        points(ii)   = sum(P.score_weights.*double(flags));
        accepted(ii) = points(ii) >= P.score_min;
    end

    peaks          = [peaks; loc(accepted)+a-1];          %#ok<AGROW>
    native_timings = [native_timings; tm(accepted,:)+a-1]; %#ok<AGROW>
    rows = [rows; [loc+a-1 z (tm(:,6)-tm(:,2))/fs*1000 ratio points double(accepted)]]; %#ok<AGROW>
end
audit = array2table(rows, 'VariableNames', {'sample','broadSD','betaSD','gammaSD','durationMs', ...
    'betaPowerRatio','gammaPowerRatio','points','accepted'});
end
