%% S01_Preprocessing.m
% =========================================================================
% Step 1 of 10 - Signal extraction, re-referencing and resampling
%
% WHAT IT DOES
%   For every recording listed in cfg.sessions.all it reads the EDF file in
%   120-s chunks (2-s overlap), converts all signals to microvolts and
%     * scalp EEG  : keeps the channels as recorded (common-average
%                    re-referencing is applied in S02, excluding mastoids);
%     * SEEG       : Laplacian re-reference - each contact minus the mean of
%                    its two physical neighbours on the same shaft; a bipolar
%                    reference is used for the first/last contact of a shaft
%                    or when a neighbour is missing. Neighbours are taken
%                    from the full shaft, so white-matter contacts serve as
%                    neighbours without being analysed;
%   then resamples every signal to 256 Hz and saves one file per recording.
%   SEEG contacts are written in groups: thalamic nuclei (prefix 'iEEG',
%   structure type 'Thalamic') and SOZ groups (structure type 'SOZ').
%
% MANUSCRIPT  Methods 2.1 (acquisition, re-referencing, contact selection)
%
% INPUT   cfg.dirs.raw/Data_Sub<subject>_<session>.edf
%         cfg.montage.Sub<subject> (output contacts and shaft layout; set in
%         config_local.m)
% OUTPUT  cfg.dirs.preproc/Data_Sub<subject>_<session><preproc_suffix>
%         variables <Group>ChannelsData [samples x contacts], <Group>ChannelsName,
%         <Group>StructureType, EEGChannelsData/EEGChannelsName, Fs (256)
%
% Notch filtering (60/120 Hz) is applied in the detection steps (S02).
% REQUIRES  MATLAB R2021a or later, Signal Processing Toolbox
% =========================================================================

cfg = config_study();
if ~exist(cfg.dirs.preproc, 'dir'), mkdir(cfg.dirs.preproc); end
assert(~isempty(cfg.sessions.all), 'No recordings listed in cfg.sessions.all (config_local.m).');

for iRec = 1:size(cfg.sessions.all, 1)
    subj = cfg.sessions.all{iRec, 1};
    sess = cfg.sessions.all{iRec, 2};
    fprintf('\n=== Sub%s | %s ===\n', subj, sess);
    preprocess_recording(cfg, subj, sess);
end

%% =======================================================================
%% Local functions
%% =======================================================================

function preprocess_recording(cfg, subj, sess)
    edfFile = fullfile(cfg.dirs.raw, ['Data_Sub' subj '_' sess '.edf']);
    if ~isfile(edfFile), error('EDF file not found: %s', edfFile); end
    m = cfg.montage.(['Sub' subj]);
    channelGroups      = m.channelGroups;
    electrodeStructure = m.electrodeStructure;

    %% Read EDF header (robust + includes scaling)
    fprintf('Reading EDF header...\n');
    info = readEDFHeader_WithScaling(edfFile);

    Fs = info.SamplingFrequency(1);
    fprintf('Calculated sampling frequency: %.2f Hz\n', Fs);

    %% Parameters
    targetFs = 256;
    [p,q] = rat(targetFs / Fs, 1e-12);
    Fs_out = Fs * p / q;
    fprintf('Resample ratio p/q = %d/%d  (%.2f Hz -> %.2f Hz)\n', p, q, Fs, Fs_out);

    % Sanity check for resample ratio (large p or q degrades filter quality)
    if max(p,q) > 20
        error('Resample ratio p/q = %d/%d is too large. Consider two-stage resampling or a different target Fs.', p, q);
    end

    chunk_duration = 120; % seconds

    % Overlap duration for resample edge-artifact removal (seconds)
    overlap_duration = 2;

    %% Find channel indices (case-insensitive)
    channelIndices = findChannelIndices(info.SignalLabels, channelGroups);

    %% Build index lookup for full shaft contacts (case-insensitive)
    electrodeNames = fieldnames(electrodeStructure);
    shaftIndices   = struct();

    for i = 1:numel(electrodeNames)
        eName    = electrodeNames{i};
        fullList = electrodeStructure.(eName).full;
        labelPrefix = eName;

        idxMap = containers.Map('KeyType','int32','ValueType','int32');
        for c = 1:numel(fullList)
            contactNum = fullList(c);
            k = find(strcmpi(info.SignalLabels, [labelPrefix num2str(contactNum)]), 1);
            if ~isempty(k)
                idxMap(contactNum) = k;
            end
        end
        shaftIndices.(eName) = idxMap;
        fprintf('%s shaft: %d/%d contacts found in EDF\n', eName, idxMap.Count, numel(fullList));
    end

    %% Chunking
    total_duration = info.NumDataRecords * info.DataRecordDuration;
    num_chunks     = ceil(total_duration / chunk_duration);
    fprintf('Duration: %.2f hour, Processing in %d chunks\n', total_duration/3600, num_chunks);

    %% Expected columns per group (for dimensional consistency check)
    % Groups can be filled by more than one shaft (e.g. bilateral pulvinar
    % shafts); expected column counts come from the channelGroups definitions.
    nCols_EEG = numel(channelIndices.EEG);
    seegGroups = m.seegGroups;
    nCols_seeg = struct();
    for i = 1:numel(seegGroups)
        nCols_seeg.(seegGroups{i}) = numel(channelIndices.(seegGroups{i}));
    end

    %% Open file
    fid = fopen(edfFile, 'r', 'l');
    if fid < 0, error('Cannot open EDF file: %s', edfFile); end

    %% Output collection
    EEG_cells = cell(num_chunks, 1);
    group_cells = struct();
    for i = 1:numel(seegGroups)
        group_cells.(seegGroups{i}) = cell(num_chunks, 1);
    end

    fprintf('Processing chunks...\n');
    lastPct = -1;

    for chunk = 1:num_chunks
        pct = floor(100*chunk/num_chunks);
        if pct > lastPct
            fprintf('Progress: %d%% (Chunk %d/%d)\n', pct, chunk, num_chunks);
            lastPct = pct;
        end

        start_time = (chunk-1) * chunk_duration;

        % Determine overlap regions for this chunk
        if chunk == 1,          pre_overlap = 0; else, pre_overlap = overlap_duration;  end
        if chunk == num_chunks, post_overlap = 0; else, post_overlap = overlap_duration; end

        read_start = start_time - pre_overlap;
        read_dur   = chunk_duration + pre_overlap + post_overlap;

        % Read extended chunk as PHYSICAL in microvolts (uV)
        data_chunk_uV = readChunk_PhysicaluV(fid, info, read_start, read_dur);
        if isempty(data_chunk_uV), break; end

        % --- Scalp EEG: NO re-referencing; resample to targetFs ---
        eeg_uV = data_chunk_uV(:, channelIndices.EEG);
        eeg_rs = resample(eeg_uV, p, q);

        % Trim overlap after resampling (with short-chunk guard)
        pre_trim  = round(pre_overlap  * Fs_out);
        post_trim = round(post_overlap * Fs_out);
        eeg_rs = safeTrimOverlap(eeg_rs, pre_trim, post_trim);

        if ~isempty(eeg_rs) && size(eeg_rs,2) == nCols_EEG
            EEG_cells{chunk} = single(eeg_rs);
        end

        % --- SEEG: Laplacian reref using full shaft neighbors; then resample ---
        seeg_reref = performSEEGRereferencing(data_chunk_uV, electrodeStructure, shaftIndices);
        for i = 1:numel(seegGroups)
            g = seegGroups{i};
            if isfield(seeg_reref, g) && ~isempty(seeg_reref.(g))
                g_rs = resample(seeg_reref.(g), p, q);
                g_rs = safeTrimOverlap(g_rs, pre_trim, post_trim);

                if ~isempty(g_rs) && size(g_rs,2) == nCols_seeg.(g)
                    group_cells.(g){chunk} = single(g_rs);
                end
            end
        end

        clear data_chunk_uV eeg_uV eeg_rs seeg_reref g_rs
    end

    fclose(fid);

    %% Concatenate + save (single)
    fprintf('Concatenating data...\n');
    saveVars = struct();

    nonEmpty = ~cellfun('isempty', EEG_cells);
    saveVars.EEGChannelsData   = vertcat(EEG_cells{nonEmpty});
    saveVars.EEGChannelsName   = channelGroups.EEG.names;
    saveVars.EEGStructureType  = 'Scalp';

    for i = 1:numel(seegGroups)
        group = seegGroups{i};
        nonEmpty = ~cellfun('isempty', group_cells.(group));
        if ~any(nonEmpty), continue; end

        if ismember(group, m.thalamicGroups), structureType = 'Thalamic'; else, structureType = 'SOZ'; end

        if ismember(group, m.thalamicGroups)
            varName  = ['iEEG' group 'ChannelsData'];
            nameVar  = ['iEEG' group 'ChannelsName'];
            typeVar  = ['iEEG' group 'StructureType'];
        else
            varName  = [group 'ChannelsData'];
            nameVar  = [group 'ChannelsName'];
            typeVar  = [group 'StructureType'];
        end

        saveVars.(varName) = vertcat(group_cells.(group){nonEmpty});
        saveVars.(nameVar) = channelGroups.(group).names;
        saveVars.(typeVar) = structureType;
    end

    saveVars.Fs = Fs_out;

    fprintf('Saving processed data...\n');
    outFile = fullfile(cfg.dirs.preproc, ['Data_Sub' subj '_' sess cfg.files.preproc_suffix]);
    save(outFile, '-struct', 'saveVars', '-v7.3');

    fprintf('Processing complete!\n');

    %% ========================= Helper Functions =========================
end

function data = safeTrimOverlap(data, pre_trim, post_trim)
    nRows = size(data,1);
    if nRows <= pre_trim + post_trim
        data = [];
        return;
    end
    data = data((pre_trim+1):(nRows - post_trim), :);
end

function info = readEDFHeader_WithScaling(filename)
    fid = fopen(filename, 'r', 'l');
    if fid < 0, error('Cannot open EDF: %s', filename); end

    fseek(fid, 236, 'bof');
    numRecords     = str2double(strtrim(char(fread(fid, 8, 'uint8')')));
    recordDuration = str2double(strtrim(char(fread(fid, 8, 'uint8')')));
    numSignals     = str2double(strtrim(char(fread(fid, 4, 'uint8')')));

    if ~isfinite(recordDuration) || recordDuration <= 0
        fclose(fid);
        error('Invalid EDF header: DataRecordDuration = %.4f', recordDuration);
    end

    headerBytes = 256 + numSignals * 256;

    fseek(fid, 256, 'bof');

    labels     = cellstr(readFixedField(fid, numSignals, 16));
    readFixedField(fid, numSignals, 80);
    physDim    = cellstr(readFixedField(fid, numSignals, 8));

    physMin    = str2double(cellstr(readFixedField(fid, numSignals, 8)));
    physMax    = str2double(cellstr(readFixedField(fid, numSignals, 8)));
    digMin     = str2double(cellstr(readFixedField(fid, numSignals, 8)));
    digMax     = str2double(cellstr(readFixedField(fid, numSignals, 8)));

    readFixedField(fid, numSignals, 80);
    samplesPerRecord = str2double(cellstr(readFixedField(fid, numSignals, 8)));
    readFixedField(fid, numSignals, 32);

    fseek(fid, 0, 'eof');
    fileSize = ftell(fid);
    dataSize = fileSize - headerBytes;

    bytesPerRecord   = sum(samplesPerRecord) * 2;
    actualNumRecords = floor(dataSize / bytesPerRecord);

    if isnan(numRecords) || numRecords <= 0
        numRecords = actualNumRecords;
    end

    info.NumDataRecords     = min(numRecords, actualNumRecords);
    info.DataRecordDuration = recordDuration;
    info.NumSignals         = numSignals;
    info.SignalLabels        = labels;
    info.SamplesPerRecord   = samplesPerRecord(:);
    info.SamplingFrequency  = samplesPerRecord(:) ./ recordDuration;
    info.HeaderBytes        = headerBytes;

    digRange = digMax - digMin;
    badGain  = (digRange == 0) | ~isfinite(digRange);
    digRange(badGain) = 1;

    gain   = (physMax - physMin) ./ digRange;
    offset = physMin - digMin .* gain;
    gain(badGain)   = 0;
    offset(badGain) = 0;

    info.ScaleGain   = gain(:);
    info.ScaleOffset = offset(:);
    info.PhysDim     = physDim(:);

    info.UnitTo_uV = ones(numSignals,1);
    for k = 1:numSignals
        raw_unit = strtrim(info.PhysDim{k});
        u = upper(raw_unit);
        hasUV = contains(u,'UV') || ...
                any(raw_unit == char(181)) || ...
                any(raw_unit == char(956));
        if hasUV
            info.UnitTo_uV(k) = 1;
        elseif contains(u,'MV')
            info.UnitTo_uV(k) = 1e3;
        elseif strcmp(u,'V')
            info.UnitTo_uV(k) = 1e6;
        else
            info.UnitTo_uV(k) = 1;
        end
    end

    fclose(fid);
end

function field = readFixedField(fid, nSignals, fieldLen)
    raw = fread(fid, nSignals*fieldLen, 'uint8=>char')';
    raw = reshape(raw, fieldLen, nSignals)';
    field = strtrim(raw);
end

function channelIndices = findChannelIndices(signalLabels, channelGroups)
% Case-insensitive channel matching
    groups = fieldnames(channelGroups);
    channelIndices = struct();
    for i = 1:numel(groups)
        g = groups{i};
        idxs = [];
        for j = 1:numel(channelGroups.(g).names)
            k = find(strcmpi(signalLabels, channelGroups.(g).names{j}), 1);
            if ~isempty(k), idxs(end+1) = k; end %#ok<AGROW>
        end
        channelIndices.(g) = idxs;
        fprintf('%s: %d channels found\n', g, numel(idxs));
    end
end

function data_uV = readChunk_PhysicaluV(fid, info, start_time, duration)
    if start_time < 0
        duration   = duration + start_time;
        start_time = 0;
    end

    start_record = floor(start_time / info.DataRecordDuration);
    num_records  = ceil(duration / info.DataRecordDuration);

    if start_record >= info.NumDataRecords
        data_uV = [];
        return;
    end
    num_records = min(num_records, info.NumDataRecords - start_record);

    if num_records <= 0
        data_uV = [];
        return;
    end

    samples_per_channel = info.SamplesPerRecord(1);
    total_samples_per_record = sum(info.SamplesPerRecord);
    bytes_per_record = total_samples_per_record * 2;

    data_uV = zeros(samples_per_channel * num_records, info.NumSignals, 'double');
    valid_rows = 0;

    for rec = 1:num_records
        record_pos = info.HeaderBytes + (start_record + rec - 1) * bytes_per_record;
        fseek(fid, record_pos, 'bof');

        record_data = fread(fid, total_samples_per_record, 'int16=>double');
        if numel(record_data) < total_samples_per_record
            break;
        end

        data_idx  = 1;
        out_start = (rec-1)*samples_per_channel + 1;

        for ch = 1:info.NumSignals
            ch_samples = info.SamplesPerRecord(ch);
            ch_dig = record_data(data_idx:(data_idx + ch_samples - 1));
            ch_dig = ch_dig(1:min(ch_samples, samples_per_channel));

            phys = ch_dig .* info.ScaleGain(ch) + info.ScaleOffset(ch);
            data_uV(out_start:(out_start+numel(phys)-1), ch) = phys .* info.UnitTo_uV(ch);

            data_idx = data_idx + ch_samples;
        end
        valid_rows = rec * samples_per_channel;
    end

    if valid_rows < size(data_uV,1)
        data_uV = data_uV(1:valid_rows, :);
    end

    if valid_rows == 0
        data_uV = [];
    end
end

function seeg_rereferenced = performSEEGRereferencing(data_chunk, electrodeStructure, shaftIndices)
% Applies Laplacian re-referencing using true physical neighbors from the
% full electrode shaft. For each output contact:
%   - If contact is the first on the shaft:  bipolar with contact+1
%   - If contact is the last on the shaft:   bipolar with contact-1
%   - Otherwise:                             Laplacian using contact-1 and contact+1
% Output contacts are split into groups via the 'split' field.
% When two shafts feed the same output group (e.g. bilateral pulvinar
% shafts), their columns are concatenated.

    seeg_rereferenced = struct();
    electrodeNames = fieldnames(electrodeStructure);

    for e = 1:numel(electrodeNames)
        eName      = electrodeNames{e};
        outputList = electrodeStructure.(eName).output;
        fullList   = electrodeStructure.(eName).full;
        splitDef   = electrodeStructure.(eName).split;
        idxMap     = shaftIndices.(eName);

        shaftMin = fullList(1);
        shaftMax = fullList(end);

        nOut     = numel(outputList);
        nSamples = size(data_chunk, 1);
        y = zeros(nSamples, nOut, 'like', data_chunk);

        for oi = 1:nOut
            c = outputList(oi);

            if ~idxMap.isKey(c), continue; end
            xc = data_chunk(:, idxMap(c));

            hasLeft  = (c > shaftMin) && idxMap.isKey(c - 1);
            hasRight = (c < shaftMax) && idxMap.isKey(c + 1);

            if hasLeft && hasRight
                xL = data_chunk(:, idxMap(c - 1));
                xR = data_chunk(:, idxMap(c + 1));
                y(:, oi) = xc - (xL + xR) / 2;
            elseif hasLeft
                y(:, oi) = xc - data_chunk(:, idxMap(c - 1));
            elseif hasRight
                y(:, oi) = xc - data_chunk(:, idxMap(c + 1));
            else
                y(:, oi) = xc;
            end
        end

        % Split output into the appropriate groups
        % For bilateral electrodes, append columns to existing group data
        for s = 1:numel(splitDef)
            groupName     = splitDef{s}{1};
            groupContacts = splitDef{s}{2};

            colMask = ismember(outputList, groupContacts);
            if any(colMask)
                newData = y(:, colMask);
                if isfield(seeg_rereferenced, groupName) && ~isempty(seeg_rereferenced.(groupName))
                    seeg_rereferenced.(groupName) = [seeg_rereferenced.(groupName), newData];
                else
                    seeg_rereferenced.(groupName) = newData;
                end
            end
        end
    end
end