function cfg = config_study()
%CONFIG_STUDY  Folder layout, file naming and shared settings for all scripts.
%
%   cfg = config_study() returns the settings used by S01-S10. Every script
%   calls this function first. Analysis parameters (filters, windows,
%   thresholds) are defined in the PARAMETERS section of the script that uses
%   them, next to the code they control.
%
%   Recording-specific information (recording list, electrode montages,
%   channel exclusions) is not part of the public code. Copy
%   config_local_TEMPLATE.m to config_local.m and fill it in; config_local.m
%   is read automatically at the end of this function and is excluded from
%   version control (see .gitignore).
%
%   Folder layout (relative to the repository root):
%     data/raw/              EDF recordings             (input to S01)
%     data/preprocessed/     256 Hz signals, hypnograms (S01 output)
%     results/01_SO_scalp_candidates/                   (S02)
%     results/02_SO_scalp/                              (S02)
%     results/03_SO_SEEG/                               (S02)
%     results/04_IIS/                                   (S03)
%     results/05_event_tables/                          (S04)
%     results/06_analyses/<analysis>/                   (S05-S10)

cfg.root = fileparts(mfilename('fullpath'));
addpath(fullfile(cfg.root, 'functions'));

% ---------------------------------------------------------------- folders
cfg.dirs.raw          = fullfile(cfg.root, 'data', 'raw');
cfg.dirs.preproc      = fullfile(cfg.root, 'data', 'preprocessed');
cfg.dirs.so_scalp_cand= fullfile(cfg.root, 'results', '01_SO_scalp_candidates');
cfg.dirs.so_scalp     = fullfile(cfg.root, 'results', '02_SO_scalp');
cfg.dirs.so_seeg      = fullfile(cfg.root, 'results', '03_SO_SEEG');
cfg.dirs.iis          = fullfile(cfg.root, 'results', '04_IIS');
cfg.dirs.tables       = fullfile(cfg.root, 'results', '05_event_tables');
cfg.dirs.analysis     = fullfile(cfg.root, 'results', '06_analyses');

% ------------------------------------------------------------- file names
% A recording is identified by a subject code and a session tag, e.g.
% subject '001' and session 'S01'. File names are built as
%   raw          Data_Sub<subject>_<session>.edf
%   preprocessed Data_Sub<subject>_<session><preproc_suffix>
%   hypnogram    Data_Sub<subject>_<session><hypno_suffix>
cfg.files.preproc_suffix   = '_preprocessed.mat';
cfg.files.hypno_suffix     = '_hypnogram.mat';
% Contact-to-category table for SOZ contacts (columns: Subject,
% ChannelName, SOZCategory with values Mesial temporal / Temporal
% neocortical / Extratemporal), built from the AAL3 assignment (Methods 2.1).
cfg.files.soz_category_map = fullfile(cfg.root, 'data', 'SOZ_contact_categories.xlsx');

% --------------------------------------------------------------- sessions
% cfg.sessions.all      : {subject, session; ...} recordings to preprocess
%                         and run detection on (S01-S03).
% cfg.sessions.retained : {'Sub<subject>_<session>', ...} recordings that
%                         enter the analyses (S04 onward). Empty = all
%                         recordings for which a scalp prefrontal SO table
%                         could be built (Methods 2.1).
cfg.sessions.all      = cell(0, 2);
cfg.sessions.retained = {};

% ---------------------------------------------------------------- montage
% cfg.montage.Sub<subject> : struct with fields
%   channelGroups      .<group>.names = EDF labels of the output contacts
%   electrodeStructure .<shaft>.output / .full / .split  (see S01)
%   seegGroups         SEEG output groups written to the preprocessed file
%   thalamicGroups     groups that are thalamic nuclei (all others are SOZ)
cfg.montage = struct();

% ---------------------------------------------------------- scalp EEG
cfg.scalp.exclude_channels       = {'M1', 'M2'};            % mastoids
cfg.scalp.patient_exclusions     = containers.Map();        % subject -> {channels}
cfg.scalp.recording_exclusions   = containers.Map();        % '<subject>__<session>' -> {channels}
% Prefrontal/frontal channels used as the PFC origin (Methods 2.1)
cfg.scalp.pfc_channels = {'FP1','FP2','F3','F4','F7','F8','F9','F10','FZ'};

% ---------------------------------------------------------------- figures
cfg.fig.font = 'Times New Roman';
cfg.fig.dpi  = 300;

% ------------------------------------------------- local (private) values
if exist(fullfile(cfg.root, 'config_local.m'), 'file') == 2
    cfg = config_local(cfg);
end
end
