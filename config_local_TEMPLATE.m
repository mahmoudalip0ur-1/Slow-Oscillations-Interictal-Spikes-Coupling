function cfg = config_local(cfg)
%CONFIG_LOCAL  Recording-specific settings (template).
%   Copy this file to config_local.m and fill it in. config_local.m is read
%   by config_study.m and is excluded from version control, because it
%   describes individual recordings and electrode montages.

% ---- folders (only if they differ from the repository layout) ------------
% cfg.dirs.raw     = '<folder with EDF files>';
% cfg.dirs.preproc = '<folder for preprocessed files>';

% ---- recordings -----------------------------------------------------------
% {subject, session tag}; raw files are Data_Sub<subject>_<session>.edf
cfg.sessions.all = {
    '001', 'S01';
    '001', 'S02';
    };
% recordings analysed (empty = every recording with a scalp prefrontal SO table)
cfg.sessions.retained = {'Sub001_S01', 'Sub001_S02'};

% ---- scalp channels excluded in single recordings (optional) --------------
% cfg.scalp.recording_exclusions('001__S02') = {'O1'};

% ---- electrode montage, one function per subject --------------------------
cfg.montage.Sub001 = montage_Sub001();
end

function m = montage_Sub001()
% Output contacts per group (EDF labels). Group 'EEG' holds the scalp channels.
m.channelGroups.EEG.names = {'Fp1','Fp2','F3','F4','F7','F8','Fz','Cz','Pz','M1','M2'};
m.channelGroups.PuM.names = {'XPUL1','XPUL2'};        % thalamic nucleus group
m.channelGroups.XAH.names = {'XAH1','XAH2','XAH3'};   % SOZ group
% Depth shafts: 'output' = contacts written to file, 'full' = all contacts on
% the shaft (used to find the neighbours for the Laplacian re-reference),
% 'split' = which output contacts go to which group.
m.electrodeStructure.XPUL.output = [1 2];
m.electrodeStructure.XPUL.full   = 1:18;
m.electrodeStructure.XPUL.split  = {{'PuM', [1 2]}};
m.electrodeStructure.XAH.output  = [1 2 3];
m.electrodeStructure.XAH.full    = 1:15;
m.electrodeStructure.XAH.split   = {{'XAH', [1 2 3]}};
m.seegGroups     = {'PuM', 'XAH'};
m.thalamicGroups = {'PuM'};
end
