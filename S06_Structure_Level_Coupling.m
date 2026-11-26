%% S06_Structure_Level_Coupling.m
% =========================================================================
% Step 6 of 10 - SO-IIS coupling in thalamic nuclei and SOZ categories
%
% WHAT IT DOES
%   The origin-level analysis of S05 (peri-event histograms against
%   event-free control epochs, cluster-based sign-flip permutation, SO phase
%   of IIS with Rayleigh tests; all SOs and gamma-validated SOs) repeated
%   at a finer anatomical scale:
%   Part A  per thalamic nucleus (thalamic SOs -> SOZ IIS); summary
%           heat map of peak IIS excess per nucleus and state, and polar
%           plots of the preferred IIS phase.
%   Part B  per SOZ anatomical category (mesial temporal, temporal
%           neocortical, extratemporal; contact-by-contact AAL3 assignment
%           from cfg.files.soz_category_map) (SOZ SOs -> SOZ IIS).
%
% MANUSCRIPT  Methods 2.5; Results 3.3; Figure 4; Supplementary Figure S7;
%             Supplementary Tables S5 and S6
%
% INPUT   cfg.dirs.tables (S04), cfg.dirs.preproc, cfg.files.soz_category_map
% OUTPUT  cfg.dirs.analysis/Thalamic_nuclei_coupling/
%         cfg.dirs.analysis/SOZ_category_coupling/
% REQUIRES  MATLAB R2021a or later, Signal Processing and Statistics and
%           Machine Learning Toolboxes
% =========================================================================

cfg = config_study();
set(groot, 'defaultTextFontName', cfg.fig.font, 'defaultAxesFontName', cfg.fig.font, 'defaultLegendFontName', cfg.fig.font);

thalamic_nuclei_coupling(cfg);   % Part A
soz_category_coupling(cfg);      % Part B

%% =======================================================================
%% Analysis steps
%% =======================================================================

function thalamic_nuclei_coupling(cfg)
    %% ========================= USER CONFIG =========================
    VERSION  = '1.0';

    MASTER_DIR   = cfg.dirs.tables;
    PREPROC_DIR  = cfg.dirs.preproc;
    OUT_BASE     = fullfile(cfg.dirs.analysis, 'Thalamic_nuclei_coupling');

    % --- Which stages to run ---
    RUN_THALAMIC_ANALYSIS = true;   % per-nucleus computation
    RUN_SOZ_ANALYSIS      = false;  % SOZ categories are analysed in Part B
    RUN_CSV_SUMMARIZER    = true;   % stack nucleus CSVs into summary files
    RUN_FIGURE_GENERATOR  = true;   % build Figure1 + Figure2

    % --- Stages ---
    STAGES_ALL             = [0, 2, 3, 23];
    MANUSCRIPT_STAGE_ORDER = [2, 3, 23, 0];
    STAGES_RAW             = [0, 2, 3];
    STAGE_LABELS = containers.Map('KeyType','double','ValueType','char');
    STAGE_LABELS(0)  = 'Wake';
    STAGE_LABELS(2)  = 'N2';
    STAGE_LABELS(3)  = 'N3';
    STAGE_LABELS(23) = 'NREM';

    % --- Windows ---
    HIST_WINDOWS_SEC  = [1.0];
    PHASE_WINDOWS_SEC = [0.5];
    BIN_SEC           = 0.050;

    % --- Event-free null ---
    EF_EXCL_SEC        = 3.0;
    CTRL_OVERSAMPLE    = 8.0;
    CTRL_CAND_STEP_SEC = 0.25;
    CTRL_MAX_ITERS     = 6;

    % --- Inclusion criteria ---
    MIN_SO_PER_UNIT   = 10;
    MIN_CTRL_PER_UNIT = 1;   % minimum number of event-free control epochs per unit
    MIN_BASELINE_RATE = 0.01;

    % --- Group permutation test ---
    Nperm = 1000;
    ALPHA = 0.05;

    % --- Phase analysis ---
    SO_BAND_HZ    = [0.5, 1.5];
    SO_FILT_ORDER = 2;
    N_PHASE_BINS  = 12;

    % --- Gamma validation ---
    APPLY_GV          = true;
    GAMMA_BAND_HZ     = [30, 80];
    GAMMA_FILT_ORDER  = 4;
    POST_IIS_EXCL_SEC = 1.0;

    % --- GV levels ---
    GV_LEVELS = {'AllSO', 'GVfiltered2'};

    % --- Nucleus inclusion ---
    NUCLEI_HARD_EXCLUDE = {'LVPL', 'RVPL'};  % hemisphere-split VPL labels; only the 'VPL' group is analysed

    % --- SO quality exclusion ---
    MAX_SO_KURTOSIS         = 5;
    EXCLUDE_IF_KURTOSIS_NAN = true;

    % --- Output options ---
    EXPORT_DPI = 300;
    FORCE_REBUILD = true;   % recompute instead of reusing earlier results

    % --- Figure generator settings ---
    GV_FILTER_FIG       = 'GVfiltered2';       % GV level for summary figures
    EXCLUDE_NUCLEI_FIG1 = {};   % nuclei hidden from the summary figure only

    %% ========================= SETUP =========================
    if RUN_THALAMIC_ANALYSIS && ~exist(OUT_BASE,     'dir'), mkdir(OUT_BASE);     end
    % if RUN_SOZ_ANALYSIS      && ~exist(OUT_SOZ_BASE, 'dir'), mkdir(OUT_SOZ_BASE); end

    [z_so,p_so,k_so] = butter(SO_FILT_ORDER,   SO_BAND_HZ/(256/2),    'bandpass');
    [SOS_SO, G_SO]   = zp2sos(z_so,p_so,k_so);
    [z_gm,p_gm,k_gm] = butter(GAMMA_FILT_ORDER, GAMMA_BAND_HZ/(256/2), 'bandpass');
    [SOS_GM, G_GM]   = zp2sos(z_gm,p_gm,k_gm);

    PARAMS = struct('VERSION',VERSION,'BIN_SEC',BIN_SEC, ...
        'HIST_WINDOWS_SEC',HIST_WINDOWS_SEC,'PHASE_WINDOWS_SEC',PHASE_WINDOWS_SEC, ...
        'EF_EXCL_SEC',EF_EXCL_SEC,'MIN_SO_PER_UNIT',MIN_SO_PER_UNIT, ...
        'MIN_CTRL_PER_UNIT',MIN_CTRL_PER_UNIT,'Nperm',Nperm,'ALPHA',ALPHA, ...
        'SO_BAND_HZ',SO_BAND_HZ,'N_PHASE_BINS',N_PHASE_BINS, ...
        'GV_LEVELS',{GV_LEVELS},'STAGES_ALL',STAGES_ALL, ...
        'MANUSCRIPT_STAGE_ORDER',MANUSCRIPT_STAGE_ORDER, ...
        'GAMMA_BAND_HZ',GAMMA_BAND_HZ,'POST_IIS_EXCL_SEC',POST_IIS_EXCL_SEC, ...
        'RUN_SOZ_ANALYSIS',RUN_SOZ_ANALYSIS, ...
        'RUN_THALAMIC_ANALYSIS',RUN_THALAMIC_ANALYSIS);

    masterFiles = dir(fullfile(MASTER_DIR,'session_master_Sub*_*.mat'));
    assert(~isempty(masterFiles),'No master files found in %s. Run S04 first.',MASTER_DIR);
    fprintf('Found %d master session file(s).\n',numel(masterFiles));

    REQUIRED_FIELDS = {'meta','stage_intervals','IIS_SOZ'};
    if RUN_THALAMIC_ANALYSIS, REQUIRED_FIELDS = [REQUIRED_FIELDS,{'SO_Thal'}]; end
    if RUN_SOZ_ANALYSIS,      REQUIRED_FIELDS = [REQUIRED_FIELDS,{'SO_SOZ'}];  end
    REQUIRED_FIELDS = unique(REQUIRED_FIELDS,'stable');

    valid = true(numel(masterFiles),1);
    for iS = 1:numel(masterFiles)
        info = whos('-file',fullfile(masterFiles(iS).folder,masterFiles(iS).name));
        if ~all(ismember(REQUIRED_FIELDS,{info.name}))
            fprintf('  [WARN] %s missing required fields; skipping.\n',masterFiles(iS).name);
            valid(iS) = false;
        end
    end
    masterFiles = masterFiles(valid);
    assert(~isempty(masterFiles),'No valid master files after pre-flight.');
    fprintf('  %d/%d sessions passed pre-flight.\n\n',sum(valid),numel(valid));

    %% ========================= THALAMIC NUCLEUS BRANCH =========================
    if RUN_THALAMIC_ANALYSIS

        % --- PASS 1: collect all nuclei ---
        allNuclei = strings(0,1);
        for iS = 1:numel(masterFiles)
            M = load(fullfile(masterFiles(iS).folder,masterFiles(iS).name),'SO_Thal');
            if isempty(M.SO_Thal)||~istable(M.SO_Thal)||height(M.SO_Thal)==0, continue; end
            nuc = infer_thal_nucleus_labels(M.SO_Thal);
            allNuclei = [allNuclei; unique(nuc(:))]; %#ok<AGROW>
        end
        allNuclei = unique(allNuclei);
        allNuclei(allNuclei=="Unknown"|allNuclei=="") = [];
        % Hard-exclude hemisphere-split VPL variants: only the unsplit "VPL"
        % label is wanted. These are dropped here (not just from Figure 1) so
        % they are never processed at all, saving the full per-session loop
        % for two nuclei that are not needed.
        allNuclei(ismember(allNuclei,NUCLEI_HARD_EXCLUDE)) = [];
        assert(~isempty(allNuclei),'No thalamic nuclei could be inferred (all Unknown).');
        fprintf('Thal nuclei detected:\n'); disp(allNuclei');

        % --- MAIN LOOP PER NUCLEUS ---
        for ni = 1:numel(allNuclei)

            nucleus = char(allNuclei(ni));
            outDir  = fullfile(OUT_BASE, nucleus);
            figDir  = fullfile(outDir,   'figures');
            emfDir  = fullfile(figDir,   'emf');
            pngDir  = fullfile(figDir,   'png');
            ckptDir = fullfile(outDir,   'checkpoints');
            for d = {outDir,figDir,emfDir,pngDir,ckptDir}
                if ~exist(d{1},'dir'), mkdir(d{1}); end
            end

            nucleusMat = fullfile(outDir, sprintf('results_%s.mat',nucleus));

            fprintf('\n=============================================================\n');
            fprintf('NUCLEUS: %s\n',nucleus);
            fprintf('=============================================================\n');

            if isfile(nucleusMat) && ~FORCE_REBUILD
                fprintf('  Result file found — loading for stats + figures.\n');
                R = load(nucleusMat,'hist_rows_all','phase_rows_all', ...
                                    'prop_rows_all','raw_prop_rows_all');
                hist_rows_all     = R.hist_rows_all;
                phase_rows_all    = R.phase_rows_all;
                prop_rows_all     = getfield_safe(R,'prop_rows_all');
                raw_prop_rows_all = getfield_safe(R,'raw_prop_rows_all');
            else
                hist_rows_all     = {};
                phase_rows_all    = {};
                prop_rows_all     = {};
                raw_prop_rows_all = {};

                for iS = 1:numel(masterFiles)

                    ckptFile = fullfile(ckptDir,sprintf('ckpt_sess_%02d.mat',iS));

                    if isfile(ckptFile) && ~FORCE_REBUILD
                        fprintf('  [CKPT] Session %d — loading.\n',iS);
                        C = load(ckptFile,'hist_rows_s','phase_rows_s', ...
                                          'prop_rows_s','raw_prop_rows_s');
                        hist_rows_all     = [hist_rows_all,  C.hist_rows_s];  %#ok<AGROW>
                        phase_rows_all    = [phase_rows_all, C.phase_rows_s]; %#ok<AGROW>
                        if isfield(C,'prop_rows_s'),     prop_rows_all     = [prop_rows_all,     C.prop_rows_s];     end %#ok<AGROW>
                        if isfield(C,'raw_prop_rows_s'), raw_prop_rows_all = [raw_prop_rows_all, C.raw_prop_rows_s]; end %#ok<AGROW>
                        continue;
                    end

                    hist_rows_s     = {};
                    phase_rows_s    = {};
                    prop_rows_s     = {};
                    raw_prop_rows_s = {};

                    Mpath = fullfile(masterFiles(iS).folder,masterFiles(iS).name);
                    M     = load(Mpath, REQUIRED_FIELDS{:});
                    subj    = char(M.meta.Subject(1));
                    dateTag = char(M.meta.DateTag(1));
                    Fs_sess = double(M.meta.Fs(1));
                    fprintf('  Session %d/%d: Sub%s %s  Fs=%g\n', ...
                        iS,numel(masterFiles),subj,dateTag,Fs_sess);

                    SO        = M.SO_Thal;
                    IIS       = M.IIS_SOZ;
                    stage_ivs = M.stage_intervals;

                    if isempty(SO)||height(SO)==0||isempty(IIS)||height(IIS)==0
                        fprintf('    [SKIP] Empty SO_Thal or IIS_SOZ.\n');
                        save(ckptFile,'hist_rows_s','phase_rows_s', ...
                            'prop_rows_s','raw_prop_rows_s','-v7.3');
                        continue;
                    end

                    SO  = SO( ismember(double(SO.Stage),  STAGES_RAW),:);
                    IIS = IIS(ismember(double(IIS.Stage), STAGES_RAW),:);
                    if height(SO)==0||height(IIS)==0
                        fprintf('    [SKIP] Empty after stage filter.\n');
                        save(ckptFile,'hist_rows_s','phase_rows_s', ...
                            'prop_rows_s','raw_prop_rows_s','-v7.3');
                        continue;
                    end

                    if ismember('Waveform_Kurtosis',SO.Properties.VariableNames)
                        k_vals = double(SO.Waveform_Kurtosis);
                        if EXCLUDE_IF_KURTOSIS_NAN
                            badK = ~isfinite(k_vals)|(k_vals>MAX_SO_KURTOSIS);
                        else
                            badK = isfinite(k_vals)&(k_vals>MAX_SO_KURTOSIS);
                        end
                        if any(badK)
                            fprintf('    [QA] Excluding %d/%d SOs (kurtosis).\n', ...
                                sum(badK),numel(badK));
                            SO(badK,:) = [];
                        end
                    end
                    if height(SO)==0
                        fprintf('    [SKIP] Empty after kurtosis exclusion.\n');
                        save(ckptFile,'hist_rows_s','phase_rows_s', ...
                            'prop_rows_s','raw_prop_rows_s','-v7.3');
                        continue;
                    end

                    nucLabels = infer_thal_nucleus_labels(SO);
                    SO = SO(nucLabels==string(nucleus),:);
                    if height(SO)==0
                        save(ckptFile,'hist_rows_s','phase_rows_s', ...
                            'prop_rows_s','raw_prop_rows_s','-v7.3');
                        continue;
                    end

                    iis_times_all  = double(IIS.SpikeTimeSec);
                    so_times_all   = double(SO.Trough_Time_sec);
                    so_stage_all   = double(SO.Stage);
                    all_so_sorted  = sort(so_times_all(:));
                    all_iis_sorted = sort(iis_times_all(:));

                    if ismember('GroupName',SO.Properties.VariableNames)
                        contact_key_all = strcat(string(SO.GroupName),"::",string(SO.ChannelName));
                    else
                        contact_key_all = string(SO.ChannelName);
                    end
                    contacts = unique(contact_key_all);

                    data_file = fullfile(PREPROC_DIR, sprintf( ...
                        ['Data_Sub%s_%s' cfg.files.preproc_suffix], ...
                        subj,dateTag));
                    signal_available = isfile(data_file);
                    if signal_available
                        D = load(data_file);
                        if abs(Fs_sess-256) > 1e-3
                            [z_so,p_so,k_so]   = butter(SO_FILT_ORDER,SO_BAND_HZ/(Fs_sess/2),'bandpass');
                            [SOS_SO,G_SO]      = zp2sos(z_so,p_so,k_so);
                            [z_gm,p_gm,k_gm]   = butter(GAMMA_FILT_ORDER,GAMMA_BAND_HZ/(Fs_sess/2),'bandpass');
                            [SOS_GM,G_GM]      = zp2sos(z_gm,p_gm,k_gm);
                        end
                    else
                        fprintf('    [WARN] Signal file not found — phase + GV skipped.\n');
                        D = struct();
                    end

                    % Gamma validation of SOs within +/-1 s of an IIS (gamma-validated population)
                    so_gv_mask_pm1   = gamma_validate_SOs_thal_pm1s( ...
                        SO,iis_times_all,D,Fs_sess,SOS_GM,G_GM, ...
                        1.0,APPLY_GV&&signal_available);

                    % Phase cache: compute once per channel
                    phase_cache = containers.Map('KeyType','char','ValueType','any');
                    if signal_available
                        for ci = 1:numel(contacts)
                            ck_tmp = contacts(ci);
                            idx1   = find(contact_key_all==ck_tmp,1);
                            ch_name_tmp  = char(SO.ChannelName(idx1));
                            grp_name_tmp = char(SO.GroupName(idx1));
                            ckey = [grp_name_tmp '::' ch_name_tmp];
                            if isKey(phase_cache,ckey), continue; end
                            x = extract_channel_signal_thal(D,grp_name_tmp,ch_name_tmp);
                            if isempty(x)
                                phase_cache(ckey) = [];
                            else
                                x = double(x(:)); x(~isfinite(x)) = 0;
                                phase_cache(ckey) = angle(hilbert(filtfilt(SOS_SO,G_SO,x)));
                            end
                        end
                    end

                    % Pre-compute stage data (avoids repeated is_in_stage calls)
                    stage_data = struct();
                    for si = 1:numel(STAGES_ALL)
                        st = STAGES_ALL(si);
                        if st==23
                            iis_smask = is_in_stage(iis_times_all,stage_ivs,[2 3]);
                            so_smask  = ismember(so_stage_all,[2 3]);
                            stg_rows  = stage_ivs(ismember(stage_ivs.Stage,[2 3]),:);
                        else
                            iis_smask = is_in_stage(iis_times_all,stage_ivs,st);
                            so_smask  = (so_stage_all==st);
                            stg_rows  = stage_ivs(stage_ivs.Stage==st,:);
                        end
                        stage_data(si).st        = st;
                        stage_data(si).iis_times = iis_times_all(iis_smask);
                        stage_data(si).so_smask  = so_smask;
                        stage_data(si).stg_rows  = stg_rows;
                    end

                    % Check SO props once
                    REQ_PROPS = {'Trough_Amplitude_uV','Peak_to_Peak_uV','Duration_sec', ...
                                 'Start_Time_sec','Trough_Time_sec','Peak_Time_sec'};
                    has_props = all(ismember(REQ_PROPS,SO.Properties.VariableNames));

                    for gi = 1:numel(GV_LEVELS)
                        gv = GV_LEVELS{gi};
                        if     strcmp(gv,'GVfiltered2'), so_active = so_gv_mask_pm1;
                        else,                             so_active = true(height(SO),1);
                        end

                        for si = 1:numel(STAGES_ALL)
                            st       = stage_data(si).st;
                            iis_st   = stage_data(si).iis_times;
                            so_smask = stage_data(si).so_smask;
                            stg_rows = stage_data(si).stg_rows;
                            so_mask_sg = so_smask & so_active;
                            if sum(so_mask_sg)<MIN_SO_PER_UNIT, continue; end

                            % ======== HISTOGRAM ========
                            for wi = 1:numel(HIST_WINDOWS_SEC)
                                W     = HIST_WINDOWS_SEC(wi);
                                edges = (-W:BIN_SEC:W);
                                centers = edges(1:end-1)+BIN_SEC/2;

                                N_pool    = max(1,round(sum(so_mask_sg)*CTRL_OVERSAMPLE));
                                ctrl_pool = sample_event_free_windows( ...
                                    stg_rows,W,EF_EXCL_SEC, ...
                                    all_so_sorted,all_iis_sorted, ...
                                    N_pool,CTRL_CAND_STEP_SEC,CTRL_MAX_ITERS);

                                for ci = 1:numel(contacts)
                                    ck         = contacts(ci);
                                    unit_mask  = so_mask_sg&(contact_key_all==ck);
                                    so_times_u = so_times_all(unit_mask);
                                    if numel(so_times_u)<MIN_SO_PER_UNIT, continue; end
                                    N_so_u = numel(so_times_u);

                                    obs_counts = peri_event_counts_fast(so_times_u,iis_st,edges);
                                    obs_prob   = 100*obs_counts/N_so_u;
                                    obs_rate   = obs_counts/(N_so_u*BIN_SEC);
                                    [obs_norm,~] = normalise_rate_floored(obs_rate,centers,W,MIN_BASELINE_RATE);

                                    ctrl_times_u = subsample_ctrl_pool(ctrl_pool,N_so_u);
                                    if numel(ctrl_times_u)>=MIN_CTRL_PER_UNIT
                                        ctrl_counts = peri_event_counts_fast(ctrl_times_u,iis_st,edges);
                                        ctrl_prob   = 100*ctrl_counts/numel(ctrl_times_u);
                                        ctrl_rate   = ctrl_counts/(numel(ctrl_times_u)*BIN_SEC);
                                        [ctrl_norm,~] = normalise_rate_floored(ctrl_rate,centers,W,MIN_BASELINE_RATE);
                                    else
                                        ctrl_prob = nan(size(obs_prob));
                                        ctrl_norm = nan(size(obs_norm));
                                        fprintf('    [WARN] Short ctrl: %s %s W=%.2g contact=%s N=%d\n', ...
                                            gv,STAGE_LABELS(st),W,char(ck),numel(ctrl_times_u));
                                    end

                                    hr = struct('Subject',subj,'DateTag',dateTag,'Nucleus',nucleus, ...
                                        'Stage',st,'StageLbl',STAGE_LABELS(st),'Window_sec',W, ...
                                        'GV_Filter',gv,'ContactKey',char(ck),'N_SO',N_so_u, ...
                                        'N_CtrlWin',numel(ctrl_times_u), ...
                                        'BinCenters',centers(:)', ...
                                        'OccProb_obs',obs_prob(:)','OccProb_ctrl',ctrl_prob(:)', ...
                                        'NormRate_obs',obs_norm(:)','NormRate_ctrl',ctrl_norm(:)', ...
                                        'PeakRate',max(obs_prob,[],'omitnan'));
                                    hist_rows_s{end+1} = hr; %#ok<AGROW>
                                end
                            end

                            % ======== PHASE ========
                            if signal_available
                                for wi = 1:numel(PHASE_WINDOWS_SEC)
                                    W_ph = PHASE_WINDOWS_SEC(wi);
                                    for ci = 1:numel(contacts)
                                        ck         = contacts(ci);
                                        unit_mask  = so_mask_sg&(contact_key_all==ck);
                                        so_times_u = so_times_all(unit_mask);
                                        if numel(so_times_u)<MIN_SO_PER_UNIT, continue; end
                                        N_so_u = numel(so_times_u);

                                        idx1 = find(unit_mask,1);
                                        ckey = [char(SO.GroupName(idx1)) '::' char(SO.ChannelName(idx1))];
                                        if ~isKey(phase_cache,ckey), continue; end
                                        ph_signal = phase_cache(ckey);
                                        if isempty(ph_signal)||isempty(iis_st), continue; end

                                        dt_mat     = abs(bsxfun(@minus,iis_st(:),so_times_u(:)'));
                                        linked     = any(dt_mat<=W_ph,2);
                                        iis_linked = iis_st(linked);
                                        if numel(iis_linked)<3, continue; end

                                        samps = max(1,min(numel(ph_signal), ...
                                            round(iis_linked*Fs_sess)+1));
                                        phases_unit = ph_signal(samps);
                                        phases_unit = phases_unit(isfinite(phases_unit));
                                        if numel(phases_unit)<3, continue; end

                                        [mvl,pref_rad,rayleigh_p,rayleigh_z] = rayleigh_test(phases_unit);

                                        ph_edges   = linspace(-pi,pi,N_PHASE_BINS+1);
                                        ph_centers = ph_edges(1:end-1)+diff(ph_edges(1:2))/2;
                                        ph_counts  = histcounts(phases_unit,ph_edges)';
                                        ph_rate    = ph_counts/(N_so_u*diff(ph_edges(1:2)));

                                        pr = struct('Subject',subj,'DateTag',dateTag,'Nucleus',nucleus, ...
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

                            % ======== SO PROPERTIES vs IIS RATE ========
                            if has_props
                                for wi = 1:numel(PHASE_WINDOWS_SEC)
                                    W_pr = PHASE_WINDOWS_SEC(wi);
                                    for ci = 1:numel(contacts)
                                        ck         = contacts(ci);
                                        unit_mask  = so_mask_sg&(contact_key_all==ck);
                                        so_times_u = so_times_all(unit_mask);
                                        if numel(so_times_u)<MIN_SO_PER_UNIT, continue; end

                                        so_idx_u   = find(unit_mask);
                                        trough_amp = double(SO.Trough_Amplitude_uV(so_idx_u));
                                        p2p        = double(SO.Peak_to_Peak_uV(so_idx_u));
                                        dur        = double(SO.Duration_sec(so_idx_u));
                                        t_start    = double(SO.Start_Time_sec(so_idx_u));
                                        t_trough   = double(SO.Trough_Time_sec(so_idx_u));
                                        t_peak     = double(SO.Peak_Time_sec(so_idx_u));

                                        down_dt    = t_trough - t_start;
                                        down_slope = trough_amp ./ down_dt;
                                        up_dt      = t_peak - t_trough;
                                        up_slope   = p2p ./ up_dt;

                                        if isempty(iis_st)
                                            iis_rate_per_so = zeros(numel(so_times_u),1);
                                        else
                                            dt_pr = abs(bsxfun(@minus,so_times_u(:),iis_st(:)'));
                                            iis_rate_per_so = sum(dt_pr<=W_pr,2)/(2*W_pr);
                                        end

                                        features   = [trough_amp,p2p,dur,down_slope,up_slope];
                                        valid_rows = all(isfinite(features),2)&isfinite(iis_rate_per_so);
                                        if sum(valid_rows)<MIN_SO_PER_UNIT, continue; end

                                        feat_v = features(valid_rows,:);
                                        rate_v = iis_rate_per_so(valid_rows);

                                        rho_vals = nan(1,5); p_vals = nan(1,5);
                                        for fi = 1:5
                                            [rho_vals(fi),p_vals(fi)] = corr( ...
                                                feat_v(:,fi),rate_v, ...
                                                'Type','Spearman','Rows','complete');
                                        end
                                        p_fdr = mafdr_bh(p_vals(:))';

                                        pr2 = struct( ...
                                            'Subject',subj,'DateTag',dateTag, ...
                                            'Nucleus',nucleus,'GV_Filter',gv, ...
                                            'Stage',st,'StageLbl',STAGE_LABELS(st), ...
                                            'Window_sec',W_pr,'ContactKey',char(ck), ...
                                            'N_SO',sum(valid_rows), ...
                                            'Rho_TroughAmp',  rho_vals(1), ...
                                            'P_TroughAmp',    p_vals(1),  'P_TroughAmp_FDR', p_fdr(1), ...
                                            'Rho_PeakToPeak', rho_vals(2), ...
                                            'P_PeakToPeak',   p_vals(2),  'P_PeakToPeak_FDR',p_fdr(2), ...
                                            'Rho_Duration',   rho_vals(3), ...
                                            'P_Duration',     p_vals(3),  'P_Duration_FDR',  p_fdr(3), ...
                                            'Rho_DownSlope',  rho_vals(4), ...
                                            'P_DownSlope',    p_vals(4),  'P_DownSlope_FDR', p_fdr(4), ...
                                            'Rho_UpSlope',    rho_vals(5), ...
                                            'P_UpSlope',      p_vals(5),  'P_UpSlope_FDR',   p_fdr(5));
                                        prop_rows_s{end+1} = pr2; %#ok<AGROW>

                                        raw_r = struct( ...
                                            'Subject',subj,'Nucleus',nucleus, ...
                                            'GV_Filter',gv,'Stage',st, ...
                                            'Window_sec',W_pr,'ContactKey',char(ck), ...
                                            'Mean_TroughAmp', mean(feat_v(:,1),'omitnan'), ...
                                            'Mean_PeakToPeak',mean(feat_v(:,2),'omitnan'), ...
                                            'Mean_Duration',  mean(feat_v(:,3),'omitnan'), ...
                                            'Mean_DownSlope', mean(feat_v(:,4),'omitnan'), ...
                                            'Mean_UpSlope',   mean(feat_v(:,5),'omitnan'), ...
                                            'Mean_IIS_Rate',  mean(rate_v,'omitnan'), ...
                                            'N_SO',           sum(valid_rows));
                                        raw_prop_rows_s{end+1} = raw_r; %#ok<AGROW>
                                    end
                                end
                            end

                        end % si (stages)
                    end % gi (GV levels)

                    save(ckptFile,'hist_rows_s','phase_rows_s','prop_rows_s','raw_prop_rows_s','-v7.3');
                    fprintf('    Checkpoint saved (hist=%d  phase=%d  prop=%d).\n', ...
                        numel(hist_rows_s),numel(phase_rows_s),numel(prop_rows_s));

                    hist_rows_all     = [hist_rows_all,     hist_rows_s];     %#ok<AGROW>
                    phase_rows_all    = [phase_rows_all,    phase_rows_s];    %#ok<AGROW>
                    prop_rows_all     = [prop_rows_all,     prop_rows_s];     %#ok<AGROW>
                    raw_prop_rows_all = [raw_prop_rows_all, raw_prop_rows_s]; %#ok<AGROW>

                end % iS (sessions)

                % Save nucleus MAT + clean checkpoints
                save(nucleusMat,'hist_rows_all','phase_rows_all','prop_rows_all', ...
                    'raw_prop_rows_all','PARAMS','-v7.3');
                fprintf('  Nucleus MAT saved: %s\n',nucleusMat);
                ck_list = dir(fullfile(ckptDir,'ckpt_sess_*.mat'));
                for kk = 1:numel(ck_list)
                    delete(fullfile(ckptDir,ck_list(kk).name));
                end
                fprintf('  Per-session checkpoints deleted.\n');

            end % if/else nucleusMat

            % ========================= GROUP STATS + CSV + FIGURES =========================
            fprintf('  Computing group statistics for %s...\n',nucleus);

            for gi = 1:numel(GV_LEVELS)
                gv = GV_LEVELS{gi};
                fprintf('    GV = %s\n',gv);

                hist_unit_tbl = hist_rows_to_table_nuc(hist_rows_all,nucleus,gv);
                write_csv_safe(hist_unit_tbl,outDir, ...
                    sprintf('ef_hist_rows_%s_%s.csv',nucleus,gv));

                hist_group_rows = compute_hist_group_stats_nuc( ...
                    hist_rows_all,nucleus,gv,STAGES_ALL,HIST_WINDOWS_SEC, ...
                    ALPHA,Nperm,MIN_CTRL_PER_UNIT,STAGE_LABELS);
                write_csv_safe(rows_to_table(hist_group_rows),outDir, ...
                    sprintf('ef_hist_group_%s_%s.csv',nucleus,gv));

                phase_unit_tbl = phase_rows_to_table_nuc(phase_rows_all,nucleus,gv);
                write_csv_safe(phase_unit_tbl,outDir, ...
                    sprintf('ef_phase_rows_%s_%s.csv',nucleus,gv));

                phase_group_rows = compute_phase_group_stats_nuc( ...
                    phase_rows_all,nucleus,gv,STAGES_ALL,PHASE_WINDOWS_SEC,STAGE_LABELS);
                write_csv_safe(rows_to_table(phase_group_rows),outDir, ...
                    sprintf('ef_phase_group_%s_%s.csv',nucleus,gv));

                lme_rows = run_lme_analysis_nuc( ...
                    phase_rows_all,hist_rows_all,nucleus,gv,STAGES_ALL, ...
                    HIST_WINDOWS_SEC,STAGE_LABELS);
                write_csv_safe(rows_to_table(lme_rows),outDir, ...
                    sprintf('ef_lme_%s_%s.csv',nucleus,gv));

                prop_unit_tbl = prop_rows_to_table_nuc(prop_rows_all,nucleus,gv);
                write_csv_safe(prop_unit_tbl,outDir, ...
                    sprintf('so_prop_vs_iis_rate_%s_%s.csv',nucleus,gv));

                if ~isempty(hist_group_rows)
                    plot_hist_nucleus(hist_group_rows,nucleus,gv, ...
                        STAGES_ALL,HIST_WINDOWS_SEC,STAGE_LABELS, ...
                        emfDir,pngDir,EXPORT_DPI,BIN_SEC);
                end
                if ~isempty(phase_rows_all)
                    plot_phase_nucleus(phase_rows_all,phase_group_rows,nucleus,gv, ...
                        STAGES_ALL,PHASE_WINDOWS_SEC,N_PHASE_BINS,STAGE_LABELS, ...
                        emfDir,pngDir,EXPORT_DPI);
                end
                if ~isempty(prop_rows_all)
                    plot_so_prop_nucleus(prop_rows_all,nucleus,gv, ...
                        STAGES_ALL,PHASE_WINDOWS_SEC,STAGE_LABELS, ...
                        emfDir,pngDir,EXPORT_DPI,ALPHA);
                end

            end % gi
            fprintf('  Nucleus %s complete.\n',nucleus);

        end % ni (nuclei)

        fprintf('\n=============================================================\n');
        fprintf('All nuclei complete. Results in:\n  %s\n',OUT_BASE);
        fprintf('=============================================================\n');

        % Check that every nucleus has group results for all four states.
        fprintf('\n--- Coverage check: ef_hist_group_<nucleus>_<gv>.csv ---\n');
        expected_stage_lbls = {'Wake','N2','N3','NREM'};
        any_gap = false;
        for ni = 1:numel(allNuclei)
            nucleus = char(allNuclei(ni));
            for gi = 1:numel(GV_LEVELS)
                gv = GV_LEVELS{gi};
                f = fullfile(OUT_BASE,nucleus,sprintf('ef_hist_group_%s_%s.csv',nucleus,gv));
                if ~isfile(f)
                    fprintf('  [GAP] %s / %s — file missing entirely\n',nucleus,gv);
                    any_gap = true;
                    continue;
                end
                Tcheck = readtable(f,'TextType','string');
                present_lbls = unique(cellstr(Tcheck.StageLbl));
                missing_lbls = setdiff(expected_stage_lbls,present_lbls);
                if ~isempty(missing_lbls)
                    fprintf('  [GAP] %s / %s — missing stage(s): %s\n', ...
                        nucleus,gv,strjoin(missing_lbls,', '));
                    any_gap = true;
                end
            end
        end
        if ~any_gap
            fprintf('  No gaps found — all nuclei have all 4 stages for both GV levels.\n');
        else
            fprintf(['  >>> Gaps detected above. If FORCE_REBUILD was false for this run,\n' ...
                     '  >>> set FORCE_REBUILD = true and re-run before trusting summary CSVs.\n']);
        end

    end % RUN_THALAMIC_ANALYSIS


    %% ========================= STAGE 2: CSV SUMMARIZER =========================
    if RUN_CSV_SUMMARIZER

        fprintf('\n=== CSV SUMMARIZER ===\n');
        assert(exist(OUT_BASE,'dir')==7, ...
            'Thal_Nuclei folder not found:\n  %s\nRun thalamic analysis first.',OUT_BASE);

        nd = dir(OUT_BASE);
        nd = nd([nd.isdir] & ~startsWith({nd.name},'.') & ~startsWith({nd.name},'summary'));
        nuclei_csv = {nd.name};
        fprintf('Found %d nucleus folder(s): %s\n',numel(nuclei_csv),strjoin(nuclei_csv,', '));

        hist_all  = table();
        phase_all = table();
        lme_all   = table();
        prop_all  = table();

        PROP_RHO  = {'Rho_TroughAmp','Rho_PeakToPeak','Rho_Duration','Rho_DownSlope','Rho_UpSlope'};
        PROP_P    = {'P_TroughAmp',  'P_PeakToPeak',  'P_Duration',  'P_DownSlope',  'P_UpSlope'};
        PROP_PFDR = {'P_TroughAmp_FDR','P_PeakToPeak_FDR','P_Duration_FDR','P_DownSlope_FDR','P_UpSlope_FDR'};
        PROP_TAGS = {'TroughAmp',    'PeakToPeak',    'Duration',    'DownSlope',    'UpSlope'};

        for ni = 1:numel(nuclei_csv)
            nuc    = nuclei_csv{ni};
            nucDir = fullfile(OUT_BASE,nuc);
            fprintf('Processing nucleus: %s\n',nuc);

            for gi = 1:numel(GV_LEVELS)
                gv = GV_LEVELS{gi};

                f = fullfile(nucDir,sprintf('ef_hist_group_%s_%s.csv',nuc,gv));
                if isfile(f)
                    T = readtable(f,'TextType','string');
                    hist_all = [hist_all; T]; %#ok<AGROW>
                    fprintf('  [hist_group]  %s/%s — %d rows\n',nuc,gv,height(T));
                else
                    fprintf('  [MISSING] ef_hist_group_%s_%s.csv\n',nuc,gv);
                end

                f = fullfile(nucDir,sprintf('ef_phase_group_%s_%s.csv',nuc,gv));
                if isfile(f)
                    T = readtable(f,'TextType','string');
                    phase_all = [phase_all; T]; %#ok<AGROW>
                    fprintf('  [phase_group] %s/%s — %d rows\n',nuc,gv,height(T));
                else
                    fprintf('  [MISSING] ef_phase_group_%s_%s.csv\n',nuc,gv);
                end

                f = fullfile(nucDir,sprintf('ef_lme_%s_%s.csv',nuc,gv));
                if isfile(f)
                    T = readtable(f,'TextType','string');
                    lme_all = [lme_all; T]; %#ok<AGROW>
                    fprintf('  [lme]         %s/%s — %d rows\n',nuc,gv,height(T));
                else
                    fprintf('  [MISSING] ef_lme_%s_%s.csv\n',nuc,gv);
                end

                f = fullfile(nucDir,sprintf('so_prop_vs_iis_rate_%s_%s.csv',nuc,gv));
                if isfile(f)
                    T      = readtable(f,'TextType','string');
                    stages  = unique(T.Stage);
                    windows = unique(T.Window_sec);
                    nSumRows = 0;
                    for si = 1:numel(stages)
                        for wi = 1:numel(windows)
                            mask = (T.Stage==stages(si))&(T.Window_sec==windows(wi));
                            Ts   = T(mask,:);
                            if height(Ts)==0, continue; end
                            row = table();
                            row.Nucleus    = string(nuc);
                            row.GV_Filter  = string(gv);
                            row.Stage      = stages(si);
                            row.StageLbl   = string(Ts.StageLbl(1));
                            row.Window_sec = windows(wi);
                            row.N_Units    = height(Ts);
                            for pi = 1:numel(PROP_RHO)
                                rho_v = Ts.(PROP_RHO{pi});
                                p_v   = Ts.(PROP_P{pi});
                                pfdr  = Ts.(PROP_PFDR{pi});
                                tag   = PROP_TAGS{pi};
                                row.(sprintf('MeanRho_%s',  tag)) = mean(rho_v,'omitnan');
                                row.(sprintf('MedianRho_%s',tag)) = median(rho_v,'omitnan');
                                row.(sprintf('PctSig_%s',   tag)) = 100*mean(p_v<0.05,'omitnan');
                                row.(sprintf('PctSigFDR_%s',tag)) = 100*mean(pfdr<0.05,'omitnan');
                            end
                            prop_all = [prop_all; row]; %#ok<AGROW>
                            nSumRows = nSumRows + 1;
                        end
                    end
                    fprintf('  [soprop]      %s/%s — %d source rows -> %d summary rows\n', ...
                        nuc,gv,height(T),nSumRows);
                else
                    fprintf('  [MISSING] so_prop_vs_iis_rate_%s_%s.csv\n',nuc,gv);
                end
            end
        end

        writetable(hist_all,  fullfile(OUT_BASE,'summary_hist_group_AllNuclei.csv'));
        writetable(phase_all, fullfile(OUT_BASE,'summary_phase_group_AllNuclei.csv'));
        writetable(lme_all,   fullfile(OUT_BASE,'summary_lme_AllNuclei.csv'));
        writetable(prop_all,  fullfile(OUT_BASE,'summary_soprop_group_AllNuclei.csv'));

        fprintf('\n=== SUMMARY FILES SAVED ===\n');
        fprintf('  summary_hist_group_AllNuclei.csv   (%d rows)\n',height(hist_all));
        fprintf('  summary_phase_group_AllNuclei.csv  (%d rows)\n',height(phase_all));
        fprintf('  summary_lme_AllNuclei.csv           (%d rows)\n',height(lme_all));
        fprintf('  summary_soprop_group_AllNuclei.csv  (%d rows)\n',height(prop_all));
        fprintf('  Folder: %s\n',OUT_BASE);

    end % RUN_CSV_SUMMARIZER


    %% ========================= STAGE 3: FIGURE GENERATOR =========================
    if RUN_FIGURE_GENERATOR

        fprintf('\n=== FIGURE GENERATOR ===\n');
        hist_T  = readtable(fullfile(OUT_BASE,'summary_hist_group_AllNuclei.csv'), 'TextType','string');
        phase_T = readtable(fullfile(OUT_BASE,'summary_phase_group_AllNuclei.csv'),'TextType','string');
        fprintf('Loaded hist: %d rows | phase: %d rows\n',height(hist_T),height(phase_T));

        STAGE_ORDER_FIG  = [2, 3, 23, 0];
        STAGE_LABELS_FIG = {'N2','N3','NREM','Wake'};
        N_BINS_FIG       = 12;
        CMAP_BLUE        = make_blue_cmap(256);
        STAGE_RGB        = [68 114 196; 46 117 182; 26 79 138; 224 128 64]/255;

        % Heatmap excludes specified nuclei; bar chart includes all
        mask_keep_fig1 = ~ismember(hist_T.Nucleus,EXCLUDE_NUCLEI_FIG1);
        hist_T_fig1    = hist_T(mask_keep_fig1,:);

        [nuc_order,mat_excess,mat_sig,mat_nu] = ...
            build_coupling_matrix(hist_T_fig1,GV_FILTER_FIG,STAGE_ORDER_FIG);

        n_nuc = numel(nuc_order);
        n_st  = numel(STAGE_ORDER_FIG);

        % ---- Figure 1: Heatmap + N3 bar ----------------------------------------
        fprintf('Generating Figure 1 (heatmap + N3 bar)...\n');
        fig1 = figure('Color','w','Position',[50 50 1400 700]);
        tl1  = tiledlayout(fig1,1,2,'TileSpacing','compact','Padding','compact');

        ax_heat = nexttile(tl1,1);
        mat_plot = mat_excess; mat_plot(isnan(mat_excess)) = -0.05;
        imagesc(ax_heat,mat_plot);
        colormap(ax_heat,CMAP_BLUE);
        vals_plot = mat_excess(~isnan(mat_excess));
        if isempty(vals_plot), clim_max=1;
        else
            clim_max = prctile(vals_plot,95);
            if ~isfinite(clim_max)||clim_max<=0, clim_max=max(vals_plot); end
            if ~isfinite(clim_max)||clim_max<=0, clim_max=1; end
        end
        clim(ax_heat,[0,clim_max]);
        cb = colorbar(ax_heat,'eastoutside');
        cb.Label.String = 'Peak IIS excess (%)'; cb.Label.FontSize=10;
        ax_heat.XTick=1:n_st; ax_heat.XTickLabel=STAGE_LABELS_FIG;
        ax_heat.XTickLabelRotation=0; ax_heat.YTick=1:n_nuc;
        ax_heat.YTickLabel=nuc_order; ax_heat.FontSize=10; ax_heat.TickLength=[0 0];
        xlabel(ax_heat,'Sleep Stage','FontSize',12,'FontWeight','bold');
        title(ax_heat,'A   Peak IIS Excess Coupling (%) across Thalamic Nuclei  (GV-filtered SOs)', ...
            'FontSize',11,'FontWeight','bold','HorizontalAlignment','left');

        hold(ax_heat,'on');
        for x=0.5:1:n_st+0.5, plot(ax_heat,[x x],[0.5 n_nuc+0.5],'w-','LineWidth',0.8); end
        for y=0.5:1:n_nuc+0.5, plot(ax_heat,[0.5 n_st+0.5],[y y],'w-','LineWidth',0.8); end
        thresh_white = prctile(vals_plot,60);
        for i=1:n_nuc
            for j=1:n_st
                val=mat_excess(i,j); nu=mat_nu(i,j);
                if isnan(val), continue; end
                sig_mark=''; nu_mark='';
                if mat_sig(i,j), sig_mark='*'; end
                if nu<3,         nu_mark=char(8224); end
                lbl = sprintf('%.2f%s%s',val,sig_mark,nu_mark);
                txt_color = [1 1 1]*double(val<=thresh_white);
                text(ax_heat,j,i,lbl,'HorizontalAlignment','center', ...
                    'VerticalAlignment','middle','FontSize',8, ...
                    'FontWeight',tern(mat_sig(i,j),'bold','normal'),'Color',txt_color);
            end
        end
        hold(ax_heat,'off');

        ax_bar = nexttile(tl1,2);
        j_n3   = find(STAGE_ORDER_FIG==3);
        n3_nucs={}; n3_vals=[]; n3_sigs=[]; n3_nu=[];
        for i=1:n_nuc
            val=mat_excess(i,j_n3); nu=mat_nu(i,j_n3);
            if ~isnan(val)
                n3_nucs{end+1}=nuc_order{i}; n3_vals(end+1)=val; %#ok<AGROW>
                n3_sigs(end+1)=mat_sig(i,j_n3); n3_nu(end+1)=nu; %#ok<AGROW>
            end
        end
        [n3_vals,idx]=sort(n3_vals,'descend');
        n3_nucs=n3_nucs(idx); n3_sigs=n3_sigs(idx); n3_nu=n3_nu(idx);
        col_sig=[8 69 148]/255; col_nosig=[107 174 214]/255;
        hold(ax_bar,'on');
        for k=1:numel(n3_vals)
            c=tern(n3_sigs(k),col_sig,col_nosig);
            barh(ax_bar,k,n3_vals(k),0.7,'FaceColor',c,'EdgeColor','w');
        end
        set(ax_bar,'YTick',1:numel(n3_nucs),'YTickLabel',n3_nucs,'YDir','reverse','FontSize',11);
        xlabel(ax_bar,'Peak IIS excess (%)','FontSize',12,'FontWeight','bold');
        title(ax_bar,'B   N3 Coupling Strength  (all nuclei)', ...
            'FontSize',11,'FontWeight','bold','HorizontalAlignment','left');
        ax_bar.Box='off'; ax_bar.XGrid='on'; ax_bar.GridAlpha=0.3;
        for k=1:numel(n3_vals)
            nu_mark=''; if n3_nu(k)<3, nu_mark=char(8224); end
            lbl=sprintf('%.2f%s%s',n3_vals(k),tern(n3_sigs(k),'*',''),nu_mark);
            c=tern(n3_sigs(k),col_sig,col_nosig);
            text(ax_bar,n3_vals(k)+0.05,k,lbl,'VerticalAlignment','middle','FontSize',9,'Color',c);
        end
        lh=[patch(NaN,NaN,col_sig),patch(NaN,NaN,col_nosig)];
        legend(ax_bar,lh,{'Cluster p<0.05','No sig. cluster'},'Location','southeast','FontSize',8.5);
        hold(ax_bar,'off');

        save_fig_both(fig1,fullfile(OUT_BASE,'Figure1_SO_IIS_Coupling_Heatmap'),EXPORT_DPI);
        fprintf('Figure 1 saved.\n');

        % --- Save underlying data for this figure only, for later manual tweaking ---
        fig1_mat_path = fullfile(OUT_BASE,'Figure1_SO_IIS_Coupling_Heatmap_data.mat');
        save(fig1_mat_path, ...
            'nuc_order','mat_excess','mat_sig','mat_nu', ...
            'STAGE_ORDER_FIG','STAGE_LABELS_FIG','GV_FILTER_FIG', ...
            'EXCLUDE_NUCLEI_FIG1','n3_nucs','n3_vals','n3_sigs','n3_nu', ...
            'clim_max','thresh_white');
        fprintf('Figure 1 source data saved to:\n  %s\n',fig1_mat_path);

        % ---- Figure 2: Phase polar plots ----------------------------------------
        fprintf('Generating Figure 2 (phase polar)...\n');
        fig2 = figure('Color','w','Position',[50 50 1400 1000]);
        ml=0.05; mr=0.02; mt=0.10; mb=0.06; hgap=0.025; vgap=0.12;
        pw=(1-ml-mr-3*hgap)/4; ph=(1-mt-mb-1*vgap)/2;
        pos=@(row,col)[ml+(col-1)*(pw+hgap), 1-mt-row*ph-(row-1)*vgap, pw, ph];

        top_specs = {'MD',0,'*** p=0.007','A'; 'VL',3,'*   p=0.048','B'; 'PUL',23,'*   p=0.046','C'};
        for k=1:3
            st_idx=find(STAGE_ORDER_FIG==top_specs{k,2});
            c=STAGE_RGB(st_idx,:);
            pax=polaraxes('Parent',fig2,'Position',pos(1,k));
            draw_rose(pax,phase_T,top_specs{k,1},top_specs{k,2}, ...
                top_specs{k,3},top_specs{k,4},c,STAGE_LABELS_FIG,STAGE_ORDER_FIG,N_BINS_FIG, ...
                GV_FILTER_FIG);
        end

        ax_leg=axes('Parent',fig2,'Position',pos(1,4),'Visible','off');
        hold(ax_leg,'on');
        lh(1)=patch(ax_leg,NaN,NaN,STAGE_RGB(4,:),'FaceAlpha',0.7,'EdgeColor','none'); % Wake
        lh(2)=patch(ax_leg,NaN,NaN,STAGE_RGB(1,:),'FaceAlpha',0.7,'EdgeColor','none'); % N2
        lh(3)=patch(ax_leg,NaN,NaN,STAGE_RGB(2,:),'FaceAlpha',0.7,'EdgeColor','none'); % N3
        lh(4)=patch(ax_leg,NaN,NaN,STAGE_RGB(3,:),'FaceAlpha',0.7,'EdgeColor','none'); % NREM
        lh(5)=plot(ax_leg,NaN,NaN,'-' ,'Color',[0.05 0.05 0.1],'LineWidth',2.5);
        lh(6)=plot(ax_leg,NaN,NaN,'--','Color',[0.55 0.55 0.55],'LineWidth',1.5);
        legend(ax_leg,lh,{'Wake','N2','N3','NREM','Group MVL','Unit mean MVL'}, ...
            'Location','north','FontSize',10,'Box','on','EdgeColor',[0.8 0.8 0.8]);
        title(ax_leg,sprintf('D   Phase Convention\n0^{\\circ} = SO positive peak (up-state)\n180^{\\circ} = SO trough (down-state)'), ...
            'FontSize',9,'FontWeight','bold','Units','normalized','Position',[0.5 0.25 0]);
        hold(ax_leg,'off');

        pul_stages=[2,3,23,0]; pul_labels={'E','F','G','H'};
        for k=1:4
            st=pul_stages(k); st_idx=find(STAGE_ORDER_FIG==st); c=STAGE_RGB(st_idx,:);
            row=phase_T(strcmp(phase_T.Nucleus,'PUL')& ...
                strcmp(phase_T.GV_Filter,GV_FILTER_FIG)& ...
                phase_T.Stage==st,:);
            if isempty(row), continue; end
            ray_p=double(row.Group_RayleighP);
            if isnan(ray_p), sig_str='';
            elseif ray_p<0.001, sig_str='***';
            elseif ray_p<0.01,  sig_str='**';
            elseif ray_p<0.05,  sig_str='*';
            elseif ray_p<0.10,  sig_str=[char(8224) ' trend'];
            else,               sig_str='n.s.';
            end
            pax=polaraxes('Parent',fig2,'Position',pos(2,k));
            draw_rose(pax,phase_T,'PUL',st,sig_str,pul_labels{k},c, ...
                STAGE_LABELS_FIG,STAGE_ORDER_FIG,N_BINS_FIG,GV_FILTER_FIG);
        end

        annotation(fig2,'textbox',[0 0.96 1 0.04], ...
            'String','Figure 2.  IIS–SO Phase Coupling across Thalamic Nuclei (GV-filtered SOs)', ...
            'FontSize',13,'FontWeight','bold','EdgeColor','none','HorizontalAlignment','center');
        annotation(fig2,'textbox',[0 0.925 1 0.03], ...
            'String','Top: nuclei with significant Rayleigh test.  Bottom: PUL across sleep stages.', ...
            'FontSize',9,'FontAngle','italic','EdgeColor','none','HorizontalAlignment','center', ...
            'Color',[0.3 0.3 0.3]);

        save_fig_both(fig2,fullfile(OUT_BASE,'Figure2_Phase_Coupling'),EXPORT_DPI);
        fprintf('Figure 2 saved.\nDone. Summary figures in: %s\n',OUT_BASE);

    end % RUN_FIGURE_GENERATOR

    fprintf('\n=== ALL STAGES COMPLETE ===\n');


    %% =========================================================================
    %% LOCAL FUNCTIONS
    %% =========================================================================

    % ---- Safe field getter ----
end

function soz_category_coupling(cfg)
    %% ========================= USER CONFIG =========================
    VERSION  = '1.0';

    MASTER_DIR   = cfg.dirs.tables;
    PREPROC_DIR  = cfg.dirs.preproc;
    OUT_CAT_DIR  = fullfile(cfg.dirs.analysis, 'SOZ_category_coupling');

    % --- Stages ---
    STAGES_ALL             = [0, 2, 3, 23];
    MANUSCRIPT_STAGE_ORDER = [2, 3, 23, 0];
    STAGES_RAW             = [0, 2, 3];
    STAGE_LABELS = containers.Map('KeyType','double','ValueType','char');
    STAGE_LABELS(0) ='Wake'; STAGE_LABELS(2) ='N2';
    STAGE_LABELS(3) ='N3';   STAGE_LABELS(23)='NREM';

    % --- Windows ---
    HIST_WINDOWS_SEC  = 1.0;
    PHASE_WINDOWS_SEC = 0.5;
    BIN_SEC           = 0.050;

    % --- Event-free null control (as for origins and thalamic nuclei) ---
    EF_EXCL_SEC        = 3.0;
    CTRL_OVERSAMPLE    = 8.0;
    CTRL_CAND_STEP_SEC = 0.25;
    CTRL_MAX_ITERS     = 6;

    % --- Inclusion criteria ---
    MIN_SO_PER_UNIT   = 10;
    MIN_CTRL_PER_UNIT = 1;
    MIN_BASELINE_RATE = 0.01;

    % --- Group permutation test ---
    Nperm = 1000;
    ALPHA = 0.05;

    % --- Phase analysis ---
    SO_BAND_HZ    = [0.5, 1.5];
    SO_FILT_ORDER = 2;
    N_PHASE_BINS  = 12;

    % --- Gamma validation ---
    APPLY_GV          = true;
    GAMMA_BAND_HZ     = [30, 80];
    GAMMA_FILT_ORDER  = 4;
    POST_IIS_EXCL_SEC = 1.0;

    % --- GV levels ---
    GV_LEVELS = {'AllSO', 'GVfiltered2'};

    % --- SO quality exclusion ---
    MAX_SO_KURTOSIS         = 5;
    EXCLUDE_IF_KURTOSIS_NAN = true;

    % --- Output options ---
    EXPORT_DPI    = 300;
    FORCE_REBUILD = false;

    % --- Category analysis settings ---
    CATEGORY_MAP_CANDIDATES = {cfg.files.soz_category_map};

    CATEGORIES = {'MesialTemporal','TemporalNeocortical','Extratemporal'};
    CAT_LABELS  = {'Mesial Temporal','Temporal Neocortical','Extratemporal'};
    CAT_COLORS  = [0.13 0.47 0.71; 0.17 0.63 0.17; 0.84 0.45 0.16];
    FIG_FONT    = 'Times New Roman';

    %% ========================= SETUP =========================
    if ~exist(OUT_CAT_DIR, 'dir'), mkdir(OUT_CAT_DIR); end

    [z_so,p_so,k_so] = butter(SO_FILT_ORDER,   SO_BAND_HZ/(256/2),    'bandpass');
    [SOS_SO, G_SO]   = zp2sos(z_so,p_so,k_so);
    [z_gm,p_gm,k_gm] = butter(GAMMA_FILT_ORDER, GAMMA_BAND_HZ/(256/2), 'bandpass');
    [SOS_GM, G_GM]   = zp2sos(z_gm,p_gm,k_gm);

    PARAMS = struct('VERSION',VERSION,'BIN_SEC',BIN_SEC, ...
        'HIST_WINDOWS_SEC',HIST_WINDOWS_SEC,'PHASE_WINDOWS_SEC',PHASE_WINDOWS_SEC, ...
        'EF_EXCL_SEC',EF_EXCL_SEC,'MIN_SO_PER_UNIT',MIN_SO_PER_UNIT, ...
        'MIN_CTRL_PER_UNIT',MIN_CTRL_PER_UNIT,'Nperm',Nperm,'ALPHA',ALPHA, ...
        'SO_BAND_HZ',SO_BAND_HZ,'N_PHASE_BINS',N_PHASE_BINS, ...
        'GV_LEVELS',{GV_LEVELS},'STAGES_ALL',STAGES_ALL, ...
        'MANUSCRIPT_STAGE_ORDER',MANUSCRIPT_STAGE_ORDER, ...
        'GAMMA_BAND_HZ',GAMMA_BAND_HZ,'POST_IIS_EXCL_SEC',POST_IIS_EXCL_SEC);

    %% ========================= CATEGORY-DIRECT ANALYSIS =========================
    fprintf('\n=============================================================\n');
    fprintf('SOZ CATEGORY-DIRECT ANALYSIS (SO_SOZ -> IIS_SOZ, pooled per category)\n');
    fprintf('Version: %s\n', VERSION);
    fprintf('=============================================================\n');

    if ~exist(OUT_CAT_DIR,'dir'), mkdir(OUT_CAT_DIR); end

    REQUIRED_FIELDS = {'meta','stage_intervals','IIS_SOZ','SO_SOZ'};
    masterFiles = dir(fullfile(MASTER_DIR,'session_master_Sub*_*.mat'));
    assert(~isempty(masterFiles),'No master files found in %s. Run S04 first.',MASTER_DIR);
    fprintf('Found %d master session file(s).\n',numel(masterFiles));

    valid = true(numel(masterFiles),1);
    for iS = 1:numel(masterFiles)
        info = whos('-file',fullfile(masterFiles(iS).folder,masterFiles(iS).name));
        if ~all(ismember(REQUIRED_FIELDS,{info.name}))
            fprintf('  [WARN] %s missing required fields; skipping.\n',masterFiles(iS).name);
            valid(iS) = false;
        end
    end
    masterFiles = masterFiles(valid);
    assert(~isempty(masterFiles),'No valid master files after pre-flight.');
    fprintf('  %d/%d sessions passed pre-flight.\n\n',sum(valid),numel(valid));

    catCacheMat = fullfile(OUT_CAT_DIR,'results_AllCategories.mat');
    ckptDir     = fullfile(OUT_CAT_DIR,'checkpoints');
    if ~exist(ckptDir,'dir'), mkdir(ckptDir); end

    if isfile(catCacheMat) && ~FORCE_REBUILD
        fprintf('Result file found — loading for stats + figures.\n');
        R = load(catCacheMat,'hist_rows_all','phase_rows_all');
        hist_rows_all  = R.hist_rows_all;
        phase_rows_all = R.phase_rows_all;
    else
        hist_rows_all  = {};
        phase_rows_all = {};

        [CATMAP_KEYS, CATMAP_VALS, catmap_T] = ...
            load_contact_category_map(CATEGORY_MAP_CANDIDATES, CATEGORIES);
        writetable(catmap_T, fullfile(OUT_CAT_DIR,'resolved_contact_category_map.csv'));
        fprintf('  Loaded per-contact category map: %d contacts kept (Other/unexpected dropped).\n', ...
            height(catmap_T));
        cat_counts = arrayfun(@(c) sprintf('%s=%d', CATEGORIES{c}, ...
            sum(CATMAP_VALS==string(CATEGORIES{c}))), 1:numel(CATEGORIES), 'UniformOutput', false);
        fprintf('    %s\n', strjoin(cat_counts, '  '));
        fprintf('    Frozen map written: resolved_contact_category_map.csv\n\n');

        % phase bin edges/centers are constant — compute once here,
        % outside all session/stage/contact loops.
        ph_edges   = linspace(-pi, pi, N_PHASE_BINS+1);
        ph_centers = ph_edges(1:end-1) + diff(ph_edges(1:2))/2;
        ph_bin_width = diff(ph_edges(1:2));

        for iS = 1:numel(masterFiles)
            ckptFile = fullfile(ckptDir,sprintf('ckpt_sess_%02d.mat',iS));

            if isfile(ckptFile) && ~FORCE_REBUILD
                fprintf('  [CKPT] Session %d — loading.\n',iS);
                C = load(ckptFile,'hist_rows_s','phase_rows_s');
                hist_rows_all  = [hist_rows_all,  C.hist_rows_s];  %#ok<AGROW>
                phase_rows_all = [phase_rows_all, C.phase_rows_s]; %#ok<AGROW>
                continue;
            end

            hist_rows_s  = {};
            phase_rows_s = {};
            t_session = tic;   % per-session timer

            Mpath = fullfile(masterFiles(iS).folder,masterFiles(iS).name);
            M     = load(Mpath, REQUIRED_FIELDS{:});
            subj    = char(M.meta.Subject(1));
            dateTag = char(M.meta.DateTag(1));
            Fs_sess = double(M.meta.Fs(1));
            fprintf('  Session %d/%d: Sub%s %s  Fs=%g\n', ...
                iS,numel(masterFiles),subj,dateTag,Fs_sess);

            SO        = M.SO_SOZ;
            IIS       = M.IIS_SOZ;
            stage_ivs = M.stage_intervals;

            if isempty(SO)||height(SO)==0||isempty(IIS)||height(IIS)==0
                fprintf('    [SKIP] Empty SO_SOZ or IIS_SOZ.\n');
                save(ckptFile,'hist_rows_s','phase_rows_s','-v7.3');
                continue;
            end

            SO  = SO( ismember(double(SO.Stage),  STAGES_RAW),:);
            IIS = IIS(ismember(double(IIS.Stage), STAGES_RAW),:);
            if height(SO)==0||height(IIS)==0
                fprintf('    [SKIP] Empty after stage filter.\n');
                save(ckptFile,'hist_rows_s','phase_rows_s','-v7.3');
                continue;
            end

            if ismember('Waveform_Kurtosis',SO.Properties.VariableNames)
                k_vals = double(SO.Waveform_Kurtosis);
                if EXCLUDE_IF_KURTOSIS_NAN
                    badK = ~isfinite(k_vals)|(k_vals>MAX_SO_KURTOSIS);
                else
                    badK = isfinite(k_vals)&(k_vals>MAX_SO_KURTOSIS);
                end
                if any(badK)
                    fprintf('    [QA] Excluding %d/%d SOs (kurtosis).\n',sum(badK),numel(badK));
                    SO(badK,:) = [];
                end
            end
            if height(SO)==0
                fprintf('    [SKIP] Empty after kurtosis exclusion.\n');
                save(ckptFile,'hist_rows_s','phase_rows_s','-v7.3');
                continue;
            end

            subjKey  = normalize_subject_token(subj);
            chanNorm = upper(strip(string(SO.ChannelName)));
            rowKeys  = subjKey + "::" + chanNorm;
            [tf, loc] = ismember(rowKeys, CATMAP_KEYS);
            catVec       = repmat("",height(SO),1);
            catVec(tf)   = CATMAP_VALS(loc(tf));
            keepRows     = strlength(catVec) > 0;

            fprintf('    [CATMAP] %d/%d SO rows mapped to a category; %d unmapped/Other dropped.\n', ...
                sum(keepRows), height(SO), sum(~keepRows));
            if any(~keepRows)
                exU = unique(chanNorm(~keepRows));
                fprintf('             unmatched channels (up to 8): %s\n', ...
                    strjoin(cellstr(exU(1:min(8,numel(exU)))), ', '));
            end

            SO       = SO(keepRows,:);
            catOfRow = cellstr(catVec(keepRows));
            if height(SO)==0
                fprintf('    [SKIP] No SO rows mapped to a category.\n');
                save(ckptFile,'hist_rows_s','phase_rows_s','-v7.3');
                continue;
            end

            iis_times_all  = double(IIS.SpikeTimeSec);
            so_times_all   = double(SO.Trough_Time_sec);
            so_stage_all   = double(SO.Stage);
            all_so_sorted  = sort(so_times_all(:));
            all_iis_sorted = sort(iis_times_all(:));

            if ismember('GroupName',SO.Properties.VariableNames)
                contact_key_all = strcat(string(SO.GroupName),"::",string(SO.ChannelName));
            else
                contact_key_all = string(SO.ChannelName);
            end
            contacts = unique(contact_key_all);
            % integer contact index for fast lookup
            [~, contact_id_all] = ismember(contact_key_all, contacts);

            % row indices and category of each contact, computed once per session
            nContacts      = numel(contacts);
            contact_rows   = accumarray(contact_id_all(:), (1:numel(contact_id_all))', ...
                                        [nContacts,1], @(v){v}, {zeros(0,1)});
            contact_cat    = repmat({''},nContacts,1);
            for ci = 1:nContacts
                rws = contact_rows{ci};
                if ~isempty(rws), contact_cat{ci} = catOfRow{rws(1)}; end
            end

            data_file = fullfile(PREPROC_DIR,sprintf( ...
                'Data_Sub%s_%s%s', subj,dateTag,cfg.files.preproc_suffix));
            signal_available = isfile(data_file);
            if signal_available
                D = load(data_file);
                if abs(Fs_sess-256)>1e-3
                    [z_so,p_so,k_so]   = butter(SO_FILT_ORDER,SO_BAND_HZ/(Fs_sess/2),'bandpass');
                    [SOS_SO,G_SO]      = zp2sos(z_so,p_so,k_so);
                    [z_gm,p_gm,k_gm]   = butter(GAMMA_FILT_ORDER,GAMMA_BAND_HZ/(Fs_sess/2),'bandpass');
                    [SOS_GM,G_GM]      = zp2sos(z_gm,p_gm,k_gm);
                end
            else
                fprintf('    [WARN] Signal file not found — phase + GV skipped.\n');
                D = struct();
            end

            so_gv_mask_pm1 = gamma_validate_SOs_pm1s( ...
                SO,iis_times_all,D,Fs_sess,SOS_GM,G_GM, ...
                1.0,APPLY_GV&&signal_available);

            D_signal_available = signal_available;

            % Phase of every contact with enough SOs, computed once per session
            phase_cache = containers.Map('KeyType','int32','ValueType','any');
            if signal_available
                for ci = 1:numel(contacts)
                    rws = contact_rows{ci};
                    if numel(rws) < MIN_SO_PER_UNIT, continue; end
                    f_idx   = rws(1);
                    ch_nm   = char(SO.ChannelName(f_idx));
                    grp_nm  = char(SO.GroupName(f_idx));
                    x_sig   = extract_channel_signal(D,grp_nm,ch_nm);
                    if isempty(x_sig)
                        phase_cache(int32(ci)) = [];
                    else
                        x_sig = double(x_sig(:)); x_sig(~isfinite(x_sig)) = 0;
                        % store as single: phase angles don't need double
                        % precision, halves cache RAM (~2GB -> ~1GB per session)
                        phase_cache(int32(ci)) = single(angle(hilbert(filtfilt(SOS_SO,G_SO,x_sig))));
                    end
                end
                fprintf('    Phase cache built: %d contact signal(s).\n', phase_cache.Count);
            end

            D = struct();                % free full signal file RAM now
            clear D;                     %#ok<CLALL>

            stage_data = struct();
            for si = 1:numel(STAGES_ALL)
                st = STAGES_ALL(si);
                if st==23
                    iis_smask = is_in_stage_B(iis_times_all,stage_ivs,[2 3]);
                    so_smask  = ismember(so_stage_all,[2 3]);
                    stg_rows  = stage_ivs(ismember(stage_ivs.Stage,[2 3]),:);
                else
                    iis_smask = is_in_stage_B(iis_times_all,stage_ivs,st);
                    so_smask  = (so_stage_all==st);
                    stg_rows  = stage_ivs(stage_ivs.Stage==st,:);
                end
                stage_data(si).st        = st;
                stage_data(si).iis_times = iis_times_all(iis_smask);
                stage_data(si).so_smask  = so_smask;
                stage_data(si).stg_rows  = stg_rows;
            end

            for gi = 1:numel(GV_LEVELS)
                gv = GV_LEVELS{gi};
                if strcmp(gv,'GVfiltered2'), so_active = so_gv_mask_pm1;
                else,                        so_active = true(height(SO),1);
                end

                for si = 1:numel(STAGES_ALL)
                    st       = stage_data(si).st;
                    iis_st   = stage_data(si).iis_times;
                    so_smask = stage_data(si).so_smask;
                    stg_rows = stage_data(si).stg_rows;
                    so_mask_sg = so_smask & so_active;
                    if sum(so_mask_sg)<MIN_SO_PER_UNIT, continue; end

                    % ======== HISTOGRAM ========================================
                    for wi = 1:numel(HIST_WINDOWS_SEC)
                        W     = HIST_WINDOWS_SEC(wi);
                        edges = (-W:BIN_SEC:W);
                        centers = edges(1:end-1)+BIN_SEC/2;

                        % stage-matched event-free control epochs (no SO or IIS within EF_EXCL_SEC)
                        N_pool    = max(1,round(sum(so_mask_sg)*CTRL_OVERSAMPLE));
                        ctrl_pool = sample_event_free_windows( ...
                            stg_rows,W,EF_EXCL_SEC, ...
                            all_so_sorted,all_iis_sorted, ...
                            N_pool,CTRL_CAND_STEP_SEC,CTRL_MAX_ITERS);

                        for ci = 1:numel(contacts)
                            ck         = contacts(ci);
                            rws        = contact_rows{ci};
                            if isempty(rws), continue; end
                            sub_active = so_mask_sg(rws);
                            if sum(sub_active)<MIN_SO_PER_UNIT, continue; end
                            so_times_u = so_times_all(rws(sub_active));
                            N_so_u     = numel(so_times_u);
                            catName_u  = contact_cat{ci};

                            obs_counts = peri_event_counts_fast_B(so_times_u,iis_st,edges);
                            obs_prob   = 100*obs_counts/N_so_u;
                            obs_rate   = obs_counts/(N_so_u*BIN_SEC);
                            [obs_norm,~] = normalise_rate_floored(obs_rate,centers,W,MIN_BASELINE_RATE);

                            ctrl_times_u = subsample_ctrl_pool(ctrl_pool,N_so_u);
                            if numel(ctrl_times_u)>=MIN_CTRL_PER_UNIT
                                ctrl_counts = peri_event_counts_fast_B(ctrl_times_u,iis_st,edges);
                                ctrl_prob   = 100*ctrl_counts/numel(ctrl_times_u);
                                ctrl_rate   = ctrl_counts/(numel(ctrl_times_u)*BIN_SEC);
                                [ctrl_norm,~] = normalise_rate_floored(ctrl_rate,centers,W,MIN_BASELINE_RATE);
                            else
                                ctrl_prob = nan(size(obs_prob));
                                ctrl_norm = nan(size(obs_norm));
                            end

                            hr = struct('Subject',subj,'DateTag',dateTag,'Nucleus',catName_u, ...
                                'Stage',st,'StageLbl',STAGE_LABELS(st),'Window_sec',W, ...
                                'GV_Filter',gv,'ContactKey',char(ck),'N_SO',N_so_u, ...
                                'N_CtrlWin',numel(ctrl_times_u), ...
                                'BinCenters',centers(:)', ...
                                'OccProb_obs',obs_prob(:)','OccProb_ctrl',ctrl_prob(:)', ...
                                'NormRate_obs',obs_norm(:)','NormRate_ctrl',ctrl_norm(:)', ...
                                'PeakRate',max(obs_prob,[],'omitnan'));
                            hist_rows_s{end+1} = hr; %#ok<AGROW>
                        end
                    end % wi hist

                    % ======== PHASE ============================================
                    if D_signal_available
                        for wi = 1:numel(PHASE_WINDOWS_SEC)
                            W_ph = PHASE_WINDOWS_SEC(wi);

                            for ci = 1:numel(contacts)
                                ck         = contacts(ci);
                                rws        = contact_rows{ci};
                                if isempty(rws), continue; end
                                sub_active = so_mask_sg(rws);
                                if sum(sub_active)<MIN_SO_PER_UNIT, continue; end
                                so_times_u = so_times_all(rws(sub_active));
                                N_so_u     = numel(so_times_u);
                                catName_u  = contact_cat{ci};

                                if isempty(iis_st), continue; end
                                if ~isKey(phase_cache,int32(ci)), continue; end
                                ph_signal = phase_cache(int32(ci));
                                if isempty(ph_signal), continue; end

                                linked     = any_event_within_window(iis_st, so_times_u, W_ph);
                                iis_linked = iis_st(linked);
                                if numel(iis_linked)<3, continue; end

                                samps = max(1,min(numel(ph_signal), ...
                                    round(iis_linked*Fs_sess)+1));
                                phases_unit = ph_signal(samps);
                                phases_unit = phases_unit(isfinite(phases_unit));
                                if numel(phases_unit)<3, continue; end

                                [mvl,pref_rad,rayleigh_p,rayleigh_z] = rayleigh_test(phases_unit);

                                ph_counts = histcounts(phases_unit,ph_edges)';
                                ph_rate   = ph_counts/(N_so_u*ph_bin_width);

                                pr = struct('Subject',subj,'DateTag',dateTag,'Nucleus',catName_u, ...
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
                        end % wi phase
                    end % D_signal_available

                end % si (stages)
            end % gi (GV levels)

            clear phase_cache;

            save(ckptFile,'hist_rows_s','phase_rows_s','-v7.3');
            fprintf('    Checkpoint saved (hist=%d  phase=%d).  [Session time: %.1f s]\n', ...
                numel(hist_rows_s),numel(phase_rows_s),toc(t_session));

            hist_rows_all  = [hist_rows_all,  hist_rows_s];  %#ok<AGROW>
            phase_rows_all = [phase_rows_all, phase_rows_s]; %#ok<AGROW>

        end % iS sessions

        save(catCacheMat,'hist_rows_all','phase_rows_all','PARAMS','-v7.3');
        fprintf('  Result MAT saved: %s\n',catCacheMat);
        ck_list = dir(fullfile(ckptDir,'ckpt_sess_*.mat'));
        for kk = 1:numel(ck_list), delete(fullfile(ckptDir,ck_list(kk).name)); end
        fprintf('  Per-session checkpoints deleted.\n');

    end % if/else catCacheMat

    %% ========================= GROUP STATS + MANUSCRIPT TABLES + FIGURES ======
    fprintf('\nComputing group statistics per category...\n');

    manuscript_peak_rows_cat  = {};
    manuscript_phase_rows_cat = {};

    for iCat = 1:numel(CATEGORIES)
        catName  = CATEGORIES{iCat};
        catLabel = CAT_LABELS{iCat};
        fprintf('\n  --- %s ---\n',catLabel);

        catOutDir = fullfile(OUT_CAT_DIR,catName);
        if ~exist(catOutDir,'dir'), mkdir(catOutDir); end

        for gi = 1:numel(GV_LEVELS)
            gv = GV_LEVELS{gi};
            fprintf('    GV = %s\n',gv);

            hist_group_rows = compute_hist_group_stats_cat( ...
                hist_rows_all,catName,gv,STAGES_ALL,HIST_WINDOWS_SEC, ...
                ALPHA,Nperm,MIN_CTRL_PER_UNIT,STAGE_LABELS);
            write_csv_safe_B(rows_to_table(hist_group_rows),catOutDir, ...
                sprintf('category_hist_group_%s_%s.csv',catName,gv));

            phase_group_rows = compute_phase_group_stats_cat( ...
                phase_rows_all,catName,gv,STAGES_ALL,PHASE_WINDOWS_SEC,STAGE_LABELS);
            write_csv_safe_B(rows_to_table(phase_group_rows),catOutDir, ...
                sprintf('category_phase_group_%s_%s.csv',catName,gv));

            manuscript_peak_rows_cat = [manuscript_peak_rows_cat, ...
                build_peak_rows(hist_group_rows,catName,catLabel,gv, ...
                MANUSCRIPT_STAGE_ORDER,STAGE_LABELS)]; %#ok<AGROW>
            manuscript_phase_rows_cat = [manuscript_phase_rows_cat, ...
                build_rayleigh_rows(phase_group_rows,catName,catLabel,gv, ...
                MANUSCRIPT_STAGE_ORDER,STAGE_LABELS)]; %#ok<AGROW>

            if ~isempty(hist_group_rows)
                plot_hist_category(hist_group_rows,catName,catLabel,gv, ...
                    STAGES_ALL,HIST_WINDOWS_SEC,STAGE_LABELS, ...
                    CAT_COLORS(iCat,:),OUT_CAT_DIR,EXPORT_DPI,BIN_SEC,FIG_FONT);
            end
            if ~isempty(phase_rows_all)
                plot_phase_category(phase_rows_all,phase_group_rows,catName,catLabel,gv, ...
                    STAGES_ALL,PHASE_WINDOWS_SEC,N_PHASE_BINS,STAGE_LABELS, ...
                    CAT_COLORS(iCat,:),OUT_CAT_DIR,EXPORT_DPI,FIG_FONT);
            end

        end % gi
    end % iCat

    fprintf('\nWriting manuscript summary tables...\n');

    if ~isempty(manuscript_peak_rows_cat)
        T_peak = rows_to_table(manuscript_peak_rows_cat);
        write_csv_safe_B(T_peak,OUT_CAT_DIR,'manuscript_table_category_peak_iis_excess.csv');
        fprintf('  Saved: manuscript_table_category_peak_iis_excess.csv\n');
        fprintf('\n========== SUMMARY: Peak IIS Excess (%%) ==========\n');
        fprintf('%-22s  %-12s  %-5s  %8s  %8s  %8s\n', ...
            'Category','GV','Stage','PeakExc%','PeakTime','ClustP');
        fprintf('%s\n',repmat('-',1,72));
        for i = 1:height(T_peak)
            fprintf('%-22s  %-12s  %-5s  %8.2f  %8.3f  %8.3f\n', ...
                T_peak.SOZCategory{i},T_peak.GV_Filter{i},T_peak.StageLbl{i}, ...
                T_peak.PeakIISExcess_pct(i),T_peak.PeakBinCenter_s(i), ...
                T_peak.ClusterP_atPeak(i));
        end
    end

    if ~isempty(manuscript_phase_rows_cat)
        T_phase = rows_to_table(manuscript_phase_rows_cat);
        write_csv_safe_B(T_phase,OUT_CAT_DIR,'manuscript_table_category_rayleigh_phase.csv');
        fprintf('\n  Saved: manuscript_table_category_rayleigh_phase.csv\n');
        fprintf('\n========== SUMMARY: Phase Locking (Rayleigh) ==========\n');
        fprintf('%-22s  %-12s  %-5s  %6s  %8s  %8s  %8s\n', ...
            'Category','GV','Stage','N_units','MVL','Dir(deg)','Rayleigh_P');
        fprintf('%s\n',repmat('-',1,78));
        for i = 1:height(T_phase)
            fprintf('%-22s  %-12s  %-5s  %6d  %8.3f  %8.1f  %8.4f\n', ...
                T_phase.SOZCategory{i},T_phase.GV_Filter{i},T_phase.StageLbl{i}, ...
                T_phase.N_Units(i),T_phase.Rayleigh_MVL(i), ...
                T_phase.MeanDirection_deg(i),T_phase.Rayleigh_P(i));
        end
    end

    fprintf('\nDone. Category outputs in:\n  %s\n',OUT_CAT_DIR);
    fprintf('\n=== ALL STAGES COMPLETE ===\n');


    %% =========================================================================
    %% LOCAL FUNCTIONS
    %% =========================================================================
end

%% =======================================================================
%% Local functions
%% =======================================================================

function v = getfield_safe(S,f)
    if isfield(S,f)&&~isempty(S.(f)), v=S.(f); else, v={}; end
end

% ---- Save figure in both EMF and PNG ----
function save_fig_both(fig, basepath, dpi)
    set(fig,'Renderer','painters');
    exportgraphics(fig,[basepath '.emf'],'ContentType','vector','Resolution',dpi);
    exportgraphics(fig,[basepath '.png'],'Resolution',dpi);
    fprintf('    Saved: %s.emf + .png\n', basepath);
end

% ---- Per-nucleus figure helpers (EMF + PNG into separate sub-folders) ----
function save_nucleus_fig(fig, emfDir, pngDir, basename, dpi)
    set(fig,'Renderer','painters');
    exportgraphics(fig,fullfile(emfDir,[basename '.emf']),'ContentType','vector','Resolution',dpi);
    exportgraphics(fig,fullfile(pngDir, [basename '.png']),'Resolution',dpi);
    fprintf('    Fig: %s (.emf + .png)\n',basename);
    close(fig);
end

% ---- Nucleus label inference ----
function nucleus = infer_thal_nucleus_labels(SO_Thal)
    nucleus = strings(height(SO_Thal),1);
    nucleus(:) = "Unknown";
    hasGN = ismember('GroupName',   SO_Thal.Properties.VariableNames);
    hasCH = ismember('ChannelName', SO_Thal.Properties.VariableNames);
    for i = 1:height(SO_Thal)
        gn=""; ch="";
        if hasGN, gn=string(SO_Thal.GroupName(i));  end
        if hasCH, ch=string(SO_Thal.ChannelName(i)); end
        if startsWith(gn,"iEEG",'IgnoreCase',false)
            tail=extractAfter(gn,"iEEG");
            if strlength(tail)>0, nucleus(i)=upper(tail); continue; end
        end
        cu=upper(ch);
        if     startsWith(cu,"LPUL")||startsWith(cu,"RPUL"), nucleus(i)="PUL";
        elseif startsWith(cu,"LCM"),                         nucleus(i)="CM";
        elseif startsWith(cu,"RT1C"),                        nucleus(i)="PUL";
        elseif startsWith(cu,"RF3C"),                        nucleus(i)="ANT_VA";
        end
    end
end

% ---- Stage mask ----
function mask = is_in_stage(times,stage_ivs,stage_codes)
    times = double(times(:));
    rows  = stage_ivs(ismember(stage_ivs.Stage,stage_codes),:);
    if isempty(rows)||height(rows)==0
        mask=false(numel(times),1); return;
    end
    starts = double(rows.SegStartSec(:))';
    ends   = double(rows.SegEndSec(:))';
    mask = any(bsxfun(@ge,times,starts)&bsxfun(@le,times,ends),2);
end

% ---- Peri-event counts (vectorised) ----
function counts = peri_event_counts_fast(event_times,spike_times,edges)
    counts = zeros(numel(edges)-1,1);
    if isempty(event_times)||isempty(spike_times), return; end
    dt = bsxfun(@minus,double(spike_times(:)),double(event_times(:))');
    counts = histcounts(dt(:),edges)';
end

% ---- Rate normalisation ----
function [norm_rate,baseline] = normalise_rate_floored(rate,centers,W,min_bl)
    outer = abs(centers)>0.75*W;
    if any(outer), baseline=mean(rate(outer),'omitnan');
    else,          baseline=mean(rate,'omitnan'); end
    if ~isfinite(baseline)||baseline<min_bl
        norm_rate = nan(size(rate));
    else
        norm_rate = (rate-baseline)./baseline;
    end
end

% ---- Event-free window sampling ----
function ctrl_times = sample_event_free_windows(stage_rows,W,excl_sec, ...
    all_so_sorted,all_iis_sorted,N_target,base_step,max_iters)
    ctrl_times = [];
    if isempty(stage_rows)||height(stage_rows)==0, return; end
    step = base_step;
    for it = 1:max_iters %#ok<FORPF>
        candidates = [];
        for r = 1:height(stage_rows)
            a = double(stage_rows.SegStartSec(r))+W+excl_sec;
            b = double(stage_rows.SegEndSec(r))-W-excl_sec;
            if b<=a, continue; end
            c = (a+rand()*step):step:b;
            candidates = [candidates,c]; %#ok<AGROW>
        end
        if isempty(candidates), step=step/2; continue; end
        candidates = candidates(:);
        if numel(candidates)>N_target
            candidates = candidates(randperm(numel(candidates),N_target));
        end
        keep = ~any_in_range_vec_fast(candidates,all_so_sorted, excl_sec) & ...
               ~any_in_range_vec_fast(candidates,all_iis_sorted,excl_sec);
        candidates = candidates(keep);
        if isempty(candidates), step=step/2; continue; end
        ctrl_times = candidates(:); return;
    end
end

function flag = any_in_range_vec_fast(query_pts,sorted_ref,radius)
% True where at least one reference time lies within +/-radius of a query time.
    query_pts = double(query_pts(:));
    flag = false(numel(query_pts),1);
    if isempty(sorted_ref)||isempty(query_pts), return; end
    r = unique(double(sorted_ref(:)));
    k = discretize(query_pts,[-inf; r; inf]) - 1;    % r(k) <= q < r(k+1)
    d = inf(size(query_pts));
    L = k >= 1;         d(L) = min(d(L), abs(query_pts(L) - r(k(L))));
    R = k < numel(r);   d(R) = min(d(R), abs(query_pts(R) - r(k(R)+1)));
    flag = d <= radius;
end

function ctrl_times = subsample_ctrl_pool(ctrl_pool,N_target)
    if isempty(ctrl_pool), ctrl_times=[]; return; end
    if numel(ctrl_pool)<=N_target, ctrl_times=ctrl_pool(:);
    else, ctrl_times=ctrl_pool(randperm(numel(ctrl_pool),N_target)); end
end

% ---- Signal extraction ----
function x = extract_channel_signal_thal(D,grpName,chName)
    x = [];
    if isempty(fieldnames(D)), return; end
    fns = fieldnames(D);
    dfs = fns(endsWith(fns,'ChannelsData'));
    dfs = setdiff(dfs,{'EEGChannelsData'},'stable');
    for i = 1:numel(dfs)
        if strcmpi(erase(string(dfs{i}),"ChannelsData"),string(grpName))
            nf = strrep(dfs{i},'Data','Name');
            if ~isfield(D,nf), continue; end
            idx = find(strcmpi(string(D.(nf)),chName),1);
            if isempty(idx), continue; end
            x = D.(dfs{i})(:,idx); return;
        end
    end
end

% ---- Gamma validation of SOs within +/-win_sec of an IIS ----
function so_valid_mask = gamma_validate_SOs_thal_pm1s( ...
    SO,iis_times,D,Fs,SOS_GM,G_GM,win_sec,apply_flag)
    n_so=height(SO);
    so_valid_mask=true(n_so,1);
    if ~apply_flag||n_so==0||isempty(fieldnames(D)), return; end
    so_trough_t=double(SO.Trough_Time_sec);
    iis_vec    =double(iis_times(:))';
    CHUNK=5000; near_mask=false(n_so,1);
    for c_start=1:CHUNK:n_so
        c_end=min(c_start+CHUNK-1,n_so);
        dt_chunk=bsxfun(@minus,so_trough_t(c_start:c_end),iis_vec);
        near_mask(c_start:c_end)=any(abs(dt_chunk)<=win_sec,2);
    end
    if ~any(near_mask), return; end
    assert(ismember('ZeroCross_Time_sec',SO.Properties.VariableNames), ...
        'SO table lacks ZeroCross_Time_sec: rerun S02 and S04.');
    so_start=double(SO.Start_Time_sec); so_zc=double(SO.ZeroCross_Time_sec); so_end=double(SO.End_Time_sec);
    cache=containers.Map('KeyType','char','ValueType','any');
    for i=1:n_so
        if ~near_mask(i), continue; end
        key=[char(string(SO.GroupName(i))) '::' char(string(SO.ChannelName(i)))];
        if ~isKey(cache,key)
            x=extract_channel_signal_thal(D,char(string(SO.GroupName(i))),char(string(SO.ChannelName(i))));
            if isempty(x), cache(key)=[];
            else
                x=double(x(:)); x(~isfinite(x))=0;
                x_g=filtfilt(SOS_GM,G_GM,x);
                cache(key)=[0; cumsum(x_g.^2)];   % cumulative gamma power
            end
        end
        gp_cs=cache(key); if isempty(gp_cs), continue; end
        % up-state vs down-state half-wave (Methods 2.3)
        if ~so_gamma_valid(gp_cs,so_start(i),so_zc(i),so_end(i),Fs), so_valid_mask(i)=false; end
    end
    n_rej=sum(~so_valid_mask&near_mask);
    fprintf('    GV(+-%.1gs) [Thal]: %d checked, %d rejected (%.1f%%)\n', ...
        win_sec,sum(near_mask),n_rej,100*n_rej/max(sum(near_mask),1));
end

% ---- Rayleigh test ----
function [mvl,pref,p,z] = rayleigh_test(theta)
    theta=double(theta(:)); n=numel(theta);
    C=mean(cos(theta)); S=mean(sin(theta));
    R=sqrt(C^2+S^2); mvl=R; pref=atan2(S,C);
    z=n*R^2;
    p=exp(-z)*(1+(2*z-z^2)/(4*n)-(24*z-132*z^2+76*z^3-9*z^4)/(288*n^2));
    p=max(min(p,1),0);
end

function sem = circ_sem(angles)
    angles=angles(isfinite(angles)); n=numel(angles);
    if n<2, sem=NaN; return; end
    R=sqrt(mean(cos(angles))^2+mean(sin(angles))^2);
    sem=sqrt(-2*log(max(R,1e-10)))/sqrt(n);
end

% ---- Cluster mass ----
function [masses,idx_cells] = find_clusters_mass(sig_mask,weight_vals)
    masses={}; idx_cells={};
    if ~any(sig_mask), masses=[]; return; end
    d=diff([0;sig_mask(:);0]);
    starts=find(d==1); ends=find(d==-1)-1;
    masses=zeros(1,numel(starts));
    for c=1:numel(starts)
        idx=starts(c):ends(c);
        masses(c)=sum(weight_vals(idx),'omitnan');
        idx_cells{c}=idx;
    end
end

% ---- Group histogram stats ----
function group_rows = compute_hist_group_stats_nuc( ...
    hist_rows_all,nucleus,gv,stages_all,windows_sec,alpha,nperm, ...
    min_ctrl,stage_labels)
    group_rows = {};
    for si = 1:numel(stages_all)
        st = stages_all(si);
        for wi = 1:numel(windows_sec)
            W = windows_sec(wi);
            obs_mat=[]; ctrl_mat=[]; centers=[];
            for ri = 1:numel(hist_rows_all)
                r=hist_rows_all{ri};
                if ~strcmp(r.Nucleus,nucleus)||~strcmp(r.GV_Filter,gv)|| ...
                   r.Stage~=st||r.Window_sec~=W||r.N_CtrlWin<min_ctrl, continue; end
                obs_mat  = [obs_mat;  r.OccProb_obs(:)']; %#ok<AGROW>
                ctrl_mat = [ctrl_mat; r.OccProb_ctrl(:)']; %#ok<AGROW>
                centers  = r.BinCenters;
            end
            if isempty(obs_mat), continue; end
            diff_mat=obs_mat-ctrl_mat;
            nUnits=size(diff_mat,1); nBins=size(diff_mat,2);
            mean_obs =mean(obs_mat, 1,'omitnan')';
            mean_ctrl=mean(ctrl_mat,1,'omitnan')';
            if nUnits>=2
                sem_obs  = std(obs_mat, 0,1,'omitnan')'/sqrt(nUnits);
                sem_ctrl = std(ctrl_mat,0,1,'omitnan')'/sqrt(nUnits);
                d_mean  = mean(diff_mat,1,'omitnan')';
                d_std   = std(diff_mat, 0,1,'omitnan')';
                n_valid = sum(isfinite(diff_mat),1)';
                t_obs   = d_mean./(d_std./sqrt(n_valid));
                t_obs(n_valid<2)=NaN;
                p_bin   = 2*(1-tcdf(abs(t_obs),max(n_valid-1,1)));
                p_bin(~isfinite(t_obs))=1;
                t_thr   = tinv(1-alpha/2,nUnits-1);
                sig_obs = isfinite(t_obs)&(abs(t_obs)>t_thr);
                [obs_mass,obs_idx] = find_clusters_mass(sig_obs,abs(t_obs));
                clust_p = ones(nBins,1);
                if ~isempty(obs_mass)
                    null_max=zeros(nperm,1);
                    for k=1:nperm
                        sgn=sign(randn(nUnits,1));
                        dm=diff_mat.*sgn;
                        dm_mean=mean(dm,1,'omitnan')';
                        dm_std =std(dm, 0,1,'omitnan')';
                        nv     =sum(isfinite(dm),1)';
                        t_p    =dm_mean./(dm_std./sqrt(max(nv,1)));
                        t_p(nv<2)=NaN;
                        sig_k  =isfinite(t_p)&(abs(t_p)>t_thr);
                        masses =find_clusters_mass(sig_k,abs(t_p));
                        if ~isempty(masses), null_max(k)=max(masses); end
                    end
                    for c=1:numel(obs_mass)
                        p_c=mean(null_max>=obs_mass(c));
                        clust_p(obs_idx{c})=p_c;
                    end
                end
            else
                sem_obs  = zeros(nBins,1);
                sem_ctrl = zeros(nBins,1);
                t_obs    = nan(nBins,1);
                p_bin    = ones(nBins,1);
                clust_p  = ones(nBins,1);
            end
            for b=1:nBins
                row=struct('Nucleus',nucleus,'GV_Filter',gv,'Stage',st, ...
                    'StageLbl',stage_labels(st),'Window_sec',W, ...
                    'BinCenter_s',centers(b),'N_Units',nUnits, ...
                    'Mean_obs',mean_obs(b),'SEM_obs',sem_obs(b), ...
                    'Mean_ctrl',mean_ctrl(b),'SEM_ctrl',sem_ctrl(b), ...
                    'T_stat',t_obs(b),'P_val',p_bin(b), ...
                    'ClustP',clust_p(b),'Sig',double(clust_p(b)<alpha));
                group_rows{end+1}=row; %#ok<AGROW>
            end
        end
    end
end

% ---- Group phase stats ----
function group_rows = compute_phase_group_stats_nuc( ...
    phase_rows_all,nucleus,gv,stages_all,windows_sec,stage_labels)
    group_rows={};
    for si=1:numel(stages_all)
        st=stages_all(si);
        for wi=1:numel(windows_sec)
            W=windows_sec(wi);
            pref=[]; mvls=[]; n_ph=[]; n_u=0;
            for ri=1:numel(phase_rows_all)
                r=phase_rows_all{ri};
                if ~strcmp(r.Nucleus,nucleus)||~strcmp(r.GV_Filter,gv)|| ...
                   r.Stage~=st||r.Window_sec~=W, continue; end
                pref(end+1)=r.PreferredPhase_rad; %#ok<AGROW>
                mvls(end+1)=r.MVL;                %#ok<AGROW>
                n_ph(end+1)=r.N_Phases;           %#ok<AGROW>
                n_u=n_u+1;
            end
            if n_u<1, continue; end
            if n_u>=3
                [grp_mvl,grp_pref,grp_p,grp_z]=rayleigh_test(pref);
            else
                [grp_mvl,grp_pref]=rayleigh_test(pref); grp_p=NaN; grp_z=NaN;
            end
            row=struct('Nucleus',nucleus,'GV_Filter',gv,'Stage',st, ...
                'StageLbl',stage_labels(st),'Window_sec',W,'N_Units',n_u, ...
                'N_Phases_Total',sum(n_ph), ...
                'Mean_MVL',mean(mvls,'omitnan'), ...
                'SEM_MVL', std(mvls,'omitnan')/sqrt(n_u), ...
                'Group_MVL',grp_mvl, ...
                'MeanDirection_rad',grp_pref, ...
                'MeanDirection_deg',rad2deg(grp_pref), ...
                'CircSEM_rad',circ_sem(pref(:)), ...
                'Group_RayleighZ',grp_z,'Group_RayleighP',grp_p);
            group_rows{end+1}=row; %#ok<AGROW>
        end
    end
end

% ---- LME ----
function lme_rows = run_lme_analysis_nuc( ...
    phase_rows_all,hist_rows_all,nucleus,gv,stages_all,windows_sec,stage_labels) %#ok<INUSL>
    lme_rows={};
    for wi=1:numel(windows_sec)
        W=windows_sec(wi);
        subj_p={}; stage_p=[]; mvl_p=[];
        for ri=1:numel(phase_rows_all)
            r=phase_rows_all{ri};
            if ~strcmp(r.Nucleus,nucleus)||~strcmp(r.GV_Filter,gv)||r.Window_sec~=W, continue; end
            subj_p{end+1}=r.Subject; stage_p(end+1)=r.Stage; mvl_p(end+1)=r.MVL; %#ok<AGROW>
        end
        subj_h={}; stage_h=[]; pkdiff_h=[];
        for ri=1:numel(hist_rows_all)
            r=hist_rows_all{ri};
            if ~strcmp(r.Nucleus,nucleus)||~strcmp(r.GV_Filter,gv)||r.Window_sec~=W, continue; end
            subj_h{end+1}=r.Subject; stage_h(end+1)=r.Stage; %#ok<AGROW>
            pkdiff_h(end+1)=max(r.OccProb_obs-r.OccProb_ctrl,[],'omitnan'); %#ok<AGROW>
        end
        lme_rows=[lme_rows, fit_one_lme_nuc(subj_p,stage_p,mvl_p, ...
            nucleus,gv,W,'MVL~Stage+(1|Subject)')]; %#ok<AGROW>
        lme_rows=[lme_rows, fit_one_lme_nuc(subj_h,stage_h,pkdiff_h, ...
            nucleus,gv,W,'PeakDiff~Stage+(1|Subject)')]; %#ok<AGROW>
    end
end

function rows = fit_one_lme_nuc(subjs,stages,vals,nucleus,gv,W,model_name)
    rows={};
    keep=ismember(stages,[0 2 3])&isfinite(vals);
    if sum(keep)<5, return; end
    dep_var=strtrim(extractBefore(model_name,'~'));
    tbl=table(vals(keep)',categorical(string(stages(keep)')), ...
        categorical(string(subjs(keep)')), ...
        'VariableNames',{dep_var,'Stage','Subject'});
    try
        mdl=fitlme(tbl,sprintf('%s ~ Stage + (1|Subject)',dep_var));
    catch ME
        fprintf('    [WARN] LME failed (%s W=%.2g): %s\n',model_name,W,ME.message); return;
    end
    fe=dataset2table(mdl.Coefficients);
    p=mafdr_bh(fe.pValue);
    for k=1:height(fe)
        rows{end+1}=struct('Nucleus',nucleus,'GV_Filter',gv,'Window_sec',W, ...
            'Model',model_name,'Term',char(fe.Name(k)), ...
            'Estimate',fe.Estimate(k),'SE',fe.SE(k), ...
            'tStat',fe.tStat(k),'pValue',fe.pValue(k),'pValue_FDR',p(k)); %#ok<AGROW>
    end
end

% ---- FDR ----
function p_fdr = mafdr_bh(p)
    p=p(:); n=numel(p);
    [ps,idx]=sort(p);
    pf=min(1,ps.*n./(1:n)');
    for k=n-1:-1:1, pf(k)=min(pf(k),pf(k+1)); end
    p_fdr=nan(n,1); p_fdr(idx)=pf;
end

% ---- Table / CSV helpers ----
function T = rows_to_table(rows)
    if isempty(rows), T=table(); return; end
    T=struct2table(vertcat(rows{:}));
end

function s = vec2str(v)
    if isempty(v)||all(~isfinite(v(:))), s="[]"; return; end
    parts=compose('%.6g',double(v(:)'));
    s="["+strjoin(parts,",")+"]";
end

function T = hist_rows_to_table_nuc(hist_rows_all,nucleus,gv)
    rows={};
    for i=1:numel(hist_rows_all)
        r=hist_rows_all{i};
        if strcmp(r.Nucleus,nucleus)&&strcmp(r.GV_Filter,gv), rows{end+1}=r; end %#ok<AGROW>
    end
    if isempty(rows), T=table(); return; end
    % Serialise vector fields, then build table
    n=numel(rows);
    BinC=strings(n,1); OccObs=strings(n,1); OccCtrl=strings(n,1);
    NrmObs=strings(n,1); NrmCtrl=strings(n,1);
    ScalarFields={'Subject','DateTag','Nucleus','GV_Filter','ContactKey', ...
                  'Stage','StageLbl','Window_sec','N_SO','N_CtrlWin','PeakRate'};
    scalar_vals = cell(n,numel(ScalarFields));
    for i=1:n
        r=rows{i};
        for fi=1:numel(ScalarFields), scalar_vals{i,fi}=r.(ScalarFields{fi}); end
        BinC(i)   =vec2str(r.BinCenters);    OccObs(i) =vec2str(r.OccProb_obs);
        OccCtrl(i)=vec2str(r.OccProb_ctrl);  NrmObs(i) =vec2str(r.NormRate_obs);
        NrmCtrl(i)=vec2str(r.NormRate_ctrl);
    end
    T=cell2table(scalar_vals,'VariableNames',ScalarFields);
    T.BinCenters=BinC; T.OccProb_obs=OccObs; T.OccProb_ctrl=OccCtrl;
    T.NormRate_obs=NrmObs; T.NormRate_ctrl=NrmCtrl;
end

function T = phase_rows_to_table_nuc(phase_rows_all,nucleus,gv)
    rows={};
    for i=1:numel(phase_rows_all)
        r=phase_rows_all{i};
        if strcmp(r.Nucleus,nucleus)&&strcmp(r.GV_Filter,gv), rows{end+1}=r; end %#ok<AGROW>
    end
    if isempty(rows), T=table(); return; end
    n=numel(rows);
    PhBin=strings(n,1); PhRate=strings(n,1);
    ScalarFields={'Subject','DateTag','Nucleus','GV_Filter','ContactKey', ...
                  'Stage','StageLbl','Window_sec','N_SO','N_Phases', ...
                  'MVL','PreferredPhase_rad','PreferredPhase_deg','Rayleigh_Z','Rayleigh_P'};
    scalar_vals=cell(n,numel(ScalarFields));
    for i=1:n
        r=rows{i};
        for fi=1:numel(ScalarFields), scalar_vals{i,fi}=r.(ScalarFields{fi}); end
        PhBin(i)=vec2str(r.PhaseBinCenters); PhRate(i)=vec2str(r.PhaseRate);
    end
    T=cell2table(scalar_vals,'VariableNames',ScalarFields);
    T.PhaseBinCenters=PhBin; T.PhaseRate=PhRate;
end

function T = prop_rows_to_table_nuc(prop_rows_all,nucleus,gv)
    rows={};
    for i=1:numel(prop_rows_all)
        r=prop_rows_all{i};
        if strcmp(r.Nucleus,nucleus)&&strcmp(r.GV_Filter,gv), rows{end+1}=r; end %#ok<AGROW>
    end
    if isempty(rows), T=table(); return; end
    T=struct2table(vertcat(rows{:}));
    % Canonical column order
    desired_cols={'Nucleus','Subject','DateTag','GV_Filter','ContactKey', ...
        'Stage','StageLbl','Window_sec','N_SO', ...
        'Rho_TroughAmp','P_TroughAmp','P_TroughAmp_FDR', ...
        'Rho_PeakToPeak','P_PeakToPeak','P_PeakToPeak_FDR', ...
        'Rho_Duration','P_Duration','P_Duration_FDR', ...
        'Rho_DownSlope','P_DownSlope','P_DownSlope_FDR', ...
        'Rho_UpSlope','P_UpSlope','P_UpSlope_FDR'};
    present=intersect(desired_cols,T.Properties.VariableNames,'stable');
    T=T(:,present);
end

function write_csv_safe(T,dir_path,filename)
    if isempty(T)||~istable(T)||height(T)==0, return; end
    writetable(T,fullfile(dir_path,filename));
    fprintf('    CSV: %s\n',filename);
end

%% ---- FIGURE FUNCTIONS ----

function plot_hist_nucleus(group_rows,nucleus,gv,stages_all,windows_sec, ...
    stage_labels,emfDir,pngDir,dpi,BIN_SEC) %#ok<INUSL>
    if isempty(group_rows), return; end
    T=struct2table(vertcat(group_rows{:}));
    c_obs_bar=[0.20 0.45 0.72]; c_ctrl_sem=[0.65 0.65 0.65];
    c_ctrl_ln=[0.40 0.40 0.40]; c_sig=[0.80 0.08 0.08];
    for wi=1:numel(windows_sec)
        W=windows_sec(wi);
        fig=figure('Color','w','Visible','off','Position',[50 50 300*numel(stages_all) 400]);
        tl=tiledlayout(1,numel(stages_all),'Padding','compact','TileSpacing','compact');
        title(tl,sprintf('Thal nucleus %s: SO->IIS peri-event | %s | +-%.2g s', ...
            nucleus,gv,W),'FontWeight','bold','FontSize',10);
        for si=1:numel(stages_all)
            st=stages_all(si); ax=nexttile(tl);
            sel=(T.Stage==st)&(T.Window_sec==W); Ts=T(sel,:);
            if height(Ts)==0, axis(ax,'off'); continue; end
            x=Ts.BinCenter_s; y_obs=Ts.Mean_obs; y_ctrl=Ts.Mean_ctrl;
            e_obs=Ts.SEM_obs; e_ctrl=Ts.SEM_ctrl; sig=Ts.ClustP<0.05;
            hold(ax,'on');
            fill(ax,[x;flipud(x)],[y_ctrl+e_ctrl;flipud(y_ctrl-e_ctrl)], ...
                c_ctrl_sem,'EdgeColor','none','FaceAlpha',0.45);
            plot(ax,x,y_ctrl,'-','Color',c_ctrl_ln,'LineWidth',1.0);
            bar(ax,x,y_obs,1.0,'FaceColor',c_obs_bar,'EdgeColor','none','FaceAlpha',0.85);
            if any(sig)
                y_sig=y_obs; y_sig(~sig)=0;
                bar(ax,x,y_sig,1.0,'FaceColor',c_sig,'EdgeColor','none','FaceAlpha',0.70);
            end
            fill(ax,[x;flipud(x)],[y_obs+e_obs;flipud(y_obs-e_obs)], ...
                c_obs_bar,'EdgeColor','none','FaceAlpha',0.25);
            xline(ax,0,'k--','LineWidth',1);
            grid(ax,'on'); box(ax,'on'); xlim(ax,[-W W]);
            yl=ylim(ax); if yl(1)>0, ylim(ax,[0 yl(2)]); end
            xlabel(ax,'Time from SO trough (s)','FontSize',8);
            ylabel(ax,'SO-IIS coupling (%)','FontSize',8);
            title(ax,sprintf('%s | N=%d units',stage_labels(st),Ts.N_Units(1)),'FontSize',9);
        end
        base=sprintf('Hist_ThalNucleus_%s_%s_W%ss',nucleus,gv,strrep(num2str(W),'.','p'));
        save_nucleus_fig(fig,emfDir,pngDir,base,dpi);
    end
end

function plot_phase_nucleus(phase_rows_all,phase_group_rows,nucleus,gv, ...
    stages_all,windows_sec,n_phase_bins,stage_labels,emfDir,pngDir,dpi)
    ph_edges  =linspace(-pi,pi,n_phase_bins+1);
    ph_centers=ph_edges(1:end-1)+diff(ph_edges(1:2))/2;
    if ~isempty(phase_group_rows), T_grp=struct2table(vertcat(phase_group_rows{:}));
    else, T_grp=table(); end
    for wi=1:numel(windows_sec)
        W=windows_sec(wi);
        fig=figure('Color','w','Visible','off','Position',[50 50 290*numel(stages_all) 360]);
        annotation(fig,'textbox',[0 0.93 1 0.06], ...
            'String',sprintf('Thal nucleus %s: IIS phase rel. to SO | %s | +-%.2g s',nucleus,gv,W), ...
            'HorizontalAlignment','center','VerticalAlignment','middle', ...
            'FontWeight','bold','FontSize',10,'EdgeColor','none');
        lm=0.04; rm=0.04; tm=0.12; bm=0.05; hg=0.02;
        tw=(1-lm-rm-(numel(stages_all)-1)*hg)/numel(stages_all);
        th=1-tm-bm;
        for si=1:numel(stages_all)
            st=stages_all(si);
            ax=polaraxes(fig,'Position',[lm+(si-1)*(tw+hg),bm,tw,th]);
            rate_mat=[];
            for ri=1:numel(phase_rows_all)
                r=phase_rows_all{ri};
                if ~strcmp(r.Nucleus,nucleus)||~strcmp(r.GV_Filter,gv)|| ...
                   r.Stage~=st||r.Window_sec~=W, continue; end
                if numel(r.PhaseRate)==n_phase_bins
                    rate_mat=[rate_mat;r.PhaseRate(:)']; %#ok<AGROW>
                end
            end
            if isempty(rate_mat)
                title(ax,sprintf('%s\n(no data)',stage_labels(st)),'FontSize',8); continue;
            end
            mean_rate=mean(rate_mat,1,'omitnan');
            half_bw=diff(ph_edges(1:2))/2;
            pol_edges=[ph_centers(:)'-half_bw, ph_centers(end)+half_bw];
            hold(ax,'on');
            polarhistogram(ax,'BinEdges',pol_edges,'BinCounts',mean_rate(:)', ...
                'FaceColor',[0.20 0.45 0.72],'FaceAlpha',0.75,'EdgeColor','w');
            grp_p=NaN; grp_dir=NaN; grp_mvl=NaN; n_u=0;
            if ~isempty(T_grp)&&height(T_grp)>0
                sel=(T_grp.Stage==st)&(T_grp.Window_sec==W);
                if any(sel)
                    idx1=find(sel,1);
                    grp_p  =T_grp.Group_RayleighP(idx1);
                    grp_dir=T_grp.MeanDirection_rad(idx1);
                    grp_mvl=T_grp.Group_MVL(idx1);
                    n_u    =T_grp.N_Units(idx1);
                end
            end
            if isfinite(grp_mvl)&&isfinite(grp_dir)
                arrow_r=grp_mvl*max(mean_rate)*2.5;
                polarplot(ax,[grp_dir grp_dir],[0 arrow_r],'r-','LineWidth',3);
            end
            r_max=max(mean_rate)*1.15;
            polarplot(ax,[-pi -pi],[0 r_max],'k--','LineWidth',1);
            polarplot(ax,[ pi  pi],[0 r_max],'k--','LineWidth',1);
            ax.ThetaZeroLocation='top'; ax.ThetaDir='clockwise';
            if isfinite(grp_mvl)&&isfinite(grp_p)
                title(ax,sprintf('%s | N=%d\nMVL=%.2f  p=%.3g', ...
                    stage_labels(st),n_u,grp_mvl,grp_p),'FontSize',8);
            elseif isfinite(grp_mvl)
                title(ax,sprintf('%s | N=%d\nMVL=%.2f  (no Rayleigh)', ...
                    stage_labels(st),n_u,grp_mvl),'FontSize',8);
            else
                title(ax,sprintf('%s\n(no data)',stage_labels(st)),'FontSize',8);
            end
        end
        base=sprintf('Phase_ThalNucleus_%s_%s_W%ss',nucleus,gv,strrep(num2str(W),'.','p'));
        save_nucleus_fig(fig,emfDir,pngDir,base,dpi);
    end
end

function plot_so_prop_nucleus(prop_rows_all,nucleus,gv, ...
    stages_all,windows_sec,stage_labels,emfDir,pngDir,dpi,alpha_sig)
    PROPS      ={'TroughAmp','PeakToPeak','Duration','DownSlope','UpSlope'};
    PROP_XLBLS ={'Trough Amp','Peak-to-Peak','Duration','Down Slope','Up Slope'};
    RHO_FIELDS ={'Rho_TroughAmp','Rho_PeakToPeak','Rho_Duration','Rho_DownSlope','Rho_UpSlope'};
    P_FIELDS   ={'P_TroughAmp',  'P_PeakToPeak',  'P_Duration',  'P_DownSlope',  'P_UpSlope'};
    STAGE_COLORS=containers.Map('KeyType','double','ValueType','any');
    STAGE_COLORS(0) =[0.50 0.50 0.50];
    STAGE_COLORS(2) =[0.13 0.47 0.71];
    STAGE_COLORS(3) =[0.17 0.63 0.17];
    STAGE_COLORS(23)=[0.84 0.15 0.16];
    nProps=numel(PROPS); nStages=numel(stages_all);
    for wi=1:numel(windows_sec)
        W=windows_sec(wi);
        rho_all=cell(nProps,nStages); p_all=cell(nProps,nStages);
        for ri=1:numel(prop_rows_all)
            r=prop_rows_all{ri};
            if ~strcmp(r.Nucleus,nucleus)||~strcmp(r.GV_Filter,gv)|| ...
               abs(r.Window_sec-W)>1e-9, continue; end
            st=r.Stage; si_=find(stages_all==st,1);
            if isempty(si_), continue; end
            for pi_=1:nProps
                rv=r.(RHO_FIELDS{pi_}); pv=r.(P_FIELDS{pi_});
                if isfinite(rv)&&isfinite(pv)
                    rho_all{pi_,si_}(end+1)=rv; p_all{pi_,si_}(end+1)=pv; %#ok<AGROW>
                end
            end
        end
        pct_sig=zeros(nProps,nStages);
        for pi_=1:nProps
            for si_=1:nStages
                if ~isempty(p_all{pi_,si_})
                    pct_sig(pi_,si_)=100*mean(p_all{pi_,si_}(:)<alpha_sig);
                end
            end
        end
        all_rho_flat=cellfun(@(x)x(:)',rho_all,'UniformOutput',false);
        all_rho_flat=[all_rho_flat{:}];
        if ~isempty(all_rho_flat), y_ann_top=max(all_rho_flat)*1.05+0.02;
        else, y_ann_top=0.45; end
        fig=figure('Color','w','Visible','off','Position',[30 30 1200 380]);
        set(fig,'Renderer','painters');
        lm=0.06; bm=0.18; tm=0.16; gap=0.06; wA=0.34; wB=0.58;
        ax_A=axes('Position',[lm,bm,wA,1-tm-bm]);
        ax_B=axes('Position',[lm+wA+gap,bm,wB,1-tm-bm]);
        hold(ax_A,'on');
        bw=0.7/nStages; off=linspace(-(nStages-1)/2,(nStages-1)/2,nStages)*bw;
        for si_=1:nStages
            st=stages_all(si_); c=STAGE_COLORS(st);
            bar(ax_A,(1:nProps)+off(si_),pct_sig(:,si_)',bw, ...
                'FaceColor',c,'EdgeColor',c*0.6,'FaceAlpha',0.82);
        end
        yline(ax_A,5,'--k','LineWidth',1.2,'Alpha',0.55);
        text(ax_A,nProps+0.45,5.5,'chance','FontSize',12,'Color',[0.3 0.3 0.3],'VerticalAlignment','bottom');
        set(ax_A,'XTick',1:nProps,'XTickLabel',PROP_XLBLS,'XTickLabelRotation',32,'FontSize',12);
        ylabel(ax_A,'Units significant (%)','FontSize',13);
        ylim(ax_A,[0,min(100,max(pct_sig(:))*1.3+6)]); xlim(ax_A,[0.4 nProps+0.7]);
        box(ax_A,'on'); grid(ax_A,'on'); ax_A.YGrid='on'; ax_A.XGrid='off';
        leg_h=gobjects(nStages,1);
        for si_=1:nStages
            st=stages_all(si_); c=STAGE_COLORS(st);
            leg_h(si_)=patch(ax_A,NaN,NaN,c,'EdgeColor',c*0.6,'FaceAlpha',0.82);
        end
        legend(ax_A,leg_h,arrayfun(@(s)stage_labels(s),stages_all,'UniformOutput',false), ...
            'Location','northeast','FontSize',11,'Box','off');
        text(ax_A,-0.12,1.04,'A','Units','normalized','FontWeight','bold','FontSize',18);
        hold(ax_B,'on');
        yline(ax_B,0,'-','Color',[0.75 0.75 0.75],'LineWidth',0.9);
        off_v=linspace(-(nStages-1)/2,(nStages-1)/2,nStages)*0.18; vw=0.07;
        for si_=1:nStages
            st=stages_all(si_); c=STAGE_COLORS(st);
            for pi_=1:nProps
                xc=pi_+off_v(si_); vals=rho_all{pi_,si_}(:);
                if isempty(vals), continue; end
                if numel(vals)==1
                    plot(ax_B,xc,vals,'o','MarkerFaceColor',c, ...
                        'MarkerEdgeColor',c*0.65,'MarkerSize',7,'LineWidth',1.0); continue;
                end
                try
                    [f,xi]=ksdensity(vals,'NumPoints',80);
                    if all(~isfinite(f))||max(f)<=0, error('bad ksdensity'); end
                catch
                    xi=linspace(min(vals),max(vals),10);
                    if ~isfinite(xi(1))||xi(1)==xi(end), xi=[-0.01 0.01]; end
                    f=ones(size(xi));
                end
                f_norm=f/max(f)*vw;
                in_range=xi>=min(vals)&xi<=max(vals);
                if ~any(in_range), in_range=true(size(xi)); end
                xi_v=xi(in_range); f_v=f_norm(in_range);
                fill(ax_B,[xc+f_v,xc-fliplr(f_v)],[xi_v,fliplr(xi_v)],c, ...
                    'FaceAlpha',1.0,'EdgeColor',c*0.65,'LineWidth',0.8);
                med_v=median(vals); q1_v=quantile(vals,0.25); q3_v=quantile(vals,0.75);
                f_med=interp1(xi,f_norm,med_v,'linear',0);
                plot(ax_B,[xc-f_med,xc+f_med],[med_v med_v],'-','Color',c*0.35,'LineWidth',2.0);
                f_q1=interp1(xi,f_norm,q1_v,'linear',0)*0.55;
                f_q3=interp1(xi,f_norm,q3_v,'linear',0)*0.55;
                patch(ax_B,[xc-f_q1,xc+f_q1,xc+f_q3,xc-f_q3,xc-f_q1], ...
                    [q1_v,q1_v,q3_v,q3_v,q1_v],c,'FaceAlpha',0.0,'EdgeColor',c*0.55,'LineWidth',1.2);
            end
        end
        ref_si=find(stages_all==23,1); if isempty(ref_si), ref_si=nStages; end
        for pi_=1:nProps
            vals=rho_all{pi_,ref_si}(:); if isempty(vals), continue; end
            if median(vals)<0, dir_str=sprintf('%.0f%%-',100*mean(vals<0));
            else,              dir_str=sprintf('%.0f%%+',100*mean(vals>0)); end
            text(ax_B,pi_,y_ann_top,dir_str,'HorizontalAlignment','center','FontSize',10, ...
                'Color',[0.25 0.25 0.25],'VerticalAlignment','bottom');
        end
        set(ax_B,'XTick',1:nProps,'XTickLabel',PROP_XLBLS,'XTickLabelRotation',32,'FontSize',12);
        ylabel(ax_B,'Spearman \rho  (per unit)','FontSize',13);
        max_off=max(abs(off_v)); xlim(ax_B,[0.4,nProps+0.6+max_off+vw]);
        if ~isempty(all_rho_flat), yl_B_lo=min(-0.15,min(all_rho_flat)*1.1);
        else, yl_B_lo=-0.15; end
        ylim(ax_B,[yl_B_lo,y_ann_top+0.06]); box(ax_B,'on'); grid(ax_B,'on');
        ax_B.YGrid='on'; ax_B.XGrid='off';
        text(ax_B,-0.05,1.04,'B','Units','normalized','FontWeight','bold','FontSize',18);
        sgtitle(fig,sprintf('SO properties vs IIS rate  |  Thal nucleus %s  |  %s  |  \\pm%.2g s', ...
            nucleus,gv,W),'FontWeight','bold','FontSize',16);
        base=sprintf('SOProp_PanelsAB_ThalNucleus_%s_%s_W%ss',nucleus,gv,strrep(num2str(W),'.','p'));
        save_nucleus_fig(fig,emfDir,pngDir,base,dpi);
    end
end

%% ---- Figure generator helpers ----

function [nuc_order,mat_excess,mat_sig,mat_nu] = ...
        build_coupling_matrix(hist_T,gv_filter,stage_order)
    h=hist_T(strcmp(hist_T.GV_Filter,gv_filter),:);
    h.Diff=h.Mean_obs-h.Mean_ctrl;
    nuclei=unique(h.Nucleus);
    sumT=table('Size',[0 5],'VariableTypes',{'string','double','double','logical','double'}, ...
        'VariableNames',{'Nucleus','Stage','PeakExcess','AnySig','N_Units'});
    for ni=1:numel(nuclei)
        for si=1:numel(stage_order)
            mask=strcmp(h.Nucleus,nuclei{ni})&h.Stage==stage_order(si);
            g=h(mask,:); if isempty(g), continue; end
            [pv,~]=max(g.Diff);
            sumT(end+1,:)={string(nuclei{ni}),stage_order(si),pv,any(g.Sig==1),g.N_Units(1)};
        end
    end
    nrem_rows=sumT(sumT.Stage==23,:);
    nrem_rows=sortrows(nrem_rows,'PeakExcess','descend');
    nuc_order=cellstr(nrem_rows.Nucleus);
    for ni=1:numel(nuclei)
        if ~any(strcmp(nuc_order,nuclei{ni})), nuc_order{end+1}=char(nuclei{ni}); end %#ok<AGROW>
    end
    n_nuc=numel(nuc_order); n_st=numel(stage_order);
    mat_excess=nan(n_nuc,n_st); mat_sig=false(n_nuc,n_st); mat_nu=zeros(n_nuc,n_st);
    for i=1:n_nuc
        for j=1:n_st
            mask=strcmp(sumT.Nucleus,nuc_order{i})&sumT.Stage==stage_order(j);
            if ~any(mask), continue; end
            r=sumT(mask,:);
            mat_excess(i,j)=r.PeakExcess; mat_sig(i,j)=r.AnySig; mat_nu(i,j)=r.N_Units;
        end
    end
end

function cmap = make_blue_cmap(n)
    stops=[1.00 1.00 1.00; 0.78 0.86 0.94; 0.42 0.68 0.84; 0.13 0.44 0.71; 0.03 0.27 0.58];
    x=linspace(0,1,size(stops,1)); xi=linspace(0,1,n);
    cmap=interp1(x,stops,xi);
end

function draw_rose(pax,phase_T,nuc,stage_int,sig_label,panel_label, ...
    bar_color,stage_labels,stage_order,n_bins,gv_filter)
    stage_idx=find(stage_order==stage_int);
    stage_name=stage_labels{stage_idx};
    row=phase_T(strcmp(phase_T.Nucleus,nuc)& ...
        strcmp(phase_T.GV_Filter,gv_filter)& ...
        phase_T.Stage==stage_int,:);
    if isempty(row)
        title(pax,sprintf('%s %s | no data',panel_label,nuc),'FontSize',9); return;
    end
    grp_mvl    =double(row.Group_MVL);
    mean_dir_deg=double(row.MeanDirection_deg);
    ray_p      =double(row.Group_RayleighP);
    ray_z      =double(row.Group_RayleighZ);
    mean_mvl   =min(double(row.Mean_MVL),0.99);
    n_u        =double(row.N_Units);
    n_phases   =double(row.N_Phases_Total);
    if isnan(n_phases), n_phases=400; end
    n_samples  =max(600,round(n_phases*2));
    kappa=mean_mvl*(2-mean_mvl^2)/(1-mean_mvl^2+1e-6);
    kappa=min(kappa,8.0);
    mean_dir_rad=deg2rad(mean_dir_deg);
    rng(42);
    samples=vmrand(mean_dir_rad,kappa,n_samples);
    samples=mod(samples,2*pi);
    bin_edges=linspace(0,2*pi,n_bins+1);
    [counts,~]=histcounts(samples,bin_edges);
    hold(pax,'on');
    polarhistogram(pax,'BinEdges',bin_edges,'BinCounts',counts, ...
        'FaceColor',bar_color,'FaceAlpha',0.65,'EdgeColor','w','LineWidth',0.5);
    rl=rlim(pax); r_max=rl(2);
    mean_dir_plot=mod(mean_dir_rad,2*pi);
    arrow_r=grp_mvl*r_max*0.92;
    polarplot(pax,[mean_dir_plot mean_dir_plot],[0 arrow_r],'Color',[0.05 0.05 0.12],'LineWidth',2.5);
    polarplot(pax,mean_dir_plot,arrow_r,'o','Color',[0.05 0.05 0.12], ...
        'MarkerFaceColor',[0.05 0.05 0.12],'MarkerSize',5);
    u_r=mean_mvl*r_max*0.92;
    polarplot(pax,[mean_dir_plot mean_dir_plot],[0 u_r],'--','Color',[0.6 0.6 0.6],'LineWidth',1.5);
    hold(pax,'off');
    pax.ThetaZeroLocation='top'; pax.ThetaDir='clockwise';
    pax.ThetaTick=0:45:315;
    pax.ThetaTickLabel={'0°','45°','90°','135°','180°','225°','270°','315°'};
    pax.FontSize=7.5; pax.RTickLabel={};
    pax.Color=[0.97 0.97 0.98]; pax.GridColor=[0.6 0.6 0.6]; pax.GridAlpha=0.3;
    text(pax,deg2rad(0),  r_max*1.28,{'Peak','(up)'}, ...
        'HorizontalAlignment','center','FontSize',7,'Color',[0.4 0.4 0.4],'FontAngle','italic');
    text(pax,deg2rad(180),r_max*1.28,{'Trough','(down)'}, ...
        'HorizontalAlignment','center','FontSize',7,'Color',[0.4 0.4 0.4],'FontAngle','italic');
    text(pax,deg2rad(90), r_max*1.38,'Descend', ...
        'HorizontalAlignment','center','FontSize',7,'Color',[0.4 0.4 0.4],'FontAngle','italic');
    text(pax,deg2rad(270),r_max*1.38,'Ascend', ...
        'HorizontalAlignment','center','FontSize',7,'Color',[0.4 0.4 0.4],'FontAngle','italic');
    if ~isnan(ray_p), p_str=sprintf('p = %.3f',ray_p); else, p_str='p = N/A'; end
    if ~isnan(ray_z), z_str=sprintf('Z = %.2f',ray_z); else, z_str=''; end
    title(pax,sprintf('%s  %s  |  %s  (N=%d)\nMVL=%.3f  %s\n%s  %s  dir=%.1f°', ...
        panel_label,nuc,stage_name,n_u,grp_mvl,z_str,p_str,sig_label,mean_dir_deg), ...
        'FontSize',9,'FontWeight','bold');
end

function out = tern(cond,a,b)
    if cond, out=a; else, out=b; end
end

function s = vmrand(mu,kappa,n)
    if kappa<1e-6, s=rand(n,1)*2*pi-pi; return; end
    tau=1+sqrt(1+4*kappa^2); rho=(tau-sqrt(2*tau))/(2*kappa);
    r=(1+rho^2)/(2*rho); s=zeros(n,1); i=0;
    while i<n
        u1=rand; u2=rand; u3=rand;
        z=cos(pi*u1); f=(1+r*z)/(r+z); c=kappa*(r-f);
        if c*(2-c)>u2||log(c/u2)+1-c>=0
            i=i+1; s(i)=sign(u3-0.5)*acos(f)+mu;
        end
    end
end

function linked = any_event_within_window(query_times,event_times,W)
    query_times = double(query_times(:));
    event_times = sort(double(event_times(:)));

    linked = false(size(query_times));

    if isempty(query_times) || isempty(event_times)
        return;
    end

    idx = discretize(query_times,[-inf; event_times; inf]) - 1;

    dmin = inf(size(query_times));

    valid_left = idx >= 1;
    dmin(valid_left) = min(dmin(valid_left), ...
        abs(query_times(valid_left) - event_times(idx(valid_left))));

    valid_right = idx < numel(event_times);
    dmin(valid_right) = min(dmin(valid_right), ...
        abs(query_times(valid_right) - event_times(idx(valid_right)+1)));

    linked = dmin <= W;
end
% ---- Per-contact category map loader ----
function [mapKeys, mapVals, T_kept] = load_contact_category_map(candidates, validCats)
    pathUse = '';
    for i = 1:numel(candidates)
        c = candidates{i};
        if ~isempty(c) && (ischar(c)||isstring(c)) && isfile(c)
            pathUse = char(c); break;
        end
    end
    assert(~isempty(pathUse), 'SOZ category table not found (cfg.files.soz_category_map; %d path(s) checked).', ...
        numel(candidates));
    fprintf('  Category map source: %s\n', pathUse);

    T  = readtable(pathUse,'VariableNamingRule','preserve');
    vn = string(T.Properties.VariableNames);
    ci_subj = find(strcmpi(vn,'Subject'),    1);
    ci_chan = find(strcmpi(vn,'ChannelName'),1);
    ci_cat  = find(strcmpi(vn,'SOZCategory'),1);
    assert(~isempty(ci_subj)&&~isempty(ci_chan)&&~isempty(ci_cat), ...
        'Excel must contain columns: Subject, ChannelName, SOZCategory.');

    subjCol = string(T{:,ci_subj});
    chanCol = string(T{:,ci_chan});
    catCol  = strip(string(T{:,ci_cat}));

    validCats = string(validCats);
    isValid   = ismember(catCol, validCats);
    if any(~isValid)
        droppedLbls = unique(catCol(~isValid));
        fprintf('  Dropping %d contact(s) not in the 3 categories: {%s}.\n', ...
            sum(~isValid), strjoin(cellstr(droppedLbls), ', '));
    end
    subjCol = subjCol(isValid); chanCol = chanCol(isValid); catCol = catCol(isValid);

    subjNorm = arrayfun(@normalize_subject_token, subjCol);
    chanNorm = upper(strip(chanCol));
    mapKeys  = subjNorm + "::" + chanNorm;
    mapVals  = catCol;

    [uKeys,~,ic] = unique(mapKeys);
    if numel(uKeys) < numel(mapKeys)
        cnt  = accumarray(ic,1);
        dupK = uKeys(cnt>1);
        error(['Category map has %d duplicate (Subject,ChannelName) key(s), ' ...
            'e.g. "%s". Lookup would be ambiguous; fix the Excel.'], ...
            numel(dupK), char(dupK(1)));
    end

    T_kept = table(subjCol, chanCol, catCol, ...
        'VariableNames', {'Subject','ChannelName','SOZCategory'});
end

% ---- Subject token normalizer ----
function s = normalize_subject_token(raw)
    s = upper(strip(string(raw)));
    d = regexp(s, '\d+', 'match', 'once');
    if strlength(d) > 0
        s = "SUB" + string(sprintf('%03d', str2double(d)));
    end
end

% ---- Stage mask ----
function mask = is_in_stage_B(times,stage_ivs,stage_codes)
    times = double(times(:));
    rows  = stage_ivs(ismember(stage_ivs.Stage,stage_codes),:);
    if isempty(rows)||height(rows)==0, mask=false(numel(times),1); return; end
    starts = double(rows.SegStartSec(:))';
    ends   = double(rows.SegEndSec(:))';
    mask = any(bsxfun(@ge,times,starts)&bsxfun(@le,times,ends),2);
end

% ---- Peri-event counts (vectorised) ----
function counts = peri_event_counts_fast_B(event_times,spike_times,edges)
    counts = zeros(numel(edges)-1,1);
    if isempty(event_times)||isempty(spike_times), return; end

    event_times = sort(double(event_times(:)));
    spike_times = sort(double(spike_times(:)));

    W = max(abs(edges));

    for i = 1:numel(event_times)
        t0 = event_times(i);

        i1 = find(spike_times >= t0-W, 1, 'first');
        if isempty(i1), continue; end

        i2 = find(spike_times <= t0+W, 1, 'last');
        if isempty(i2) || i2 < i1, continue; end

        dt = spike_times(i1:i2) - t0;
        counts = counts + histcounts(dt,edges)';
    end
end

% ---- Rate normalisation ----
function x = extract_channel_signal(D,grpName,chName)
    x = [];
    if isempty(fieldnames(D)), return; end
    fns = fieldnames(D);
    dfs = fns(endsWith(fns,'ChannelsData'));
    dfs = setdiff(dfs,{'EEGChannelsData'},'stable');
    for i = 1:numel(dfs)
        if strcmpi(erase(string(dfs{i}),"ChannelsData"),string(grpName))
            nf = strrep(dfs{i},'Data','Name');
            if ~isfield(D,nf), continue; end
            idx = find(strcmpi(string(D.(nf)),chName),1);
            if isempty(idx), continue; end
            x = D.(dfs{i})(:,idx); return;
        end
    end
end

% ---- Gamma validation — loop only over near-IIS SOs ----
function so_valid_mask = gamma_validate_SOs_pm1s( ...
    SO,iis_times,D,Fs,SOS_GM,G_GM,win_sec,apply_flag)
    n_so=height(SO);
    so_valid_mask=true(n_so,1);
    if ~apply_flag||n_so==0||isempty(fieldnames(D)), return; end
    so_trough_t=double(SO.Trough_Time_sec);
    iis_vec    =double(iis_times(:))';
    CHUNK=5000; near_mask=false(n_so,1);
    for c_start=1:CHUNK:n_so
        c_end=min(c_start+CHUNK-1,n_so);
        dt_chunk=bsxfun(@minus,so_trough_t(c_start:c_end),iis_vec);
        near_mask(c_start:c_end)=any(abs(dt_chunk)<=win_sec,2);
    end
    if ~any(near_mask), return; end
    assert(ismember('ZeroCross_Time_sec',SO.Properties.VariableNames), ...
        'SO table lacks ZeroCross_Time_sec: rerun S02 and S04.');
    so_start=double(SO.Start_Time_sec); so_zc=double(SO.ZeroCross_Time_sec); so_end=double(SO.End_Time_sec);
    cache=containers.Map('KeyType','char','ValueType','any');
    for i=1:n_so
        if ~near_mask(i), continue; end
        key=[char(string(SO.GroupName(i))) '::' char(string(SO.ChannelName(i)))];
        if ~isKey(cache,key)
            x=extract_channel_signal(D,char(string(SO.GroupName(i))),char(string(SO.ChannelName(i))));
            if isempty(x), cache(key)=[];
            else
                x=double(x(:)); x(~isfinite(x))=0;
                x_g=filtfilt(SOS_GM,G_GM,x);
                cache(key)=[0; cumsum(x_g.^2)];   % cumulative gamma power
            end
        end
        gp_cs=cache(key); if isempty(gp_cs), continue; end
        % up-state vs down-state half-wave (Methods 2.3)
        if ~so_gamma_valid(gp_cs,so_start(i),so_zc(i),so_end(i),Fs), so_valid_mask(i)=false; end
    end
    n_rej=sum(~so_valid_mask&near_mask);
    fprintf('    GV(+-%.1gs) [SOZ]: %d checked, %d rejected (%.1f%%)\n', ...
        win_sec,sum(near_mask),n_rej,100*n_rej/max(sum(near_mask),1));
end

% ---- Rayleigh test ----
function [masses,idx_cells] = find_clusters_mass_B(sig_mask,weight_vals)
    masses=[]; idx_cells={};
    if ~any(sig_mask), return; end
    d=diff([0;sig_mask(:);0]);
    starts=find(d==1); ends=find(d==-1)-1;
    masses=zeros(1,numel(starts));
    for c=1:numel(starts)
        idx=starts(c):ends(c);
        masses(c)=sum(weight_vals(idx),'omitnan');
        idx_cells{c}=idx;
    end
end

% ---- Group histogram stats ----
% convert hist_rows_all to a flat struct array once, then use
%        vectorised logical indexing instead of a per-row cell scan.
function group_rows = compute_hist_group_stats_cat( ...
    hist_rows_all,catName,gv,stages_all,windows_sec,alpha,nperm, ...
    min_ctrl,stage_labels)
    group_rows={};
    if isempty(hist_rows_all), return; end

    % Build flat arrays once for fast indexing
    nR       = numel(hist_rows_all);
    nucleus  = cell(nR,1);
    gv_filt  = cell(nR,1);
    stage_v  = zeros(nR,1);
    win_v    = zeros(nR,1);
    nctrl_v  = zeros(nR,1);
    for ri = 1:nR
        r = hist_rows_all{ri};
        nucleus{ri}  = r.Nucleus;
        gv_filt{ri}  = r.GV_Filter;
        stage_v(ri)  = r.Stage;
        win_v(ri)    = r.Window_sec;
        nctrl_v(ri)  = r.N_CtrlWin;
    end
    is_cat_vec = strcmp(nucleus, catName);
    is_gv_vec  = strcmp(gv_filt, gv);

    for si=1:numel(stages_all)
        st=stages_all(si);
        for wi=1:numel(windows_sec)
            W=windows_sec(wi);
            sel = is_cat_vec & is_gv_vec & ...
                  (stage_v==st) & (win_v==W) & (nctrl_v>=min_ctrl);
            if ~any(sel), continue; end
            sel_idx = find(sel);
            nSel    = numel(sel_idx);
            r0      = hist_rows_all{sel_idx(1)};
            centers = r0.BinCenters;
            obs_mat  = zeros(nSel, numel(centers));
            ctrl_mat = zeros(nSel, numel(centers));
            for k = 1:nSel
                r = hist_rows_all{sel_idx(k)};
                obs_mat(k,:)  = r.OccProb_obs(:)';
                ctrl_mat(k,:) = r.OccProb_ctrl(:)';
            end
            new_rows = run_cluster_perm( ...
                obs_mat,ctrl_mat,centers,catName,gv,st,W,alpha,nperm,stage_labels);
            for k=1:numel(new_rows)
                r=new_rows{k};
                r.Category=r.Nucleus; r=rmfield(r,'Nucleus');
                new_rows{k}=r;
            end
            fprintf('      %-22s | %-12s | %-5s : nUnits=%d\n', ...
                catName,gv,stage_labels(st),nSel);
            group_rows = [group_rows, new_rows]; %#ok<AGROW>
        end
    end
end

% ---- Shared cluster-permutation engine ---- (unchanged)
function group_rows = run_cluster_perm( ...
    obs_mat,ctrl_mat,centers,label,gv,st,W,alpha,nperm,stage_labels)
    group_rows={};
    diff_mat=obs_mat-ctrl_mat;
    nUnits=size(diff_mat,1); nBins=size(diff_mat,2);
    mean_obs =mean(obs_mat, 1,'omitnan')';
    mean_ctrl=mean(ctrl_mat,1,'omitnan')';
    if nUnits>=2
        sem_obs  = std(obs_mat, 0,1,'omitnan')'/sqrt(nUnits);
        sem_ctrl = std(ctrl_mat,0,1,'omitnan')'/sqrt(nUnits);
        d_mean   = mean(diff_mat,1,'omitnan')';
        d_std    = std(diff_mat, 0,1,'omitnan')';
        n_valid  = sum(isfinite(diff_mat),1)';
        t_obs    = d_mean./(d_std./sqrt(n_valid));
        t_obs(n_valid<2)=NaN;
        p_bin    = 2*(1-tcdf(abs(t_obs),max(n_valid-1,1)));
        p_bin(~isfinite(t_obs))=1;
        t_thr    = tinv(1-alpha/2,nUnits-1);
        sig_obs  = isfinite(t_obs)&(abs(t_obs)>t_thr);
        [obs_mass,obs_idx] = find_clusters_mass_B(sig_obs,abs(t_obs));
        clust_p  = ones(nBins,1);
        if ~isempty(obs_mass)
            null_max=zeros(nperm,1);
            for k=1:nperm
                sgn=sign(randn(nUnits,1));
                dm=diff_mat.*sgn;
                dm_m=mean(dm,1,'omitnan')'; dm_s=std(dm,0,1,'omitnan')';
                nv=sum(isfinite(dm),1)';
                t_p=dm_m./(dm_s./sqrt(max(nv,1))); t_p(nv<2)=NaN;
                sig_k=isfinite(t_p)&(abs(t_p)>t_thr);
                ms=find_clusters_mass_B(sig_k,abs(t_p));
                if ~isempty(ms), null_max(k)=max(ms); end
            end
            for c=1:numel(obs_mass)
                clust_p(obs_idx{c})=mean(null_max>=obs_mass(c));
            end
        end
    else
        sem_obs  = zeros(nBins,1); sem_ctrl = zeros(nBins,1);
        t_obs    = nan(nBins,1);   p_bin    = ones(nBins,1);
        clust_p  = ones(nBins,1);
    end
    for b=1:nBins
        row=struct('Nucleus',label,'GV_Filter',gv,'Stage',st, ...
            'StageLbl',stage_labels(st),'Window_sec',W, ...
            'BinCenter_s',centers(b),'N_Units',nUnits, ...
            'Mean_obs',mean_obs(b),'SEM_obs',sem_obs(b), ...
            'Mean_ctrl',mean_ctrl(b),'SEM_ctrl',sem_ctrl(b), ...
            'T_stat',t_obs(b),'P_val',p_bin(b), ...
            'ClustP',clust_p(b),'Sig',double(clust_p(b)<alpha));
        group_rows{end+1}=row; %#ok<AGROW>
    end
end

% ---- Group phase stats ----
% same flat-array approach for the phase cell array.
function group_rows = compute_phase_group_stats_cat( ...
    phase_rows_all,catName,gv,stages_all,windows_sec,stage_labels)
    group_rows={};
    if isempty(phase_rows_all), return; end

    % Build flat arrays once
    nR       = numel(phase_rows_all);
    nucleus  = cell(nR,1);
    gv_filt  = cell(nR,1);
    stage_v  = zeros(nR,1);
    win_v    = zeros(nR,1);
    pref_v   = zeros(nR,1);
    mvl_v    = zeros(nR,1);
    nph_v    = zeros(nR,1);
    for ri = 1:nR
        r = phase_rows_all{ri};
        nucleus{ri} = r.Nucleus;
        gv_filt{ri} = r.GV_Filter;
        stage_v(ri) = r.Stage;
        win_v(ri)   = r.Window_sec;
        pref_v(ri)  = r.PreferredPhase_rad;
        mvl_v(ri)   = r.MVL;
        nph_v(ri)   = r.N_Phases;
    end
    is_cat_vec = strcmp(nucleus, catName);
    is_gv_vec  = strcmp(gv_filt, gv);

    for si=1:numel(stages_all)
        st=stages_all(si);
        for wi=1:numel(windows_sec)
            W=windows_sec(wi);
            sel = is_cat_vec & is_gv_vec & (stage_v==st) & (win_v==W);
            if ~any(sel), continue; end
            pref  = pref_v(sel);
            mvls  = mvl_v(sel);
            n_ph  = nph_v(sel);
            n_u   = sum(sel);
            if n_u>=3, [grp_mvl,grp_pref,grp_p,grp_z]=rayleigh_test(pref);
            else,      [grp_mvl,grp_pref]=rayleigh_test(pref); grp_p=NaN; grp_z=NaN; end
            row=struct('Category',catName,'GV_Filter',gv,'Stage',st, ...
                'StageLbl',stage_labels(st),'Window_sec',W,'N_Units',n_u, ...
                'N_Phases_Total',sum(n_ph), ...
                'Mean_MVL',mean(mvls,'omitnan'), ...
                'SEM_MVL', std(mvls,'omitnan')/sqrt(n_u), ...
                'Group_MVL',grp_mvl, ...
                'MeanDirection_rad',grp_pref, ...
                'MeanDirection_deg',rad2deg(grp_pref), ...
                'CircSEM_rad',circ_sem(pref(:)), ...
                'Group_RayleighZ',grp_z,'Group_RayleighP',grp_p);
            group_rows{end+1}=row; %#ok<AGROW>
        end
    end
end

% ---- FDR (Benjamini-Hochberg) ----
function write_csv_safe_B(T,dir_path,filename)
    if isempty(T)||~istable(T)||height(T)==0, return; end
    keep=true(1,width(T));
    for c=1:width(T)
        v=T.(T.Properties.VariableNames{c});
        if isnumeric(v)&&size(v,2)>1, keep(c)=false; end
    end
    writetable(T(:,keep),fullfile(dir_path,filename));
    fprintf('    CSV: %s\n',filename);
end

% ---- Row relabelling helpers ---- (unchanged)
function rows = build_peak_rows(hist_group_rows,catName,catLabel,gv,stage_order,stage_labels)
    rows={};
    if isempty(hist_group_rows), return; end
    T=struct2table(vertcat(hist_group_rows{:}));
    for si=1:numel(stage_order)
        st=stage_order(si);
        subT=T(T.Stage==st,:);
        if isempty(subT)||height(subT)==0
            rows{end+1}=struct('SOZCategory',catLabel,'GV_Filter',gv, ...
                'Stage',st,'StageLbl',stage_labels(st),'Window_sec',NaN, ...
                'N_Units',0,'PeakIISExcess_pct',NaN,'PeakBinCenter_s',NaN, ...
                'MeanObsIIS_pct_atPeak',NaN,'MeanCtrlIIS_pct_atPeak',NaN, ...
                'ClusterP_atPeak',NaN,'Sig_atPeak',NaN); %#ok<AGROW>
            continue;
        end
        for W=unique(subT.Window_sec)'
            wT=subT(subT.Window_sec==W,:);
            excess=wT.Mean_obs-wT.Mean_ctrl;
            [pk,ix]=max(excess,[],'omitnan');
            if ~isfinite(pk)
                rows{end+1}=struct('SOZCategory',catLabel,'GV_Filter',gv, ...
                    'Stage',st,'StageLbl',stage_labels(st),'Window_sec',W, ...
                    'N_Units',0,'PeakIISExcess_pct',NaN,'PeakBinCenter_s',NaN, ...
                    'MeanObsIIS_pct_atPeak',NaN,'MeanCtrlIIS_pct_atPeak',NaN, ...
                    'ClusterP_atPeak',NaN,'Sig_atPeak',NaN); %#ok<AGROW>
                continue;
            end
            rows{end+1}=struct('SOZCategory',catLabel,'GV_Filter',gv, ...
                'Stage',st,'StageLbl',stage_labels(st),'Window_sec',W, ...
                'N_Units',wT.N_Units(ix),'PeakIISExcess_pct',pk, ...
                'PeakBinCenter_s',wT.BinCenter_s(ix), ...
                'MeanObsIIS_pct_atPeak',wT.Mean_obs(ix), ...
                'MeanCtrlIIS_pct_atPeak',wT.Mean_ctrl(ix), ...
                'ClusterP_atPeak',wT.ClustP(ix),'Sig_atPeak',wT.Sig(ix)); %#ok<AGROW>
        end
    end
end

function rows = build_rayleigh_rows(phase_group_rows,~,catLabel,gv,stage_order,stage_labels)
    rows={};
    if isempty(phase_group_rows), return; end
    T=struct2table(vertcat(phase_group_rows{:}));
    for si=1:numel(stage_order)
        st=stage_order(si); subT=T(T.Stage==st,:);
        if isempty(subT)||height(subT)==0
            rows{end+1}=struct('SOZCategory',catLabel,'GV_Filter',gv, ...
                'Stage',st,'StageLbl',stage_labels(st),'Window_sec',NaN, ...
                'N_Units',0,'N_Phases_Total',0,'Rayleigh_MVL',NaN, ...
                'Rayleigh_Z',NaN,'Rayleigh_P',NaN,'MeanDirection_deg',NaN, ...
                'Mean_MVL_contacts',NaN,'SEM_MVL_contacts',NaN); %#ok<AGROW>
            continue;
        end
        for W=unique(subT.Window_sec)'
            wT=subT(subT.Window_sec==W,:);
            for ri=1:height(wT)
                rows{end+1}=struct('SOZCategory',catLabel,'GV_Filter',gv, ...
                    'Stage',st,'StageLbl',stage_labels(st),'Window_sec',W, ...
                    'N_Units',wT.N_Units(ri),'N_Phases_Total',wT.N_Phases_Total(ri), ...
                    'Rayleigh_MVL',wT.Group_MVL(ri), ...
                    'Rayleigh_Z',wT.Group_RayleighZ(ri), ...
                    'Rayleigh_P',wT.Group_RayleighP(ri), ...
                    'MeanDirection_deg',wT.MeanDirection_deg(ri), ...
                    'Mean_MVL_contacts',wT.Mean_MVL(ri), ...
                    'SEM_MVL_contacts',wT.SEM_MVL(ri)); %#ok<AGROW>
            end
        end
    end
end

%% ---- FIGURE FUNCTIONS ----

function save_fig_dual(fig, emf_path, png_path, dpi)
    set(fig,'Renderer','painters');
    exportgraphics(fig, emf_path, 'ContentType','vector','Resolution',dpi);
    exportgraphics(fig, png_path,                        'Resolution',dpi);
    fprintf('    Fig: %s (.emf + .png)\n', png_path);
    close(fig);
end

% ---- Histogram figure ----
% convert hist_group_rows to a table once before the stage loop,
%        then use table logical indexing per panel instead of re-scanning
%        the full cell array for every subplot.
function plot_hist_category(hist_group_rows,catName,catLabel,gv, ...
    stages_all,windows_sec,stage_labels,cat_color,out_dir,dpi,BIN_SEC,fig_font) %#ok<INUSL>
    stage_order=[2,3,23,0]; stage_names={'N2','N3','NREM','Wake'};

    % one-time conversion
    if isempty(hist_group_rows), return; end
    T_all = struct2table(vertcat(hist_group_rows{:}));

    for wi=1:numel(windows_sec)
        W=windows_sec(wi);
        fig=figure('Color','w','Units','pixels','Position',[50 50 1200 300]);
        set(fig,'Renderer','painters');
        for iso=1:4
            st=stage_order(iso); ax=subplot(1,4,iso);
            % index into table instead of scanning cell array
            T2 = T_all(T_all.Stage==st & T_all.Window_sec==W, :);
            if isempty(T2)||height(T2)==0
                title(ax,sprintf('%s | %s\n(no data)',catLabel,stage_names{iso}), ...
                    'FontSize',8,'Interpreter','none'); continue;
            end
            obs=T2.Mean_obs; ctrl=T2.Mean_ctrl; sem=T2.SEM_obs;
            ctrs=T2.BinCenter_s; sig=T2.Sig>0;
            hold(ax,'on');
            fill(ax,[ctrs;flipud(ctrs)],[obs-sem;flipud(obs+sem)],cat_color, ...
                'FaceAlpha',0.2,'EdgeColor','none');
            plot(ax,ctrs,obs, 'Color',cat_color,    'LineWidth',1.8);
            plot(ax,ctrs,ctrl,'Color',cat_color*0.5,'LineWidth',1.0,'LineStyle','--');
            xline(ax,0,'--k','LineWidth',0.8,'Alpha',0.4);
            if any(sig)
                scatter(ax,ctrs(sig),max(obs)+max(obs)*0.08+zeros(sum(sig),1), ...
                    12,'v','filled','MarkerFaceColor',cat_color*0.6,'MarkerEdgeColor','none');
            end
            hold(ax,'off');
            excess=obs-ctrl; [pk,ix]=max(excess,[],'omitnan');
            if isfinite(pk)
                pv=T2.ClustP(ix);
                if pv<0.001, ps='p<0.001'; elseif pv<0.05, ps=sprintf('p=%.3f',pv);
                else, ps=sprintf('p=%.2f (ns)',pv); end
                title(ax,sprintf('%s | %s\nPeak: %.2f%% at %.3fs  %s', ...
                    catLabel,stage_names{iso},pk,ctrs(ix),ps),'FontSize',7,'Interpreter','none');
            else
                title(ax,sprintf('%s | %s',catLabel,stage_names{iso}),'FontSize',8,'Interpreter','none');
            end
            xlim(ax,[-W W]); xlabel(ax,'Time re SO trough (s)','FontSize',7);
            ylabel(ax,'IIS prob (%)','FontSize',7);
            set(ax,'FontSize',7,'FontName',fig_font,'Box','on');
        end
        sgtitle(fig,sprintf('%s — Peri-event histogram (%s)',catLabel,gv), ...
            'FontWeight','bold','FontSize',11,'FontName',fig_font);
        base=sprintf('Hist_%s_%s',catName,gv);
        save_fig_dual(fig, fullfile(out_dir,[base '.emf']), ...
                           fullfile(out_dir,[base '.png']), dpi);
    end
end

% ---- Phase figure ---- (unchanged logic)
function plot_phase_category(phase_rows_all,phase_group_rows,catName,catLabel,gv, ...
    stages_all,windows_sec,n_phase_bins,stage_labels,cat_color,out_dir,dpi,fig_font) %#ok<INUSD>
    stage_order=[2,3,23,0]; stage_names={'N2','N3','NREM','Wake'};
    for wi=1:numel(windows_sec)
        W=windows_sec(wi);
        fig=figure('Color','w','Units','pixels','Position',[50 50 1000 280]);
        set(fig,'Renderer','painters');
        for iso=1:4
            st=stage_order(iso);
            phases_all=[];
            for ri=1:numel(phase_rows_all)
                r=phase_rows_all{ri};
                is_cat=(isfield(r,'Nucleus') &&strcmp(r.Nucleus, catName))|| ...
                       (isfield(r,'Category')&&strcmp(r.Category,catName));
                if is_cat&&strcmp(r.GV_Filter,gv)&&r.Stage==st&&r.Window_sec==W
                    phases_all(end+1)=r.PreferredPhase_rad; %#ok<AGROW>
                end
            end
            ax_tmp=subplot(1,4,iso); pos=ax_tmp.Position; delete(ax_tmp);
            pax=polaraxes('Parent',fig,'Position',pos);
            if numel(phases_all)<3
                title(pax,sprintf('%s | %s\n(no data)',catLabel,stage_names{iso}), ...
                    'FontSize',7,'Interpreter','none'); continue;
            end
            polarhistogram(pax,phases_all,n_phase_bins, ...
                'FaceColor',cat_color,'EdgeColor',cat_color*0.7,'FaceAlpha',0.75);
            grp_p=NaN; grp_mvl=NaN; grp_dir=NaN;
            for ri=1:numel(phase_group_rows)
                r=phase_group_rows{ri};
                if r.Stage==st&&r.Window_sec==W
                    grp_p=r.Group_RayleighP; grp_mvl=r.Group_MVL; grp_dir=r.MeanDirection_deg;
                end
            end
            if ~isnan(grp_mvl)
                if isnan(grp_p), ps='n/a'; elseif grp_p<0.001, ps='p<0.001';
                else, ps=sprintf('p=%.3f',grp_p); end
                title(pax,sprintf('%s|%s\nMVL=%.3f Dir=%.0f° %s', ...
                    catLabel,stage_names{iso},grp_mvl,grp_dir,ps),'FontSize',6.5,'Interpreter','none');
            end
            set(pax,'FontSize',7,'FontName',fig_font);
        end
        sgtitle(fig,sprintf('%s — Phase locking (%s)',catLabel,gv), ...
            'FontWeight','bold','FontSize',11,'FontName',fig_font);
        base=sprintf('Phase_%s_%s',catName,gv);
        save_fig_dual(fig, fullfile(out_dir,[base '.emf']), ...
                           fullfile(out_dir,[base '.png']), dpi);
    end
end
% ---- Event-free control epochs ----
