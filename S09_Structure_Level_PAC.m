%% S09_Structure_Level_PAC.m
% =========================================================================
% Step 9 of 10 - Pre-onset PAC in thalamic nuclei and SOZ categories, and
% the statistics of all PAC analyses
%
% WHAT IT DOES (reads the per-SO PAC tables of S08)
%   Part A  Thalamic nuclei: per recording day and nucleus, Welch t-test
%           (permissive vs non-permissive SOs) for every PAC pair,
%           Benjamini-Hochberg FDR across all tests of a state; heat maps of
%           mean t per nucleus x pair. A nucleus meets the consistency
%           criterion when >= 30% of its analysable recording days have at
%           least one FDR-significant pair.
%   Part B  The same for the three SOZ anatomical categories (contacts
%           assigned via cfg.files.soz_category_map).
%   Part C  Statistics reported in the text: origin-level tests with t, df,
%           p, FDR q and Cohen's d; structure-level summaries (analysable
%           days, patients, days meeting the criterion, FDR-significant
%           tests, effect sizes); sensitivity of the 30% criterion
%           (10-60%); permutation null of the criterion (class labels
%           shuffled within units); mean duration of the pre-onset window.
%
% MANUSCRIPT  Methods 2.7; Results 3.5; Figure 7; Supplementary Figure S13
%
% INPUT   cfg.dirs.analysis/PreOnset_PAC (S08), cfg.dirs.tables (S04),
%         cfg.files.soz_category_map
% OUTPUT  cfg.dirs.analysis/Structure_level_PAC/{Thalamic_nuclei,
%         SOZ_categories, Statistics}/
% REQUIRES  MATLAB R2021a or later, Statistics and Machine Learning Toolbox
% =========================================================================

cfg = config_study();
set(groot, 'defaultTextFontName', cfg.fig.font, 'defaultAxesFontName', cfg.fig.font, 'defaultLegendFontName', cfg.fig.font);

thalamic_nuclei_pac(cfg);   % Part A
soz_category_pac(cfg);      % Part B
pac_statistics(cfg);        % Part C

%% =======================================================================
%% Analysis steps
%% =======================================================================

function thalamic_nuclei_pac(cfg)
    %% ============================= CONFIG ====================================
    PAC_RESULTS = fullfile(cfg.dirs.analysis, 'PreOnset_PAC');   % S08 output
    MASTER_DIR    = cfg.dirs.tables;
    OUT_DIR       = fullfile(cfg.dirs.analysis, 'Structure_level_PAC', 'Thalamic_nuclei');

    % --- Analysis scope ---
    ORIGIN        = 'Thal';
    % Populations to run: {results-field, label}. AllSO = all detected SOs;
    % GVfiltered2 = gamma-validated (±1 s) population used in the manuscript.
    POPULATIONS   = {{'perSO_allSO','AllSO'}, {'perSO_gvf2','GVfiltered2'}};
    % Stages to plot/store. 0=Wake, 2=N2, 3=N3, 23=NREM(N2+N3 pooled).
    % FDR is applied independently within each stage (per origin x stage family),
    % matching the StructureLevel compute engine.
    STAGES        = [0, 2, 3, 23];
    STAGE_NAMES   = {'Wake','N2','N3','NREM'};

    % Color-axis mode across the 4 stage panels:
    %   'perstage' = each heatmap symmetric about its own max |t| (preserves the
    %                already-approved Wake look)
    %   'shared'   = one symmetric clim shared by all stages (better cross-stage
    %                comparison; Wake's range may change)
    CLIM_MODE     = 'perstage';

    % --- Statistics ---
    MIN_PER_CLASS = 5;     % min SOs per class (permissive/non-permissive) per nucleus-session
    PCT_THRESH    = 30;    % nucleus "consistent" if >=30% of tested sessions are FDR-significant
    KEY_SCALE     = 1e6;   % trough-key precision for the label join (microsecond)
    FEATURE_PREFIX= 'FeatB_PAC_';

    % --- Nucleus handling (group names as in the event tables) ---
    % Hard-exclude hemisphere-split VPL variants; keep the unsplit "VPL".
    NUCLEI_HARD_EXCLUDE = {'LVPL','RVPL'};
    % Row order (M-row 1 = BOTTOM of the heatmap, YDir normal) to match Figure 6.
    % Any nucleus present in data but not listed is appended at the top.
    NUCLEI_ORDER  = {'PuL','PuM','CM','PuA','VPL','Pf','VL','ANT','CL','MD','VA'};

    % --- Plot appearance (matched to the manuscript Figure 6) ---
    FIG_POS       = [120 120 1400 500];
    FIG_FONT      = 'Times New Roman';
    YFONT         = 12;
    XFONT         = 12;
    TITLE_FONT    = 12;
    STAR_FONT     = 13;
    STAR_COLOR    = 'w';            % Figure 6 uses WHITE asterisks
    CMAP          = parula(256);
    CBAR_LABEL    = 'Mean t-value  (permissive vs non-permissive)';
    EXPORT_DPI    = 300;

    if ~exist(OUT_DIR,'dir'), mkdir(OUT_DIR); end

    %% =================== CANONICAL PAC FEATURE ORDER =========================
    % 15 phase->amplitude pairs in manuscript order (delta/theta/alpha phase).
    [FEATS, FEAT_LABELS] = canonical_pac_features();   % columns of the heatmap
    nFeat = numel(FEATS);

    %% =================== STEP 1: TROUGH-KEY -> GroupName MAP =================
    % Population-independent: recover GroupName for each SO from the master
    % SO_Thal tables via {Subject, Session, TroughKey}. Built ONCE, reused by
    % every population.
    fprintf('[%s] Building trough-key -> GroupName map from master tables...\n', datestr(now,'HH:MM:SS'));
    mfiles = dir(fullfile(MASTER_DIR, 'session_master_Sub*_*.mat'));
    assert(~isempty(mfiles), 'No master files found in %s', MASTER_DIR);

    key2grp = containers.Map('KeyType','char','ValueType','char');
    ambKeys = containers.Map('KeyType','char','ValueType','logical');   % keys on >1 nucleus
    for k = 1:numel(mfiles)
        M = load(fullfile(mfiles(k).folder, mfiles(k).name), 'meta','SO_Thal');
        if ~isfield(M,'meta') || isempty(M.meta) || ~isfield(M,'SO_Thal'), continue; end
        SO = M.SO_Thal;
        if ~istable(SO) || height(SO)==0, continue; end
        if ~all(ismember({'Trough_Time_sec','GroupName'}, SO.Properties.VariableNames)), continue; end

        subj = string(M.meta.Subject(1));
        sess = string(M.meta.DateTag(1));
        TK   = int64(round(double(SO.Trough_Time_sec) * KEY_SCALE));
        grp  = string(SO.GroupName);
        for r = 1:height(SO)
            kk = sprintf('%s|%s|%d', subj, sess, TK(r));
            if ~isKey(key2grp, kk)
                key2grp(kk) = char(grp(r));
            elseif ~strcmp(key2grp(kk), char(grp(r)))
                ambKeys(kk) = true;       % same trough time in two nuclei: ambiguous
            end
        end
    end
    if ambKeys.Count > 0, remove(key2grp, keys(ambKeys)); end   % ambiguous keys dropped
    fprintf('  map entries: %d (ambiguous keys dropped: %d)\n', key2grp.Count, ambKeys.Count);

    %% =================== POPULATION LOOP ====================================
    csv_rows = {};   % combined CSV rows across ALL populations x stages
    matPath  = fullfile(PAC_RESULTS, ORIGIN, sprintf('results_permissiveSO_%s.mat', ORIGIN));
    assert(isfile(matPath), 'Missing results file:\n  %s', matPath);

    for pop_i = 1:numel(POPULATIONS)
        POP_FIELD = POPULATIONS{pop_i}{1};
        POP_LABEL = POPULATIONS{pop_i}{2};
        fprintf('\n================ POPULATION: %s (%s) ================\n', POP_LABEL, POP_FIELD);

        %% ---- Load perSO population ----
        S = load(matPath, POP_FIELD);
        if ~isfield(S, POP_FIELD) || ~istable(S.(POP_FIELD)) || height(S.(POP_FIELD))==0
            fprintf('  [SKIP] %s missing/empty in results file.\n', POP_FIELD);
            continue;
        end
        T = S.(POP_FIELD);

        % Normalise key columns (S08 names: Subject, DateTag, Stage,
        % Permissive_Label, SO_TroughTimeSec, FeatB_PAC_*).
        if ~ismember('Session', T.Properties.VariableNames)
            if ismember('DateTag', T.Properties.VariableNames)
                T.Session = T.DateTag;
            else
                error('No Session/DateTag column in perSO table.');
            end
        end
        if ~ismember('Label', T.Properties.VariableNames)
            assert(ismember('Permissive_Label', T.Properties.VariableNames), 'No label column.');
            T.Label = T.Permissive_Label;
        end
        assert(ismember('SO_TroughTimeSec', T.Properties.VariableNames), 'SO_TroughTimeSec missing.');

        T.Subject = string(T.Subject);
        T.Session = string(T.Session);
        T.Stage   = double(T.Stage);
        T.Label   = double(T.Label);
        T.SO_TroughTimeSec = double(T.SO_TroughTimeSec);
        T.TroughKey = int64(round(T.SO_TroughTimeSec * KEY_SCALE));
        fprintf('  rows loaded: %d\n', height(T));

        %% ---- Join GroupName onto perSO ----
        grpCol = strings(height(T),1);
        for i = 1:height(T)
            kk = sprintf('%s|%s|%d', T.Subject(i), T.Session(i), T.TroughKey(i));
            if isKey(key2grp, kk), grpCol(i) = string(key2grp(kk)); end
        end
        T.GroupName = grpCol;
        T.Session = T.Subject + "|" + T.Session;   % recording day = patient + recording

        nMatched = sum(T.GroupName ~= "");
        fprintf('  matched %d / %d rows (%.2f%%)\n', nMatched, height(T), 100*nMatched/max(height(T),1));
        T = T(T.GroupName ~= "", :);
        if height(T)==0, fprintf('  [SKIP] no rows after GroupName join.\n'); continue; end

        % Clean nucleus label (strip iEEG) and drop hard-excluded variants.
        T.Nucleus = erase(T.GroupName, "iEEG");
        T = T(~ismember(T.Nucleus, string(NUCLEI_HARD_EXCLUDE)), :);

        %% ============== PER-STAGE STATS / MATRIX (this population) ===========
        % Compute everything per stage first (own FDR family), store results, then
        % plot. This lets us (a) share a common nucleus row order across all stage
        % panels and (b) optionally share one color axis.

        nStage   = numel(STAGES);
        Mall     = cell(nStage,1);   % t-stat matrix per stage
        Starall  = cell(nStage,1);   % star mask per stage

        % First pass: build the union of nuclei present across ALL stages, ordered by
        % NUCLEI_ORDER, so every stage panel shares the same rows in the same order.
        nuclei_all = strings(0,1);
        R_by_stage = cell(nStage,1);
    for s = 1:nStage
        st = STAGES(s);
        if st == 23
            Ts = T(ismember(T.Stage,[2 3]), :);
        else
            Ts = T(T.Stage == st, :);
        end
        if height(Ts) == 0
            fprintf('  [%s] no rows — stage skipped in stats.\n', STAGE_NAMES{s});
            R_by_stage{s} = table();
            continue;
        end

        featCols = intersect(FEATS, string(Ts.Properties.VariableNames), 'stable');
        assert(~isempty(featCols), 'No canonical PAC feature columns present in the table.');

        units = unique(Ts(:, {'Session','Nucleus'}), 'rows');
        local = {};
        for u = 1:height(units)
            Tc = Ts(Ts.Session==units.Session(u) & Ts.Nucleus==units.Nucleus(u), :);
            y  = double(Tc.Label);
            if sum(y==1) < MIN_PER_CLASS || sum(y==0) < MIN_PER_CLASS, continue; end

            for f = 1:numel(featCols)
                x  = Tc.(char(featCols(f)));
                xp = x(y==1); xp = xp(isfinite(xp));
                xn = x(y==0); xn = xn(isfinite(xn));
                if numel(xp)<MIN_PER_CLASS || numel(xn)<MIN_PER_CLASS, continue; end

                [~,p,~,stt] = ttest2(xp, xn, 'Vartype','unequal');
                diffv = mean(xp,'omitnan') - mean(xn,'omitnan');
                sp = sqrt(((numel(xp)-1)*var(xp,'omitnan') + (numel(xn)-1)*var(xn,'omitnan')) / (numel(xp)+numel(xn)-2));
                d  = diffv / (sp + eps);

                local{end+1,1} = table( ...
                    string(units.Session(u)), string(units.Nucleus(u)), string(featCols(f)), ...
                    stt.tstat, p, d, numel(xp), numel(xn), ...
                    'VariableNames', {'Session','Nucleus','FeatureName','Tstat','Pvalue','CohensD','Nperm','Nnon'}); %#ok<AGROW>
            end
        end

        if isempty(local)
            fprintf('  [%s] no statistical rows (check MIN_PER_CLASS).\n', STAGE_NAMES{s});
            R_by_stage{s} = table();
            continue;
        end

        R = vertcat(local{:});
        R.Qvalue_FDR = bh_fdr(R.Pvalue);     % BH-FDR within this stage only
        R.IsFDR      = R.Qvalue_FDR < 0.05;
        R_by_stage{s} = R;
        nuclei_all = [nuclei_all; unique(R.Nucleus,'stable')]; %#ok<AGROW>
        fprintf('  [%s] tests: %d  |  FDR-significant: %d\n', STAGE_NAMES{s}, height(R), sum(R.IsFDR));
    end

    nuclei = order_nuclei(unique(nuclei_all,'stable'), NUCLEI_ORDER);  % shared row order
    nNuc   = numel(nuclei);
    if nNuc == 0
        fprintf('  [SKIP] no nuclei with computable stats in any stage for %s.\n', POP_LABEL);
        continue;
    end

    % Second pass: build the matrix + star mask + CSV rows per stage.
    for s = 1:nStage
        R = R_by_stage{s};
        M    = nan(nNuc, nFeat);
        Star = false(nNuc, nFeat);

        if ~isempty(R)
            for i = 1:nNuc
                Rc = R(R.Nucleus == nuclei(i), :);
                if isempty(Rc)
                    % still emit CSV rows so every stage x nucleus x feature is recorded
                    for j = 1:nFeat
                        csv_rows{end+1} = {STAGE_NAMES{s}, char(nuclei(i)), char(FEAT_LABELS(j)), ...
                            NaN, 0, 0, 0, false, false, POP_LABEL}; %#ok<AGROW>
                    end
                    continue;
                end

                sessList = unique(Rc.Session, 'stable');
                nSig = 0;
                for sj = 1:numel(sessList)
                    if any(Rc.IsFDR(Rc.Session == sessList(sj))), nSig = nSig + 1; end
                end
                pctSig    = 100 * nSig / max(numel(sessList),1);
                isPredict = pctSig >= PCT_THRESH;

                for j = 1:nFeat
                    rr = Rc(Rc.FeatureName == FEATS(j), :);
                    if ~isempty(rr)
                        tv = rr.Tstat(isfinite(rr.Tstat));
                        if ~isempty(tv), M(i,j) = mean(tv); end
                        Star(i,j) = isPredict && any(rr.IsFDR);
                    end
                    csv_rows{end+1} = {STAGE_NAMES{s}, char(nuclei(i)), char(FEAT_LABELS(j)), ...
                        M(i,j), numel(sessList), nSig, pctSig, isPredict, Star(i,j), POP_LABEL}; %#ok<AGROW>
                end
            end
        end

        Mall{s}    = M;
        Starall{s} = Star;
    end

    %% =================== STEP 7: PLOT EACH STAGE + SAVE ======================
    % Resolve color axis.
    if strcmpi(CLIM_MODE, 'shared')
        vmax = 0;
        for s = 1:nStage
            v = Mall{s}(isfinite(Mall{s}));
            if ~isempty(v), vmax = max(vmax, max(abs(v))); end
        end
        if vmax == 0 || ~isfinite(vmax), vmax = 1; end
        shared_clim = [-vmax vmax];
    end

    for s = 1:nStage
        M    = Mall{s};
        Star = Starall{s};
        if strcmpi(CLIM_MODE,'shared'), clim_vals = shared_clim; else, clim_vals = symmetric_clim(M); end

        fig = figure('Color','w','Units','pixels','Position',FIG_POS);
        set(fig,'Renderer','painters');
        ax = axes(fig);

        imagesc(ax, M, 'AlphaData', double(isfinite(M)));
        axis(ax,'tight'); set(ax,'YDir','normal','Color',[0.90 0.90 0.90]);
        colormap(ax, CMAP); caxis(ax, clim_vals);

        xticks(ax,1:nFeat); xticklabels(ax, FEAT_LABELS); ax.XAxis.TickLabelRotation = 55;
        yticks(ax,1:nNuc);  yticklabels(ax, nuclei);
        set(ax,'TickLabelInterpreter','tex','FontName',FIG_FONT,'FontSize',XFONT);
        try, ax.YAxis.FontSize = YFONT; catch, end

        xlabel(ax,'PAC feature (phase \rightarrow amplitude)','FontSize',XFONT,'Interpreter','tex');
        ylabel(ax,'Thalamic nuclei','FontSize',XFONT);
        title(ax, sprintf('Thalamus | %s | %s  —  nucleus-level PAC t-value  (FDR-corrected)', POP_LABEL, STAGE_NAMES{s}), ...
              'FontSize',TITLE_FONT,'FontName',FIG_FONT);

        hold(ax,'on');
        [rS,cS] = find(Star);
        for k = 1:numel(rS)
            text(ax, cS(k), rS(k), '*', 'HorizontalAlignment','center', ...
                'VerticalAlignment','middle','Color',STAR_COLOR,'FontWeight','bold','FontSize',STAR_FONT);
        end
        hold(ax,'off');

        cb = colorbar(ax); ylabel(cb, CBAR_LABEL, 'FontSize', 10, 'FontName', FIG_FONT);

        outBase = fullfile(OUT_DIR, sprintf('Thal_%s_%s_NucleusLevel_PAC_tstat_heatmap', POP_LABEL, STAGE_NAMES{s}));
        exportgraphics(fig, [outBase '.emf'], 'ContentType','vector','BackgroundColor','white','Resolution',EXPORT_DPI);
        exportgraphics(fig, [outBase '.png'], 'Resolution',EXPORT_DPI,'BackgroundColor','white');
        close(fig);
        fprintf('  Saved: %s.emf/.png  (clim=[%.3f %.3f])\n', outBase, clim_vals(1), clim_vals(2));
    end

    end % ===================== END POPULATION LOOP ============================

    %% =================== COMBINED CSV (ALL POPULATIONS x STAGES) =============
    csv_out = fullfile(OUT_DIR, 'Thal_AllPops_AllStages_NucleusLevel_PAC_tstat_summary.csv');
    fid = fopen(csv_out,'w');
    fprintf(fid,'Population,Stage,Nucleus,PACfeature,Mean_Tstat,N_sessions,N_sig_sessions,PctSigSessions,IsPredictive,IsStarred\n');
    for r = csv_rows
        row = r{1};
        if isnan(row{4}), tstr='NaN'; else, tstr=sprintf('%.4f',row{4}); end
        fprintf(fid,'%s,%s,%s,%s,%s,%d,%d,%.1f,%d,%d\n', ...
            row{10},row{1},row{2},row{3},tstr,row{5},row{6},row{7},row{8},row{9});
    end
    fclose(fid);
    fprintf('  Saved: %s\n', csv_out);
    fprintf('\nDONE Figure 6. Populations: %s  |  Stages: %s  |  clim mode=%s\n', ...
            strjoin(cellfun(@(c) c{2}, POPULATIONS, 'UniformOutput', false), ', '), ...
            strjoin(STAGE_NAMES,', '), CLIM_MODE);

    %% ============================ LOCAL FUNCTIONS ============================
end

function soz_category_pac(cfg)
    %% ============================= CONFIG ====================================
    PAC_RESULTS = fullfile(cfg.dirs.analysis, 'PreOnset_PAC');   % S08 output
    MASTER_DIR    = cfg.dirs.tables;
    % contact -> SOZ category table (columns ChannelName, SOZCategory)
    CAT_MAP_XLSX  = cfg.files.soz_category_map;
    OUT_DIR       = fullfile(cfg.dirs.analysis, 'Structure_level_PAC', 'SOZ_categories');

    % --- Analysis scope ---
    ORIGIN        = 'SOZ';
    % Populations to run: {results-field, label}. AllSO = all detected SOs;
    % GVfiltered2 = gamma-validated (±1 s) population used in the manuscript.
    POPULATIONS   = {{'perSO_allSO','AllSO'}, {'perSO_gvf2','GVfiltered2'}};
    % Stages to plot/store. 0=Wake, 2=N2, 3=N3, 23=NREM(N2+N3 pooled).
    % FDR is applied independently within each stage (per origin x stage family),
    % matching the ContactLevel compute engine.
    STAGES        = [0, 2, 3, 23];
    STAGE_NAMES   = {'Wake','N2','N3','NREM'};

    % Color-axis mode across the 4 stage panels:
    %   'perstage' = each heatmap symmetric about its own max |t| (preserves the
    %                already-approved Wake look)
    %   'shared'   = one symmetric clim shared by all stages (better cross-stage
    %                comparison; Wake's range may change)
    CLIM_MODE     = 'perstage';

    % --- Statistics ---
    MIN_PER_CLASS = 5;     % min SOs per class (permissive/non-permissive) per contact-session
    PCT_THRESH    = 30;    % category "consistent" if >=30% of tested sessions are FDR-significant
    KEY_SCALE     = 1e6;   % trough-key precision for the label join (microsecond)
    FEATURE_PREFIX= 'FeatB_PAC_';

    % --- Category handling (M-row 1 = BOTTOM, YDir normal) to match Figure S8 ---
    CATEGORIES    = {'MesialTemporal','TemporalNeocortical','Extratemporal'};
    CAT_LABELS    = {'Mesial Temporal','Temporal Neocortical','Extratemporal'};
    EXCLUDE_CATEGORIES = {'Other'};   % contacts outside the three SOZ categories

    % --- Plot appearance (matched to the manuscript Figure S8) ---
    FIG_POS       = [120 120 1100 340];
    FIG_FONT      = 'Times New Roman';
    YFONT         = 11;
    XFONT         = 11;
    TITLE_FONT    = 11;
    STAR_FONT     = 13;
    STAR_COLOR    = [0.85 0 0.85]; % Figure S8 uses MAGENTA asterisks
    CMAP          = parula(256);
    CBAR_LABEL    = 'Mean t-value  (permissive vs non-permissive)';
    EXPORT_DPI    = 300;

    if ~exist(OUT_DIR,'dir'), mkdir(OUT_DIR); end

    %% =================== CANONICAL PAC FEATURE ORDER =========================
    [FEATS, FEAT_LABELS] = canonical_pac_features();
    nFeat = numel(FEATS);

    %% =================== STEP 0: LOAD CATEGORY MAP ===========================
    fprintf('[%s] Loading SOZ category map...\n', datestr(now,'HH:MM:SS'));
    assert(isfile(CAT_MAP_XLSX), 'Category map not found:\n  %s', CAT_MAP_XLSX);
    catMap = readtable(CAT_MAP_XLSX, 'TextType','string');
    catMap.ChannelName = string(catMap.ChannelName);
    catMap.SOZCategory = string(catMap.SOZCategory);
    chan2cat = containers.Map('KeyType','char','ValueType','char');
    for i = 1:height(catMap)   % key = patient + channel (channel names can repeat across patients)
        ch = char(soz_subject_key(catMap.Subject(i)) + "::" + upper(strip(catMap.ChannelName(i))));
        if ~isKey(chan2cat, ch), chan2cat(ch) = char(catMap.SOZCategory(i)); end
    end
    fprintf('  %d channel->category entries.\n', chan2cat.Count);

    %% =================== STEP 1: TROUGH-KEY -> ChannelName MAP ===============
    % Population-independent: recover ChannelName for each SO from the master
    % SO_SOZ tables via {Subject, Session, TroughKey}. Built ONCE, reused by
    % every population.
    fprintf('[%s] Building trough-key -> ChannelName map from master tables...\n', datestr(now,'HH:MM:SS'));
    mfiles = dir(fullfile(MASTER_DIR, 'session_master_Sub*_*.mat'));
    assert(~isempty(mfiles), 'No master files found in %s', MASTER_DIR);

    key2chan = containers.Map('KeyType','char','ValueType','char');
    ambKeys  = containers.Map('KeyType','char','ValueType','logical');   % keys on >1 contact
    for k = 1:numel(mfiles)
        M = load(fullfile(mfiles(k).folder, mfiles(k).name), 'meta','SO_SOZ');
        if ~isfield(M,'meta') || isempty(M.meta) || ~isfield(M,'SO_SOZ'), continue; end
        SO = M.SO_SOZ;
        if ~istable(SO) || height(SO)==0, continue; end
        if ~all(ismember({'Trough_Time_sec','ChannelName'}, SO.Properties.VariableNames)), continue; end

        subj = string(M.meta.Subject(1));
        sess = string(M.meta.DateTag(1));
        TK   = int64(round(double(SO.Trough_Time_sec) * KEY_SCALE));
        ch   = string(SO.ChannelName);
        for r = 1:height(SO)
            kk = sprintf('%s|%s|%d', subj, sess, TK(r));
            if ~isKey(key2chan, kk), key2chan(kk) = char(ch(r));
            elseif ~strcmp(key2chan(kk), char(ch(r))), ambKeys(kk) = true; end   % ambiguous
        end
    end
    if ambKeys.Count > 0, remove(key2chan, keys(ambKeys)); end   % ambiguous keys dropped
    fprintf('  map entries: %d (ambiguous keys dropped: %d)\n', key2chan.Count, ambKeys.Count);

    %% =================== POPULATION LOOP ====================================
    csv_rows = {};   % combined CSV rows across ALL populations x stages
    matPath  = fullfile(PAC_RESULTS, ORIGIN, sprintf('results_permissiveSO_%s.mat', ORIGIN));
    assert(isfile(matPath), 'Missing results file:\n  %s', matPath);

    for pop_i = 1:numel(POPULATIONS)
        POP_FIELD = POPULATIONS{pop_i}{1};
        POP_LABEL = POPULATIONS{pop_i}{2};
        fprintf('\n================ POPULATION: %s (%s) ================\n', POP_LABEL, POP_FIELD);

        %% ---- Load perSO population ----
        S = load(matPath, POP_FIELD);
        if ~isfield(S, POP_FIELD) || ~istable(S.(POP_FIELD)) || height(S.(POP_FIELD))==0
            fprintf('  [SKIP] %s missing/empty in results file.\n', POP_FIELD);
            continue;
        end
        T = S.(POP_FIELD);

        if ~ismember('Session', T.Properties.VariableNames)
            if ismember('DateTag', T.Properties.VariableNames)
                T.Session = T.DateTag;
            else
                error('No Session/DateTag column in perSO table.');
            end
        end
        if ~ismember('Label', T.Properties.VariableNames)
            assert(ismember('Permissive_Label', T.Properties.VariableNames), 'No label column.');
            T.Label = T.Permissive_Label;
        end
        assert(ismember('SO_TroughTimeSec', T.Properties.VariableNames), 'SO_TroughTimeSec missing.');

        T.Subject = string(T.Subject);
        T.Session = string(T.Session);
        T.Stage   = double(T.Stage);
        T.Label   = double(T.Label);
        T.SO_TroughTimeSec = double(T.SO_TroughTimeSec);
        T.TroughKey = int64(round(T.SO_TroughTimeSec * KEY_SCALE));
        fprintf('  rows loaded: %d\n', height(T));

        %% ---- Join ChannelName onto perSO ----
        chanCol = strings(height(T),1);
        for i = 1:height(T)
            kk = sprintf('%s|%s|%d', T.Subject(i), T.Session(i), T.TroughKey(i));
            if isKey(key2chan, kk), chanCol(i) = string(key2chan(kk)); end
        end
        T.ChannelName = chanCol;
        T.Session = T.Subject + "|" + T.Session;   % recording day = patient + recording
        nMatched = sum(T.ChannelName ~= "");
        fprintf('  matched %d / %d rows (%.2f%%)\n', nMatched, height(T), 100*nMatched/max(height(T),1));
        T = T(T.ChannelName ~= "", :);
        if height(T)==0, fprintf('  [SKIP] no rows after ChannelName join.\n'); continue; end

    %% =================== PER-STAGE STATS / MAP / MATRIX (this population) =====
    % Per stage: contact-level stats (own FDR family) -> map contacts to category
    % -> build the 3-row category matrix. Results stored, then plotted below.
    nCat     = numel(CATEGORIES);
    nStage   = numel(STAGES);
    Mall     = cell(nStage,1);
    Starall  = cell(nStage,1);
    stageStats = cell(nStage,1);

    for s = 1:nStage
        st = STAGES(s);
        fprintf('[%s] Computing contact-level PAC stats (%s)...\n', datestr(now,'HH:MM:SS'), STAGE_NAMES{s});

        if st == 23
            Ts = T(ismember(T.Stage,[2 3]), :);
        else
            Ts = T(T.Stage == st, :);
        end

        M    = nan(nCat, nFeat);
        Star = false(nCat, nFeat);
        stageStats{s} = struct('nSess',zeros(nCat,1),'nSig',zeros(nCat,1), ...
                               'pct',zeros(nCat,1),'pred',false(nCat,1));

        if height(Ts) == 0
            fprintf('  [%s] no rows — stage skipped.\n', STAGE_NAMES{s});
        else
            featCols = intersect(FEATS, string(Ts.Properties.VariableNames), 'stable');
            assert(~isempty(featCols), 'No canonical PAC feature columns present in the table.');

            % ---- contact-level t-tests ----
            units = unique(Ts(:, {'Session','ChannelName'}), 'rows');
            local = {};
            for u = 1:height(units)
                Tc = Ts(Ts.Session==units.Session(u) & Ts.ChannelName==units.ChannelName(u), :);
                y  = double(Tc.Label);
                if sum(y==1) < MIN_PER_CLASS || sum(y==0) < MIN_PER_CLASS, continue; end

                for f = 1:numel(featCols)
                    x  = Tc.(char(featCols(f)));
                    xp = x(y==1); xp = xp(isfinite(xp));
                    xn = x(y==0); xn = xn(isfinite(xn));
                    if numel(xp)<MIN_PER_CLASS || numel(xn)<MIN_PER_CLASS, continue; end

                    [~,p,~,stt] = ttest2(xp, xn, 'Vartype','unequal');
                    diffv = mean(xp,'omitnan') - mean(xn,'omitnan');
                    sp = sqrt(((numel(xp)-1)*var(xp,'omitnan') + (numel(xn)-1)*var(xn,'omitnan')) / (numel(xp)+numel(xn)-2));
                    d  = diffv / (sp + eps);

                    local{end+1,1} = table( ...
                        string(units.Session(u)), string(units.ChannelName(u)), string(featCols(f)), ...
                        stt.tstat, p, d, numel(xp), numel(xn), ...
                        'VariableNames', {'Session','ChannelName','FeatureName','Tstat','Pvalue','CohensD','Nperm','Nnon'}); %#ok<AGROW>
                end
            end

            if isempty(local)
                fprintf('  [%s] no statistical rows (check MIN_PER_CLASS).\n', STAGE_NAMES{s});
            else
                R = vertcat(local{:});
                R.Qvalue_FDR = bh_fdr(R.Pvalue);     % BH-FDR within this stage only
                R.IsFDR      = R.Qvalue_FDR < 0.05;
                fprintf('  [%s] tests: %d  |  FDR-significant: %d\n', STAGE_NAMES{s}, height(R), sum(R.IsFDR));

                % ---- map contacts -> SOZ category ----
                R.SOZCategory = strings(height(R),1);
                nMap=0; nMiss=0;
                for i = 1:height(R)
                    ch = char(soz_subject_key(extractBefore(R.Session(i), "|")) + "::" + upper(R.ChannelName(i)));
                    if isKey(chan2cat, ch)
                        R.SOZCategory(i) = string(chan2cat(ch)); nMap=nMap+1;
                    else
                        ch_shaft = regexprep(ch, '\d+$', '');   % fallback: strip trailing digits
                        if isKey(chan2cat, ch_shaft)
                            R.SOZCategory(i) = string(chan2cat(ch_shaft)); nMap=nMap+1;
                        else
                            nMiss=nMiss+1;
                        end
                    end
                end
                fprintf('  [%s] category mapped: %d  |  unmapped: %d\n', STAGE_NAMES{s}, nMap, nMiss);
                R = R(R.SOZCategory ~= "" & ~ismember(R.SOZCategory, string(EXCLUDE_CATEGORIES)), :);

                % ---- roll up to the 3 categories ----
                catNSess = zeros(nCat,1); catNSig = zeros(nCat,1);
                catPct   = zeros(nCat,1); catPred = false(nCat,1);
                for i = 1:nCat
                    Rc = R(R.SOZCategory == CATEGORIES{i}, :);
                    if isempty(Rc)
                        fprintf('    %-22s : no rows\n', CATEGORIES{i});
                        continue;
                    end
                    sessList = unique(Rc.Session, 'stable');
                    nSig = 0;
                    for sj = 1:numel(sessList)
                        if any(Rc.IsFDR(Rc.Session == sessList(sj))), nSig = nSig + 1; end
                    end
                    pctSig    = 100 * nSig / max(numel(sessList),1);
                    isPredict = pctSig >= PCT_THRESH;
                    catNSess(i)=numel(sessList); catNSig(i)=nSig; catPct(i)=pctSig; catPred(i)=isPredict;
                    fprintf('    %-22s : sessions=%d sig=%d (%.0f%%) meets_criterion=%d\n', ...
                        CATEGORIES{i}, numel(sessList), nSig, pctSig, isPredict);

                    for j = 1:nFeat
                        rr = Rc(Rc.FeatureName == FEATS(j), :);
                        if ~isempty(rr)
                            tv = rr.Tstat(isfinite(rr.Tstat));
                            if ~isempty(tv), M(i,j) = mean(tv); end
                            Star(i,j) = isPredict && any(rr.IsFDR);
                        end
                    end
                end
                stageStats{s} = struct('nSess',catNSess,'nSig',catNSig,'pct',catPct,'pred',catPred);
            end
        end

        % ---- CSV rows for every category x feature (even empty) ----
        ss = stageStats{s};
        for i = 1:nCat
            for j = 1:nFeat
                csv_rows{end+1} = {STAGE_NAMES{s}, CAT_LABELS{i}, char(FEAT_LABELS(j)), M(i,j), ...
                    ss.nSess(i), ss.nSig(i), ss.pct(i), ss.pred(i), Star(i,j), POP_LABEL}; %#ok<AGROW>
            end
        end

        Mall{s}    = M;
        Starall{s} = Star;
    end

    %% =================== STEP 7: PLOT EACH STAGE + SAVE ======================
    if strcmpi(CLIM_MODE, 'shared')
        vmax = 0;
        for s = 1:nStage
            v = Mall{s}(isfinite(Mall{s}));
            if ~isempty(v), vmax = max(vmax, max(abs(v))); end
        end
        if vmax == 0 || ~isfinite(vmax), vmax = 1; end
        shared_clim = [-vmax vmax];
    end

    for s = 1:nStage
        M    = Mall{s};
        Star = Starall{s};
        if strcmpi(CLIM_MODE,'shared'), clim_vals = shared_clim; else, clim_vals = symmetric_clim(M); end

        fig = figure('Color','w','Units','pixels','Position',FIG_POS);
        set(fig,'Renderer','painters');
        ax = axes(fig);

        imagesc(ax, M, 'AlphaData', double(isfinite(M)));
        axis(ax,'tight'); set(ax,'YDir','normal','Color',[0.90 0.90 0.90]);
        colormap(ax, CMAP); caxis(ax, clim_vals);

        xticks(ax,1:nFeat); xticklabels(ax, FEAT_LABELS); ax.XAxis.TickLabelRotation = 55;
        yticks(ax,1:nCat);  yticklabels(ax, CAT_LABELS);
        set(ax,'TickLabelInterpreter','tex','FontName',FIG_FONT,'FontSize',XFONT);
        try, ax.YAxis.FontSize = YFONT; catch, end

        xlabel(ax,'PAC feature (phase \rightarrow amplitude)','FontSize',XFONT,'Interpreter','tex');
        ylabel(ax,'SOZ category','FontSize',XFONT);
        title(ax, sprintf('SOZ | %s | %s  —  category-level PAC t-value  (FDR-corrected, PCT_{thresh}=%d%%)', ...
              POP_LABEL, STAGE_NAMES{s}, PCT_THRESH), 'FontSize',TITLE_FONT,'FontName',FIG_FONT,'Interpreter','tex');

        hold(ax,'on');
        [rS,cS] = find(Star);
        for k = 1:numel(rS)
            text(ax, cS(k), rS(k), '*', 'HorizontalAlignment','center', ...
                'VerticalAlignment','middle','Color',STAR_COLOR,'FontWeight','bold','FontSize',STAR_FONT);
        end
        hold(ax,'off');

        cb = colorbar(ax); ylabel(cb, CBAR_LABEL, 'FontSize', 9, 'FontName', FIG_FONT);

        outBase = fullfile(OUT_DIR, sprintf('SOZ_%s_%s_CategoryLevel_PAC_tstat_heatmap', POP_LABEL, STAGE_NAMES{s}));
        exportgraphics(fig, [outBase '.emf'], 'ContentType','vector','BackgroundColor','white','Resolution',EXPORT_DPI);
        exportgraphics(fig, [outBase '.png'], 'Resolution',EXPORT_DPI,'BackgroundColor','white');
        close(fig);
        fprintf('  Saved: %s.emf/.png  (clim=[%.3f %.3f])\n', outBase, clim_vals(1), clim_vals(2));
    end

    end % ===================== END POPULATION LOOP ============================

    %% =================== COMBINED CSV (ALL POPULATIONS x STAGES) =============
    csv_out = fullfile(OUT_DIR, 'SOZ_AllPops_AllStages_CategoryLevel_PAC_tstat_summary.csv');
    fid = fopen(csv_out,'w');
    fprintf(fid,'Population,Stage,SOZCategory,PACfeature,Mean_Tstat,N_sessions,N_sig_sessions,PctSigSessions,IsPredictive,IsStarred\n');
    for r = csv_rows
        row = r{1};
        if isnan(row{4}), tstr='NaN'; else, tstr=sprintf('%.4f',row{4}); end
        fprintf(fid,'%s,%s,%s,%s,%s,%d,%d,%.1f,%d,%d\n', ...
            row{10},row{1},row{2},row{3},tstr,row{5},row{6},row{7},row{8},row{9});
    end
    fclose(fid);
    fprintf('  Saved: %s\n', csv_out);
    fprintf('\nDONE Figure S8. Populations: %s  |  Stages: %s  |  clim mode=%s\n', ...
            strjoin(cellfun(@(c) c{2}, POPULATIONS, 'UniformOutput', false), ', '), ...
            strjoin(STAGE_NAMES,', '), CLIM_MODE);

    %% ============================ LOCAL FUNCTIONS ============================
end

function pac_statistics(cfg)
    PAC_DIR    = fullfile(cfg.dirs.analysis, 'PreOnset_PAC');      % S08 output
    MASTER_DIR = cfg.dirs.tables;
    OUT_DIR    = fullfile(cfg.dirs.analysis, 'Structure_level_PAC', 'Statistics');
    CAT_CANDIDATES = {cfg.files.soz_category_map};
    POPULATIONS = {'perSO_gvf2', 'GVfiltered2'; 'perSO_allSO', 'AllSO'};
    STAGES = [0 2 3 23]; STAGE_NAMES = {'Wake','N2','N3','NREM'};
    MIN_PER_CLASS = 5; PCT_THRESH = 30; THRESHOLDS = [10 20 30 40 50 60];
    N_PERM = 200; RNG_SEED = 1;
    NUCLEI_HARD_EXCLUDE = {'LVPL','RVPL'};          % as in the Figure 6A script
    CATEGORIES = {'MesialTemporal','TemporalNeocortical','Extratemporal'};
    KEY_SCALE = 1e6;
    if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end
    rng(RNG_SEED);
    rep = {sprintf('Pre-onset PAC statistics  (%s)', char(datetime('now'))), repmat('=',1,70)};

    %% ================== 1) ORIGIN LEVEL + 5) WINDOW LENGTH ==================
    OL = {}; WD = {};
    for origin = {'PFC','Thal','SOZ'}
        f = fullfile(PAC_DIR, origin{1}, sprintf('results_permissiveSO_%s.mat', origin{1}));
        if ~isfile(f), fprintf('[%s] missing %s\n', origin{1}, f); continue; end
        fprintf('[%s] Step 1/3: loading origin-level PAC results (%s) ...\n', datestr(now,'HH:MM:SS'), origin{1});
        A = load(f, 'stats_B_PAC', 'label_summary', 'perSO_gvf2');
        if isfield(A, 'stats_B_PAC') && istable(A.stats_B_PAC) && height(A.stats_B_PAC) > 0
            B = A.stats_B_PAC;
            for i = 1:height(B)
                OL(end+1, :) = {origin{1}, char(B.GV_Filter(i)), char(B.Stage_Label(i)), pac_label(char(B.Feature(i))), ...
                    B.N_Sessions(i), B.MeanDiff(i), B.T_stat(i), B.N_Sessions(i) - 1, B.P_value(i), B.P_FDR(i), B.CohensD(i)}; %#ok<SAGROW>
            end
        end
        if isfield(A, 'label_summary') && istable(A.label_summary)
            Ls = A.label_summary;
            for st = 1:numel(STAGES)
                m = double(Ls.Stage) == STAGES(st);
                if any(m)
                    rep{end+1} = sprintf('%s %s: permissive / non-permissive SOs (gamma-validated) = %d / %d over %d days', ...
                        origin{1}, STAGE_NAMES{st}, sum(Ls.N_Permissive_GVfiltered2(m)), sum(Ls.N_Protective_GVfiltered2(m)), ...
                        sum(m & (Ls.N_Permissive_GVfiltered2 + Ls.N_Protective_GVfiltered2) > 0)); %#ok<SAGROW>
                end
            end
        end
        if isfield(A, 'perSO_gvf2') && istable(A.perSO_gvf2) && height(A.perSO_gvf2) > 0
            P = A.perSO_gvf2;
            wlen = double(P.SO_StartTimeSec) - (double(P.SO_TroughTimeSec) - 2);
            for st = 1:numel(STAGES)
                m = stage_mask(double(P.Stage), STAGES(st));
                if any(m)
                    WD(end+1, :) = {origin{1}, STAGE_NAMES{st}, sum(m), mean(wlen(m), 'omitnan'), std(wlen(m), 'omitnan'), ...
                        prctile(wlen(m), 5), prctile(wlen(m), 95)}; %#ok<SAGROW>
                end
            end
        end
    end
    if ~isempty(OL)
        writetable(cell2table(OL, 'VariableNames', {'Origin','Population','Stage','PAC_Feature','N_Days','MeanDiff', ...
            'T','df','P','Q_FDR','CohensD'}), fullfile(OUT_DIR, 'OriginLevel_PAC_Tests.csv'));
    end
    if ~isempty(WD)
        TW = cell2table(WD, 'VariableNames', {'Origin','Stage','N_SOs','MeanWindow_s','SD_s','P5_s','P95_s'});
        writetable(TW, fullfile(OUT_DIR, 'PreOnsetWindow_Duration.csv'));
        rep{end+1} = sprintf('Pre-onset window length (2 s before trough -> SO onset), all origins/states: mean %.2f s (range of means %.2f-%.2f s)', ...
            sum(TW.MeanWindow_s .* TW.N_SOs) / sum(TW.N_SOs), min(TW.MeanWindow_s), max(TW.MeanWindow_s));
    end

    %% ======================= 2-4) STRUCTURE LEVEL ==========================
    % trough-key -> GroupName / ChannelName; keys shared by more than one
    % contact (ambiguous) are counted and dropped.
    fprintf('[%s] Step 2/3: building trough-time -> contact maps from master tables ...\n', datestr(now,'HH:MM:SS'));
    [k2g, k2c, nAmbT, nAmbS] = build_key_maps(MASTER_DIR, KEY_SCALE);
    fprintf('[%s]   maps ready (Thal %d keys, SOZ %d keys)\n', datestr(now,'HH:MM:SS'), numel(k2g.keys), numel(k2c.keys));
    rep{end+1} = sprintf('Trough-key join: ambiguous keys (same trough time on >1 contact) dropped: Thal %d, SOZ %d', nAmbT, nAmbS);

    catFile = ''; for i = 1:numel(CAT_CANDIDATES), if isfile(CAT_CANDIDATES{i}), catFile = CAT_CANDIDATES{i}; break; end, end
    chan2cat = containers.Map('KeyType','char','ValueType','char');
    if ~isempty(catFile)
        cm = readtable(catFile, 'TextType', 'string');
        for i = 1:height(cm)
            ch = char(soz_subject_key(cm.Subject(i)) + "::" + upper(strip(cm.ChannelName(i))));   % patient + channel
            if ~isKey(chan2cat, ch), chan2cat(ch) = char(cm.SOZCategory(i)); end
        end
        nm = string(cm.ChannelName); [u,~,j] = unique(nm); dup = u(accumarray(j,1) > 1);
        rep{end+1} = sprintf('SOZ category map: %s (%d entries; %d channel names listed more than once)', catFile, height(cm), numel(dup));
    else
        rep{end+1} = 'WARNING: SOZ category map not found - SOZ category analysis skipped.';
    end

    SUM = {}; FT = {}; TH = {}; NUL = {};
    for lvl = {'Thal','SOZ'}
        lev = lvl{1};
        f = fullfile(PAC_DIR, lev, sprintf('results_permissiveSO_%s.mat', lev));
        if ~isfile(f) || (strcmp(lev, 'SOZ') && isempty(catFile)), continue; end
        for pp = 1:size(POPULATIONS, 1)
            fprintf('[%s] Step 3/3: %s %s - loading per-SO table and joining contacts ...\n', datestr(now,'HH:MM:SS'), lev, POPULATIONS{pp,2});
            A = load(f, POPULATIONS{pp,1});
            if ~isfield(A, POPULATIONS{pp,1}) || ~istable(A.(POPULATIONS{pp,1})), continue; end
            T = A.(POPULATIONS{pp,1});
            T.Subject = string(T.Subject); T.Session = string(T.DateTag); T.Stage = double(T.Stage);
            T.Label = double(T.Permissive_Label);
            keys = compose('%s|%s|%d', T.Subject, T.Session, int64(round(double(T.SO_TroughTimeSec) * KEY_SCALE)));
            % Unit = recording day (subject + session); patients counted by subject code.
            T.Patient = extractBefore(T.Subject + "_", "_");
            T.Session = T.Subject + "|" + string(T.DateTag);
            if strcmp(lev, 'Thal')
                st = lookup(k2g, keys); T.Unit = erase(st, "iEEG"); T.Struct = T.Unit;
                T = T(T.Unit ~= "" & ~ismember(T.Unit, string(NUCLEI_HARD_EXCLUDE)), :);
            else
                ch = lookup(k2c, keys);
                % category per UNIQUE channel (a few hundred), then broadcast -
                % assigning row by row into a table column is extremely slow
                [us, ~, js] = unique(T.Subject); skU = arrayfun(@soz_subject_key, us);
                ckey = skU(js) + "::" + upper(ch); ckey(ch == "") = "";   % patient + channel
                [uc, ~, jc] = unique(ckey);
                ucat = strings(numel(uc), 1);
                for i = 1:numel(uc)
                    c = char(uc(i)); if isempty(c), continue; end
                    if isKey(chan2cat, c), ucat(i) = string(chan2cat(c));
                    elseif isKey(chan2cat, regexprep(c, '\d+$', '')), ucat(i) = string(chan2cat(regexprep(c, '\d+$', ''))); end
                end
                T.Unit = ch; T.Struct = ucat(jc);
                T = T(T.Unit ~= "" & ismember(T.Struct, string(CATEGORIES)), :);
            end
            feats = T.Properties.VariableNames(startsWith(T.Properties.VariableNames, 'FeatB_PAC_'));
            for s = 1:numel(STAGES)
                Ts = T(stage_mask(T.Stage, STAGES(s)), :);
                if height(Ts) == 0, continue; end
                U = build_units(Ts, feats, MIN_PER_CLASS);              % one entry per Session x Unit
                if isempty(U), continue; end
                [obsPct, obsInfo, tests] = structure_stats(U, 0);
                % ---- per structure summary ----
                for k = 1:numel(obsInfo)
                    I = obsInfo(k);
                    SUM(end+1, :) = {lev, POPULATIONS{pp,2}, STAGE_NAMES{s}, char(I.struct), I.nDays, I.nPatients, I.nSigDays, ...
                        I.pct, I.pct >= PCT_THRESH, I.nTests, I.nFDR, I.medAbsD_sig, I.meanT, I.minFeatT, I.maxFeatT, I.sigDays}; %#ok<SAGROW>
                    for th = THRESHOLDS
                        TH(end+1, :) = {lev, POPULATIONS{pp,2}, STAGE_NAMES{s}, char(I.struct), th, I.pct >= th}; %#ok<SAGROW>
                    end
                end
                for r = 1:size(tests, 1)
                    FT(end+1, :) = [{lev, POPULATIONS{pp,2}, STAGE_NAMES{s}}, tests(r, :)]; %#ok<SAGROW>
                end
                % ---- permutation null ----
                nullPct = nan(N_PERM, numel(obsInfo));
                for b = 1:N_PERM
                    nullPct(b, :) = structure_stats(U, 1);
                end
                for k = 1:numel(obsInfo)
                    NUL(end+1, :) = {lev, POPULATIONS{pp,2}, STAGE_NAMES{s}, char(obsInfo(k).struct), obsInfo(k).pct, ...
                        mean(nullPct(:,k)), prctile(nullPct(:,k), 95), (1 + sum(nullPct(:,k) >= obsInfo(k).pct)) / (N_PERM + 1)}; %#ok<SAGROW>
                end
                fprintf('[%s %s %s] %d units, %d structures done\n', lev, POPULATIONS{pp,2}, STAGE_NAMES{s}, numel(U), numel(obsInfo));
            end
        end
    end

    if ~isempty(SUM)
        TS = cell2table(SUM, 'VariableNames', {'Level','Population','Stage','Structure','N_AnalysableDays','N_Patients', ...
            'N_Days_with_FDR_Hit','Pct_Days','Meets_30pct','N_Tests','N_FDR_Sig_Tests','Median_absD_SigTests', ...
            'Mean_T_AllTests','Min_FeatureMeanT','Max_FeatureMeanT','Days_with_FDR_Hit'});
        writetable(TS, fullfile(OUT_DIR, 'StructureLevel_Summary.csv'));
        writetable(cell2table(FT, 'VariableNames', {'Level','Population','Stage','Structure','PAC_Feature','N_Days_Tested', ...
            'N_Days_FDR_Sig','Mean_T','Mean_CohensD'}), fullfile(OUT_DIR, 'StructureLevel_FeatureTests.csv'));
        writetable(cell2table(TH, 'VariableNames', {'Level','Population','Stage','Structure','Threshold_Pct','Passes'}), ...
            fullfile(OUT_DIR, 'Threshold_Sensitivity.csv'));
        TN = cell2table(NUL, 'VariableNames', {'Level','Population','Stage','Structure','Observed_Pct_Days', ...
            'Null_Mean_Pct','Null_95th_Pct','P_perm'});
        writetable(TN, fullfile(OUT_DIR, 'PermutationNull.csv'));
        rep{end+1} = '';
        rep{end+1} = 'Structure level, gamma-validated (Days = recording days analysable for that structure):';
        q = strcmp(TS.Population, 'GVfiltered2');
        for i = find(q)'
            j = find(strcmp(TN.Level, TS.Level{i}) & strcmp(TN.Population, TS.Population{i}) & strcmp(TN.Stage, TS.Stage{i}) & ...
                strcmp(TN.Structure, TS.Structure{i}), 1);
            rep{end+1} = sprintf(['  %-4s %-5s %-20s days %2d (patients %d) | FDR-hit days %2d (%5.1f%%) | FDR tests %3d/%3d | ' ...
                'median|d| %.2f | null 95th %5.1f%% | p_perm %.3f%s'], TS.Level{i}, TS.Stage{i}, TS.Structure{i}, ...
                TS.N_AnalysableDays(i), TS.N_Patients(i), TS.N_Days_with_FDR_Hit(i), TS.Pct_Days(i), TS.N_FDR_Sig_Tests(i), ...
                TS.N_Tests(i), TS.Median_absD_SigTests(i), TN.Null_95th_Pct(j), TN.P_perm(j), ternary(TS.Meets_30pct(i), '  <-- meets 30%', '')); %#ok<SAGROW>
        end
        rep{end+1} = sprintf('Chance level of "%% days with >=1 FDR hit": median of null 95th percentiles = %.1f%%', median(TN.Null_95th_Pct, 'omitnan'));
    end
    fid = fopen(fullfile(OUT_DIR, 'PAC_statistics_report.txt'), 'w'); fprintf(fid, '%s\n', rep{:}); fclose(fid);
    fprintf('%s\n', rep{:});
    fprintf('Saved to %s\n', OUT_DIR);

    %% ========================================================================
end

%% =======================================================================
%% Local functions
%% =======================================================================

function [feats, labels] = canonical_pac_features()
    phases = {'delta','theta','alpha'};
    amps   = {'theta','alpha','sigma','beta','lgamma','hgamma'};
    bandOrder = {'delta','theta','alpha','sigma','beta','lgamma','hgamma'};
    tex = containers.Map(bandOrder, ...
          {'\delta','\theta','\alpha','\sigma','\beta','L\Gamma','H\Gamma'});
    feats = strings(0,1); labels = strings(0,1);
    for pi = 1:numel(phases)
        ip = find(strcmp(bandOrder, phases{pi}));
        for ai = 1:numel(amps)
            ia = find(strcmp(bandOrder, amps{ai}));
            if ia <= ip, continue; end   % amplitude band must be higher than phase band
            feats(end+1,1)  = sprintf('FeatB_PAC_%s_to_%s', phases{pi}, amps{ai}); %#ok<AGROW>
            labels(end+1,1) = sprintf('%s-%s', tex(phases{pi}), tex(amps{ai}));    %#ok<AGROW>
        end
    end
end

function ordered = order_nuclei(present, desiredOrder)
    present = string(present(:));
    desired = string(desiredOrder(:));
    head = desired(ismember(desired, present));         % requested order, only those present
    tail = present(~ismember(present, desired));        % any extras, appended at top
    ordered = [head; tail];
end

function climVals = symmetric_clim(M)
    v = M(isfinite(M));
    if isempty(v), climVals = [-1 1]; return; end
    mx = max(abs(v)); if mx==0 || ~isfinite(mx), mx = 1; end
    climVals = [-mx mx];
end

function q = bh_fdr(p)
    p = p(:); n = numel(p);
    [sp, ord] = sort(p);
    q_sorted = min(1, sp .* n ./ (1:n)');
    for k = n-1:-1:1, q_sorted(k) = min(q_sorted(k), q_sorted(k+1)); end
    q = nan(n,1); q(ord) = q_sorted;
end

function m = stage_mask(st, code)
    if code == 23, m = ismember(st, [2 3]); else, m = st == code; end
end

function out = lookup(map, keys)
% vectorised: map.keys / map.vals are string arrays (first occurrence kept)
    out = strings(numel(keys), 1);
    [tf, loc] = ismember(string(keys(:)), map.keys);
    out(tf) = map.vals(loc(tf));
end

function [k2g, k2c, nAmbT, nAmbS] = build_key_maps(masterDir, scale)
% trough-key -> GroupName (thalamus) / ChannelName (SOZ). Vectorised; keys
% with the same trough time on more than one contact are counted and dropped.
    mf = dir(fullfile(masterDir, 'session_master_Sub*_*.mat'));
    KT = strings(0,1); VT = strings(0,1); KS = strings(0,1); VS = strings(0,1);
    for k = 1:numel(mf)
        M = load(fullfile(mf(k).folder, mf(k).name), 'meta', 'SO_Thal', 'SO_SOZ');
        subj = string(M.meta.Subject(1)); sess = string(M.meta.DateTag(1));
        for which = 1:2
            if which == 1, SO = M.SO_Thal; else, SO = M.SO_SOZ; end
            if ~istable(SO) || height(SO) == 0, continue; end
            n = height(SO);
            kk = compose('%s|%s|%d', repmat(subj, n, 1), repmat(sess, n, 1), int64(round(double(SO.Trough_Time_sec) * scale)));
            if which == 1, KT = [KT; kk]; VT = [VT; string(SO.GroupName)]; %#ok<AGROW>
            else,          KS = [KS; kk]; VS = [VS; string(SO.ChannelName)]; end %#ok<AGROW>
        end
        fprintf('    master %d/%d\n', k, numel(mf));
    end
    [k2g, nAmbT] = first_map(KT, VT); [k2c, nAmbS] = first_map(KS, VS);
end

function [m, nAmb] = first_map(K, V)
    up = unique(K + "#" + V);                         % distinct key-value pairs
    [uk, ~, jj] = unique(extractBefore(up, "#"));
    amb = uk(accumarray(jj, 1) > 1); nAmb = numel(amb);   % keys mapped to >1 contact
    keep = ~ismember(K, amb);                         % ambiguous keys dropped
    K = K(keep); V = V(keep);
    [m.keys, ia] = unique(K, 'stable'); m.vals = V(ia);
end

function U = build_units(Ts, feats, minN)
% one struct per Session x Unit with the PAC matrix and labels
    U = struct('session', {}, 'subject', {}, 'struct', {}, 'X', {}, 'y', {});
    [g, ~, j] = unique(Ts(:, {'Session','Unit'}), 'rows');
    Xall = Ts{:, feats}; Lab = Ts.Label; Sub = Ts.Patient; Str = Ts.Struct;   % extract once (patient ID)
    [js, order] = sort(j); edges = [0; find(diff(js)); numel(js)];          % rows grouped by unit
    for u = 1:height(g)
        rows = order(edges(u)+1:edges(u+1)); y = Lab(rows);
        if sum(y == 1) < minN || sum(y == 0) < minN, continue; end
        U(end+1) = struct('session', g.Session(u), 'subject', Sub(rows(1)), 'struct', Str(rows(1)), ...
            'X', Xall(rows, :), 'y', y); %#ok<AGROW>
    end
    if ~isempty(U), [U.feats] = deal(feats); end
end

function [pct, info, tests] = structure_stats(U, shuffle)
% Welch t-test per unit x feature, BH-FDR across the whole state family,
% then % of days (sessions) per structure with >= 1 FDR-significant feature.
    nU = numel(U); nF = size(U(1).X, 2);
    T = nan(nU, nF); P = nan(nU, nF); D = nan(nU, nF);
    for u = 1:nU
        y = U(u).y; if shuffle, y = y(randperm(numel(y))); end
        X = U(u).X; a = X(y == 1, :); b = X(y == 0, :);
        na = sum(isfinite(a), 1); nb = sum(isfinite(b), 1);
        ma = mean(a, 1, 'omitnan'); mb = mean(b, 1, 'omitnan');
        va = var(a, 0, 1, 'omitnan'); vb = var(b, 0, 1, 'omitnan');
        se = sqrt(va ./ na + vb ./ nb);
        t = (ma - mb) ./ se;
        df = (va./na + vb./nb).^2 ./ ((va./na).^2 ./ (na-1) + (vb./nb).^2 ./ (nb-1));
        p = 2 * tcdf(-abs(t), df);
        ok = na >= 5 & nb >= 5;
        t(~ok) = NaN; p(~ok) = NaN;
        sp = sqrt(((na-1).*va + (nb-1).*vb) ./ (na + nb - 2));
        T(u,:) = t; P(u,:) = p; D(u,:) = (ma - mb) ./ (sp + eps);
    end
    v = isfinite(P); Q = nan(size(P)); Q(v) = bh(P(v)); S = Q < 0.05;
    vU = any(isfinite(T), 2)';                 % units with >= 1 test (as in the Figure 6 scripts)
    structAll = [U.struct]; sessAll = [U.session];   % built once (not inside the loops)
    structs = unique(structAll(vU));
    pct = zeros(1, numel(structs));
    info = struct('struct', {}, 'nDays', {}, 'nPatients', {}, 'nSigDays', {}, 'pct', {}, 'nTests', {}, 'nFDR', {}, ...
        'medAbsD_sig', {}, 'meanT', {}, 'minFeatT', {}, 'maxFeatT', {}, 'sigDays', {});
    tests = {};
    for k = 1:numel(structs)
        m = structAll == structs(k) & vU;
        sess = sessAll(m); us = unique(sess);
        anyS = any(S, 2)';                          % unit has >= 1 FDR-significant feature
        sigSess = false(size(us));
        for i = 1:numel(us), sigSess(i) = any(anyS(m & sessAll == us(i))); end
        pct(k) = 100 * mean(sigSess);
        if nargout > 1
            Tm = T(m,:); Dm = D(m,:); Sm = S(m,:);
            featMeanT = mean(Tm, 1, 'omitnan');
            info(k) = struct('struct', structs(k), 'nDays', numel(us), 'nPatients', numel(unique([U(m).subject])), ...
                'nSigDays', sum(sigSess), 'pct', pct(k), 'nTests', sum(isfinite(Tm(:))), 'nFDR', sum(Sm(:)), ...
                'medAbsD_sig', median(abs(Dm(Sm)), 'omitnan'), 'meanT', mean(Tm(:), 'omitnan'), ...
                'minFeatT', min(featMeanT), 'maxFeatT', max(featMeanT), 'sigDays', strjoin(us(sigSess), ' '));
            for f = 1:nF
                tests(end+1, :) = {char(structs(k)), pac_label(U(1).feats{f}), sum(isfinite(Tm(:,f))), ...
                    numel(unique(sess(Sm(:,f)))), mean(Tm(:,f), 'omitnan'), mean(Dm(:,f), 'omitnan')}; %#ok<AGROW>
            end
        end
    end
end

function q = bh(p)
    p = p(:); n = numel(p); [ps, o] = sort(p);
    qs = ps .* n ./ (1:n)'; qs = flipud(cummin(flipud(qs))); qs = min(qs, 1);
    q = zeros(n, 1); q(o) = qs;
end

function s = pac_label(f)
    s = regexprep(f, '^FeatB_PAC_', ''); s = strrep(s, '_to_', '->');
end

function out = ternary(c, a, b)
    if c, out = a; else, out = b; end
end
