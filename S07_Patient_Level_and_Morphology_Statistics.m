%% S07_Patient_Level_and_Morphology_Statistics.m
% =========================================================================
% Step 7 of 10 - Patient-level coupling statistics and SO morphology tests
%
% WHAT IT DOES (reads the per-contact results of S05; no signal processing)
%   Part A  Patient-level SO-IIS coupling, for each origin, SO population
%           and state:
%             * contact-days and patients per unit;
%             * hierarchical bootstrap (5000 resamples; patients with
%               replacement, then contact-days within patients): 95% CI of
%               the peri-event IIS probability and of its excess over the
%               event-free control, peak value and timing;
%             * exact two-sided patient-level sign-flip test (all 2^6 sign
%               patterns) on each patient's excess at the group peak bin;
%               one-sided max-cluster sign-flip test as a supplementary check;
%             * leave-one-patient-out peak values;
%             * units and patients per thalamic nucleus and state.
%   Part B  SO morphology vs IIS rate (Spearman rho per contact-day):
%             * number of significant contacts, uncorrected and after
%               Benjamini-Hochberg FDR across contacts;
%             * one-tailed binomial test of the proportion of significant
%               contacts against 5%, FDR and Bonferroni corrected across
%               features and states;
%             * median rho per patient and two-sided exact sign test across
%               patients.
%
% MANUSCRIPT  Methods 2.6, 2.8; Results 3.2, 3.4; Figure 5 statistics;
%             Supplementary Figure S4; Supplementary Table S4
%
% INPUT   cfg.dirs.analysis/SO_IIS_coupling/<origin>/results_<origin>.mat (S05)
% OUTPUT  cfg.dirs.analysis/Patient_level_coupling/
%         cfg.dirs.analysis/Morphology_statistics/
% REQUIRES  MATLAB R2021a or later, Statistics and Machine Learning Toolbox
% =========================================================================

cfg = config_study();
set(groot, 'defaultTextFontName', cfg.fig.font, 'defaultAxesFontName', cfg.fig.font);

patient_level_coupling(cfg);   % Part A
morphology_statistics(cfg);    % Part B

%% =======================================================================
%% Analysis steps
%% =======================================================================

function patient_level_coupling(cfg)
    %% ============================ CONFIGURATION ============================
    RES_DIR  = fullfile(cfg.dirs.analysis, 'SO_IIS_coupling');      % S05 output
    OUT_DIR  = fullfile(cfg.dirs.analysis, 'Patient_level_coupling');
    ORIGINS  = {'PFC','Thal','SOZ'};
    STAGES   = [0 2 3 23]; SLBL = containers.Map({0,2,3,23}, {'Wake','N2','N3','NREM'});
    N_BOOT = 5000; ALPHA = 0.05; PEAK_WIN = [-0.5 0.5];   % peak searched within +/-0.5 s of the trough
    WINDOW_SEC = 1.0;
    if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end
    rng(7);

    UNITS = {}; SUMM = {}; CURV = {}; SF = {}; LOPO = {}; NUC = {};
    PLOTS = struct();
    for o = 1:numel(ORIGINS)
        origin = ORIGINS{o};
        f = fullfile(RES_DIR, origin, sprintf('results_%s.mat', origin));
        if ~isfile(f), fprintf('[%s] missing results -> skipped\n', origin); continue; end
        R = load(f, 'hist_rows_all');
        H = R.hist_rows_all;
        H = H(:)';
        getS = @(fn) string(cellfun(@(r) char(string(r.(fn))), H, 'UniformOutput', false))';
        subj = getS('Subject'); day = getS('DateTag'); gvl = getS('GV_Filter'); ck = getS('ContactKey');
        stg = cellfun(@(r) double(r.Stage), H)'; win = cellfun(@(r) double(r.Window_sec), H)';
        for gv = unique(gvl)'
            for s = STAGES
                q = find(gvl == gv & stg == s & abs(win - WINDOW_SEC) < 1e-9);
                if numel(q) < 3, continue; end
                centers = H{q(1)}.BinCenters(:)';
                OBS = cell2mat(cellfun(@(r) r.OccProb_obs(:)', H(q), 'UniformOutput', false)');
                CTR = cell2mat(cellfun(@(r) r.OccProb_ctrl(:)', H(q), 'UniformOutput', false)');
                EXC = OBS - CTR;
                sq = subj(q); us = unique(sq); nS = numel(us);
                % ---- 1) units ----
                for u = 1:nS
                    m = sq == us(u);
                    UNITS(end+1, :) = {origin, char(gv), SLBL(s), char(us(u)), sum(m), numel(unique(extractAfter(ck(q(m)), "::"))), ...
                        numel(unique(day(q(m))))}; %#ok<SAGROW>
                end
                % ---- 2) hierarchical bootstrap ----
                idxBySubj = arrayfun(@(u) find(sq == us(u)), 1:nS, 'UniformOutput', false);
                BO = nan(N_BOOT, numel(centers)); BE = BO;
                for b = 1:N_BOOT
                    pick = randi(nS, nS, 1); rows = [];
                    for j = 1:nS
                        ii = idxBySubj{pick(j)}; rows = [rows; ii(randi(numel(ii), numel(ii), 1))]; %#ok<AGROW>
                    end
                    BO(b, :) = mean(OBS(rows, :), 1, 'omitnan'); BE(b, :) = mean(EXC(rows, :), 1, 'omitnan');
                end
                mO = mean(OBS, 1, 'omitnan'); mE = mean(EXC, 1, 'omitnan');
                ciO = prctile(BO, [2.5 97.5]); ciE = prctile(BE, [2.5 97.5]);
                pw = centers >= PEAK_WIN(1) & centers <= PEAK_WIN(2);
                [pkO, iO] = max(mO(pw)); cpw = centers(pw); tO = cpw(iO);
                bootPk = max(BO(:, pw), [], 2); [~, bi] = max(BO(:, pw), [], 2); bootT = cpw(bi);
                [pkE, iE] = max(mE(pw)); tE = cpw(iE); bootPkE = max(BE(:, pw), [], 2);
                sigBins = ciE(1, :) > 0;
                SUMM(end+1, :) = {origin, char(gv), SLBL(s), numel(q), nS, pkO, prctile(bootPk, 2.5), prctile(bootPk, 97.5), ...
                    tO, prctile(bootT, 2.5), prctile(bootT, 97.5), pkE, prctile(bootPkE, 2.5), prctile(bootPkE, 97.5), tE, ...
                    100*mean(bootPkE <= 0), windows_str(centers, sigBins)}; %#ok<SAGROW>
                for t = 1:numel(centers)
                    CURV(end+1, :) = {origin, char(gv), SLBL(s), centers(t), mO(t), ciO(1,t), ciO(2,t), mE(t), ciE(1,t), ciE(2,t)}; %#ok<SAGROW>
                end
                % ---- 3) patient-level sign-flip cluster test ----
                Sm = nan(nS, numel(centers)); So = Sm;
                for u = 1:nS
                    Sm(u, :) = mean(EXC(sq == us(u), :), 1, 'omitnan'); So(u, :) = mean(OBS(sq == us(u), :), 1, 'omitnan');
                end
                % exact two-sided sign-flip test on each patient's excess at the group peak bin (Supp. Table S4)
                iPk = find(pw); iPk = iPk(iE);
                [pSF, nPos] = signflip_exact_2sided(Sm(:, iPk));
                % supplementary: one-sided test on the largest positive cluster mass
                [pClu, cluWin, minP] = signflip_cluster(Sm, centers, ALPHA);
                SF(end+1, :) = {origin, char(gv), SLBL(s), nS, nPos, pSF, pClu, cluWin, minP}; %#ok<SAGROW>
                % ---- 4) leave one patient out ----
                for u = 1:nS
                    mm = mean(OBS(sq ~= us(u), :), 1, 'omitnan'); [pv, ii] = max(mm(pw));
                    LOPO(end+1, :) = {origin, char(gv), SLBL(s), char(us(u)), pv, cpw(ii)}; %#ok<SAGROW>
                end
                % store for figure
                fld = matlab.lang.makeValidName(char(gv));
                PLOTS.(fld).(origin).(SLBL(s)) = struct('t', centers, 'm', mO, 'ci', ciO, 'subj', So);
                fprintf('[%s %s %s] %d contact-days, %d patients | peak %.2f%% [%.2f, %.2f] | sign-flip p = %.3f (%d/%d positive), cluster p = %.3f\n', ...
                    origin, gv, SLBL(s), numel(q), nS, pkO, prctile(bootPk,2.5), prctile(bootPk,97.5), pSF, nPos, nS, pClu);
                % ---- 5) thalamic nuclei ----
                if strcmp(origin, 'Thal')
                    nuc = erase(extractBefore(ck(q), "::"), "iEEG");
                    for nn = unique(nuc)'
                        m = nuc == nn;
                        NUC(end+1, :) = {char(gv), SLBL(s), char(nn), sum(m), numel(unique(sq(m))), ...
                            sum(cellfun(@(r) r.N_SO, H(q(m))))}; %#ok<SAGROW>
                    end
                end
            end
        end
    end

    %% ============================== WRITE ==================================
    writetable(cell2table(UNITS, 'VariableNames', {'Origin','Population','Stage','Patient','N_ContactDays','N_UniqueContacts','N_Days'}), ...
        fullfile(OUT_DIR, 'Units_perPatient.csv'));
    TS = cell2table(SUMM, 'VariableNames', {'Origin','Population','Stage','N_ContactDays','N_Patients','PeakProb_pct', ...
        'PeakProb_CI_lo','PeakProb_CI_hi','PeakTime_s','PeakTime_CI_lo','PeakTime_CI_hi','PeakExcess_pct','PeakExcess_CI_lo', ...
        'PeakExcess_CI_hi','PeakExcessTime_s','BootPct_PeakExcess_le0','Bins_ExcessCI_above0'});
    writetable(TS, fullfile(OUT_DIR, 'Bootstrap_Summary.csv'));
    writetable(cell2table(CURV, 'VariableNames', {'Origin','Population','Stage','BinCenter_s','Prob_mean','Prob_CI_lo','Prob_CI_hi', ...
        'Excess_mean','Excess_CI_lo','Excess_CI_hi'}), fullfile(OUT_DIR, 'Bootstrap_Curves.csv'));
    TF = cell2table(SF, 'VariableNames', {'Origin','Population','Stage','N_Patients','N_Positive','SignFlip_P_2sided', ...
        'Cluster_P_exact','Cluster_Window','Min_Attainable_P'});
    writetable(TF, fullfile(OUT_DIR, 'SignFlip_Cluster.csv'));
    writetable(cell2table(LOPO, 'VariableNames', {'Origin','Population','Stage','LeftOutPatient','PeakProb_pct','PeakTime_s'}), ...
        fullfile(OUT_DIR, 'LOPO_Peaks.csv'));
    if ~isempty(NUC)
        writetable(cell2table(NUC, 'VariableNames', {'Population','Stage','Nucleus','N_ContactDays','N_Patients','N_SO'}), ...
            fullfile(OUT_DIR, 'Thalamic_Nuclei_Units.csv'));
    end

    %% ============================== FIGURE =================================
    for fld = fieldnames(PLOTS)'
        fig = figure('Color','w','Visible','off','Position',[50 50 1000 750]);
        tl = tiledlayout(fig, 3, 2, 'TileSpacing','compact','Padding','compact');
        for o = 1:3
            for sgi = 1:2
                sg = {'Wake','NREM'}; sg = sg{sgi};
                ax = nexttile(tl); hold(ax, 'on');
                if ~isfield(PLOTS.(fld{1}), ORIGINS{o}) || ~isfield(PLOTS.(fld{1}).(ORIGINS{o}), sg)
                    title(ax, sprintf('%s | %s: not analysed', ORIGINS{o}, sg)); axis(ax, 'off'); continue;
                end
                P = PLOTS.(fld{1}).(ORIGINS{o}).(sg);
                plot(ax, P.t, P.subj', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.6);
                fill(ax, [P.t fliplr(P.t)], [P.ci(1,:) fliplr(P.ci(2,:))], [0.85 0.2 0.2], 'FaceAlpha', 0.25, 'EdgeColor', 'none');
                plot(ax, P.t, P.m, 'Color', [0.7 0 0], 'LineWidth', 1.6);
                xline(ax, 0, 'k:'); grid(ax, 'on'); box(ax, 'on');
                xlabel(ax, 'Time from SO trough (s)'); ylabel(ax, 'IIS probability (%)');
                title(ax, sprintf('%s | %s', ORIGINS{o}, sg));
            end
        end
        title(tl, {sprintf('Peri-event IIS probability with patient-level (hierarchical) bootstrap 95%% CI - %s', fld{1}), ...
            'red = mean of contact-days with 95% CI (patients, then contact-days resampled); grey = individual patients'});
        exportgraphics(fig, fullfile(OUT_DIR, sprintf('Bootstrap_%s.png', fld{1})), 'Resolution', 300); close(fig);
    end

    %% ============================== REPORT =================================
    L = {sprintf('Patient-level SO-IIS coupling  (%s)', char(datetime('now'))), repmat('=',1,70)};
    for i = 1:height(TS)
        j = find(strcmp(TF.Origin, TS.Origin{i}) & strcmp(TF.Population, TS.Population{i}) & strcmp(TF.Stage, TS.Stage{i}), 1);
        L{end+1} = sprintf(['%-4s %-11s %-4s | %4d contact-days, %d patients | peak %.2f%% (95%% CI %.2f-%.2f) at %+.3f s | ' ...
            'excess %.2f (CI %.2f-%.2f) | patient-level cluster p = %.3f (min attainable %.3f) %s'], TS.Origin{i}, TS.Population{i}, ...
            TS.Stage{i}, TS.N_ContactDays(i), TS.N_Patients(i), TS.PeakProb_pct(i), TS.PeakProb_CI_lo(i), TS.PeakProb_CI_hi(i), ...
            TS.PeakTime_s(i), TS.PeakExcess_pct(i), TS.PeakExcess_CI_lo(i), TS.PeakExcess_CI_hi(i), TF.Cluster_P_exact(j), ...
            TF.Min_Attainable_P(j), TF.Cluster_Window{j}); %#ok<SAGROW>
    end
    fid = fopen(fullfile(OUT_DIR, 'Patient_level_report.txt'), 'w'); fprintf(fid, '%s\n', L{:}); fclose(fid);
    fprintf('%s\n', L{:});

    %% ========================================================================
end

function morphology_statistics(cfg)
    RES_DIR  = fullfile(cfg.dirs.analysis, 'SO_IIS_coupling');      % S05 output
    OUT_DIR  = fullfile(cfg.dirs.analysis, 'Morphology_statistics');
    ORIGINS  = {'PFC','Thal','SOZ'};
    FEATS    = {'TroughAmp','PeakToPeak','Duration','DownSlope','UpSlope'};
    FEAT_LBL = {'Trough amplitude','Peak-to-peak amplitude','Duration','Down-slope','Up-slope'};
    STAGE_LBL = containers.Map({0,2,3,23}, {'Wake','N2','N3','NREM'});
    ALPHA = 0.05;
    if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end

    %% ============================== MAIN ===================================
    C = {}; S = {}; rep = {sprintf('SO morphology - IIS rate statistics  (%s)', char(datetime('now'))), repmat('=',1,70)};
    for o = 1:numel(ORIGINS)
        origin = ORIGINS{o};
        f = fullfile(RES_DIR, origin, sprintf('results_%s.mat', origin));
        if ~isfile(f), fprintf('[%s] results file missing -> skipped\n', origin); continue; end
        R = load(f, 'prop_rows_all');
        if ~isfield(R, 'prop_rows_all') || isempty(R.prop_rows_all), fprintf('[%s] no prop rows\n', origin); continue; end
        T = struct2table([R.prop_rows_all{:}]);
        T.Subject = string(T.Subject); T.GV_Filter = string(T.GV_Filter);
        wins = unique(T.Window_sec);
        rep{end+1} = sprintf('%s: IIS window(s) in saved results: +/- %s s', origin, strjoin(compose('%.2g', wins), ', ')); %#ok<SAGROW>

        for gv = unique(T.GV_Filter)'
            for w = wins'
                idxFam = size(C, 1) + 1;         % first row of this binomial family
                for st = unique(T.Stage)'
                    q = T.GV_Filter == gv & T.Window_sec == w & T.Stage == st;
                    if ~any(q), continue; end
                    Tq = T(q, :);
                    for fi = 1:numel(FEATS)
                        rho = Tq.(['Rho_' FEATS{fi}]); p = Tq.(['P_' FEATS{fi}]);
                        ok = isfinite(rho) & isfinite(p);
                        rho = rho(ok); p = p(ok); subj = Tq.Subject(ok);
                        n = numel(p); if n == 0, continue; end
                        kU = sum(p < ALPHA);
                        qF = bh_fdr(p); kF = sum(qF < ALPHA);
                        pb = 1 - binocdf(kU - 1, n, ALPHA);           % one-tailed P(X >= kU)
                        C(end+1, :) = {origin, char(gv), w, STAGE_LBL(st), FEAT_LBL{fi}, n, numel(unique(subj)), ...
                            kU, 100*kU/n, kF, 100*kF/n, median(rho), prctile(rho,25), prctile(rho,75), ...
                            100*mean(rho > 0), pb, NaN, NaN}; %#ok<SAGROW>
                        % ---- subject level ----
                        us = unique(subj); med = nan(numel(us),1); pr = nan(numel(us),1); nu = nan(numel(us),1);
                        for u = 1:numel(us)
                            m = subj == us(u); med(u) = median(rho(m)); pr(u) = 100*mean(p(m) < ALPHA); nu(u) = sum(m);
                        end
                        dom = sign(median(rho)); kS = sum(sign(med) == dom); nS = numel(us);
                        pSign = min(1, 2 * binocdf(min(kS, nS - kS), nS, 0.5));
                        pW = NaN; if nS >= 5, pW = signrank(med); end
                        S(end+1, :) = {origin, char(gv), w, STAGE_LBL(st), FEAT_LBL{fi}, nS, ...
                            strjoin(compose('%s:%+.3f(n=%d)', us, med, nu)', '; '), median(med), kS, pSign, pW, ...
                            min(pr), max(pr)}; %#ok<SAGROW>
                    end
                end
                % ---- family-wise correction of the binomial tests ----
                fam = idxFam:size(C, 1);
                if ~isempty(fam)
                    pbv = cell2mat(C(fam, 16));
                    qb = bh_fdr(pbv); pbon = min(1, pbv * numel(pbv));
                    for j = 1:numel(fam), C{fam(j), 17} = qb(j); C{fam(j), 18} = pbon(j); end
                end
            end
        end
    end
    assert(~isempty(C), 'No morphology results found.');

    TC = cell2table(C, 'VariableNames', {'Origin','Population','IIS_Window_s','Stage','Feature','N_ContactDays','N_Patients', ...
        'N_Sig_Uncorr','Pct_Sig_Uncorr','N_Sig_FDR','Pct_Sig_FDR','Median_Rho','Rho_Q25','Rho_Q75','Pct_Rho_Positive', ...
        'Binomial_P','Binomial_P_FDR','Binomial_P_Bonferroni'});
    TS = cell2table(S, 'VariableNames', {'Origin','Population','IIS_Window_s','Stage','Feature','N_Patients', ...
        'PerPatient_MedianRho','Median_of_PatientMedians','N_Patients_DominantSign','SignTest_P','Wilcoxon_P', ...
        'MinPct_Sig_perPatient','MaxPct_Sig_perPatient'});
    writetable(TC, fullfile(OUT_DIR, 'Morphology_ContactLevel_Stats.csv'));
    writetable(TS, fullfile(OUT_DIR, 'Morphology_SubjectLevel_Stats.csv'));

    %% ============================== REPORT =================================
    rep{end+1} = '';
    rep{end+1} = 'PFC, gamma-validated, NREM (Section 3.4 / Figure 4):';
    q = strcmp(TC.Origin,'PFC') & contains(TC.Population,'GV') & strcmp(TC.Stage,'NREM');
    for i = find(q)'
        rep{end+1} = sprintf(['  %-24s n=%d contact-days (%d patients) | sig uncorr %d (%.1f%%), FDR %d (%.1f%%) | ' ...
            'median rho %+.3f [%+.3f, %+.3f] | binomial p=%.2g (FDR %.2g, Bonf %.2g)'], TC.Feature{i}, TC.N_ContactDays(i), ...
            TC.N_Patients(i), TC.N_Sig_Uncorr(i), TC.Pct_Sig_Uncorr(i), TC.N_Sig_FDR(i), TC.Pct_Sig_FDR(i), TC.Median_Rho(i), ...
            TC.Rho_Q25(i), TC.Rho_Q75(i), TC.Binomial_P(i), TC.Binomial_P_FDR(i), TC.Binomial_P_Bonferroni(i)); %#ok<SAGROW>
        j = find(strcmp(TS.Origin, TC.Origin{i}) & strcmp(TS.Population, TC.Population{i}) & ...
            TS.IIS_Window_s == TC.IIS_Window_s(i) & strcmp(TS.Stage, TC.Stage{i}) & strcmp(TS.Feature, TC.Feature{i}), 1);
        if ~isempty(j)
            rep{end+1} = sprintf('      subject level: %d/%d patients same sign, sign-test p=%.3g, Wilcoxon p=%.3g', ...
                TS.N_Patients_DominantSign(j), TS.N_Patients(j), TS.SignTest_P(j), TS.Wilcoxon_P(j)); %#ok<SAGROW>
        end
    end
    rep{end+1} = '';
    rep{end+1} = sprintf('Binomial tests surviving family-wise BH-FDR: %d of %d; Bonferroni: %d of %d', ...
        sum(TC.Binomial_P_FDR < ALPHA), height(TC), sum(TC.Binomial_P_Bonferroni < ALPHA), height(TC));
    fid = fopen(fullfile(OUT_DIR, 'Morphology_report.txt'), 'w'); fprintf(fid, '%s\n', rep{:}); fclose(fid);
    fprintf('%s\n', rep{:});
    fprintf('Saved to %s\n', OUT_DIR);

    %% ========================================================================
end

%% =======================================================================
%% Local functions
%% =======================================================================

function s = windows_str(t, mask)
    s = ''; d = diff([0 mask(:)' 0]); a = find(d == 1); b = find(d == -1) - 1;
    for i = 1:numel(a), s = [s sprintf('[%+.3f, %+.3f] ', t(a(i)), t(b(i)))]; end %#ok<AGROW>
    s = strtrim(s); if isempty(s), s = 'none'; end
end

function [p, nPos] = signflip_exact_2sided(x)
% exact two-sided patient-level sign-flip test on the mean (all 2^n sign patterns)
    x = x(isfinite(x)); n = numel(x); nPos = sum(x > 0);
    if n == 0, p = NaN; return; end
    signs = dec2bin(0:2^n - 1) - '0'; signs(signs == 0) = -1;
    nullM = signs * x(:) / n;
    p = mean(abs(nullM) >= abs(mean(x)) - 1e-12);
end

function [p, win, minP] = signflip_cluster(Sm, t, alpha)
% exact patient-level sign-flip test on the largest positive cluster mass
    nS = size(Sm, 1); minP = 1 / 2^nS;
    tcrit = tinv(1 - alpha/2, nS - 1);
    tObs = mean(Sm, 1) ./ (std(Sm, 0, 1) / sqrt(nS));
    [mObs, win] = max_cluster(tObs, tcrit, t);
    signs = dec2bin(0:2^nS - 1) - '0'; signs(signs == 0) = -1;
    nullMax = zeros(size(signs, 1), 1);
    for k = 1:size(signs, 1)
        X = Sm .* signs(k, :)';
        tk = mean(X, 1) ./ (std(X, 0, 1) / sqrt(nS));
        nullMax(k) = max_cluster(tk, tcrit, t);
    end
    if mObs <= 0, p = 1; else, p = mean(nullMax >= mObs); end
end

function [m, win] = max_cluster(tv, tcrit, t)
    supra = tv > tcrit; supra(~isfinite(tv)) = false;
    d = diff([0 supra(:)' 0]); a = find(d == 1); b = find(d == -1) - 1;
    m = 0; win = 'none';
    for i = 1:numel(a)
        mass = sum(tv(a(i):b(i)));
        if mass > m, m = mass; win = sprintf('[%+.3f, %+.3f]', t(a(i)), t(b(i))); end
    end
end

function q = bh_fdr(p)
    p = p(:); n = numel(p); [ps, o] = sort(p);
    qs = ps .* n ./ (1:n)'; qs = flipud(cummin(flipud(qs))); qs = min(qs, 1);
    q = zeros(n, 1); q(o) = qs;
end
