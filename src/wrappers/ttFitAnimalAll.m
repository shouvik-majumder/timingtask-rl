function R = ttFitAnimalAll(in, animal, varargin)
%TTFITANIMALALL  Fit every session of one animal with the lick-time distribution, the policy models (empirical Bayes) and the static and dynamic regressions.
%
%   R = ttFitAnimalAll(D, animal)
%   R = ttFitAnimalAll(root, animal, 'outDir', d, 'plot', true)
%   R = ttFitAnimalAll(in, animal, 'models', "all", 'policyModels', V, 'policyLabels', L, 'regModels', ["TR2_mix", "TR2_log_t"], 'regSettings', "auto", ...
%                      'staticModels', ["t", "mix"], 'covariates', "preCue", 'policyCovariates', "preCue7", 'distFamily', 'ln_exp', 'minBlock', 80, ...
%                      'dropFirst', 0, 'ebIter', 8, 'nStarts', 3, 'minTrials', 50, 'sessions', {...}, 'buildOptions', {...}, 'verbose', true, ...
%                      'scoring', "split", 'shuffle', "all", 'nShuffle', 1, 'shuffleSeed', 1)
%
%   Input
%     D        dataset structure (ttBuildDataset, ttSimulateDataset) holding the animal's sessions
%     root     folder with one subfolder per animal of processed or Bpod session files. The dataset
%              is built by ttBuildDataset(root, animal, buildOptions{:}) (for the Bpod layout pass
%              'buildOptions', {'pattern', fullfile('*', 'Session Data', '*.mat')})
%     animal   animal name
%   Options: 'models', 'policyModels', 'policyLabels', 'regModels', 'staticModels', 'covariates',
%   'policyCovariates', 'staticFitRows', 'dropFirst', 'distFamily', 'minBlock', 'nStarts', 'outDir',
%   'plot', 'scoring', 'shuffle', 'nShuffle', 'shuffleSeed' as in ttFitSessionAll, and
%     'regSettings'  'settings' of ttRegFitSessions with one group per phase: "auto" (default)
%                    fits the settings crossfold within a phase that has 2 or more sessions and on
%                    the session itself otherwise, "self", "crossfold", "pooled" (settings fitted
%                    on all sessions of the phase and applied to the same sessions)
%     'ebIter'       empirical-Bayes iterations of ttFitAnimal. Default 8.
%     'minTrials'    fewest fitted trials of a session for the policy models (ttFitAnimal).
%                    Default 50. Sessions with fewer than 30 fitted trials are not fitted at all.
%     'sessions'     subset of session names
%
%   Per session, the fitted trials are the cued trials after the first 'dropFirst' trials.
%   Covariates: a column preCue_<name> is available when it has at least 10 finite values, not all
%   equal, on the fitted trials of the animal. Models with covariates use the available columns of
%   their list and are left out, with a message, when none is available. Undefined values of a
%   session are set to the session mean.
%   Distribution: as in ttFitSessionAll, per session and per delay block.
%   Policy models: ttFitAnimal over the animal's sessions (empirical-Bayes prior, then a MAP fit
%   per session, parameter SD by ttPosteriorSD under the final prior), then ttForward with each
%   session's parameters for the per-trial latent variables. A model with covariate terms takes the
%   fit of the same model without them from the list as its base fit. With fewer than 2 sessions the
%   default prior ttPrior is used (ttFitSession).
%   Static regressions: ttStaticRegFit over the animal's sessions with 'groups' = phase (prior
%   centred on the pooled fit of the phase, prior width by marginal likelihood, and the prior of a
%   single session for a phase with one session).
%   Dynamic regressions: ttRegFitSessions over the animal's sessions with 'groups' = phase.
%   Phase labels come from the dataset (ttAssignPhases). The group label of the animal is copied to
%   R.summary and enters no fit.
%
%   Scoring ('scoring', default "split", score definitions and columns in ttFitSessionAll).
%   Fit on the first 70 % ("split", "both"): per session, the fitting trials are the first
%   max(23, round(0.7 n)) of its n fitted trials. Policy models: one MAP fit per session under the
%   final empirical-Bayes prior of the whole-session fits, with the log-likelihood summed over the
%   fitting trials, started at the whole-session parameters and then at the nStarts starts of
%   ttFitSession. No further empirical-Bayes iteration is run. Static regressions: ttStaticRegFit
%   'fitRows' "first70", so that the pooled fit of a phase, the prior width and the coefficients of
%   every session use fitting trials only. Dynamic regressions: ttRegFitSessions 'fitTrials'
%   "first70" with the same 'regSettings', so that the sessions that supply the settings enter with
%   their fitting trials only. The distribution is fitted to the fitting trials of the session.
%   The empirical-Bayes prior of the policy models is the one animal-level quantity that uses the
%   scored trials of the animal's sessions.
%   Shuffled copies ("shuffle", "both"): every session is shuffled within itself ('shuffle', seed
%   shuffleSeed + 1000 (c - 1) + sessionIndex for copy c), and the animal-level quantities of the
%   fits of a copy (empirical-Bayes prior, pooled prior, regression settings) are estimated from
%   the shuffled sessions. For "both" the empirical-Bayes prior of a copy comes from whole-session
%   fits of its shuffled sessions, and the other quantities from their fitting trials.
%
%   Output
%     R.sessions  cell array, one ttFitSessionAll result structure per session (trials, fits,
%                 params, split, density, dist, rl, sreg, reg, settings)
%     R.summary   one row per session: animal, session, sessionIndex, stage, phase, nTrials, nCued,
%                 nFitted, nDelayBlocks, dist_median_s, dist_weightEarly, dist_llPerTrial, and per
%                 policy model rl_<label>_llPerTrial, rl_<label>_mae30 (s), rl_<label>_r30, per
%                 dynamic regression reg_<label>_llPerTrial, reg_<label>_ll30 (ll30 of
%                 ttRegFitSessions for the whole-session fit: mean log predictive density on the
%                 last 30 %, in every scoring mode), reg_<label>_mae30 (s), reg_<label>_r30,
%                 reg_<label>_settingsMode, then group (when the dataset has it)
%                 and one column per fitted quantity and score of the session, named
%                 <branch>_<label>_<param> (values of R.params with unit "session") and
%                 <branch>_<label>_<score> (llPerTrial, mae30, r30, rLog30, lpd30, maeAll,
%                 rLogAll, lpdAll, and with shuffled copies the scores with the suffix _sh).
%                 Every score column holds the value of R.fits.
%     R.trials, R.fits, R.params   the per-session tables stacked
%     R.prior     per policy model: label, shortName, prior (ttFitAnimal Res.prior)
%     R.static    per static regression: label, name, info (ttStaticRegFit: per phase the prior
%                 width tau, the marginal likelihood per tau and the pooled fit)
%     R.settings  options and model lists
%   With 'outDir': <outDir>/<session>_fits.mat (variable R of that session) and <session>_trials.csv
%   for every session, <animal>_summary.csv and <animal>_summary.mat (variables summary, fits,
%   params, trials, prior, static, settings), and with 'plot' the ttPlotSessionFit figures of every
%   session and the ttPlotAnimalFit figures of the animal.
p = inputParser;
p.addParameter('outDir', '', @(x) ischar(x) || isstring(x)); p.addParameter('dropFirst', 0, @(x) isnumeric(x) && x >= 0);
p.addParameter('models', "all", @(x) ischar(x) || isstring(x) || iscellstr(x));
p.addParameter('policyModels', {}, @iscell); p.addParameter('policyLabels', strings(0), @(x) isstring(x) || iscellstr(x));
p.addParameter('regModels', strings(0), @(x) isstring(x) || iscellstr(x) || isstruct(x)); p.addParameter('regSettings', "auto", @(x) ismember(string(x), ["auto", "self", "crossfold", "pooled"]));
p.addParameter('staticModels', strings(0), @(x) isstring(x) || iscellstr(x)); p.addParameter('staticFitRows', "all", @(x) ismember(string(x), ["all", "first70"]));
p.addParameter('covariates', "preCue", @(x) ischar(x) || isstring(x) || iscellstr(x)); p.addParameter('policyCovariates', "preCue7", @(x) ischar(x) || isstring(x) || iscellstr(x));
p.addParameter('distFamily', 'ln_exp', @ischar); p.addParameter('minBlock', 80, @isnumeric); p.addParameter('nStarts', 3, @isnumeric); p.addParameter('ebIter', 8, @isnumeric);
p.addParameter('minTrials', 50, @isnumeric); p.addParameter('sessions', {}, @(x) iscell(x) || isstring(x)); p.addParameter('buildOptions', {}, @iscell);
p.addParameter('scoring', "split", @(x) ismember(lower(string(x)), ["split", "shuffle", "both", "none"])); p.addParameter('shuffle', "all", @(x) ismember(lower(string(x)), ["all", "order", "covariates"]));
p.addParameter('nShuffle', 1, @(x) isnumeric(x) && x >= 0); p.addParameter('shuffleSeed', 1, @isnumeric);
p.addParameter('plot', false, @islogical); p.addParameter('verbose', true, @islogical);
p.parse(varargin{:}); o = p.Results; given = setdiff(p.Parameters, p.UsingDefaults); animal = string(animal); tic;
if isstruct(in), D = in; source = "dataset"; else, D = ttBuildDataset(char(in), animal, o.buildOptions{:}); source = string(in); end
S = sortrows(D.sessions(D.sessions.animal == animal, :), 'sessionIndex'); if ~isempty(o.sessions), S = S(ismember(S.session, string(o.sessions)), :); end
if isempty(S), error('ttFitAnimalAll:animal', 'no sessions of %s', animal); end
Ta = D.trials(D.trials.animal == animal & ismember(D.trials.session, S.session), :); Ta = sortrows(Ta, {'sessionIndex', 'trialNum'});
if ismember('preCue_trialInterval', Ta.Properties.VariableNames), Ta.preCue_trialInterval = []; end
[g, ~] = findgroups(Ta.session); rk = zeros(height(Ta), 1); for i = 1:max(g), j = find(g == i); rk(j) = 1:numel(j); end
dropped = rk <= o.dropFirst; fitted = Ta.cued & ~dropped;
covAvail = wrapCovAvail(Ta(fitted, :)); M = wrapDefaults(o, given, covAvail); V = M.V; labels = M.labels; regs = M.regs; nG = numel(regs); nK = numel(M.sregs);
models = cell(numel(V), 1); for k = 1:numel(V), models{k} = ttModel(V{k}{:}); end
mode = lower(string(o.scoring)); shf = lower(string(o.shuffle)); nSh = o.nShuffle * ismember(mode, ["shuffle", "both"]);
if o.verbose, fprintf('ttFitAnimalAll %s: %d sessions\n', animal, height(S)); for s = M.notes, fprintf('  %s\n', s); end, end
% whole-session fits of the sessions
A0 = fitSet(Ta, dropped, S, animal, M, models, o, false, [], true, false, o.verbose);
if isempty(A0.ses), error('ttFitAnimalAll:sessions', 'no session of %s has 30 fitted trials', animal); end
% fits on the first 70 % of every session
A1 = [];
if ismember(mode, ["split", "both"])
    if o.verbose, fprintf('  scoring: every model fitted on the first 70 %% of the fitted trials of every session\n'); end
    A1 = fitSet(Ta, dropped, S, animal, M, models, o, true, A0, false, false, false);
end
% shuffled copies: every session shuffled within itself, animal-level quantities estimated from the shuffled sessions
Csh = cell(nSh, 1);
for c = 1:nSh
    if o.verbose, fprintf('  scoring: shuffled copy %d of %d (%s)\n', c, nSh, shf); end
    Tc = Ta;
    for s = 1:height(S), r = Ta.session == S.session(s); Tc(r, :) = wrapShuffle(Ta(r, :), fitted(r), shf, RandStream('mt19937ar', 'Seed', o.shuffleSeed + 1000 * (c - 1) + S.sessionIndex(s))); end
    if mode == "shuffle"
        Csh{c} = fitSet(Tc, dropped, S, animal, M, models, o, false, [], false, false, false);
    else
        Csh{c} = fitSet(Tc, dropped, S, animal, M, models, o, true, fitSet(Tc, dropped, S, animal, M, models, o, false, [], false, true, false), false, false, false);
    end
end
Res = A0.Res; SI = A0.SI;
% per session
Rs = {}; rows = {}; regNames = strings(1, 0); if nG > 0, regNames = [regs.name]; end, stNames = strings(1, 0); if nK > 0, stNames = [M.sregs.name]; end
for i = 1:numel(A0.ses)
    e = A0.ses(i); s = e.row; ses = e.session; q = e.q;
    settings = struct('source', source, 'animal', animal, 'session', ses, 'sessionIndex', S.sessionIndex(s), 'stage', S.stage(s), 'phase', S.phase(s), 'dropFirst', o.dropFirst, ...
        'nTrials', height(e.T), 'nCued', sum(e.T.cued), 'nFitted', height(q), 'distFamily', string(o.distFamily), 'minBlock', o.minBlock, 'models', string(o.models), 'policyModels', {V}, 'policyLabels', labels, ...
        'policyShortNames', string(cellfun(@(m) m.shortName, models, 'UniformOutput', false))', 'prior', string(cellfun(@(r) r.prior.source, Res, 'UniformOutput', false))', 'nStarts', o.nStarts, 'ebIter', o.ebIter, ...
        'regModels', regNames, 'regSettings', e.smode, 'staticModels', stNames, 'staticFitRows', string(o.staticFitRows), 'covariatesAvailable', covAvail, 'skipped', M.skipped, 'created', string(datetime('now')), 'matlab', string(version));
    Rk = wrapSession(e.T, e.dr, e.F.Z, e.F.rl, e.F.reg, e.F.sreg, settings);
    Sw = wrapScores(e.F, q.trialNum, q.lickTime); Ss = []; Pt = []; Sh = [];
    if ~isempty(A1), [Ss, Pt] = wrapScores(A1.ses(i).F, q.trialNum, q.lickTime); end
    if nSh > 0, Sh = wrapMeanScores(cellfun(@(a) wrapScores(a.ses(i).F, a.ses(i).q.trialNum, a.ses(i).q.lickTime), Csh, 'UniformOutput', false)); end
    Rk = wrapScoring(Rk, mode, Sw, Ss, Sh, Pt, struct('shuffle', shf, 'nShuffle', nSh, 'shuffleSeed', o.shuffleSeed, 'nFit', wrapNFit(height(q)))); Rs{end+1} = Rk; %#ok<AGROW>
    rows{end+1} = summaryRow(Rk, S(s, :), labels, regs, e.smode); %#ok<AGROW>
    if o.outDir ~= "", wrapSave(Rk, char(o.outDir)); end
    if o.plot, ttPlotSessionFit(Rk, 'outDir', char(o.outDir)); end
    if o.verbose, fprintf('  %s: %d fitted trials\n', ses, height(q)); end
end
prior = struct('label', cellstr(labels), 'shortName', cellfun(@(m) m.shortName, models, 'UniformOutput', false)', 'prior', cellfun(@(r) r.prior, Res, 'UniformOutput', false)');
static = struct('label', {}, 'name', {}, 'info', {}); for k = 1:nK, static(k) = struct('label', M.sregs(k).label, 'name', M.sregs(k).name, 'info', SI{k}); end
settings = struct('source', source, 'animal', animal, 'nSessions', numel(Rs), 'dropFirst', o.dropFirst, 'distFamily', string(o.distFamily), 'minBlock', o.minBlock, 'models', string(o.models), 'policyModels', {V}, 'policyLabels', labels, ...
    'nStarts', o.nStarts, 'ebIter', o.ebIter, 'minTrials', o.minTrials, 'regModels', regNames, 'regSettings', string(o.regSettings), 'regGroups', "phase", 'staticModels', stNames, 'staticFitRows', string(o.staticFitRows), ...
    'covariatesAvailable', covAvail, 'skipped', M.skipped, 'scoring', mode, 'shuffle', shf, 'nShuffle', nSh, 'shuffleSeed', o.shuffleSeed, 'runtime_s', toc, 'created', string(datetime('now')), 'matlab', string(version));
summary = vertcat(rows{:}); fits = cellfun(@(r) r.fits, Rs, 'UniformOutput', false); fits = vertcat(fits{:}); params = cellfun(@(r) r.params, Rs, 'UniformOutput', false); params = vertcat(params{:});
tr = cellfun(@(r) r.trials, Rs, 'UniformOutput', false); trials = vertcat(tr{:});
R = struct('animal', animal, 'sessions', {Rs}, 'summary', summary, 'trials', trials, 'fits', fits, 'params', params, 'prior', prior, 'static', static, 'settings', settings);
if o.outDir ~= ""
    writetable(summary, fullfile(char(o.outDir), animal + "_summary.csv")); save(fullfile(char(o.outDir), animal + "_summary.mat"), 'summary', 'fits', 'params', 'trials', 'prior', 'static', 'settings');
    if o.plot, ttPlotAnimalFit(R, 'outDir', char(o.outDir)); end
end
if o.verbose, fprintf('ttFitAnimalAll %s done: %d sessions in %.0f s\n', animal, numel(Rs), toc); end
end

function A = fitSet(Ta, dropped, S, animal, M, models, o, split, ref, full, rlOnly, vb)
% Every model fitted to the sessions of one animal, on all fitted trials (split false) or on the first nFit fitted trials
% of every session (split true, wrapNFit). Animal-level quantities: empirical-Bayes prior of the policy models (whole
% fits. A split fit uses the prior and, as its first start, the parameters of ref, the whole fit set of the same trial
% table), pooled prior of the static regressions and settings of the dynamic regressions per phase.
% full: parameter SD and mean densities. rlOnly: policy models alone (A.ses empty).
% A.ses, one element per session with 30 or more fitted trials: row (of S), session, T, dr, q, F (fit set of
% wrapScores and wrapSession), smode. A.Res per policy model, A.SI per static regression.
V = M.V; nV = numel(V); regs = M.regs; nG = numel(regs); nK = numel(M.sregs);
Df = struct('trials', Ta, 'sessions', S); Df.trials.cued = Ta.cued & ~dropped;
Mw = 0; try, pool = gcp('nocreate'); if ~isempty(pool), Mw = pool.NumWorkers; end, catch, end
Bp = ttSessionBlocks(Df, animal, 'minTrials', o.minTrials); nP = numel(Bp); Res = cell(nV, 1);
for k = 1:nV
    m = models{k}; ss = strings(nP, 1); th = nan(nP, m.nParam); sd = th; ef = nan(nP, 1); for s = 1:nP, ss(s) = string(Bp{s}.session); end
    if split
        pr = ref.Res{k}.prior; P0 = ref.Res{k}.params; Bc = Bp; mk = cell(nP, 1); st = cell(nP, 1); nSt = o.nStarts + 1; mfe = 6000 + 2000 * (m.nCov > 0);
        for s = 1:nP
            n = numel(Bp{s}.tau); mk{s} = (1:n)' <= wrapNFit(n); if m.nCov > 0, Bc{s}.C = ttCovariateMatrix(Bp{s}, m.cov, mk{s}); end
            j = find(P0.session == ss(s), 1); st{s} = zeros(0, 1); if ~isempty(j) && all(isfinite(P0{j, m.names})), st{s} = P0{j, m.names}'; end
        end
        parfor (s = 1:nP, Mw)
            [t, ft] = ttFitSession(Bc{s}, m, pr, 'nStarts', nSt - isempty(st{s}), 'llMask', mk{s}, 'start', st{s}, 'maxFunEvals', mfe); th(s, :) = t'; ef(s) = ft.exitflag;
        end
    elseif nP >= 2
        a = {'save', false, 'ebIter', o.ebIter, 'nStarts', o.nStarts, 'minTrials', o.minTrials, 'verbose', vb, 'sd', full};
        if m.nCov > 0
            nb = m.nParam - m.nCov;
            for j = 1:k - 1, if isequal(string(models{j}.names(:)), string(reshape(m.names(1:nb), [], 1))), a = [a, {'base', Res{j}}]; break; end, end %#ok<AGROW>
        end
        Res{k} = ttFitAnimal(Df, animal, m, a{:}); continue
    else
        pr = ttPrior(m);
        for s = 1:nP, [t, ft] = ttFitSession(Bp{s}, m, pr, 'nStarts', o.nStarts, 'sd', full); th(s, :) = t'; ef(s) = ft.exitflag; if full, sd(s, :) = ft.sd(:)'; end, end
    end
    P = [table(ss, 'VariableNames', {'session'}), array2table(th, 'VariableNames', m.names)]; P.exitflag = ef;
    Res{k} = struct('params', P, 'prior', pr, 'sd', [table(ss, 'VariableNames', {'session'}), array2table(sd, 'VariableNames', m.names)]);
end
A = struct('ses', struct('row', {}, 'session', {}, 'T', {}, 'dr', {}, 'q', {}, 'F', {}, 'smode', {}), 'Res', {Res}, 'SI', {cell(nK, 1)});
if rlOnly, return; end
% regressions over the animal's sessions, one group per phase
[Br, Sb] = ttSessionBlocks(Df, animal, 'minTrials', 30); RP = cell(nG, 1); RS = RP; RT = RP; SP = cell(nK, 1); SS = SP; SI = SP;
fr = string(o.staticFitRows); ft = "all"; if split, fr = "first70"; ft = "first70"; end
for k = 1:nK
    m = M.sregs(k); cv = "none"; if ~isempty(m.cov), cv = m.cov; end
    if ~isempty(Br), [SP{k}, SS{k}, SI{k}] = ttStaticRegFit(Br, 'model', m.model, 'covariates', cv, 'groups', string(Sb.phase), 'fitRows', fr, 'verbose', vb); end
end
for k = 1:nG, if ~isempty(Br), [RP{k}, RS{k}, RT{k}] = ttRegFitSessions(Br, 'model', regs(k), 'settings', o.regSettings, 'groups', string(Sb.phase), 'fitTrials', ft, 'verbose', vb); end, end
A.SI = SI;
for s = 1:height(S)
    ses = S.session(s); r = Ta.session == ses; [T, ~] = wrapInput(Ta(r, :), animal, ses); dr = dropped(r);
    q = T(T.cued & ~dr, :); n = height(q); if n < 30, if vb, fprintf('  %s: %d fitted trials, not fitted\n', ses, n); end; continue; end
    B = wrapBlock(q, ses, S.sessionIndex(s), S.phase(s), animal); nFit = n; if split, nFit = wrapNFit(n); end
    if split, Z = wrapDist(q.lickTime, q.delay, o.distFamily, o.minBlock, nFit); else, Z = wrapDist(q.lickTime, q.delay, o.distFamily, o.minBlock); end
    xg = zeros(0, 1); if full, xg = Z.curves{1}.x; end
    rl = struct('label', {}, 'model', {}, 'theta', {}, 'sd', {}, 'fit', {}, 'prior', {}, 'cols', {}, 'dens', {});
    for k = 1:nV
        j = find(Res{k}.params.session == ses, 1); m = models{k}; src = string(Res{k}.prior.source); th = nan(m.nParam, 1); sd = th; ef = NaN; Bk = B;
        if split && m.nCov > 0, Bk.C = ttCovariateMatrix(B, m.cov, (1:n)' <= nFit); end
        if ~isempty(j), th = Res{k}.params{j, m.names}'; ef = Res{k}.params.exitflag(j); if isfield(Res{k}, 'sd'), sd = Res{k}.sd{Res{k}.sd.session == ses, m.names}'; end, end
        [cols, dens] = wrapRL(th, Bk, m, xg); rl(k) = struct('label', M.labels(k), 'model', m, 'theta', th, 'sd', sd, 'fit', struct('exitflag', ef), 'prior', src, 'cols', cols, 'dens', dens);
    end
    sreg = struct('label', {}, 'name', {}, 'S', {}, 'info', {}, 'cols', {}, 'dens', {});
    for k = 1:nK
        m = M.sregs(k); i = []; if ~isempty(SS{k}), i = find(SS{k}.session == ses, 1); end
        if isempty(i), [cols, dens] = wrapStatic([], [], xg); sreg(k) = struct('label', m.label, 'name', m.name, 'S', [], 'info', [], 'cols', cols, 'dens', dens);
        else, [cols, dens] = wrapStatic(SP{k}(SP{k}.session == ses, :), SS{k}(i, :), xg); sreg(k) = struct('label', m.label, 'name', m.name, 'S', SS{k}(i, :), 'info', SI{k}([SI{k}.group] == SS{k}.group(i)), 'cols', cols, 'dens', dens); end
    end
    reg = struct('label', {}, 'spec', {}, 'S', {}, 'settings', {}, 'cols', {}, 'dens', {}); smode = strings(1, nG);
    for k = 1:nG
        if isempty(RS{k}), i = []; else, i = find(RS{k}.session == ses, 1); end
        if isempty(i)
            [cols, dens] = wrapReg([], regs(k), [], xg); reg(k) = struct('label', regs(k).name, 'spec', regs(k), 'S', [], 'settings', [], 'cols', cols, 'dens', dens); smode(k) = "";
        else
            [cols, dens] = wrapReg(RP{k}(RP{k}.session == ses, :), regs(k), RS{k}(i, :), xg);
            reg(k) = struct('label', regs(k).name, 'spec', regs(k), 'S', RS{k}(i, :), 'settings', RT{k}(RS{k}.fitIndex(i)), 'cols', cols, 'dens', dens); smode(k) = RS{k}.settingsMode(i);
        end
    end
    A.ses(end+1) = struct('row', s, 'session', ses, 'T', T, 'dr', dr, 'q', q, 'F', struct('Z', Z, 'rl', rl, 'sreg', sreg, 'reg', reg, 'split', split, 'nFit', nFit), 'smode', smode);
end
end

function r = summaryRow(Rk, s, labels, regs, mode)
F = Rk.fits; d = F(F.branch == "dist" & F.unit == "session", :); sm = jsondecode(Rk.dist.units.summary(1));
md = Rk.dist.units.predMedian(1); we = NaN; if isfield(sm, 'weight_exp'), we = sm.weight_exp; end
r = table(Rk.animal, Rk.session, s.sessionIndex, s.stage, s.phase, height(Rk.trials), sum(Rk.trials.cued), sum(Rk.trials.fitted), height(Rk.dist.units) - 1, md, we, d.llPerTrial, ...
    'VariableNames', {'animal', 'session', 'sessionIndex', 'stage', 'phase', 'nTrials', 'nCued', 'nFitted', 'nDelayBlocks', 'dist_median_s', 'dist_weightEarly', 'dist_llPerTrial'});
for k = 1:numel(labels), f = F(F.branch == "rl" & F.label == labels(k), :); L = "rl_" + labels(k) + "_"; r.(L + "llPerTrial") = f.llPerTrial; r.(L + "mae30") = f.mae30; r.(L + "r30") = f.r30; end
for k = 1:numel(regs)
    f = F(F.branch == "reg" & F.label == regs(k).name, :); L = "reg_" + regs(k).name + "_"; ll30 = NaN; if ~isempty(Rk.reg(k).S), ll30 = Rk.reg(k).S.ll30; end
    r.(L + "llPerTrial") = f.llPerTrial; r.(L + "ll30") = ll30; r.(L + "mae30") = f.mae30; r.(L + "r30") = f.r30; r.(L + "settingsMode") = mode(k);
end
if ismember('group', s.Properties.VariableNames), r.group = string(s.group); end
W = wrapWide(Rk); W = W(:, ~ismember(W.Properties.VariableNames, r.Properties.VariableNames)); r = [r, W];
end
