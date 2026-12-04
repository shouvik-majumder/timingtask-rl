function R = ttFitAnimalAll(in, animal, varargin)
%TTFITANIMALALL  Fit every session of one animal with the lick-time distribution, the policy models (empirical Bayes) and the dynamic regressions.
%
%   R = ttFitAnimalAll(D, animal)
%   R = ttFitAnimalAll(root, animal, 'outDir', d, 'plot', true)
%   R = ttFitAnimalAll(in, animal, 'policyModels', V, 'policyLabels', L, 'regModels', ["TR2_mix", "TR2_log_t"], 'regSettings', "auto", ...
%                      'distFamily', 'ln_exp', 'minBlock', 80, 'dropFirst', 0, 'ebIter', 8, 'nStarts', 3, 'minTrials', 50, ...
%                      'sessions', {...}, 'buildOptions', {...}, 'verbose', true)
%
%   Input
%     D        dataset structure (ttBuildDataset, ttSimulateDataset) holding the animal's sessions
%     root     folder with one subfolder per animal of processed or Bpod session files. The dataset
%              is built by ttBuildDataset(root, animal, buildOptions{:}) (for the Bpod layout pass
%              'buildOptions', {'pattern', fullfile('*', 'Session Data', '*.mat')})
%     animal   animal name
%   Options: 'dropFirst', 'distFamily', 'minBlock', 'policyModels', 'policyLabels', 'regModels',
%   'nStarts', 'outDir', 'plot' as in ttFitSessionAll, and
%     'regSettings'  'settings' of ttRegFitSessions with one group per phase: "auto" (default)
%                    fits the settings crossfold within a phase that has 2 or more sessions and on
%                    the session itself otherwise, "self", "crossfold"
%     'ebIter'       empirical-Bayes iterations of ttFitAnimal. Default 8.
%     'minTrials'    fewest fitted trials of a session for the policy models (ttFitAnimal).
%                    Default 50. Sessions with fewer than 30 fitted trials are not fitted at all.
%     'sessions'     subset of session names
%
%   Per session, the fitted trials are the cued trials after the first 'dropFirst' trials.
%   Distribution: as in ttFitSessionAll, per session and per delay block.
%   Policy models: ttFitAnimal over the animal's sessions (empirical-Bayes prior, then a MAP fit
%   per session), then ttForward with each session's parameters for the per-trial latent
%   variables. With fewer than 2 sessions the default prior ttPrior is used (ttFitSession).
%   Regressions: ttRegFitSessions over the animal's sessions with 'groups' = phase.
%
%   Output
%     R.sessions  cell array, one ttFitSessionAll result structure per session (trials, fits,
%                 params, dist, rl, reg, settings)
%     R.summary   one row per session: animal, session, sessionIndex, stage, phase, nTrials, nCued,
%                 nFitted, nDelayBlocks, dist_median_s, dist_weightEarly, dist_llPerTrial, and per
%                 policy model rl_<label>_llPerTrial, rl_<label>_mae30 (s), rl_<label>_r30, per
%                 regression reg_<label>_llPerTrial, reg_<label>_ll30, reg_<label>_mae30 (s),
%                 reg_<label>_r30, reg_<label>_settingsMode
%     R.trials, R.fits, R.params   the per-session tables stacked
%     R.prior     per policy model: label, shortName, prior (ttFitAnimal Res.prior)
%     R.settings  options and model lists
%   With 'outDir': <outDir>/<session>_fits.mat (variable R of that session) and <session>_trials.csv
%   for every session, <animal>_summary.csv and <animal>_summary.mat (variables summary, fits,
%   params, prior, settings), and with 'plot' the ttPlotSessionFit figures of every session.
p = inputParser;
p.addParameter('outDir', '', @(x) ischar(x) || isstring(x)); p.addParameter('dropFirst', 0, @(x) isnumeric(x) && x >= 0);
p.addParameter('policyModels', {}, @iscell); p.addParameter('policyLabels', strings(0), @(x) isstring(x) || iscellstr(x));
p.addParameter('regModels', ["TR2_mix", "TR2_log_t"], @(x) isstring(x) || iscellstr(x) || isstruct(x)); p.addParameter('regSettings', "auto", @(x) ismember(string(x), ["auto", "self", "crossfold"]));
p.addParameter('distFamily', 'ln_exp', @ischar); p.addParameter('minBlock', 80, @isnumeric); p.addParameter('nStarts', 3, @isnumeric); p.addParameter('ebIter', 8, @isnumeric);
p.addParameter('minTrials', 50, @isnumeric); p.addParameter('sessions', {}, @(x) iscell(x) || isstring(x)); p.addParameter('buildOptions', {}, @iscell);
p.addParameter('plot', false, @islogical); p.addParameter('verbose', true, @islogical);
p.parse(varargin{:}); o = p.Results; animal = string(animal); tic;
if isstruct(in), D = in; source = "dataset"; else, D = ttBuildDataset(char(in), animal, o.buildOptions{:}); source = string(in); end
[V, labels, regs] = wrapDefaults(o.policyModels, o.policyLabels, o.regModels);
S = sortrows(D.sessions(D.sessions.animal == animal, :), 'sessionIndex'); if ~isempty(o.sessions), S = S(ismember(S.session, string(o.sessions)), :); end
if isempty(S), error('ttFitAnimalAll:animal', 'no sessions of %s', animal); end
Ta = D.trials(D.trials.animal == animal & ismember(D.trials.session, S.session), :); Ta = sortrows(Ta, {'sessionIndex', 'trialNum'});
[g, ~] = findgroups(Ta.session); rk = zeros(height(Ta), 1); for i = 1:max(g), j = find(g == i); rk(j) = 1:numel(j); end
dropped = rk <= o.dropFirst; Df = struct('trials', Ta, 'sessions', S); Df.trials.cued = Ta.cued & ~dropped;
if o.verbose, fprintf('ttFitAnimalAll %s: %d sessions\n', animal, height(S)); end
% policy models over the animal's sessions
Bp = ttSessionBlocks(Df, animal, 'minTrials', o.minTrials); Res = cell(numel(V), 1); models = cell(numel(V), 1);
for k = 1:numel(V)
    models{k} = ttModel(V{k}{:});
    if numel(Bp) >= 2
        Res{k} = ttFitAnimal(Df, animal, models{k}, 'save', false, 'ebIter', o.ebIter, 'nStarts', o.nStarts, 'minTrials', o.minTrials, 'verbose', o.verbose);
    else
        pr = ttPrior(models{k}); ss = strings(numel(Bp), 1); th = nan(numel(Bp), models{k}.nParam); ef = nan(numel(Bp), 1);
        for s = 1:numel(Bp), [t, ft] = ttFitSession(Bp{s}, models{k}, pr, 'nStarts', o.nStarts); th(s, :) = t'; ef(s) = ft.exitflag; ss(s) = string(Bp{s}.session); end
        P = [table(ss, 'VariableNames', {'session'}), array2table(th, 'VariableNames', models{k}.names)]; P.exitflag = ef; Res{k} = struct('params', P, 'prior', pr);
    end
end
% regressions over the animal's sessions, one group per phase
[Br, Sb] = ttSessionBlocks(Df, animal, 'minTrials', 30); RP = cell(numel(regs), 1); RS = RP; RT = RP;
for k = 1:numel(regs), if ~isempty(Br), [RP{k}, RS{k}, RT{k}] = ttRegFitSessions(Br, 'model', regs(k), 'settings', o.regSettings, 'groups', string(Sb.phase)); end, end
% per session
Rs = {}; rows = {};
for s = 1:height(S)
    ses = S.session(s); [T, ~] = wrapInput(Ta(Ta.session == ses, :), animal, ses); dr = dropped(Ta.session == ses);
    q = T(T.cued & ~dr, :); if height(q) < 30, if o.verbose, fprintf('  %s: %d fitted trials, not fitted\n', ses, height(q)); end; continue; end
    B = struct('tau', q.lickTime, 'R', double(q.rewarded), 'delay', q.delay, 'trialNum', q.trialNum, 'session', char(ses), 'sessionIndex', S.sessionIndex(s), 'phase', char(S.phase(s)), 'animal', char(animal));
    Z = wrapDist(q.lickTime, q.delay, o.distFamily, o.minBlock);
    rl = struct('label', {}, 'model', {}, 'theta', {}, 'fit', {}, 'prior', {}, 'cols', {});
    for k = 1:numel(V)
        j = find(Res{k}.params.session == ses, 1); m = models{k}; src = string(Res{k}.prior.source);
        if isempty(j)
            rl(k) = struct('label', labels(k), 'model', m, 'theta', nan(m.nParam, 1), 'fit', struct('exitflag', NaN), 'prior', src, 'cols', emptyCols({'trialNum', 'timedMedian', 'uz', 'step', 'delta', 'rho', 'resp', 'predMedian', 'surprise', 'est', 'piEarly', 'logLik'}));
        else
            th = Res{k}.params{j, m.names}'; rl(k) = struct('label', labels(k), 'model', m, 'theta', th, 'fit', struct('exitflag', Res{k}.params.exitflag(j)), 'prior', src, 'cols', wrapRL(th, B, m));
        end
    end
    reg = struct('label', {}, 'spec', {}, 'S', {}, 'settings', {}, 'cols', {}); smode = strings(1, numel(regs));
    for k = 1:numel(regs)
        if isempty(RS{k}), i = []; else, i = find(RS{k}.session == ses, 1); end
        if isempty(i)
            reg(k) = struct('label', regs(k).name, 'spec', regs(k), 'S', [], 'settings', [], 'cols', emptyCols({'trialNum', 'pred', 'bias', 'biasLog', 'biasStep', 'err', 'qExp', 'w', 'logLik'})); smode(k) = "";
        else
            reg(k) = struct('label', regs(k).name, 'spec', regs(k), 'S', RS{k}(i, :), 'settings', RT{k}(RS{k}.fitIndex(i)), 'cols', wrapReg(RP{k}(RP{k}.session == ses, :), regs(k))); smode(k) = RS{k}.settingsMode(i);
        end
    end
    settings = struct('source', source, 'animal', animal, 'session', ses, 'sessionIndex', S.sessionIndex(s), 'stage', S.stage(s), 'phase', S.phase(s), 'dropFirst', o.dropFirst, ...
        'nTrials', height(T), 'nCued', sum(T.cued), 'nFitted', height(q), 'distFamily', string(o.distFamily), 'minBlock', o.minBlock, 'policyModels', {V}, 'policyLabels', labels, ...
        'policyShortNames', string(cellfun(@(m) m.shortName, models, 'UniformOutput', false))', 'prior', string(cellfun(@(r) r.prior.source, Res, 'UniformOutput', false))', 'nStarts', o.nStarts, 'ebIter', o.ebIter, ...
        'regModels', [regs.name], 'regSettings', smode, 'created', string(datetime('now')), 'matlab', string(version));
    Rk = wrapSession(T, dr, Z, rl, reg, settings); Rs{end+1} = Rk; %#ok<AGROW>
    rows{end+1} = summaryRow(Rk, S(s, :), labels, regs, smode); %#ok<AGROW>
    if o.outDir ~= "", wrapSave(Rk, char(o.outDir)); end
    if o.plot, ttPlotSessionFit(Rk, 'outDir', char(o.outDir)); end
    if o.verbose, fprintf('  %s: %d fitted trials\n', ses, height(q)); end
end
prior = struct('label', cellstr(labels), 'shortName', cellfun(@(m) m.shortName, models, 'UniformOutput', false)', 'prior', cellfun(@(r) r.prior, Res, 'UniformOutput', false)');
settings = struct('source', source, 'animal', animal, 'nSessions', numel(Rs), 'dropFirst', o.dropFirst, 'distFamily', string(o.distFamily), 'minBlock', o.minBlock, 'policyModels', {V}, 'policyLabels', labels, ...
    'nStarts', o.nStarts, 'ebIter', o.ebIter, 'minTrials', o.minTrials, 'regModels', [regs.name], 'regSettings', string(o.regSettings), 'regGroups', "phase", 'runtime_s', toc, 'created', string(datetime('now')), 'matlab', string(version));
summary = vertcat(rows{:}); fits = cellfun(@(r) r.fits, Rs, 'UniformOutput', false); fits = vertcat(fits{:}); params = cellfun(@(r) r.params, Rs, 'UniformOutput', false); params = vertcat(params{:});
tr = cellfun(@(r) r.trials, Rs, 'UniformOutput', false);
R = struct('animal', animal, 'sessions', {Rs}, 'summary', summary, 'trials', vertcat(tr{:}), 'fits', fits, 'params', params, 'prior', prior, 'settings', settings);
if o.outDir ~= ""
    writetable(summary, fullfile(char(o.outDir), animal + "_summary.csv")); save(fullfile(char(o.outDir), animal + "_summary.mat"), 'summary', 'fits', 'params', 'prior', 'settings');
end
if o.verbose, fprintf('ttFitAnimalAll %s done: %d sessions in %.0f s\n', animal, numel(Rs), toc); end
end

function C = emptyCols(names)
C = array2table(zeros(0, numel(names)), 'VariableNames', names);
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
end
