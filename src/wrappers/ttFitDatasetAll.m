function R = ttFitDatasetAll(D, outDir, varargin)
%TTFITDATASETALL  Fit every animal of a dataset with ttFitAnimalAll and write one table per session and one per trial.
%
%   R = ttFitDatasetAll(D, outDir)
%   R = ttFitDatasetAll(D, outDir, 'animals', ["M01", "M02"], 'resume', true, 'models', "quick", 'plot', false, 'verbose', true, ...)
%   R = ttFitDatasetAll(D, outDir, 'scoring', "both", 'shuffle', "all", 'nShuffle', 1, 'shuffleSeed', 1)
%
%   D is a dataset structure (ttBuildDataset, ttSimulateDataset). Every animal of D.sessions (or of
%   'animals') is fitted by ttFitAnimalAll(D, animal, 'outDir', <outDir>/<animal>, ...). Options
%   other than 'animals', 'resume' and 'verbose' are passed to ttFitAnimalAll, among them 'scoring'
%   ("split" by default: scores on the last 30 % of every session from fits on its first 70 %,
%   "shuffle", "both", "none"), 'shuffle', 'nShuffle' and 'shuffleSeed'. A saved animal keeps the
%   scoring mode it was fitted with.
%   Animals run in parallel when a parallel pool is open (no pool is started), one animal per
%   worker. With 'resume' true (default) an animal with a saved <outDir>/<animal>/<animal>_summary.mat
%   is read from that file. An animal whose fit fails is reported in R.failed and the loop continues.
%   Group labels: the column group of D.sessions is copied to the output tables. It enters no fit.
%
%   R.sessions  one row per fitted session: the R.summary rows of ttFitAnimalAll (animal, session,
%               sessionIndex, stage, phase, group, trial counts, scores, and one column per fitted
%               quantity named <branch>_<label>_<param>). Columns absent for an animal are NaN.
%   R.trials    one row per trial: the R.trials rows of ttFitAnimalAll with group, sessionIndex and
%               phase, keyed by session and trialNum (or bpodTrial)
%   R.fits, R.params   the per-fit and per-quantity tables stacked, with animal and group. R.fits
%               carries the score columns of ttFitSessionAll (scores of the session, the scores of the
%               shuffled copies with the suffix _sh, heldOut, scoring, nShuffle).
%   R.failed    table animal, message
%   R.settings  animals, options, runtime_s
%   Files: <outDir>/sessions.csv, trials.csv, fits.csv, params.csv, dataset_fits.mat (variable R),
%   and per animal the files of ttFitAnimalAll in <outDir>/<animal>.
p = inputParser; p.KeepUnmatched = true; p.addParameter('animals', strings(0), @(x) isstring(x) || iscellstr(x) || ischar(x)); p.addParameter('resume', true, @islogical); p.addParameter('verbose', true, @islogical);
p.parse(varargin{:}); o = p.Results; pass = [fieldnames(p.Unmatched), struct2cell(p.Unmatched)]'; pass = pass(:)'; t0 = tic; outDir = char(outDir);
an = unique(D.sessions.animal, 'stable')'; if ~isempty(o.animals), an = an(ismember(an, string(o.animals))); end
if isempty(an), error('ttFitDatasetAll:animals', 'no animals to fit'); end
if ~exist(outDir, 'dir'), mkdir(outDir); end
nA = numel(an); out = cell(nA, 1); msg = strings(nA, 1); M = 0; try, pool = gcp('nocreate'); if ~isempty(pool), M = pool.NumWorkers; end, catch, end
res = o.resume; vb = o.verbose;
parfor (i = 1:nA, M)
    [out{i}, msg(i)] = fitAnimal(D, an(i), fullfile(outDir, char(an(i))), res, vb, pass);
end
ok = ~cellfun(@isempty, out); ses = cell(nA, 1); tr = ses; ft = ses; pm = ses; gcol = ismember('group', D.sessions.Properties.VariableNames);
for i = find(ok)'
    L = out{i}; g = ""; if gcol, g = string(D.sessions.group(find(D.sessions.animal == an(i), 1))); end
    s = L.summary; s.group = repmat(g, height(s), 1); s = movevars(s, 'group', 'After', 'phase'); ses{i} = s;
    t = L.trials; [~, loc] = ismember(t.session, s.session); t.group = repmat(g, height(t), 1); t.sessionIndex = s.sessionIndex(loc); t.phase = s.phase(loc);
    tr{i} = movevars(t, {'group', 'sessionIndex', 'phase'}, 'After', 'animal');
    f = L.fits; f.animal = repmat(an(i), height(f), 1); f.group = repmat(g, height(f), 1); ft{i} = movevars(f, {'animal', 'group'}, 'Before', 'session');
    q = L.params; q.animal = repmat(an(i), height(q), 1); q.group = repmat(g, height(q), 1); pm{i} = movevars(q, {'animal', 'group'}, 'Before', 'session');
end
R = struct('sessions', wrapStack(ses), 'trials', wrapStack(tr), 'fits', wrapStack(ft), 'params', wrapStack(pm), 'failed', table(an(~ok)', msg(~ok), 'VariableNames', {'animal', 'message'}), ...
    'settings', struct('animals', an, 'options', {pass}, 'resume', o.resume, 'runtime_s', toc(t0), 'created', string(datetime('now')), 'matlab', string(version)));
if any(ok)
    writetable(R.sessions, fullfile(outDir, 'sessions.csv')); writetable(R.trials, fullfile(outDir, 'trials.csv')); writetable(R.fits, fullfile(outDir, 'fits.csv')); writetable(R.params, fullfile(outDir, 'params.csv'));
end
save(fullfile(outDir, 'dataset_fits.mat'), 'R');
if o.verbose, fprintf('ttFitDatasetAll: %d animals fitted, %d failed, %.0f s\n', sum(ok), sum(~ok), toc(t0)); end
end

function [L, msg] = fitAnimal(D, a, dirA, resume, verbose, pass)
% summary tables of one animal, from the saved file when present
L = []; msg = ""; f = fullfile(dirA, char(a + "_summary.mat"));
try
    if ~(resume && exist(f, 'file')), ttFitAnimalAll(D, a, 'outDir', dirA, 'verbose', verbose, pass{:}); elseif verbose, fprintf('ttFitDatasetAll: %s read from %s\n', a, f); end
    L = load(f, 'summary', 'trials', 'fits', 'params');
catch ME
    msg = string(ME.message); if verbose, fprintf('ttFitDatasetAll: %s failed: %s\n', a, ME.message); end
end
end
