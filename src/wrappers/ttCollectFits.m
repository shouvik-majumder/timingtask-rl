function C = ttCollectFits(in, varargin)
%TTCOLLECTFITS  Collect the results of ttFitSessionAll for many sessions into one set of tables.
%
%   C = ttCollectFits(outDir)
%   C = ttCollectFits(outDir, 'pattern', '*_fits.mat', 'recursive', true, 'write', false)
%   C = ttCollectFits({R1, R2, ...})
%
%   Input
%     outDir       folder holding the files <session>_fits.mat written by ttFitSessionAll or
%                  ttFitAnimalAll with 'outDir' (variable R, one session per file)
%     {R1, ...}    cell array of result structures R of ttFitSessionAll
%   Options
%     'pattern'    file name pattern. Default '*_fits.mat'.
%     'recursive'  true (default) also reads the subfolders of outDir.
%     'write'      true writes sessions.csv, trials.csv, fits.csv and params.csv to outDir. A folder
%                  name writes them to that folder, with either input. Default false.
%
%   Output C
%     C.sessions  one row per session: session, animal, file, nTrials, nCued, nFitted, scoring, and
%                 one column per fitted quantity and score, <branch>_<label>_<param> and
%                 <branch>_<label>_<score> (dist_<param> for the lick-time distribution), with the
%                 values of R.params and R.fits of the session
%     C.trials    R.trials of all sessions, one row per trial, keys session and trialNum
%     C.fits      R.fits of all sessions, one row per fit
%     C.params    R.params of all sessions, one row per fitted quantity, with value and sd
%     C.files     files read (string column, empty for a cell array input)
%     C.skipped   files matching the pattern that hold no session result
%   The tables are stacked over the union of the columns of the sessions. A column absent from a
%   session (a model that was not fitted, a covariate that was not recorded) is NaN there. Rows are
%   ordered by animal and session.
%
%   Every session enters once. Two results with the same session name give the error
%   ttCollectFits:duplicateSession, which names the files.
p = inputParser; p.addParameter('pattern', '*_fits.mat'); p.addParameter('recursive', true); p.addParameter('write', false); p.parse(varargin{:}); o = p.Results;
Rs = {}; files = strings(0, 1); skipped = strings(0, 1); folder = "";
if iscell(in)
    Rs = in(:); files = strings(numel(Rs), 1);
elseif isstruct(in)
    Rs = {in}; files = "";
else
    folder = string(in); assert(exist(folder, 'dir') == 7, 'ttCollectFits:noFolder', 'Folder not found: %s', folder);
    if o.recursive, d = dir(fullfile(char(folder), '**', char(o.pattern))); else, d = dir(fullfile(char(folder), char(o.pattern))); end
    d = d(~[d.isdir]);
    for i = 1:numel(d)
        f = string(fullfile(d(i).folder, d(i).name)); w = whos('-file', char(f)); R = [];
        if any(strcmp({w.name}, 'R')), L = load(char(f), 'R'); R = L.R; end
        if isSessionResult(R), Rs{end+1, 1} = R; files(end+1, 1) = f; else, skipped(end+1, 1) = f; end %#ok<AGROW>
    end
end
assert(~isempty(Rs), 'ttCollectFits:noResults', 'No session result found.');
assert(all(cellfun(@isSessionResult, Rs)), 'ttCollectFits:input', 'Every element of the cell array is a result structure of ttFitSessionAll.');
names = cellfun(@(r) string(r.session), Rs); animals = cellfun(@(r) string(r.animal), Rs);
[u, ~, g] = unique(names); n = accumarray(g, 1); k = find(n > 1, 1);
if ~isempty(k)
    dup = files(g == k); dup(dup == "") = "(structure " + find(g == k & files == "") + ")";
    error('ttCollectFits:duplicateSession', 'Session %s occurs %d times: %s', u(k), n(k), strjoin(dup, ', '));
end
[~, ord] = sortrows([animals, names]); Rs = Rs(ord); files = files(ord);
rows = cell(numel(Rs), 1); tr = rows; ft = rows; pr = rows;
for i = 1:numel(Rs)
    R = Rs{i}; T = R.trials; sc = "none"; if ismember('scoring', R.fits.Properties.VariableNames), sc = R.fits.scoring(1); end
    r = table(string(R.session), string(R.animal), files(i), height(T), sum(T.cued), sum(T.fitted), sc, 'VariableNames', {'session', 'animal', 'file', 'nTrials', 'nCued', 'nFitted', 'scoring'});
    W = wrapWide(R); rows{i} = [r, W(:, ~ismember(W.Properties.VariableNames, r.Properties.VariableNames))]; tr{i} = T; ft{i} = R.fits; pr{i} = R.params;
end
C = struct('sessions', wrapStack(rows), 'trials', wrapStack(tr), 'fits', wrapStack(ft), 'params', wrapStack(pr), 'files', files(files ~= ""), 'skipped', skipped);
out = ""; if (ischar(o.write) || isstring(o.write)) && string(o.write) ~= "", out = string(o.write); elseif islogical(o.write) && o.write, out = folder; end
if islogical(o.write) && o.write, assert(out ~= "", 'ttCollectFits:write', 'With a cell array input, ''write'' names the folder of the csv files.'); end
if out ~= ""
    if ~exist(out, 'dir'), mkdir(out); end
    writetable(C.sessions, fullfile(char(out), 'sessions.csv')); writetable(C.trials, fullfile(char(out), 'trials.csv')); writetable(C.fits, fullfile(char(out), 'fits.csv')); writetable(C.params, fullfile(char(out), 'params.csv'));
end
end

function tf = isSessionResult(R)
tf = isstruct(R) && isscalar(R) && all(isfield(R, {'session', 'animal', 'trials', 'fits', 'params'})) && istable(R.trials) && istable(R.fits) && istable(R.params);
end
