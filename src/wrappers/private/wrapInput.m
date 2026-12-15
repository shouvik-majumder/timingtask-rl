function [T, source] = wrapInput(in, animal, session)
%WRAPINPUT  Trial table of one session with the columns of ttLoadSession from a file, a structure or a table.
%
%   [T, source] = wrapInput(in, animal, session)
%
%   in: path of a processed or Bpod session file, path of a file holding a trial table (a .mat
%   file with a table variable, or a .csv file), a processed structure S, a Bpod SessionData
%   structure, a table with at least lickTime (s), or a session structure with fields tau (s), R and
%   optionally delay, trialNum, session (as from ttSessionBlocks, ttRegSimulate, ttSimulate).
%   animal and session (strings, "" to keep) override the names found in the input.
%   T columns: animal, session, trialNum, bpodTrial, lickTime, outcome, rewarded, delay, cued, noCue,
%   and the covariate columns preCue_<name> of the input (table columns, or the fields cov and
%   covNames of a session structure), one row per trial, sorted by trialNum. source: file path or the class of the input.
%   A trial table read from a file without the column session takes the file name as session.
source = "";
if ischar(in) || isstring(in)
    source = string(in); [~, nm, ext] = fileparts(char(in)); tab = [];
    if strcmpi(ext, '.csv')
        tab = readtable(char(in), 'TextType', 'string');
    elseif strcmpi(ext, '.mat')
        w = whos('-file', char(in)); k = find(strcmp({w.class}, 'table'), 1);
        if ~isempty(k) && ~any(ismember({w.name}, {'S', 'SessionData'})), L = load(char(in), w(k).name); tab = L.(w(k).name); end
    end
    if isempty(tab), T = ttLoadSession(char(in), 'animal', animal, 'session', session); return; end
    in = tab; if ~ismember('session', in.Properties.VariableNames), in.session = repmat(string(nm), height(in), 1); end
end
if isstruct(in) && (isfield(in, 'RawEvents') || isfield(in, 'Trial'))
    T = ttLoadSession(in, 'animal', animal, 'session', session); source = "structure"; return
end
if isstruct(in)
    n = numel(in.tau); q = table((1:n)', in.tau(:), 'VariableNames', {'trialNum', 'lickTime'});
    if isfield(in, 'trialNum') && numel(in.trialNum) == n, q.trialNum = in.trialNum(:); end
    q.rewarded = logical(in.R(:)); if isfield(in, 'delay') && numel(in.delay) == n, q.delay = in.delay(:); end
    if isfield(in, 'session'), q.session = repmat(string(in.session), n, 1); end
    if isfield(in, 'animal'), q.animal = repmat(string(in.animal), n, 1); end
    if isfield(in, 'cov') && isfield(in, 'covNames') && size(in.cov, 1) == n, q = [q, array2table(in.cov, 'VariableNames', cellstr(in.covNames))]; end
    in = q; source = "session structure";
elseif source == ""
    source = "table";
end
T = in; n = height(T); v = T.Properties.VariableNames;
if ~ismember('trialNum', v), T.trialNum = (1:n)'; end
if ~ismember('bpodTrial', v), T.bpodTrial = T.trialNum; end
if ~ismember('outcome', v), T.outcome = double(T.rewarded); T.outcome(~(isfinite(T.lickTime) & T.lickTime > 0)) = 2; end
if ~ismember('rewarded', v), T.rewarded = T.outcome == 1; end
if ~ismember('delay', v), T.delay = nan(n, 1); end
if ~ismember('cued', v), T.cued = ismember(T.outcome, [0 1]) & isfinite(T.lickTime) & T.lickTime > 0; end
if ~ismember('noCue', v), T.noCue = T.outcome == 3; end
if ~ismember('animal', v), T.animal = repmat("", n, 1); end
if ~ismember('session', v), T.session = repmat("session", n, 1); end
if string(animal) ~= "", T.animal(:) = string(animal); end
if string(session) ~= "", T.session(:) = string(session); end
T.animal = string(T.animal); T.session = string(T.session); T.rewarded = logical(T.rewarded); T.cued = logical(T.cued); T.noCue = logical(T.noCue);
v = T.Properties.VariableNames; cv = v(startsWith(v, 'preCue_') & ~strcmp(v, 'preCue_trialInterval'));
T = sortrows(T(:, [{'animal', 'session', 'trialNum', 'bpodTrial', 'lickTime', 'outcome', 'rewarded', 'delay', 'cued', 'noCue'}, cv]), 'trialNum');
end
