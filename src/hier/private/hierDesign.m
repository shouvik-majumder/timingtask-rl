function M = hierDesign(D, o, st)
%HIERDESIGN  Rows, regressors and session-level fixed effects of the hierarchical regressions.
%
%   M = hierDesign(D, o)
%   M = hierDesign(D, o, st)
%
%   D   dataset structure (ttBuildDataset). o: options of hierOptions. st: standardisation of an
%       earlier fit (M.st). With st, regressors and session covariates are centred and scaled with
%       the stored values and the fixed-effect columns are those of the earlier fit.
%   Scored sequence of a session: the trials selected by o.rows (default D.trials.cued) with a
%   finite positive lick time, in trialNum order. Design rows: positions max(4, lags + 1)..n.
%
%   M.X         N x d, column 1 = 1, then the standardised regressors (undefined values = 0)
%   M.y, M.tsec log lick time (log s) and lick time (s)
%   M.fit       N x 1 logical, rows that enter the fit
%   M.ses       N x 1 session index, rows contiguous per session (M.i0, M.i1)
%   M.trialNum, M.trialRow   trial number and row of D.trials
%   M.sessions  rows of D.sessions in animal and sessionIndex order, sessions with design rows only
%   M.sesPhase, M.phases, M.sesAnimal, M.units, M.nA   phase index, phase names, index and names of
%               the units of the upper random-effect level (nA = 0 without that level)
%   M.F, M.fixedNames, M.names, M.mask, M.st
if nargin < 3, st = []; end
T = D.trials; Q = D.sessions; tv = string(T.Properties.VariableNames); qv = string(Q.Properties.VariableNames);
for c = ["animal", "session", "trialNum", "lickTime", "rewarded", "cued"], if ~ismember(c, tv), error('ttHier:input', 'D.trials has no column %s', c); end, end
for c = ["animal", "session", "sessionIndex"], if ~ismember(c, qv), error('ttHier:input', 'D.sessions has no column %s', c); end, end
Q.animal = string(Q.animal); Q.session = string(Q.session); if ~ismember("phase", qv), Q.phase = repmat("all", height(Q), 1); end, Q.phase = string(Q.phase);
if numel(unique(Q.session)) < height(Q), error('ttHier:input', 'the session names of D.sessions are not unique'); end
Q = sortrows(Q, {'animal', 'sessionIndex'}); nQ = height(Q);
% session covariates: log session index, stage index, log(1 + calendar days since the animal's previous session)
dprev = nan(nQ, 1);
if ismember("date", qv) && isdatetime(Q.date)
    dd = dateshift(Q.date, 'start', 'day'); j = find([false; Q.animal(2:end) == Q.animal(1:end-1)]); dprev(j) = max(days(dd(j) - dd(j - 1)), 0);
end
stg = nan(nQ, 1); if ismember("stageIndex", qv), stg = double(Q.stageIndex); end
L = [log(double(Q.sessionIndex)), stg, log1p(dprev)]; Lnames = ["logSessionIndex", "stageIndex", "logDaysSincePrev"];
% trials in session and trial order
nT = height(T); [tf, si] = ismember(string(T.session), Q.session); lt = double(T.lickTime);
rows = hierMask(o.rows, T, logical(T.cued), 'rows') & tf & isfinite(lt) & lt > 0; fitm = hierMask(o.fitRows, T, true(nT, 1), 'fitRows');
[~, ord] = sortrows([si, double(T.trialNum)]); ord = ord(tf(ord)); sa = si(ord);
rw = double(T.rewarded(ord)); rw(~(rw == 1)) = 0; firstA = [true; diff(sa) ~= 0]; a0 = find(firstA); ce = cumsum(rw) - rw; ce = ce - ce(a0(cumsum(firstA)));
sc = rows(ord); k = ord(sc); ss = sa(sc); n = numel(k); if n == 0, error('ttHier:input', 'no trial with a lick is selected'); end
first = [true; diff(ss) ~= 0]; s0 = find(first); pos = (1:n)' - s0(cumsum(first)) + 1;
y = log(lt(k)); R = 2 * double(T.rewarded(k) == 1) - 1; tn = double(T.trialNum(k));
raw = zeros(n, 0); names = "intercept";
for l = 1:o.lags
    yl = [nan(l, 1); y(1:n-l)]; Rl = [nan(l, 1); R(1:n-l)]; yl(pos <= l) = NaN; Rl(pos <= l) = NaN; raw = [raw, yl, Rl]; names = [names, "logLick" + l, "reward" + l]; %#ok<AGROW>
end
for c = o.preCue
    if ~ismember(c, tv), error('ttHier:covariates', 'D.trials has no column %s', c); end
    v = double(T.(c)(k)); raw = [raw, min(max(sign(v) .* log1p(abs(v)), -12), 12)]; names = [names, c]; %#ok<AGROW>
end
if o.within, v = tn; v(v <= -1) = NaN; raw = [raw, log1p(v), ce(sc) / 100]; names = [names, "logTrialNum", "cumRewards"]; end
keep = pos >= max(4, o.lags + 1); raw = raw(keep, :); ss = ss(keep); k = k(keep); y = y(keep); tn = tn(keep); N = numel(y);
if N == 0, error('ttHier:input', 'no session has %d or more trials with a lick', max(4, o.lags + 1)); end
[us, ~, ses] = unique(ss); Q = Q(us, :); L = L(us, :); S = numel(us); fit = fitm(k);
i0 = find([true; diff(ses) ~= 0]); i1 = [i0(2:end) - 1; N];
% phases in training order
canon = ["cueAssoc", "delayEarly", "delayLate", "fixed", "fixedPre", "switching", "fixedPost"];
if isempty(st), pres = unique(Q.phase)'; phases = [canon(ismember(canon, pres)), sort(pres(~ismember(pres, canon)))]; else, phases = st.phases; end
[okp, sesPhase] = ismember(Q.phase, phases); if ~all(okp), error('ttHier:phase', 'phase %s is absent from the fit', Q.phase(find(~okp, 1))); end
nP = numel(phases); rp = sesPhase(ses); dr = size(raw, 2);
% regressors centred and scaled per phase over the fitting rows
if isempty(st), st = struct('phases', phases, 'mu', zeros(nP, dr), 'sd', ones(nP, dr)); new = true; else, new = false; end
X = ones(N, dr + 1);
for kk = 1:nP
    sel = rp == kk; if ~any(sel), continue; end
    if new
        f = sel & fit; mu = zeros(1, dr); sd = ones(1, dr);
        if any(f), mu = mean(raw(f, :), 1, 'omitnan'); end, if sum(f) > 1, sd = std(raw(f, :), 0, 1, 'omitnan'); end
        mu(~isfinite(mu)) = 0; sd(~isfinite(sd) | sd <= 0) = 1; st.mu(kk, :) = mu; st.sd(kk, :) = sd;
    end
    X(sel, 2:end) = (raw(sel, :) - st.mu(kk, :)) ./ st.sd(kk, :);
end
X(~isfinite(X)) = 0;
% session-level fixed effects
tok = strsplit(o.fixedEffects, "+"); F = zeros(S, 0); fn = strings(1, 0);
if ismember("constant", tok), F = ones(S, 1); fn = "constant"; end
if ismember("phase", tok), F = double(sesPhase == 1:nP); fn = phases; end
if ismember("session", tok)
    if new, st.fixedMu = mean(L, 1, 'omitnan'); st.fixedSd = std(L, 0, 1, 'omitnan'); st.fixedUse = isfinite(st.fixedSd) & st.fixedSd > 0; end
    Z = (L - st.fixedMu) ./ st.fixedSd; Z(~isfinite(Z)) = 0; F = [F, Z(:, st.fixedUse)]; fn = [fn, Lnames(st.fixedUse)];
end
if new, st.extraUse = true(1, numel(o.extraFixed)); end
for j = 1:numel(o.extraFixed)
    c = o.extraFixed(j); if ~ismember(c, qv), error('ttHier:fixedEffects', 'D.sessions has no column %s', c); end
    v = double(Q.(c)); v(~isfinite(v)) = 0; if new, st.extraUse(j) = any(v ~= 0); end
    if st.extraUse(j), F = [F, v]; fn = [fn, c]; end %#ok<AGROW>
end
if new && rank(F) < size(F, 2), error('ttHier:fixedEffects', 'the session-level fixed effects (%s) are linearly dependent over the %d sessions. Use fewer terms in ''fixedEffects''.', strjoin(fn, ', '), S); end
% upper random-effect level
ul = o.upperLevel; if ul == "animal" && numel(unique(Q.animal)) < 2, ul = "none"; end
switch ul
    case "animal", [units, ~, sesAnimal] = unique(Q.animal);
    case "animalPhase", [units, ~, sesAnimal] = unique(Q.animal + ":" + Q.phase);
    otherwise, units = strings(0, 1); sesAnimal = zeros(S, 1);
end
M = struct('X', X, 'y', y, 'tsec', exp(y), 'fit', fit, 'ses', ses, 'i0', i0, 'i1', i1, 'trialNum', tn, 'trialRow', k, 'sessions', Q, 'nS', S, 'sesPhase', sesPhase, 'phases', phases, ...
    'sesAnimal', sesAnimal, 'units', units, 'nA', numel(units), 'F', F, 'fixedNames', fn, 'names', names, 'mask', true(dr + 1, size(F, 2)), 'st', st);
end

function m = hierMask(v, T, dflt, name)
% logical selection of the rows of D.trials from a logical vector or the name of a logical column
if isempty(v), m = dflt; elseif islogical(v), m = v(:); else, m = logical(T.(char(v))); end
if numel(m) ~= height(T), error('ttHier:input', '''%s'' has %d elements and D.trials has %d rows', name, numel(m), height(T)); end
end
