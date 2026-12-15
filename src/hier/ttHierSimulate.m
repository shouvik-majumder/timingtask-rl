function D = ttHierSimulate(varargin)
%TTHIERSIMULATE  Simulated cohort drawn from the hierarchical static regression, with lines and groups of animals.
%
%   D = ttHierSimulate()
%   D = ttHierSimulate('nAnimals', 24, 'nTrials', 250, 'sessionsPerPhase', [2 3 3 3], 'seed', 1, 'drift', 0, 'groupEffect', E)
%   D = ttHierSimulate('groups', ["A_mut", "A_wt", "B_mut", "B_wt"], 'groupSizes', [12 8 7 6], ...
%                      'phases', ["cueAssoc", "delayEarly", "delayLate", "fixedPre", "switching", "fixedPost"], 'sessionsPerPhase', [2 4 4 3 4 4])
%
%   Groups: 'groups' is a string array of labels of the form <line>_<name> (default L1_wt, L1_mut,
%   L2_wt, L2_mut, lines L1 and L2). Animals are assigned to the groups in turn, or in blocks of
%   'groupSizes' animals per group (nAnimals is then the sum).
%   Phases: 'phases' is a subset of cueAssoc, delayEarly, delayLate, fixed, fixedPre, switching,
%   fixedPost (delays 0.1, 0.6, 1.2, 1.8, 1.8, 1.4, 1.8 s, generating intercepts -1.3, -0.55,
%   -0.05, 0.3, 0.3, 0.15, 0.3 log s). Default: the first four. Every animal runs the phases in
%   the given order with sessionsPerPhase sessions each, one session per weekday.
%   Generating model of trial t of session s (y = log lick time, R = +1 rewarded, -1 not):
%     mu_t = a_s + sum_j c_sj r_tj
%     a_s  = intercept(phase) + group effect + u_a + v_s,   u_a ~ N(0, sdAnimal^2), v_s ~ N(0, sdSession^2)
%     c_sj = coef_j + group effect + N(0, sdAnimalSlope^2) per animal + N(0, sdSlope^2) per session
%            (sdAnimalSlope default 0, both terms for the nonzero coef_j only)
%     r_t  = [y_(t-1), R_(t-1), y_(t-2), R_(t-2), nine before-cue covariates after the transform
%            sign(v) log(1 + |v|), log(1 + trialNum), rewarded trials before t / 100]
%     with probability 1 - pi_s the lick time is exp(mu_t + sigma_s e_t), e_t ~ N(0, 1), and
%     Exponential(lambda_s) otherwise. log sigma_s, logit pi_s and log lambda_s carry animal and
%     session effects with the SDs of 'scaleSD'.
%   'drift' > 0 adds a random walk with that step SD (log s per trial) to a_s within the session.
%   'groupEffect' is a structure array with fields group, phase (string array), coef (name of a
%   regressor or "intercept") and value, added to the coefficient of the sessions of that group
%   and phase. Default: L1_mut has +0.6 on the intercept and -0.08 on reward1 in delayLate and
%   fixed. Line L2 has no group effect.
%   The trial is rewarded when the lick time is at or above the delay.
%
%   D has the layout of ttBuildDataset: D.trials (animal, session, trialNum, lickTime, outcome,
%   rewarded, delay, cued, noCue, sessionIndex, stage, phase, the nine preCue_* columns) and
%   D.sessions (animal, session, sessionIndex, date, nTrials, nCued, nRewarded, nNoCue, delayLevels,
%   delayMean, stage, phase, stageIndex, stageIndexFromEnd, group, line).
%   D.truth: names (regressors in the order of r_t), intercept (per phase), coef, sdAnimal,
%   sdSession, sdSlope, sdAnimalSlope, sigma, pi, lambda, scaleSD, drift, groupEffect, and sessions (table with
%   the generating a_s and c_s of every session).
dflt = struct('group', {"L1_mut", "L1_mut"}, 'phase', {["delayLate", "fixed"], ["delayLate", "fixed"]}, 'coef', {"intercept", "reward1"}, 'value', {0.6, -0.08});
p = inputParser; p.addParameter('nAnimals', 24, @isnumeric); p.addParameter('nTrials', 250, @isnumeric); p.addParameter('sessionsPerPhase', [2 3 3 3], @isnumeric);
p.addParameter('seed', 1, @isnumeric); p.addParameter('drift', 0, @isnumeric); p.addParameter('groupEffect', dflt, @isstruct);
p.addParameter('sdAnimal', 0.25, @isnumeric); p.addParameter('sdSession', 0.30, @isnumeric); p.addParameter('sdSlope', 0.02, @isnumeric); p.addParameter('sdAnimalSlope', 0, @isnumeric); p.addParameter('scaleSD', [0.15 0.2 0.4 0.3], @(x) isnumeric(x) && numel(x) == 4);
p.addParameter('groups', ["L1_wt", "L1_mut", "L2_wt", "L2_mut"], @(x) isstring(x) || iscellstr(x)); p.addParameter('groupSizes', [], @isnumeric);
p.addParameter('phases', ["cueAssoc", "delayEarly", "delayLate", "fixed"], @(x) isstring(x) || iscellstr(x));
p.parse(varargin{:}); o = p.Results; rs = RandStream('mt19937ar', 'Seed', o.seed);
allPhases = ["cueAssoc", "delayEarly", "delayLate", "fixed", "fixedPre", "switching", "fixedPost"]; phases = reshape(string(o.phases), 1, []); [okp, pix] = ismember(phases, allPhases); nPh = numel(phases);
if ~all(okp), error('ttHier:input', 'unknown phase %s', phases(find(~okp, 1))); end
if numel(o.sessionsPerPhase) ~= nPh, error('ttHier:input', '''sessionsPerPhase'' needs one value per phase'); end
allStages = ["cueAssociation", "delayTraining", "delayTraining", "fixedDelay", "fixedDelay", "switching", "fixedDelay"]; allDelays = [0.1 0.6 1.2 1.8 1.8 1.4 1.8]; allIcpt = [-1.3, -0.55, -0.05, 0.3, 0.3, 0.15, 0.3];
stages = allStages(pix); delays = allDelays(pix);
cov = "preCue_" + ["tSession", "cueInterval", "nLicks", "stopLickPeriod", "stopLickTimer", "sinceLastLick", "itiLicks", "itiDuration", "itiLickRate"];
names = ["logLick1", "reward1", "logLick2", "reward2", cov, "logTrialNum", "cumRewards"]; nr = numel(names);
coef = [0.15, -0.06, 0.05, -0.02, 0, 0.03, -0.02, 0, -0.03, -0.04, 0, 0.05, -0.03, 0.04, 0.05]; icpt = allIcpt(pix);
sigma = 0.3; w0 = 0.1; lambda = 3; groups = reshape(string(o.groups), 1, []); n = o.nTrials; gOf = 1 + mod((1:o.nAnimals) - 1, numel(groups));
if ~isempty(o.groupSizes)
    if numel(o.groupSizes) ~= numel(groups), error('ttHier:input', '''groupSizes'' needs one value per group'); end
    gOf = repelem(1:numel(groups), o.groupSizes); o.nAnimals = numel(gOf);
end
trials = cell(0, 1); sessions = cell(0, 1); truth = cell(0, 1);
for a = 1:o.nAnimals
    animal = sprintf("SIM%02d", a); group = groups(gOf(a)); line = extractBefore(group, "_"); ua = o.sdAnimal * randn(rs); sa = o.scaleSD(1) * randn(rs, 1, 3) .* [1 1 1];
    sa(2) = o.scaleSD(1) * 2 * randn(rs); k = 0; day = datetime(2025, 1, 6) + caldays(a); us = zeros(1, nr); if o.sdAnimalSlope > 0, us = o.sdAnimalSlope * randn(rs, 1, nr) .* (coef ~= 0); end
    for ph = 1:nPh
        for i = 1:o.sessionsPerPhase(ph)
            k = k + 1; day = day + caldays(1); while weekday(day) == 1 || weekday(day) == 7, day = day + caldays(1); end
            as = icpt(ph) + ua + o.sdSession * randn(rs); cs = coef + us + o.sdSlope * randn(rs, 1, nr) .* (coef ~= 0);
            for e = o.groupEffect
                if e.group ~= group || ~ismember(phases(ph), e.phase), continue; end
                if e.coef == "intercept", as = as + e.value; else, cs(names == e.coef) = cs(names == e.coef) + e.value; end
            end
            sg = sigma * exp(sa(1) + o.scaleSD(2) * randn(rs)); wk = 1 / (1 + exp(-(log(w0 / (1 - w0)) + sa(2) + o.scaleSD(3) * randn(rs)))); lm = lambda * exp(sa(3) + o.scaleSD(4) * randn(rs));
            % before-cue covariates
            iti = 3 + exprnd1(rs, n, 2.5); slp = 1 + 1.5 * rand(rs, n, 1); itiL = poiss(rs, n, 3); tS = cumsum(iti + slp + 1.5);
            C = [tS, iti + slp, poiss(rs, n, 2), slp, slp + exprnd1(rs, n, 1), exprnd1(rs, n, 3), itiL, iti, itiL ./ iti]; Z = sign(C) .* log1p(abs(C));
            y = nan(n, 1); R = nan(n, 1); nrew = 0; dr = 0; yl = [as as] / (1 - coef(1) - coef(3)); Rl = [1 1];
            for t = 1:n
                dr = dr + o.drift * randn(rs); r = [yl(1), Rl(1), yl(2), Rl(2), Z(t, :), log1p(t), nrew / 100]; mu = as + dr + r * cs';
                if rand(rs) < wk, tau = -log(rand(rs)) / lm; else, tau = exp(mu + sg * randn(rs)); end
                tau = min(max(tau, 0.02), 20); y(t) = log(tau); R(t) = 2 * (tau >= delays(ph)) - 1; nrew = nrew + (R(t) > 0); yl = [y(t), yl(1)]; Rl = [R(t), Rl(1)];
            end
            sid = sprintf("%s_%s_120000", animal, string(day, 'yyMMdd')); tau = exp(y); rew = R > 0;
            T = table(repmat(animal, n, 1), repmat(sid, n, 1), (1:n)', tau, double(rew), rew, repmat(delays(ph), n, 1), true(n, 1), false(n, 1), repmat(k, n, 1), repmat(stages(ph), n, 1), repmat(phases(ph), n, 1), ...
                'VariableNames', {'animal', 'session', 'trialNum', 'lickTime', 'outcome', 'rewarded', 'delay', 'cued', 'noCue', 'sessionIndex', 'stage', 'phase'});
            T = [T, array2table(C, 'VariableNames', cellstr(cov))]; trials{end + 1} = T; %#ok<AGROW>
            sessions{end + 1} = table(animal, sid, k, day + hours(12), n, n, sum(rew), 0, string(mat2str(delays(ph), 3)), delays(ph), stages(ph), phases(ph), group, line, ...
                'VariableNames', {'animal', 'session', 'sessionIndex', 'date', 'nTrials', 'nCued', 'nRewarded', 'nNoCue', 'delayLevels', 'delayMean', 'stage', 'phase', 'group', 'line'}); %#ok<AGROW>
            truth{end + 1} = table(animal, sid, phases(ph), group, as, cs, sg, wk, lm, 'VariableNames', {'animal', 'session', 'phase', 'group', 'intercept', 'coef', 'sigma', 'pi', 'lambda'}); %#ok<AGROW>
        end
    end
end
S = vertcat(sessions{:}); S.stageIndex = nan(height(S), 1); S.stageIndexFromEnd = nan(height(S), 1);
[g, ~] = findgroups(S.animal, S.stage); for i = 1:max(g), j = find(g == i); S.stageIndex(j) = (1:numel(j))'; S.stageIndexFromEnd(j) = (1:numel(j))' - numel(j) - 1; end
S = movevars(S, {'group', 'line'}, 'After', 'stageIndexFromEnd');
D = struct('trials', vertcat(trials{:}), 'sessions', S);
D.truth = struct('names', names, 'phases', phases, 'intercept', icpt, 'coef', coef, 'sdAnimal', o.sdAnimal, 'sdSession', o.sdSession, 'sdSlope', o.sdSlope, 'sdAnimalSlope', o.sdAnimalSlope, 'sigma', sigma, 'pi', w0, 'lambda', lambda, ...
    'scaleSD', o.scaleSD, 'drift', o.drift, 'groupEffect', o.groupEffect, 'sessions', vertcat(truth{:}));
end
function x = exprnd1(rs, n, m)
x = -m * log(rand(rs, n, 1));
end
function k = poiss(rs, n, m)
% Poisson counts by inversion of the cumulative distribution
u = rand(rs, n, 1); k = zeros(n, 1); pk = exp(-m) * ones(n, 1); F = pk;
for j = 1:60, up = u > F; if ~any(up), break; end, k(up) = k(up) + 1; pk = pk * m / j; F = F + pk; end
end
