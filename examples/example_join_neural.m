%EXAMPLE_JOIN_NEURAL  Join per-trial model quantities with a per-trial neural measure and correlate them within session.
%
%   Three simulated animals with three sessions each are fitted by ttFitSessionAll. A per-trial
%   neural table is simulated for the same trials: one row per trial with the session, the Bpod
%   trial number, the lick time and outcome as recorded by the acquisition system, and two scalar
%   epoch responses. preCue (before the cue) follows the generating bias of the session, and
%   postLick (after the first lick) follows the outcome relative to the recent reward rate, with an
%   added dependence on lick time.
%   Steps
%     1. join the fit table and the neural table on session and Bpod trial number
%     2. check the alignment: lick time and outcome agree trial by trial, and agree best at shift 0
%     3. per session, partial Spearman correlation of a model quantity with an epoch response, with
%        lick time and trial number held constant, against a circular-shift null
%     4. hierarchical bootstrap over animals, then sessions within animal
%   Runs without data and without a parallel pool.
root = ttSetup(); rng(1);
animals = ["SIMA", "SIMB", "SIMC"]; nSes = 3; F = {}; N = {};

% 1. fit every session and simulate the neural table of the same trials
for a = 1:numel(animals)
    for s = 1:nSes
        sid = sprintf('%s_s%d', animals(a), s); seed = 100 * a + s;
        dl = [ones(200, 1); 1.5 * ones(200, 1)];
        B = ttRegSimulate('nTrials', 400, 'delay', dl, 'stepSD', 0.04, 'session', sid, 'sessionIndex', s, 'seed', seed);
        R = ttFitSessionAll(B, 'animal', animals(a), 'nStarts', 1, 'scoring', "none", 'verbose', false);
        F{end+1} = R.trials; %#ok<SAGROW>
        rs = RandStream('mt19937ar', 'Seed', seed); n = numel(B.tau);
        rate = filter(0.05, [1, -0.95], B.R);                         % reward rate after each trial
        before = [0; rate(1:end-1)];                                  % reward rate before each trial
        Nt = table(repmat(string(sid), n, 1), (1:n)', round(B.tau * 1000) / 1000, logical(B.R), ...
            'VariableNames', {'session', 'bpodTrial', 'lickTimeNeural', 'rewardedNeural'});
        Nt.preCue = 0.8 * B.trueBias + 0.3 * randn(rs, n, 1);
        Nt.postLick = (B.R - before) + 0.5 * log(B.tau) + 0.4 * randn(rs, n, 1);
        N{end+1} = Nt(6:end, :); %#ok<SAGROW>                        % the recording starts at trial 6
    end
end
F = vertcat(F{:}); N = vertcat(N{:});

% join on session and Bpod trial number (bpodTrial equals trialNum for Bpod files)
J = innerjoin(F, N, 'Keys', {'session', 'bpodTrial'});
fprintf('%d trials in the fit table, %d in the neural table, %d joined\n', height(F), height(N), height(J));

% 2. alignment: lick time and outcome per trial, then the same comparison with the neural table shifted
ok = J.fitted;
match = abs(J.lickTime(ok) - J.lickTimeNeural(ok)) < 0.002 & J.rewarded(ok) == J.rewardedNeural(ok);
fprintf('fitted trials whose lick time and outcome agree: %.3f\n', mean(match));
shifts = -3:3; agree = nan(size(shifts));
for k = 1:numel(shifts)
    Ns = N; Ns.bpodTrial = Ns.bpodTrial - shifts(k);
    Js = innerjoin(F(F.fitted, :), Ns, 'Keys', {'session', 'bpodTrial'});
    agree(k) = mean(abs(Js.lickTime - Js.lickTimeNeural) < 0.002 & Js.rewarded == Js.rewardedNeural);
end
disp(table(shifts', agree', 'VariableNames', {'shift_trials', 'fraction_agree'}));

% 3. per session, partial Spearman correlation with lick time and trial number held constant
tests = { ...
    "reg_TR2_mix_biasLog", "preCue", "all"; ...                 % defined before the trial
    "rl_policyGradient_delta", "postLick", "rewarded"; ...      % uses the trial's outcome
    "rl_policyGradient_delta", "postLick", "unrewarded"};
nShift = 200; S = {};
ses = unique(J.session, 'stable');
for i = 1:numel(ses)
    t = sortrows(J(J.session == ses(i) & J.fitted, :), 'trialNum'); rs = RandStream('mt19937ar', 'Seed', i);
    for k = 1:size(tests, 1)
        q = tests{k, 1}; e = tests{k, 2}; sb = tests{k, 3};
        switch sb, case "all", m = true(height(t), 1); case "rewarded", m = t.rewarded; otherwise, m = ~t.rewarded; end
        m = m & isfinite(t.(q)) & isfinite(t.(e)); n = sum(m);
        if n < 40 || std(t.(q)(m)) == 0, continue; end
        x = t.(q)(m); y = t.(e)(m); Z = [log(t.lickTime(m)), t.trialNum(m)];
        r = partialSpearman(x, y, Z);
        nl = nan(nShift, 1);
        for j = 1:nShift, nl(j) = partialSpearman(circshift(x, randi(rs, [10, n - 10])), y, Z); end
        S{end+1} = table(t.animal(1), ses(i), string(q), string(e), string(sb), n, corr(x, y, 'Type', 'Spearman'), r, mean(nl), ...
            mean(abs(nl - mean(nl)) >= abs(r - mean(nl))), 'VariableNames', {'animal', 'session', 'quantity', 'epoch', 'subset', 'n', 'rRaw', 'rPartial', 'nullMean', 'pShift'}); %#ok<SAGROW>
    end
end
S = vertcat(S{:}); disp(S);

% 4. hierarchical bootstrap: animals with replacement, then sessions within each drawn animal
nBoot = 2000; rs = RandStream('mt19937ar', 'Seed', 5); [g, G] = findgroups(S(:, {'quantity', 'epoch', 'subset'}));
G.r = nan(height(G), 1); G.ci_lo = G.r; G.ci_hi = G.r; G.p = G.r; G.nAnimals = G.r; G.nSessions = G.r;
for i = 1:height(G)
    t = S(g == i, :); [ga, an] = findgroups(t.animal); nA = numel(an); idx = arrayfun(@(a) find(ga == a), 1:nA, 'UniformOutput', false);
    bt = nan(nBoot, 1);
    for b = 1:nBoot
        aa = randi(rs, nA, nA, 1); m = nan(nA, 1);
        for j = 1:nA, ii = idx{aa(j)}; ii = ii(randi(rs, numel(ii), numel(ii), 1)); m(j) = median(t.rPartial(ii)); end
        bt(b) = median(m);
    end
    G.r(i) = median(cellfun(@(ii) median(t.rPartial(ii)), idx)); G.ci_lo(i) = prctile(bt, 2.5); G.ci_hi(i) = prctile(bt, 97.5);
    G.p(i) = min(1, 2 * min(mean(bt <= 0), mean(bt >= 0))); G.nAnimals(i) = nA; G.nSessions(i) = height(t);
end
disp(G);

function r = partialSpearman(x, y, Z)
% Spearman correlation of x and y after removing the linear effect of the ranks of the columns of Z from the ranks of both
C = [ones(numel(x), 1), tiedrank(Z(:, 1)), tiedrank(Z(:, 2))]; rx = tiedrank(x); ry = tiedrank(y);
ex = rx - C * (C \ rx); ey = ry - C * (C \ ry); r = (ex' * ey) / (norm(ex) * norm(ey));
end
