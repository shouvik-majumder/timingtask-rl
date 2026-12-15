function T = ttSimulateCovariates(n, seed)
%TTSIMULATECOVARIATES  Simulated before-cue covariates of one session, drawn independently of the lick times.
%
%   T = ttSimulateCovariates(n, seed)
%
%   T has n rows and the ten columns of ttCovariateNames("all"). Per trial:
%     preCue_stopLickTimer   0.5 s + min(Exp(mean 2.2 s), 4.7 s)
%     preCue_nLicks          number of restarts of the timer, geometric with success probability 0.7
%     preCue_stopLickPeriod  the timer plus Exp(mean 1.5 s) per restart
%     preCue_itiDuration     1.5 s + the no-lick period + LogNormal(log 0.8, 0.6)
%     preCue_cueInterval     preCue_itiDuration + LogNormal(log 0.8, 0.5)
%     preCue_tSession        cumulative sum of preCue_cueInterval
%     preCue_itiLicks        preCue_nLicks + Poisson(1.5)
%     preCue_itiLickRate     preCue_itiLicks / preCue_itiDuration
%     preCue_sinceLastLick   the timer when the trial has a restart or a lick in the interval, the
%                            interval duration otherwise
%     preCue_preSample       NaN
%   The first trial has NaN in the columns that refer to the previous trial. The columns exist so
%   that examples and tests run without Bpod files. Their dependence on the previous trial of a
%   recorded session is absent.
rs = RandStream('mt19937ar', 'Seed', seed);
timer = 0.5 + min(-2.2 * log(rand(rs, n, 1)), 4.7); nl = floor(log(rand(rs, n, 1)) / log(0.3));
per = timer; for i = find(nl > 0)', per(i) = per(i) - sum(1.5 * log(rand(rs, nl(i), 1))); end
iti = 1.5 + per + exp(log(0.8) + 0.6 * randn(rs, n, 1)); ci = iti + exp(log(0.8) + 0.5 * randn(rs, n, 1));
u = rand(rs, n, 1); extra = zeros(n, 1); p = exp(-1.5); c = p; for k = 1:12, extra = extra + (u > c); p = p * 1.5 / k; c = c + p; end
il = nl + extra; since = iti; since(il > 0) = timer(il > 0);
T = table(cumsum(ci), ci, nl, per, timer, since, nan(n, 1), il, iti, il ./ iti, 'VariableNames', cellstr(ttCovariateNames("all")));
T{1, {'preCue_cueInterval', 'preCue_sinceLastLick', 'preCue_itiLicks', 'preCue_itiDuration', 'preCue_itiLickRate'}} = NaN;
end
