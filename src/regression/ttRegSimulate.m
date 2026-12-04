function B = ttRegSimulate(varargin)
%TTREGSIMULATE  Simulate one session from the dynamic regression of log lick time with an optional exponential component.
%
%   B = ttRegSimulate()
%   B = ttRegSimulate('nTrials', 600, 'bias0', 0, 'stepSD', 0.03, 'coefT', [0.2 0.1], 'coefR', [-0.05 0], ...
%                     'sigma', 0.3, 'nu', Inf, 'w', 0.15, 'rate', 3, 'delay', 1, 'seed', 1)
%
%   Trial t:
%     timed lick:  log tau_t = b_t + sum_l coefT(l) log tau_(t-l) + sum_l coefR(l) r_(t-l) + sigma e_t
%                  e_t standard normal (nu = Inf) or Student t with round(nu) degrees of freedom
%     with probability w the lick is drawn from Exponential(rate) instead (rate in 1/s)
%     b_t = b_(t-1) + stepSD * N(0, 1), b_1 = bias0, or the path given by 'bias' (n-vector, log s)
%     r_t = 1 if tau_t >= delay_t, coded 1 or -1 in the history terms
%   History terms start once L = numel(coefT) earlier trials exist. coefT and coefR have the same
%   length. 'delay' is a scalar or an n-vector (s).
%   B: tau (s), R (0/1), delay, trialNum, session, sessionIndex, phase, and the generating values
%   trueBias (b_t, log s) and fromExp (lick drawn from the exponential component).
p = inputParser; p.addParameter('nTrials', 600, @isnumeric); p.addParameter('bias0', 0, @isnumeric); p.addParameter('stepSD', 0.03, @isnumeric); p.addParameter('bias', [], @isnumeric);
p.addParameter('coefT', [0.2 0.1], @isnumeric); p.addParameter('coefR', [-0.05 0], @isnumeric); p.addParameter('sigma', 0.3, @isnumeric); p.addParameter('nu', Inf, @isnumeric);
p.addParameter('w', 0.15, @isnumeric); p.addParameter('rate', 3, @isnumeric); p.addParameter('delay', 1, @isnumeric); p.addParameter('seed', 1, @isnumeric);
p.addParameter('session', "sim1", @(x) ischar(x) || isstring(x)); p.addParameter('sessionIndex', 1, @isnumeric); p.addParameter('phase', "sim", @(x) ischar(x) || isstring(x)); p.parse(varargin{:}); o = p.Results;
n = o.nTrials; L = numel(o.coefT); rs = RandStream('mt19937ar', 'Seed', o.seed);
if numel(o.coefR) ~= L, error('ttRegSimulate:coef', 'coefT and coefR need the same length'); end
dl = o.delay(:); if isscalar(dl), dl = dl * ones(n, 1); end
if isempty(o.bias), b = o.bias0 + [0; cumsum(o.stepSD * randn(rs, n - 1, 1))]; else, b = o.bias(:); end
e = randn(rs, n, 1); if isfinite(o.nu), e = e ./ sqrt(sum(randn(rs, n, round(o.nu)).^2, 2) / round(o.nu)); end
fromExp = rand(rs, n, 1) < o.w; ex = -log(rand(rs, n, 1)) / o.rate;
lt = nan(n, 1); R = nan(n, 1);
for t = 1:n
    m = b(t); if t > L, for l = 1:L, m = m + o.coefT(l) * lt(t - l) + o.coefR(l) * (2 * R(t - l) - 1); end, end
    if fromExp(t), lt(t) = log(ex(t)); else, lt(t) = m + o.sigma * e(t); end
    R(t) = double(exp(lt(t)) >= dl(t));
end
B = struct('tau', exp(lt), 'R', R, 'delay', dl, 'trialNum', (1:n)', 'session', char(o.session), 'sessionIndex', o.sessionIndex, 'phase', char(o.phase), 'trueBias', b, 'fromExp', fromExp);
end
