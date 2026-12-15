function dyn = ttHierDyn(D, fit, varargin)
%TTHIERDYN  Hierarchical regression of log lick time with an intercept that follows a random walk within the session.
%
%   dyn = ttHierDyn(D, fit)
%   dyn = ttHierDyn(D, fit, 'maxIter', 60, 'stepVar0', 1.5e-4, 'verbose', true)
%
%   D is the dataset and fit the static fit of ttHierFit on it ('noise', "mix"). The regressors,
%   rows, session-level fixed effects and model form are those of fit.
%
%   Model, row t of session s (phase k, animal a):
%     mu_t = x_t' theta_t,   theta_t = theta_(t-1) + e_t,   e_t ~ N(0, diag(q_k, 0, ..., 0))
%     p(tau_t) = (1 - pi_s) LogNormal(tau_t; mu_t, sigma_s^2) + pi_s Exponential(tau_t; lambda_s)
%     theta_0 ~ N(B f_s + E[u_a | other sessions of a], diag(Sv_k) + Cov[u_a | other sessions of a])
%   The intercept follows a random walk and the other coefficients are constant within the
%   session. log sigma_s, logit pi_s and log lambda_s are the sums of phase, animal and session
%   effects as in ttHierFit.
%   Prior of the session: the posterior of u_a given the animal's other sessions comes from the
%   Gaussian session likelihoods of the static fit, with its row weights and Su held fixed. With
%   Lam_s and h_s the precision and linear term of session s for B f_s + u_a (v_s integrated out),
%     K_s = (sum_(r ~= s) Lam_r + diag(Su)^-1)^-1,   E[u_a | other] = K_s sum_(r ~= s) (h_r - Lam_r B f_r),
%   which is linear in B. Without an upper level the prior is N(B f_s, diag(Sv_k)).
%   Filter: two-component assumed-density filter (as ttKalmanMix, in absolute units), run through
%   every design row of the session:
%     P <- P + Q,  f = x' P x + sigma^2,  e = y - x' b,  r = posterior probability of the log-normal component,
%     b <- b + r g e,  P <- P - r g x' P + r (1 - r) (g e)(g e)',  g = P x / f.
%   Estimation: B, Sv_k, q_k and the scale effects maximise the sum over the fitting rows of the
%   log one-step-ahead predictive density plus the Gaussian log prior of the animal and session
%   scale effects, whose variances are held at the static estimates. L-BFGS (fminunc, 20
%   corrections) with the gradient from the adjoint recursion of the filter, from the static
%   estimates and q_k = stepVar0. Stops after maxIter iterations or at the tolerances of fminunc
%   (first-order optimality 1e-7, step 1e-10).
%
%   Options
%     'maxIter'        Default 60. 0 evaluates the objective at the start without optimisation.
%     'stepVar0'       starting q_k, (log s)^2 per trial. Default 1.5e-4.
%     'batch'          sessions filtered together in padded arrays. Default 128.
%     'start'          starting parameter vector (dyn.state.theta of an earlier call)
%     'checkGradient'  true: dyn.gradCheck holds the largest relative difference between the
%                      analytic directional derivative and a central difference (step 1e-5) over 12
%                      random directions at a perturbed starting point. Default false.
%     'verbose'        Default true.
%
%   Output
%     dyn.names, dyn.fixedNames, dyn.phases
%     dyn.B, dyn.fixed       d x p estimate of B and the table coef, term, estimate
%     dyn.variance           table: coef, sdUpper (static fit), sdSession_<phase> or sdSession
%     dyn.sdSession          sqrt Sv
%     dyn.step               table: phase, stepSD (sqrt q_k, log s per trial)
%     dyn.scale.phase        table: phase, logSigma, logitPi, logLambda
%     dyn.sessions           the rows of fit.sessions with theta and thetaSD (filtered mean and SD
%                            of the coefficients after the last fitting row), theta0 (prior mean),
%                            sigma, pi, lambda, stepSD
%     dyn.objective, dyn.objective0   objective at the estimate and at the start: minus the
%                            penalised sum of log predictive densities of log lick time, divided
%                            by the number of fitting rows
%     dyn.llFit, dyn.llHeldOut   mean log predictive density of lick time (nats per trial, density
%                            per s) over the fitting rows and over the other design rows (each
%                            predicted before its own update)
%     dyn.nIter, dyn.funcCount, dyn.exitflag, dyn.gradCheck, dyn.options (of the static fit),
%     dyn.dynOptions, dyn.standardisation, dyn.nRows, dyn.nFitRows, dyn.state (parameter vector
%     theta with its index structure, and per session the filter inputs m0, P0, q, s2, lpi, l1pi, llam)
%
%   See also ttHierFit, ttHierPredict, ttKalmanMix.
p = inputParser; p.addParameter('maxIter', 60, @isnumeric); p.addParameter('stepVar0', 1.5e-4, @isnumeric); p.addParameter('verbose', true, @islogical); p.addParameter('batch', 128, @isnumeric);
p.addParameter('start', [], @isnumeric); p.addParameter('checkGradient', false, @islogical); p.parse(varargin{:}); od = p.Results; o = fit.options;
if fit.type ~= "static" || o.noise ~= "mix", error('ttHier:dyn', 'ttHierDyn needs a static fit of ttHierFit with ''noise'', "mix"'); end
M = hierDesign(D, o); st = fit.state; hierCheckRows(M, st); M.mask = st.mask;
d = numel(M.names); pp = numel(M.fixedNames); S = M.nS; nA = M.nA; nP = numel(M.phases); ph = M.sesPhase; an = M.sesAnimal; sse = o.scaleSessionEffects; par = st.par; tau = st.tau;
% prior of every session from the animal's other sessions
cs = zeros(d, S); Gam = zeros(d * S, d * pp); K = zeros(d, d, S);
if nA > 0
    Pu = diag(1 ./ st.Su);
    for s = 1:S
        a = an(s); Ls = st.Lam(:, :, s); Ks = inv(st.La(:, :, a) - Ls + Pu); Ks = (Ks + Ks') / 2; K(:, :, s) = Ks;
        cs(:, s) = Ks * (st.Ha(:, a) - st.h(:, s)); Gam((s - 1) * d + (1:d), :) = Ks * (st.G(:, :, a) - kron(Ls, M.F(s, :)));
    end
end
% parameter vector
free = find(M.mask'); n = 0; ix = struct(); th0 = zeros(0, 1);
put('beta', st.beta(free)); put('logSv', log(st.Sv)); put('logq', log(od.stepVar0) * ones(nP, 1));
put('g', par.g); put('ga', par.ga); put('gs', par.gs); put('h', par.h); put('ha', par.ha); if sse, put('hs', par.hs); else, ix.hs = zeros(0, 1); end
put('k', par.k); put('ka', par.ka); if sse, put('ks', par.ks); else, ix.ks = zeros(0, 1); end
pen = struct('name', "gs", 'tau', tau.tss); if nA > 0, pen = [pen, struct('name', {"ga", "ha", "ka"}, 'tau', {tau.tsa, tau.tpa, tau.tla})]; end
if sse, pen = [pen, struct('name', {"hs", "ks"}, 'tau', {tau.tps, tau.tls})]; end
C = struct('d', d, 'p', pp, 'S', S, 'nA', nA, 'ph', ph, 'an', an, 'F', M.F, 'cs', cs, 'Gam', Gam, 'K', K, 'free', free, 'idx', ix, 'pen', pen, 'nFit', sum(M.fit), 'bk', hierBuckets(M, od.batch));
if ~isempty(od.start), th0 = od.start(:); end
gc = NaN;
if od.checkGradient
    rs = RandStream('mt19937ar', 'Seed', 1); tc = th0 + 0.05 * randn(rs, numel(th0), 1); [~, ga] = hierDynObjective(tc, C); gc = 0;
    for i = 1:12, v = randn(rs, numel(th0), 1); v = v / norm(v); fd = (hierDynObjective(tc + 1e-5 * v, C) - hierDynObjective(tc - 1e-5 * v, C)) / 2e-5; gc = max(gc, abs(fd - ga' * v) / max(abs(ga' * v), 1e-12)); end
end
f0 = hierDynObjective(th0, C); th = th0; fv = f0; ef = 0; out = struct('iterations', 0, 'funcCount', 1);
if o.verbose && od.verbose, fprintf('ttHierDyn: %d sessions, %d rows (%d fitted), %d parameters, objective at the start %.6f\n', S, numel(M.y), C.nFit, numel(th0), f0); end
if od.maxIter > 0
    dsp = 'off'; if od.verbose, dsp = 'iter'; end
    opt = optimoptions('fminunc', 'Algorithm', 'quasi-newton', 'HessianApproximation', {'lbfgs', 20}, 'SpecifyObjectiveGradient', true, 'MaxIterations', od.maxIter, 'MaxFunctionEvaluations', 20 * od.maxIter, ...
        'OptimalityTolerance', 1e-7, 'StepTolerance', 1e-10, 'Display', dsp);
    [th, fv, ef, out] = fminunc(@(t) hierDynObjective(t, C), th0, opt);
end
[~, ~, V] = hierDynObjective(th, C);
% one-step-ahead predictions of every design row and the filtered coefficients after the last fitting row
lp = nan(numel(M.y), 1); bE = zeros(d, S); vE = zeros(d, S);
for i = 1:numel(C.bk)
    b = C.bk(i); j = b.ses; [~, ~, pr] = hierFilter(b, V.m0(:, j), V.P0(:, :, j), V.q(j), V.s2(j), V.lpi(j), V.l1pi(j), V.llam(j), "predict"); k = b.row > 0; lp(b.row(k)) = pr.l(k); bE(:, j) = pr.bEnd; vE(:, j) = pr.vEnd;
end
lp = lp - M.y; beta = zeros(d * pp, 1); beta(free) = th(ix.beta); B = reshape(beta, pp, d)'; B(~M.mask) = NaN; Sv = exp(reshape(th(ix.logSv), [], d)); q = exp(th(ix.logq));
Q = fit.sessions; Q.theta = bE'; Q.thetaSD = sqrt(max(vE, 0))'; Q.theta0 = V.m0'; Q.sigma = sqrt(V.s2)'; Q.pi = exp(V.lpi)'; Q.lambda = exp(V.llam)'; Q.stepSD = sqrt(V.q)';
if ismember('unitEffect', Q.Properties.VariableNames), Q.unitEffect = []; end
[jj, cc] = find(M.mask'); fixed = table(M.names(cc)', M.fixedNames(jj)', B(sub2ind([d pp], cc, jj)), 'VariableNames', {'coef', 'term', 'estimate'});
Vt = table(M.names', fit.sdUpper', 'VariableNames', {'coef', 'sdUpper'}); if size(Sv, 1) == 1, Vt.sdSession = sqrt(Sv)'; else, for k = 1:nP, Vt.("sdSession_" + M.phases(k)) = sqrt(Sv(k, :))'; end, end
scale = struct('phase', table(M.phases', th(ix.g), th(ix.h), th(ix.k), 'VariableNames', {'phase', 'logSigma', 'logitPi', 'logLambda'}));
dyn = struct('type', "dynamic", 'names', M.names, 'fixedNames', M.fixedNames, 'phases', M.phases, 'B', B, 'fixed', fixed, 'variance', Vt, 'sdSession', sqrt(Sv), ...
    'step', table(M.phases', sqrt(q), 'VariableNames', {'phase', 'stepSD'}), 'scale', scale, 'sessions', Q, 'objective', fv, 'objective0', f0, 'llFit', mean(lp(M.fit)), 'llHeldOut', mean(lp(~M.fit)), ...
    'nIter', out.iterations, 'funcCount', out.funcCount, 'exitflag', ef, 'gradCheck', gc, 'options', o, 'dynOptions', rmfield(od, 'start'), 'standardisation', M.st, 'nRows', numel(M.y), 'nFitRows', C.nFit);
dyn.state = struct('theta', th, 'idx', ix, 'm0', V.m0, 'P0', V.P0, 'q', V.q, 's2', V.s2, 'lpi', V.lpi, 'l1pi', V.l1pi, 'llam', V.llam, 'rowSession', M.ses, 'rowTrialNum', M.trialNum, 'session', M.sessions.session, 'batch', od.batch);
if o.verbose && od.verbose, fprintf('ttHierDyn: %d iterations, objective %.6f, log density per trial %.4f (fitting rows), %.4f (other rows)\n', dyn.nIter, fv, dyn.llFit, dyn.llHeldOut); end
    function put(name, v)
        ix.(name) = n + (1:numel(v))'; n = n + numel(v); th0 = [th0; v(:)];
    end
end
