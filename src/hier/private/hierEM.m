function R = hierEM(M, o, init)
%HIEREM  Variational EM of the static hierarchical regression on a design structure.
%
%   R = hierEM(M, o, init)
%
%   M: hierDesign output. o: options (noise, sessionVariance, scaleSessionEffects, maxIter, tol,
%   verbose). init: [] or a structure with fields Sv, Su, par, tau, wrow of an earlier run.
%   Iteration: session statistics with the row precisions w_t / sigma_s^2, posterior of B, u, v
%   (hierPosterior), row weights from E[e_t^2] = (y_t - x_t' E theta_s)^2 + x_t' Cov(theta_s) x_t,
%   scale effects (hierScaleStep), nu_phase every fifth iteration ("t"), Su and Sv from the
%   posterior second moments of u and v. Stops after o.maxIter iterations, or after iteration 42
%   when no random-effect SD changed by more than o.tol over 5 iterations.
%   R: Sv (nP x d or 1 x d), Su (1 x d), par, tau, wrow, post, A, b, hist (mean log predictive
%   density of log lick time over the fitting rows per iteration), nIter, converged, change.
d = size(M.X, 2); S = M.nS; nP = numel(M.phases); nA = M.nA; N = numel(M.y); mix = o.noise == "mix"; ses = M.ses; ph = M.sesPhase; fit = M.fit;
svp = o.sessionVariance == "phase"; sse = mix && o.scaleSessionEffects; rph = ph(ses); nFit = accumarray(ses, double(fit), [S 1]); has = nFit > 0;
if ~any(fit), error('ttHier:input', 'no fitting row'); end
if isempty(init)
    Sv = repmat([1, 0.05 * ones(1, d - 1)], 1 + (nP - 1) * svp, 1); Su = [0.3, 0.02 * ones(1, d - 1)]; sdp = ones(nP, 1); mtp = ones(nP, 1);
    for k = 1:nP, j = fit & rph == k; if any(j), sdp(k) = max(std(M.y(j), 1), 1e-3); mtp(k) = mean(M.tsec(j)); end, end
    par = struct('g', log(0.8 * sdp), 'ga', zeros(nA, 1), 'gs', zeros(S, 1)); tau = struct('tsa', 0.05, 'tss', 0.05);
    if mix
        par.h = log(0.1 / 0.9) * ones(nP, 1); par.ha = zeros(nA, 1); par.hs = zeros(S, 1); par.k = log(1 ./ mtp); par.ka = zeros(nA, 1); par.ks = zeros(S, 1);
        tau.tpa = 0.5; tau.tla = 0.5; tau.tps = 0.3; tau.tls = 0.3;
    else
        par.nu = 5 * ones(nP, 1);
    end
    wrow = ones(N, 1);
else
    Sv = init.Sv; Su = init.Su; par = init.par; tau = init.tau; wrow = init.wrow;
end
tn = "tss"; if nA > 0, tn = [tn, "tsa"]; end, if mix && nA > 0, tn = [tn, "tpa", "tla"]; end, if sse, tn = [tn, "tps", "tls"]; end
hist = nan(o.maxIter, 1); pv = cell(o.maxIter, 1); converged = false; change = NaN; t0 = tic; it = 0;
for it = 1:o.maxIter
    [sig, w, lam] = hierValues(M, par, o.noise);
    [A, b] = hierStats(M, wrow .* fit ./ sig(ses).^2);
    post = hierPosterior(A, b, priorPrec(), Su, M.F, M.sesAnimal, nA, M.mask);
    [m, v] = hierMoments(M, post.Eth, post.Cth); e2 = (M.y - m).^2 + v;
    wrow = weights(sig, w, lam); wf = wrow .* fit;
    if mix
        st = struct('n', nFit, 'Nq', accumarray(ses, wf, [S 1]), 'SS', accumarray(ses, wf .* e2, [S 1]), 'Nr', accumarray(ses, (1 - wrow) .* fit, [S 1]), 'Tr', accumarray(ses, (1 - wrow) .* fit .* M.tsec, [S 1]));
    else
        st = struct('n', nFit, 'SW', accumarray(ses, wf .* e2, [S 1]));
    end
    [par, tau] = hierScaleStep(st, par, tau, M, o);
    if ~mix && (mod(it - 1, 5) == 0 || it == o.maxIter)
        sig = hierValues(M, par, o.noise); r = sqrt(e2); sr = sig(ses);
        for k = 1:nP
            j = fit & rph == k; if ~any(j), continue; end
            ln = fminbnd(@(ln) -sum(hierLogPdf(r(j), [], 0, 0, sr(j), exp(ln), [], "t")), 0, log(200), optimset('TolX', 1e-3)); par.nu(k) = exp(ln);
        end
        [sig, w] = hierValues(M, par, o.noise); wrow = (w(ses) + 1) ./ (w(ses) + e2 ./ sig(ses).^2);
    end
    if nA > 0, Su = max(mean(post.Eu.^2 + diagOf(post.Ku), 2)', 1e-8); end
    mv = (post.Ev.^2 + diagOf(post.Cv))'; pool = max(mean(mv(has, :), 1), 1e-8);
    if svp
        % a phase with fewer than 3 fitted sessions takes the variance pooled over all sessions
        for k = 1:nP, j = has & ph == k; if sum(j) >= 3, Sv(k, :) = max(mean(mv(j, :), 1), 1e-8); else, Sv(k, :) = pool; end, end
    else
        Sv = pool;
    end
    [sig, w, lam] = hierValues(M, par, o.noise); lp = hierLogPdf(M.y, M.tsec, m, v, sig(ses), w(ses), pick(lam), o.noise); hist(it) = mean(lp(fit));
    vec = sqrt(Sv(:)'); if nA > 0, vec = [sqrt(Su), vec]; end %#ok<AGROW>
    for c = tn, vec(end + 1) = sqrt(tau.(c)); end %#ok<AGROW>
    pv{it} = vec;
    if o.verbose && (mod(it - 1, 10) == 0 || it == o.maxIter), fprintf('  iteration %3d  log density %.5f  intercept SD: session %.4f, upper level %.4f  (%.0f s)\n', it, hist(it), sqrt(Sv(1)), sqrt(Su(1)) * (nA > 0), toc(t0)); end
    if it > 5, change = max(abs(pv{it} - pv{it - 5})); end
    if it > 41 && change < o.tol, converged = true; break; end
end
if isempty(it), it = 0; end   % o.maxIter = 0
[sig, ~, ~] = hierValues(M, par, o.noise); [A, b] = hierStats(M, wrow .* fit ./ sig(ses).^2);
post = hierPosterior(A, b, priorPrec(), Su, M.F, M.sesAnimal, nA, M.mask);
R = struct('Sv', Sv, 'Su', Su, 'par', par, 'tau', tau, 'wrow', wrow, 'post', post, 'A', A, 'b', b, 'hist', hist(1:it), 'nIter', it, 'converged', converged, 'change', change);
    function Pv = priorPrec()
        if svp, Pv = 1 ./ Sv(ph, :)'; else, Pv = repmat(1 ./ Sv', 1, S); end
    end
    function wr = weights(sig, w, lam)
        s = sig(ses);
        if mix
            ws = w(ses); ls = lam(ses); a1 = log1p(-ws) - 0.5 * log(2 * pi) - log(s) - 0.5 * e2 ./ s.^2 - M.y; a2 = log(ws) + log(ls) - ls .* M.tsec;
            mx = max(a1, a2); wr = exp(a1 - mx - log(exp(a1 - mx) + exp(a2 - mx)));
        else
            nu = w(ses); wr = (nu + 1) ./ (nu + e2 ./ s.^2);
        end
    end
    function x = pick(lam)
        if isempty(lam), x = []; else, x = lam(ses); end
    end
end
function D = diagOf(C)
% diagonals of the pages of C as columns
d = size(C, 1); C = reshape(C, d * d, []); D = C(1:d+1:d*d, :);
end
