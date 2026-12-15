function [par, tau] = hierScaleStep(st, par, tau, M, o)
%HIERSCALESTEP  Maximum a posteriori scale effects given expected sufficient statistics, and their variances.
%
%   [par, tau] = hierScaleStep(st, par, tau, M, o)
%
%   st holds one value per session. "mix": n (fitting rows), Nq = sum q_t, SS = sum q_t E[e_t^2],
%   Nr = sum (1 - q_t), Tr = sum (1 - q_t) tsec_t. "t": n, SW = sum w_t E[e_t^2].
%   The objective separates into three concave problems in eta_s = phase effect + unit effect +
%   session effect, with Gaussian priors N(0, tau) on the unit and session effects:
%     log sigma (or log t scale)   sum_s -N_s eta_s - SS_s exp(-2 eta_s) / 2      (N = Nq or n)
%     logit pi                     sum_s Nq_s log(1 - pi_s) + Nr_s log pi_s
%     log lambda                   sum_s Nr_s eta_s - exp(eta_s) Tr_s
%   Each is maximised by Newton iterations with step halving on the sparse Hessian.
%   Variances: mean over units (sessions with fitting rows) of the squared mode plus the inverse of
%   the diagonal curvature c + 1 / tau, with c the curvature of the data term in eta_s for a
%   session effect and sum_s 1 / (1 / c_s + tau_session) for a unit effect. The variances on the
%   right-hand side are those before the update.
ph = M.sesPhase; an = M.sesAnimal; nP = numel(M.phases); nA = M.nA; S = M.nS; mix = o.noise == "mix"; sse = mix && o.scaleSessionEffects; has = st.n > 0; new = tau;
if mix, Ns = st.Nq; SS = st.SS; else, Ns = st.n; SS = st.SW; end
[par.g, par.ga, par.gs] = block(@(e) fsig(e, Ns, SS), par.g, par.ga, par.gs, tau.tsa, tau.tss, true);
ls = par.g(ph) + lev(par.ga) + par.gs; cs = 2 * SS .* exp(-2 * ls);
new.tss = max(mean(par.gs(has).^2 + 1 ./ (cs(has) + 1 / tau.tss)), 1e-6);
if nA > 0, new.tsa = max(mean(par.ga.^2 + 1 ./ (accumarray(an, 1 ./ (1 ./ max(cs, 1e-12) + tau.tss), [nA 1]) + 1 / tau.tsa)), 1e-6); end
if mix
    [par.h, par.ha, par.hs] = block(@(e) fpi(e, st.Nq, st.Nr), par.h, par.ha, par.hs, tau.tpa, tau.tps, sse);
    [par.k, par.ka, par.ks] = block(@(e) flam(e, st.Nr, st.Tr), par.k, par.ka, par.ks, tau.tla, tau.tls, sse);
    w = 1 ./ (1 + exp(-(par.h(ph) + lev(par.ha) + par.hs))); lam = exp(par.k(ph) + lev(par.ka) + par.ks); dp = st.n .* w .* (1 - w); dl = lam .* st.Tr; cp = dp; cl = dl;
    if sse
        new.tps = max(mean(par.hs(has).^2 + 1 ./ (dp(has) + 1 / tau.tps)), 1e-6); new.tls = max(mean(par.ks(has).^2 + 1 ./ (dl(has) + 1 / tau.tls)), 1e-6);
        cp = 1 ./ (1 ./ max(dp, 1e-12) + tau.tps); cl = 1 ./ (1 ./ max(dl, 1e-12) + tau.tls);
    end
    if nA > 0
        new.tpa = max(mean(par.ha.^2 + 1 ./ (accumarray(an, cp, [nA 1]) + 1 / tau.tpa)), 1e-6); new.tla = max(mean(par.ka.^2 + 1 ./ (accumarray(an, cl, [nA 1]) + 1 / tau.tla)), 1e-6);
    end
end
tau = new;
    function u = lev(v)
        if isempty(v), u = 0; else, u = v(an); end
    end
    function [a, u, e] = block(fun, a, u, e, tu, te, sesEff)
        Z = sparse(1:S, ph, 1, S, nP); pr = 1e-10 * ones(nP, 1); x = a;
        if nA > 0, Z = [Z, sparse(1:S, an, 1, S, nA)]; pr = [pr; ones(nA, 1) / tu]; x = [x; u]; end
        if sesEff, Z = [Z, speye(S)]; pr = [pr; ones(S, 1) / te]; x = [x; e]; end
        [f, g, c] = fun(Z * x); obj = sum(f) - 0.5 * sum(pr .* x.^2);
        for it = 1:100
            gr = Z' * g - pr .* x; H = Z' * (c .* Z) + spdiags(pr, 0, numel(x), numel(x)); dx = H \ gr; t = 1; sl = gr' * dx;
            while true
                xn = x + t * dx; [fn, gn, cn] = fun(Z * xn); on = sum(fn) - 0.5 * sum(pr .* xn.^2);
                if (isfinite(on) && on >= obj + 1e-4 * t * sl) || t < 1e-8, break; end
                t = t / 2;
            end
            if ~(on >= obj), break; end
            x = xn; g = gn; c = cn; step = t * max(abs(dx)); obj = on; if step < 1e-10, break; end
        end
        a = x(1:nP); if nA > 0, u = x(nP + (1:nA)); end, if sesEff, e = x(nP + nA + (1:S)); end
    end
end
function [f, g, c] = fsig(e, N, SS)
x = SS .* exp(-2 * e); f = -N .* e - 0.5 * x; g = -N + x; c = 2 * x;
end
function [f, g, c] = fpi(e, Nq, Nr)
w = 1 ./ (1 + exp(-e)); sp = @(x) max(x, 0) + log1p(exp(-abs(x))); f = -Nq .* sp(e) - Nr .* sp(-e); g = Nr - (Nq + Nr) .* w; c = (Nq + Nr) .* w .* (1 - w);
end
function [f, g, c] = flam(e, Nr, Tr)
x = exp(e) .* Tr; f = Nr .* e - x; g = Nr - x; c = x;
end
