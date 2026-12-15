function [sig, pi, lam] = hierValues(M, par, noise)
%HIERVALUES  Scale parameters of every session from the scale effects.
%
%   [sig, pi, lam] = hierValues(M, par, noise)
%
%   "mix": sig = exp(g_phase + ga_a + gs_s), pi = logistic(h_phase + ha_a + hs_s),
%   lam = exp(k_phase + ka_a + ks_s) (1/s). "t": sig is the t scale, pi holds nu_phase, lam = [].
ph = M.sesPhase; an = M.sesAnimal; sig = exp(par.g(ph) + lev(par.ga, an) + par.gs);
if noise == "mix"
    pi = 1 ./ (1 + exp(-(par.h(ph) + lev(par.ha, an) + par.hs))); lam = exp(par.k(ph) + lev(par.ka, an) + par.ks);
else
    pi = par.nu(ph); lam = [];
end
end
function u = lev(v, an)
if isempty(v), u = 0; else, u = v(an); end
end
