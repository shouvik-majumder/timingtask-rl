function W = wrapWide(R)
%WRAPWIDE  One-row table of the fitted quantities and scores of one session, one column per quantity.
%
%   W = wrapWide(R)
%
%   R is a ttFitSessionAll result. Columns: <branch>_<label>_<param> for every row of R.params with
%   unit "session" (value), and <branch>_<label>_<score> for the scores llPerTrial, mae30, r30,
%   rLog30, lpd30, maeAll, rLogAll, lpdAll of R.fits, and with shuffled copies the scores mae30_sh,
%   r30_sh, rLog30_sh, lpd30_sh and, for the scoring mode "shuffle", maeAll_sh, rLogAll_sh, lpdAll_sh.
%   Column names are made valid MATLAB names. A score column always holds the value of R.fits: a
%   row of R.params whose column name equals that of a score is left out.
W = table(); P = R.params(R.params.unit == "session", :); F = R.fits(R.fits.unit == "session", :); sc = ["llPerTrial", "mae30", "r30", "rLog30", "lpd30"];
if ismember('scoring', F.Properties.VariableNames)
    sc = [sc, "maeAll", "rLogAll", "lpdAll"]; md = F.scoring(1);
    if ismember(md, ["shuffle", "both"]) && any(F.nShuffle > 0), sc = [sc, "mae30_sh", "r30_sh", "rLog30_sh", "lpd30_sh"]; if md == "shuffle", sc = [sc, "maeAll_sh", "rLogAll_sh", "lpdAll_sh"]; end, end
end
for i = 1:height(F)
    L = F.branch(i) + "_" + F.label(i) + "_"; if F.branch(i) == "dist", L = "dist_"; end
    for s = sc, W.(matlab.lang.makeValidName(L + s)) = F.(s)(i); end
end
nsc = W.Properties.VariableNames;
for i = 1:height(P)
    L = P.branch(i) + "_" + P.label(i) + "_"; if P.branch(i) == "dist", L = "dist_"; end
    c = matlab.lang.makeValidName(L + P.param(i)); if ismember(c, nsc), continue; end
    W.(c) = P.value(i);
end
end
