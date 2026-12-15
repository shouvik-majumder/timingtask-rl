function R = wrapScoring(R, mode, Sw, Ss, Sh, Pt, info)
%WRAPSCORING  Score columns of R.fits for one scoring mode.
%
%   R = wrapScoring(R, mode, Sw, Ss, Sh, Pt, info)
%
%   R     wrapSession result. Its columns mae30, r30, nScored30, rLog30, lpd30 are the scores of the
%         whole-session fit on the last 30 % of the fitted trials.
%   mode  "split", "shuffle", "both" or "none"
%   Sw    wrapScores table of the whole-session fit (columns maeAll, rLogAll, lpdAll, nScoredAll)
%   Ss    wrapScores table of the fit on the first 70 % ([] without one). Replaces the 30 % scores.
%   Sh    scores of the shuffled copies, averaged over the copies ([] without copies): of their
%         whole-session fits for "shuffle", of their fits on the first 70 % for "both"
%   Pt    prediction table of the fit on the first 70 % (wrapScores), [] without one
%   info  struct with fields shuffle, nShuffle, shuffleSeed, nFit
%   R.fits gains maeAll, rLogAll, lpdAll, nScoredAll, the columns mae30_sh, r30_sh, rLog30_sh,
%   lpd30_sh, maeAll_sh, rLogAll_sh, lpdAll_sh (NaN when not computed), heldOut (the 30 % scores
%   come from a fit on the first 70 %), scoring and nShuffle. Rows of delay blocks keep NaN scores.
%   R.split is Pt with the session name, or an empty table. R.settings gains scoring, shuffle,
%   nShuffle, shuffleSeed and nFitSplit.
F = R.fits; n = height(F); key = F.branch + "|" + F.label; ses = F.unit == "session";
for c = ["maeAll", "rLogAll", "lpdAll", "nScoredAll", "mae30_sh", "r30_sh", "rLog30_sh", "lpd30_sh", "maeAll_sh", "rLogAll_sh", "lpdAll_sh"], F.(c) = nan(n, 1); end
F.heldOut = false(n, 1); F.scoring = repmat(string(mode), n, 1); F.nShuffle = zeros(n, 1);
[tf, loc] = ismember(key, Sw.branch + "|" + Sw.label); m = tf & ses;
for c = ["maeAll", "rLogAll", "lpdAll", "nScoredAll"], F.(c)(m) = Sw.(c)(loc(m)); end
if ~isempty(Ss)
    [tf, loc] = ismember(key, Ss.branch + "|" + Ss.label); m = tf & ses;
    for c = ["mae30", "r30", "nScored30", "rLog30", "lpd30"], F.(c)(m) = Ss.(c)(loc(m)); end
    F.heldOut(m) = true;
end
if ~isempty(Sh)
    [tf, loc] = ismember(key, Sh.branch + "|" + Sh.label); m = tf & ses; F.nShuffle(m) = info.nShuffle;
    for c = ["mae30", "r30", "rLog30", "lpd30", "maeAll", "rLogAll", "lpdAll"], F.(c + "_sh")(m) = Sh.(c)(loc(m)); end
end
R.fits = F; R.split = table();
if ~isempty(Pt), R.split = [table(repmat(R.session, height(Pt), 1), 'VariableNames', {'session'}), Pt]; end
R.settings.scoring = string(mode); R.settings.shuffle = string(info.shuffle); R.settings.nShuffle = info.nShuffle; R.settings.shuffleSeed = info.shuffleSeed; R.settings.nFitSplit = info.nFit;
end
