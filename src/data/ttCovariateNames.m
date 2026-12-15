function names = ttCovariateNames(set)
%TTCOVARIATENAMES  Column names of the before-cue covariates in a named set.
%
%   names = ttCovariateNames("preCue")
%   names = ttCovariateNames(["preCue_cueInterval", "preCue_itiLicks"])
%
%   Sets (string row vector of trial-table column names, see ttLoadSession):
%     "all"      preCue_tSession, preCue_cueInterval, preCue_nLicks, preCue_stopLickPeriod,
%                preCue_stopLickTimer, preCue_sinceLastLick, preCue_preSample, preCue_itiLicks,
%                preCue_itiDuration, preCue_itiLickRate
%     "preCue"   the columns of "all" without preCue_preSample (nine columns)
%     "preCue7"  preCue_stopLickPeriod, preCue_stopLickTimer, preCue_sinceLastLick,
%                preCue_itiDuration, preCue_cueInterval, preCue_nLicks, preCue_itiLicks
%     "none"     no column
%   Any other input is returned as a string row vector of column names.
all10 = "preCue_" + ["tSession", "cueInterval", "nLicks", "stopLickPeriod", "stopLickTimer", "sinceLastLick", "preSample", "itiLicks", "itiDuration", "itiLickRate"];
if nargin < 1 || isempty(set), names = strings(1, 0); return; end
set = string(set); set = set(:)';
if isscalar(set)
    switch set
        case "all",     names = all10; return
        case "preCue",  names = all10([1:6, 8:10]); return
        case "preCue7", names = "preCue_" + ["stopLickPeriod", "stopLickTimer", "sinceLastLick", "itiDuration", "cueInterval", "nLicks", "itiLicks"]; return
        case "none",    names = strings(1, 0); return
    end
end
names = set(strlength(set) > 0);
end
