function D = ttRestage(D, varargin)
%TTRESTAGE  Recompute the protocol stage of every session from the trials already in a dataset, then reassign phases.
%
%   D = ttRestage(D)
%   D = ttRestage(D, 'stageOptions', {...}, 'phaseOptions', {...})
%
%   The stage and the delay levels of every session of D.sessions are computed by ttClassifyStage
%   from the delays of the cued trials in D.trials ('stageOptions' are passed to it), the stage
%   column of D.trials is updated, and the phases are assigned by ttAssignPhases ('phaseOptions').
%   No session file is read.
p = inputParser; p.addParameter('stageOptions', {}, @iscell); p.addParameter('phaseOptions', {}, @iscell); p.parse(varargin{:}); o = p.Results;
S = D.sessions; T = D.trials;
for s = 1:height(S)
    m = T.session == S.session(s); dc = T.delay(m & T.cued); [S.stage(s), lv] = ttClassifyStage(dc, sum(m), o.stageOptions{:}); S.delayLevels(s) = string(mat2str(lv, 3));
end
D.sessions = S; [tf, loc] = ismember(T.animal + "|" + T.session, S.animal + "|" + S.session); D.trials.stage(tf) = S.stage(loc(tf));
D = ttAssignPhases(D, o.phaseOptions{:});
end
