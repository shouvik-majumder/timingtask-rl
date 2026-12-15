function hierCheckRows(M, state)
%HIERCHECKROWS  Error when the design rows differ from those of a fit state.
%
%   hierCheckRows(M, state)
if numel(M.y) ~= numel(state.rowTrialNum) || any(M.trialNum ~= state.rowTrialNum) || any(M.ses ~= state.rowSession) || ~isequal(M.sessions.session, state.session)
    error('ttHier:rows', 'the design rows of D differ from those of the fit. Pass the dataset and options of the fit.');
end
end
