function T = ttLoadSession(S, varargin)
%TTLOADSESSION  Trial table of one session from a processed session file (variable S) or a Bpod session file (variable SessionData).
%
%   T = ttLoadSession(S)
%   T = ttLoadSession(S, 'animal', 'M01', 'session', 'M01_250221_155134')
%   T = ttLoadSession(SessionData)
%   T = ttLoadSession(file)
%
%   Inputs
%     S            the structure of a processed session file (one .mat file per session, variable
%                  S). The fields used:
%                    S.Trial.firstLickTime        first lick after the cue, s (NaN when none)
%                    S.Trial.ResponseTypeVector   0 early lick, 1 reward, 2 no response, 3 no-cue trial
%                    S.TrialSetting.DelayPeriod   delay of each trial, s
%                    S.numTrimmedTrials           trials removed before the first kept trial (optional)
%     SessionData  the structure of a Bpod session file (variable SessionData, with RawEvents,
%                  TrialSettings, nTrials). Every trial is read with the rules that produce the
%                  processed session file: the cue is the start of state
%                  SamplePeriod (NoSoundTrial on no-cue trials), the first lick is the first Port1In
%                  event after it, the outcome comes from the states Reward, NoResponse, EarlyLick,
%                  EarlyLickSample, NoSoundTrial, and the delay is TrialSettings.currentDelay
%                  (GUI.DelayPeriod when the field is absent or reward-probability modulation is on).
%                  Non-task trials, calibration trials and the five trials after a manual water
%                  delivery have outcome NaN. No trial is trimmed.
%     file         path of a .mat file holding S or SessionData. animal and session default to the
%                  file name: <animal>_<yymmdd>_<HHMMSS> for a processed file and
%                  <animal>_<protocol>_<yyyymmdd>_<HHMMSS> for a Bpod file, both returned as
%                  session <animal>_<yymmdd>_<HHMMSS>.
%
%   Output columns: animal, session, trialNum, bpodTrial, lickTime, outcome, rewarded, delay, cued,
%   noCue.
%     trialNum   position of the trial in the loaded trial arrays: the Bpod trial number for a Bpod
%                file, the position in the processed arrays for a processed structure (which start
%                after the trimmed trials)
%     bpodTrial  Bpod trial number: trialNum + S.numTrimmedTrials(1) for a processed structure
%                (trialNum when the field is absent), trialNum for a Bpod file
%   cued = outcome in {0, 1} with a first lick after the cue and a defined delay; these are the
%   trials every model is fitted to. noCue = outcome 3; lickTime is kept for those trials when a
%   lick occurred.
%
%   Before-cue covariates (ten further columns, ttCovariateNames("all")). Each is known before the
%   cue of the trial. Times are on the Bpod session clock, TrialStartTimestamp(t) plus the state or
%   event time within trial t. The cue onset of a trial is the first entry into SamplePeriod
%   (NoSoundTrial on no-cue trials), and licks are Port1In events.
%     preCue_tSession        cue onset minus the start of the first Bpod trial, s
%     preCue_cueInterval     cue onset minus the cue onset of the previous trial with a cue onset, s
%     preCue_nLicks          licks of the trial before its cue onset
%     preCue_stopLickPeriod  first entry into state StopLickingPre to the end of its last visit, s.
%                            A lick during the state restarts its timer
%     preCue_stopLickTimer   duration of the last visit of StopLickingPre, s (the no-lick timer
%                            drawn for the trial)
%     preCue_sinceLastLick   cue onset minus the last lick before it, in this or an earlier trial, s
%     preCue_preSample       duration of state PreSamplePeriod or PreSample, s
%     preCue_itiLicks        licks from the first lick after the previous cue onset (the previous
%                            cue onset when that trial had no lick) to the cue onset, that first
%                            lick excluded
%     preCue_itiDuration     duration of that interval, s
%     preCue_itiLickRate     preCue_itiLicks / preCue_itiDuration, 1/s
%   Bpod records no events between the end of a trial and the start of the next, so licks in
%   these gaps are absent from the counts. Trials without a start time stamp have NaN in every
%   covariate. The columns are computed for every trial of a Bpod file, cued or not. A processed
%   structure gives NaN columns except preCue_stopLickPeriod and preCue_nLicks, read from
%   S.Trial.StopLickPeriod and S.Trial.numLickbefore0 when the fields are present. The delay of a
%   trial enters none of the covariates.
p = inputParser; p.addParameter('animal', '', @(x) ischar(x) || isstring(x)); p.addParameter('session', '', @(x) ischar(x) || isstring(x)); p.parse(varargin{:}); o = p.Results;
if ischar(S) || isstring(S)
    [~, stem] = fileparts(char(S)); w = whos('-file', char(S)); nm = {w.name};
    if any(strcmp(nm, 'S')), L = load(char(S), 'S'); S = L.S; elseif any(strcmp(nm, 'SessionData')), L = load(char(S), 'SessionData'); S = L.SessionData; else, error('ttLoadSession:file', '%s holds neither S nor SessionData', S); end
    [a, sid] = namesFromFile(stem); if string(o.animal) == "", o.animal = a; end; if string(o.session) == "", o.session = sid; end
end
off = 0; cn = ttCovariateNames("all");
if isfield(S, 'RawEvents')
    [fl, oc, dl] = fromBpod(S); C = covFromBpod(S, numel(fl));
else
    fl = S.Trial.firstLickTime(:); oc = S.Trial.ResponseTypeVector(:); dl = S.TrialSetting.DelayPeriod(:);
    if isfield(S, 'numTrimmedTrials') && ~isempty(S.numTrimmedTrials), off = S.numTrimmedTrials(1); end
    C = nan(numel(fl), numel(cn));
    if isfield(S.Trial, 'StopLickPeriod') && numel(S.Trial.StopLickPeriod) == numel(fl), C(:, cn == "preCue_stopLickPeriod") = S.Trial.StopLickPeriod(:); end
    if isfield(S.Trial, 'numLickbefore0') && numel(S.Trial.numLickbefore0) == numel(fl), C(:, cn == "preCue_nLicks") = S.Trial.numLickbefore0(:); end
end
n = min([numel(fl), numel(oc), numel(dl)]); fl = fl(1:n); oc = double(oc(1:n)); dl = dl(1:n);
T = table(repmat(string(o.animal), n, 1), repmat(string(o.session), n, 1), (1:n)', (1:n)' + off, fl, oc, oc == 1, dl, ...
    'VariableNames', {'animal', 'session', 'trialNum', 'bpodTrial', 'lickTime', 'outcome', 'rewarded', 'delay'});
T.cued = ismember(oc, [0 1]) & ~isnan(fl) & fl > 0 & ~isnan(dl);
T.noCue = oc == 3;
T = [T, array2table(C(1:n, :), 'VariableNames', cellstr(cn))];
end

function [a, sid] = namesFromFile(stem)
% <animal>_<yymmdd>_<HHMMSS> (processed) or <animal>_<protocol>_<yyyymmdd>_<HHMMSS> (Bpod)
a = string(regexp(stem, '^[^_]+', 'match', 'once')); sid = string(stem);
tok = regexp(stem, '_(\d{8})_(\d{6})$', 'tokens', 'once');
if ~isempty(tok), sid = a + "_" + string(tok{1}(3:end)) + "_" + string(tok{2}); end
end

function [fl, oc, dl] = fromBpod(SD)
n = numel(SD.RawEvents.Trial); if isfield(SD, 'nTrials'), n = min(n, SD.nTrials); end
fl = nan(n, 1); oc = nan(n, 1); dl = nan(n, 1); cnt = 0; hasNames = isfield(SD, 'TrialNames');
protoNames = {}; try, protoNames = SD.TrialSettings(1).GUIMeta.ProtocolType.String; catch, end
for i = 1:n
    st = SD.RawEvents.Trial{i}.States; ev = SD.RawEvents.Trial{i}.Events; gui = SD.TrialSettings(i).GUI;
    pt = NaN; if isfield(gui, 'ProtocolType'), pt = gui.ProtocolType; end
    manual = isfield(st, 'GiveLeftDropShort') && ~isnan(st.GiveLeftDropShort(1)); if manual, cnt = 1; end
    cal = hasNames && strcmp(SD.TrialNames{i}, 'cal');
    aoCal = ~isempty(protoNames) && isfinite(pt) && pt <= numel(protoNames) && strcmp(protoNames{pt}, 'AO-Calibration');
    if ~(isfield(st, 'WaitForLick') || isfield(st, 'TrigTrialStart')) || cnt > 0 || cal || aoCal
        % excluded trial. The count of trials after a manual water delivery advances on trials with an outcome
        hasOut = isfield(st, 'Reward') && (~isnan(st.Reward(1)) || (isfield(st, 'EarlyLick') && ~isnan(st.EarlyLick(1))));
        if ~(pt > 2 && hasNames && cal)
            if cnt == 5, cnt = 0; elseif ~manual && hasOut, cnt = cnt + 1; end
        end
        continue
    end
    if ~isnan(st.Reward(1)), oc(i) = 1;
    elseif ~isnan(st.NoResponse(1)), oc(i) = 2;
    elseif ~isnan(st.EarlyLick(1)), oc(i) = 0;
    elseif isfield(st, 'EarlyLickSample') && ~isnan(st.EarlyLickSample(1)), oc(i) = 0;
    elseif isfield(st, 'NoSoundTrial') && ~isnan(st.NoSoundTrial(1)), oc(i) = 3;
    elseif isfield(st, 'RewardStim') && ~isnan(st.RewardStim(1)), oc(i) = 4;
    elseif isfield(st, 'NoReward') && ~isnan(st.NoReward(1)), oc(i) = 5;
    elseif isfield(st, 'LateLick') && ~isnan(st.LateLick(1)), oc(i) = 6;
    end
    if oc(i) == 3, t0 = st.NoSoundTrial(1, 1); else, t0 = st.SamplePeriod(1, 1); end
    if isfield(ev, 'Port1In'), lk = ev.Port1In - t0; lk = lk(lk > 0); if ~isempty(lk), fl(i) = lk(1); end, end
    if isfield(SD.TrialSettings, 'currentDelay') && ~isempty(SD.TrialSettings(i).currentDelay), dl(i) = SD.TrialSettings(i).currentDelay; else, dl(i) = gui.DelayPeriod; end
    if isfield(gui, 'RewardProbModulationOn') && gui.RewardProbModulationOn == 2, dl(i) = gui.DelayPeriod; end
end
end

function C = covFromBpod(SD, n)
% before-cue covariates of every trial, columns in the order of ttCovariateNames("all")
C = nan(n, 10); t0 = nan(n, 1);
if isfield(SD, 'TrialStartTimestamp'), k = min(n, numel(SD.TrialStartTimestamp)); t0(1:k) = SD.TrialStartTimestamp(1:k); end
i0 = find(~isnan(t0), 1); if isempty(i0), return; end
s0 = t0(i0); lastLick = NaN; prevCue = NaN; prevResp = NaN; prevPost = NaN;
for i = 1:n
    if isnan(t0(i)), continue; end
    st = SD.RawEvents.Trial{i}.States; ev = SD.RawEvents.Trial{i}.Events;
    lk = []; if isfield(ev, 'Port1In'), lk = ev.Port1In(:); end
    cue = NaN;
    if isfield(st, 'NoSoundTrial') && ~isnan(st.NoSoundTrial(1)), cue = st.NoSoundTrial(1, 1); elseif isfield(st, 'SamplePeriod') && ~isnan(st.SamplePeriod(1)), cue = st.SamplePeriod(1, 1); end
    cueAbs = t0(i) + cue; C(i, 1) = cueAbs - s0; C(i, 2) = cueAbs - prevCue;
    if isfinite(cue)
        pre = lk(lk < cue); post = lk(lk > cue); C(i, 3) = numel(pre);
        if ~isempty(pre), C(i, 6) = cue - pre(end); else, C(i, 6) = cueAbs - lastLick; end
        C(i, 8) = prevPost + numel(pre); C(i, 9) = cueAbs - prevResp;
        if C(i, 9) > 0, C(i, 10) = C(i, 8) / C(i, 9); end
    end
    if isfield(st, 'StopLickingPre') && ~isnan(st.StopLickingPre(1)), a = st.StopLickingPre; C(i, 4) = a(end, 2) - a(1, 1); C(i, 5) = a(end, 2) - a(end, 1); end
    for nm = ["PreSamplePeriod", "PreSample"]
        if isfield(st, nm) && ~isnan(st.(nm)(1)), a = st.(nm); C(i, 7) = a(end, 2) - a(1, 1); break; end
    end
    if ~isempty(lk), lastLick = t0(i) + lk(end); end
    if isfinite(cue)
        prevCue = cueAbs; prevPost = max(numel(post) - 1, 0);
        if ~isempty(post), prevResp = t0(i) + post(1); else, prevResp = cueAbs; end
    end
end
end
