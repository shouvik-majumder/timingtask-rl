function T = ttLoadSession(S, varargin)
%TTLOADSESSION  Trial table of one session from the laboratory's processed session structure or from a Bpod session file.
%
%   T = ttLoadSession(S)
%   T = ttLoadSession(S, 'animal', 'RD50', 'session', 'RD50_250221_155134')
%   T = ttLoadSession(SessionData)
%   T = ttLoadSession(file)
%
%   Inputs
%     S            the structure saved by the laboratory's session processing (one .mat file per
%                  session, variable S). The fields used:
%                    S.Trial.firstLickTime        first lick after the cue, s (NaN when none)
%                    S.Trial.ResponseTypeVector   0 early lick, 1 reward, 2 no response, 3 no-cue trial
%                    S.TrialSetting.DelayPeriod   delay of each trial, s
%                    S.numTrimmedTrials           trials removed before the first kept trial (optional)
%     SessionData  the structure saved by Bpod (RawEvents, TrialSettings, nTrials). Every trial is
%                  read with the rules of the laboratory's processing: the cue is the start of state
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
p = inputParser; p.addParameter('animal', '', @(x) ischar(x) || isstring(x)); p.addParameter('session', '', @(x) ischar(x) || isstring(x)); p.parse(varargin{:}); o = p.Results;
if ischar(S) || isstring(S)
    [~, stem] = fileparts(char(S)); w = whos('-file', char(S)); nm = {w.name};
    if any(strcmp(nm, 'S')), L = load(char(S), 'S'); S = L.S; elseif any(strcmp(nm, 'SessionData')), L = load(char(S), 'SessionData'); S = L.SessionData; else, error('ttLoadSession:file', '%s holds neither S nor SessionData', S); end
    [a, sid] = namesFromFile(stem); if string(o.animal) == "", o.animal = a; end; if string(o.session) == "", o.session = sid; end
end
off = 0;
if isfield(S, 'RawEvents')
    [fl, oc, dl] = fromBpod(S);
else
    fl = S.Trial.firstLickTime(:); oc = S.Trial.ResponseTypeVector(:); dl = S.TrialSetting.DelayPeriod(:);
    if isfield(S, 'numTrimmedTrials') && ~isempty(S.numTrimmedTrials), off = S.numTrimmedTrials(1); end
end
n = min([numel(fl), numel(oc), numel(dl)]); fl = fl(1:n); oc = double(oc(1:n)); dl = dl(1:n);
T = table(repmat(string(o.animal), n, 1), repmat(string(o.session), n, 1), (1:n)', (1:n)' + off, fl, oc, oc == 1, dl, ...
    'VariableNames', {'animal', 'session', 'trialNum', 'bpodTrial', 'lickTime', 'outcome', 'rewarded', 'delay'});
T.cued = ismember(oc, [0 1]) & ~isnan(fl) & fl > 0 & ~isnan(dl);
T.noCue = oc == 3;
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
