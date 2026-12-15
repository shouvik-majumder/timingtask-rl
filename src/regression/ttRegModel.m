function spec = ttRegModel(name, varargin)
%TTREGMODEL  Specification of a dynamic regression of lick time on trial history and trial covariates.
%
%   spec = ttRegModel()                         "TR2_mix"
%   spec = ttRegModel("TR2_log_t")
%   spec = ttRegModel("TR2_mix", 'covariates', "preCue")
%   spec = ttRegModel("TR2_mix", 'which', "none", 'mix', "online", 'drive', "cumR", 'block', "none", 'centre', true, 'scaling', "auto")
%
%   Names: <regressors><lags>_<scale>_<noise>, or <regressors><lags>_mix for the two-component model.
%     regressors  letters from T (previous lick time, log s on the log scale), R (previous reward,
%                 coded 1 or -1), I (T x R), or "none" (bias only)
%     lags        lags 1..L of every regressor
%     scale       "log" (y = log lick time, prediction exp(x' b) = median) or "sec" (y = lick time, s)
%     noise       "gauss", "t" (Student t, fitted degrees of freedom), "laplace"
%     mix         log scale, a log-normal component around exp(x' b) mixed with an exponential
%                 component of weight w and rate r (ttKalmanMix)
%   Examples: "TR2_mix" (default), "TR2_log_t", "TI2_sec_gauss", "none_log_gauss".
%   A name with the suffix "_cov" ("TR2_mix_cov") is the model of that name with 'covariates' "preCue".
%   Options
%     'which'   coefficients that follow a random walk within a session: "bias" (default), "all"
%               (one step variance per coefficient), "hist" (history coefficients only), "none"
%               (all constant, recursive least squares from the starting coefficients). "none" gives
%               the static regression with coefficients updated causally.
%     'mix'     two-component model: "const" (w and r constant, default), "online" (w and r updated
%               within the session from the earlier trials with fitted prior counts nW, nR), "hist"
%               (logit w_t = [1, scaled regressors, long delay block] * eta)
%     'drive'   regressors with constant coefficients built from the outcomes of all earlier trials of
%               the session: "none" (default), "cumR" (sum of reward coded 1 or -1), "cumR2" (number
%               of rewarded and number of unrewarded earlier trials), "leak5", "leak20", "leak50"
%               (exponentially weighted sum of reward with that time constant in trials)
%     'block'   one-component models only: "none" (default), "bias" (one bias per delay block in
%               sessions with two delay levels), "all" (bias and history coefficients per block).
%               The block of a trial is its delay relative to the midpoint of the session's delay
%               range. Step variances are shared between the blocks.
%     'centre'  true (default): regressors centred and scaled. false: scaled only. Applies to
%               'scaling' "pooled".
%     'covariates'  trial covariates of trial t added to the regressors of trial t: "none" (default),
%               a set name of ttCovariateNames ("preCue": the nine before-cue columns of
%               ttLoadSession without preCue_preSample) or a list of column names. Covariates are
%               transformed as in ttCovariateMatrix (durations log s, counts and the lick rate
%               log(1 + x)). Their coefficients are constant within the session ('which' "bias",
%               "hist" and "none") and share the prior variance of the history coefficients.
%     'scaling' "pooled": every regressor other than the bias is centred and divided by its SD,
%               with the mean and SD of the pooled fitting rows. Coefficients are in units of y per
%               SD of the regressor. "session": every regressor other than the bias is centred on
%               its mean over the design rows of the session and left in its own units.
%               Coefficients are in units of y per unit of the regressor (log s per log s for T, log
%               s per unit of R, log s per log unit of a covariate), and the bias is the prediction
%               at the session means. Undefined regressor values are set to 0 after centring.
%               "auto" (default): "pooled" without covariates, "session" with covariates.
%   spec.name is the given name with "_<which>Varying" appended when which is not "bias",
%   "_<drive>" when drive is not "none", "_cov" with covariates, and "_session" or "_pooled" when
%   'scaling' differs from the "auto" choice. spec.cov holds the covariate column names.
if nargin < 1 || isempty(name), name = "TR2_mix"; end
p = inputParser; p.addParameter('which', "bias", @(x) ismember(string(x), ["bias", "all", "hist", "none"])); p.addParameter('mix', "const", @(x) ismember(string(x), ["const", "online", "hist"]));
p.addParameter('drive', "none", @(x) ismember(string(x), ["none", "cumR", "cumR2", "leak5", "leak20", "leak50"])); p.addParameter('block', "none", @(x) ismember(string(x), ["none", "bias", "all"]));
p.addParameter('centre', true, @islogical); p.addParameter('covariates', "none", @(x) ischar(x) || isstring(x) || iscellstr(x));
p.addParameter('scaling', "auto", @(x) ismember(string(x), ["auto", "pooled", "session"])); p.parse(varargin{:}); o = p.Results;
if endsWith(string(name), "_cov"), name = extractBefore(string(name), strlength(string(name)) - 3); if isempty(ttCovariateNames(o.covariates)), o.covariates = "preCue"; end, end
tok = regexp(char(name), '^(none|[TRI]+)(\d*)_(mix|log|sec)_?(gauss|t|laplace)?$', 'tokens', 'once');
if isempty(tok), error('ttRegModel:name', 'model name %s not recognised', name); end
reg = string(tok{1}); L = str2double(tok{2}); if isnan(L), L = 0; end
if reg ~= "none" && L < 1, error('ttRegModel:lags', 'model %s needs at least one lag', name); end
if tok{3} == "mix", scale = "log"; noise = "mix"; else, scale = string(tok{3}); noise = string(tok{4}); if noise == "", error('ttRegModel:noise', 'model %s needs a noise model', name); end, end
if noise == "mix" && string(o.block) ~= "none", error('ttRegModel:block', 'delay blocks are available for one-component models only'); end
cov = ttCovariateNames(o.covariates); auto = "pooled"; if ~isempty(cov), auto = "session"; end
sc = string(o.scaling); if sc == "auto", sc = auto; end
if ~isempty(cov) && string(o.which) == "all", error('ttRegModel:covariates', 'covariate coefficients are constant: which "all" is unavailable with covariates'); end
nm = string(name); if string(o.which) ~= "bias", nm = nm + "_" + o.which + "Varying"; end, if string(o.drive) ~= "none", nm = nm + "_" + o.drive; end
if noise == "mix" && string(o.mix) ~= "const", nm = replace(nm, "_mix", "_mix" + upper(extractBefore(o.mix, 2)) + extractAfter(o.mix, 1)); end
if ~isempty(cov), nm = nm + "_cov"; end, if sc ~= auto, nm = nm + "_" + sc; end
spec = struct('name', nm, 'reg', reg, 'L', L, 'which', string(o.which), 'scale', scale, 'noise', noise, 'mix', string(o.mix), 'drive', string(o.drive), 'block', string(o.block), 'centre', o.centre, ...
    'cov', cov, 'scaling', sc);
end
