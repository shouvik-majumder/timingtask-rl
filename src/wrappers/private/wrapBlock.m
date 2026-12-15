function B = wrapBlock(q, ses, idx, phase, animal)
%WRAPBLOCK  Session structure of the fitted trials (table q) with the covariate columns in fields cov and covNames.
%
%   B = wrapBlock(q, ses, idx, phase, animal)
B = struct('tau', q.lickTime, 'R', double(q.rewarded), 'delay', q.delay, 'trialNum', q.trialNum, 'session', char(ses), 'sessionIndex', idx, 'phase', char(phase), 'animal', char(animal));
cn = string(q.Properties.VariableNames); cn = cn(startsWith(cn, "preCue_")); if ~isempty(cn), B.cov = q{:, cn}; B.covNames = cn; end
end
