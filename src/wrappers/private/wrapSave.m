function files = wrapSave(R, outDir)
%WRAPSAVE  Write the result structure of one session to <outDir>/<session>_fits.mat (variable R) and its trial table to <session>_trials.csv.
%
%   files = wrapSave(R, outDir)
if ~exist(outDir, 'dir'), mkdir(outDir); end
files = [fullfile(outDir, R.session + "_fits.mat"); fullfile(outDir, R.session + "_trials.csv")];
save(files(1), 'R'); writetable(R.trials, files(2));
end
