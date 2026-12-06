function result = runAcquisitionAwareContrast(values, acquisitionIDs, isTreatment, options)
%RUNACQUISITIONAWARECONTRAST Treatment-minus-control contrast that keeps
%cells nested in their acquisition (image/field of view).
%
%   result = runAcquisitionAwareContrast(values, acquisitionIDs, isTreatment)
%   result = runAcquisitionAwareContrast(..., options)
%
%   Cells imaged in the same field share preparation, focus, illumination
%   and segmentation context, so they are not independent observations.
%   Treating them as independent inflates the false-positive rate as the
%   between-field share of variance grows. This function reports three
%   complementary acquisition-aware summaries for one endpoint:
%
%     1. A linear mixed model, value ~ 1 + treatment [+ block] +
%        (1 | acquisition), fitted by REML. The treatment coefficient is
%        tested with Satterthwaite degrees of freedom.
%     2. A Welch t-test on per-acquisition medians (one value per field).
%     3. A stratified acquisition-cluster bootstrap percentile interval for
%        the difference in mean acquisition medians.
%
%   The model also returns the intraclass correlation (between-acquisition
%   variance / total variance) and the design effect
%   1 + (m_eff - 1) * ICC, where m_eff = sum(m.^2) / sum(m) for cluster
%   sizes m. Acquisitions are the highest level identifiable from file
%   labels; when several fields come from one dish or donor, the
%   independent unit is higher still and these intervals remain too narrow
%   for population inference.
%
%   INPUTS
%     values          numeric vector, one value per cell (NaN/Inf ignored)
%     acquisitionIDs  string/cellstr/categorical vector, same length
%     isTreatment     logical vector, true for treatment cells
%     options         optional struct:
%        .blockValues          numeric vector (e.g. laser repetition rate)
%                              added as a categorical fixed effect when it
%                              takes more than one value; [] to disable
%        .bootstrapIterations  default 2000
%        .randomSeed           default 42 ([] keeps the caller's stream)
%        .alpha                default 0.05
%        .minAcquisitionsPerArm default 2
%
%   OUTPUT  struct with fields
%     status ('ok' | 'no_data' | 'insufficient_acquisitions' | 'constant' |
%     'fit_failed'),
%     nCellsControl, nCellsTreatment, nAcqControl, nAcqTreatment,
%     meanCellsPerAcquisition, effectiveClusterSize,
%     lmmEstimate, lmmSE, lmmDF, lmmT, lmmP, lmmCI (1x2),
%     betweenAcqVariance, withinAcqVariance, icc, designEffect,
%     blockUsed (logical), blockLevels,
%     acqMedianControl, acqMedianTreatment (mean of acquisition medians),
%     acqMedianDifference, acqWelchP, acqWelchDF,
%     clusterBootstrapCI (1x2), message.
%
%   See also FITLME, TTEST2, RUNSTATISTICALANALYSIS.

if nargin < 4 || isempty(options)
    options = struct();
end
options = applyDefaults(options);

values = double(values(:));
isTreatment = logical(isTreatment(:));
acquisitionIDs = string(acquisitionIDs(:));
if numel(acquisitionIDs) ~= numel(values) || numel(isTreatment) ~= numel(values)
    error('runAcquisitionAwareContrast:SizeMismatch', ...
        'values, acquisitionIDs and isTreatment must have the same length.');
end

blockValues = options.blockValues;
if ~isempty(blockValues)
    blockValues = blockValues(:);
    if numel(blockValues) ~= numel(values)
        error('runAcquisitionAwareContrast:BlockSizeMismatch', ...
            'blockValues must have one entry per cell.');
    end
end

keep = isfinite(values) & strlength(acquisitionIDs) > 0;
if ~isempty(blockValues)
    keep = keep & ~ismissing(blockValues);
end
values = values(keep);
isTreatment = isTreatment(keep);
acquisitionIDs = acquisitionIDs(keep);
if ~isempty(blockValues)
    blockValues = blockValues(keep);
end

% An acquisition must belong to one arm only.
[acqNames, ~, acqIndex] = unique(acquisitionIDs);
acqArm = accumarray(acqIndex, double(isTreatment), [], @(x) mean(x));
if any(acqArm > 0 & acqArm < 1)
    error('runAcquisitionAwareContrast:MixedAcquisition', ...
        'Each acquisition must contain cells from only one condition.');
end
acqIsTreatment = acqArm == 1;
cellsPerAcq = accumarray(acqIndex, 1);

result = emptyResult();
result.nCellsControl = nnz(~isTreatment);
result.nCellsTreatment = nnz(isTreatment);
result.nAcqControl = nnz(~acqIsTreatment);
result.nAcqTreatment = nnz(acqIsTreatment);
if ~isempty(cellsPerAcq)
    result.meanCellsPerAcquisition = mean(cellsPerAcq);
    result.effectiveClusterSize = sum(cellsPerAcq .^ 2) / sum(cellsPerAcq);
end

if isempty(values)
    result.status = 'no_data';
    result.message = ['No cell has a finite value for this endpoint (for example, ' ...
        'no mitochondria were segmented).'];
    return;
end
if result.nAcqControl < options.minAcquisitionsPerArm || ...
        result.nAcqTreatment < options.minAcquisitionsPerArm
    result.status = 'insufficient_acquisitions';
    result.message = sprintf('Need at least %d acquisitions per arm (control %d, treatment %d).', ...
        options.minAcquisitionsPerArm, result.nAcqControl, result.nAcqTreatment);
    return;
end

% A constant endpoint (for example a data-availability flag that is false in
% every cell) has no contrast to estimate; fitlme fails on an all-zero
% response with an internal error.
if all(values == values(1))
    result.status = 'constant';
    result.message = sprintf('All %d values equal %g; no contrast is estimated.', ...
        numel(values), values(1));
    return;
end

%% Acquisition-level summaries (one value per field)
acqMedians = accumarray(acqIndex, values, [], @median);
ctrlMedians = acqMedians(~acqIsTreatment);
trtMedians = acqMedians(acqIsTreatment);
result.acqMedianControl = mean(ctrlMedians);
result.acqMedianTreatment = mean(trtMedians);
result.acqMedianDifference = result.acqMedianTreatment - result.acqMedianControl;
if var(ctrlMedians) + var(trtMedians) > 0
    [~, result.acqWelchP, ~, welchStats] = ttest2(trtMedians, ctrlMedians, 'Vartype', 'unequal');
    result.acqWelchDF = welchStats.df;
end

%% Stratified acquisition-cluster bootstrap of the difference in mean medians
if ~isempty(options.randomSeed)
    previousRng = rng;
    rng(options.randomSeed, 'twister');
    restoreRng = onCleanup(@() rng(previousRng));
end
B = options.bootstrapIterations;
nC = numel(ctrlMedians);
nT = numel(trtMedians);
bootDiff = mean(trtMedians(randi(nT, nT, B)), 1) - mean(ctrlMedians(randi(nC, nC, B)), 1);
result.clusterBootstrapCI = quantile(bootDiff, [options.alpha / 2, 1 - options.alpha / 2]);

%% Random-intercept mixed model
tbl = table(values, categorical(double(isTreatment)), categorical(acqNames(acqIndex)), ...
    'VariableNames', {'y', 'treatment', 'acquisition'});
formula = 'y ~ 1 + treatment + (1|acquisition)';
if ~isempty(blockValues)
    blockCat = categorical(blockValues);
    levels = categories(removecats(blockCat));
    if numel(levels) > 1
        tbl.block = blockCat;
        formula = 'y ~ 1 + treatment + block + (1|acquisition)';
        result.blockUsed = true;
        result.blockLevels = strjoin(string(levels), ';');
    end
end

try
    [lme, fitWarning] = fitMixedModelQuietly(tbl, formula);
    [~, ~, fe] = fixedEffects(lme, 'DFMethod', 'satterthwaite', 'Alpha', options.alpha);
    row = find(strcmp(fe.Name, 'treatment_1'), 1);
    result.lmmEstimate = fe.Estimate(row);
    result.lmmSE = fe.SE(row);
    result.lmmDF = fe.DF(row);
    result.lmmT = fe.tStat(row);
    result.lmmP = fe.pValue(row);
    result.lmmCI = [fe.Lower(row), fe.Upper(row)];
    [psi, mse] = covarianceParameters(lme);
    result.betweenAcqVariance = double(psi{1});
    result.withinAcqVariance = double(mse);
    total = result.betweenAcqVariance + result.withinAcqVariance;
    if total > 0
        result.icc = result.betweenAcqVariance / total;
        result.designEffect = 1 + (result.effectiveClusterSize - 1) * result.icc;
    end
    result.status = 'ok';
    if ~isempty(fitWarning)
        result.message = ['fitlme warning: ' fitWarning];
    end
catch fitError
    result.status = 'fit_failed';
    result.message = fitError.message;
end
end

function options = applyDefaults(options)
defaults = struct('blockValues', [], 'bootstrapIterations', 2000, ...
    'randomSeed', 42, 'alpha', 0.05, 'minAcquisitionsPerArm', 2);
names = fieldnames(defaults);
for k = 1:numel(names)
    if ~isfield(options, names{k})
        options.(names{k}) = defaults.(names{k});
    end
end
if ~(isnumeric(options.bootstrapIterations) && isscalar(options.bootstrapIterations) && ...
        options.bootstrapIterations >= 100 && options.bootstrapIterations == fix(options.bootstrapIterations))
    error('runAcquisitionAwareContrast:InvalidBootstrap', ...
        'bootstrapIterations must be an integer >= 100.');
end
end

function result = emptyResult()
result = struct( ...
    'status', 'not_run', 'message', '', ...
    'nCellsControl', 0, 'nCellsTreatment', 0, 'nAcqControl', 0, 'nAcqTreatment', 0, ...
    'meanCellsPerAcquisition', NaN, 'effectiveClusterSize', NaN, ...
    'lmmEstimate', NaN, 'lmmSE', NaN, 'lmmDF', NaN, 'lmmT', NaN, 'lmmP', NaN, ...
    'lmmCI', [NaN, NaN], 'betweenAcqVariance', NaN, 'withinAcqVariance', NaN, ...
    'icc', NaN, 'designEffect', NaN, 'blockUsed', false, 'blockLevels', "", ...
    'acqMedianControl', NaN, 'acqMedianTreatment', NaN, 'acqMedianDifference', NaN, ...
    'acqWelchP', NaN, 'acqWelchDF', NaN, 'clusterBootstrapCI', [NaN, NaN]);
end
