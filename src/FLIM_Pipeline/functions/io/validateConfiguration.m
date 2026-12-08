function validateConfiguration(config)
%VALIDATECONFIGURATION Validate a pipeline configuration struct.
%
%   VALIDATECONFIGURATION(CONFIG) checks that CONFIG (as produced by
%   GETDEFAULTCONFIG and optionally edited by the caller) has valid
%   types, ranges, and required fields before RUN_FLIM_ANALYSIS begins
%   any processing. Throws a descriptive error identifying exactly which
%   field is invalid and why; does not attempt to silently repair or
%   default an invalid value.
%
%   COMPLETENESS: validates every field defined by GETDEFAULTCONFIG.m,
%   including config.grouping and config.output (previously unchecked -
%   found during a publication-readiness audit) and every
%   config.lowRes/config.highRes scalar field.
%
%   See also GETDEFAULTCONFIG, RUN_FLIM_ANALYSIS.

mustBeNonEmptyChar(config, 'datasetRoot');
if ~isfolder(config.datasetRoot)
    error('validateConfiguration:DatasetRootNotFound', ...
        'config.datasetRoot does not exist or is not a folder:\n  %s', config.datasetRoot);
end

if ~ischar(config.outputRoot) && ~isstring(config.outputRoot)
    error('validateConfiguration:InvalidOutputRoot', ...
        'config.outputRoot must be a character/string path (empty string is allowed).');
end

if ~ischar(config.segmentationDependencyDir) && ~isstring(config.segmentationDependencyDir)
    error('validateConfiguration:InvalidSegmentationDependencyDir', ...
        'config.segmentationDependencyDir must be a character/string path (empty string is allowed).');
end
if ~isempty(config.segmentationDependencyDir) && ~isfolder(config.segmentationDependencyDir)
    error('validateConfiguration:SegmentationDependencyDirNotFound', ...
        'config.segmentationDependencyDir does not exist or is not a folder:\n  %s', ...
        char(config.segmentationDependencyDir));
end

if ~ismember(config.resolutionMode, {'auto', 'lowres', 'highres'})
    error('validateConfiguration:InvalidResolutionMode', ...
        'config.resolutionMode must be ''auto'', ''lowres'', or ''highres'' (got "%s").', ...
        char(config.resolutionMode));
end
mustBePositiveScalar(config.resolutionModeThresholdUm, 'resolutionModeThresholdUm');

if ~isempty(config.pixelSizeOverride_um)
    mustBePositiveScalar(config.pixelSizeOverride_um, 'pixelSizeOverride_um');
end
if ~isfield(config, 'lifetimeInputUnit') || ...
        ~(ischar(config.lifetimeInputUnit) || ...
          (isstring(config.lifetimeInputUnit) && isscalar(config.lifetimeInputUnit))) || ...
        ~ismember(char(config.lifetimeInputUnit), {'auto', 'seconds', 'nanoseconds'})
    error('validateConfiguration:InvalidLifetimeInputUnit', ...
        ['config.lifetimeInputUnit must be ''auto'', ''seconds'', or ' ...
         '''nanoseconds''.']);
end

lr = config.lowRes;
mustBeNonEmptyChar(lr, 'cellposeModel', 'lowRes.');
mustBePositiveScalar(lr.cellposeDiameter_um, 'lowRes.cellposeDiameter_um');
mustBePositiveScalar(lr.cellposeMinSize_um,  'lowRes.cellposeMinSize_um');
mustBePositiveScalar(lr.cellposeFlowThreshold, 'lowRes.cellposeFlowThreshold');
mustBeFiniteScalar(lr.cellposeCellProbThreshold, 'lowRes.cellposeCellProbThreshold');
mustBeNonNegativeScalar(lr.erosionDiskSize_px, 'lowRes.erosionDiskSize_px');
mustBePositiveScalar(lr.minCellArea_px,      'lowRes.minCellArea_px');
mustBePositiveScalar(lr.maxCellArea_px,      'lowRes.maxCellArea_px');
if lr.maxCellArea_px <= lr.minCellArea_px
    error('validateConfiguration:InvalidCellAreaRange', ...
        'config.lowRes.maxCellArea_px (%g) must be greater than minCellArea_px (%g).', ...
        lr.maxCellArea_px, lr.minCellArea_px);
end
mustBeNonNegativeScalar(lr.minCellIntensity_au, 'lowRes.minCellIntensity_au');
mustBeNonNegativeScalar(lr.maxCellIntensity_au, 'lowRes.maxCellIntensity_au');
if lr.maxCellIntensity_au <= lr.minCellIntensity_au
    error('validateConfiguration:InvalidIntensityRange', ...
        'config.lowRes.maxCellIntensity_au must be greater than minCellIntensity_au.');
end
mustBePositiveScalar(lr.claheClipLimit, 'lowRes.claheClipLimit');
if ~isnumeric(lr.claheTileGridSize) || numel(lr.claheTileGridSize) ~= 2 || ...
        ~isreal(lr.claheTileGridSize) || any(~isfinite(lr.claheTileGridSize)) || ...
        any(lr.claheTileGridSize <= 0) || any(lr.claheTileGridSize ~= round(lr.claheTileGridSize))
    error('validateConfiguration:InvalidClaheTileGridSize', ...
        'config.lowRes.claheTileGridSize must be a 2-element vector of positive integers (got %s).', ...
        mat2str(lr.claheTileGridSize));
end
if ~isnumeric(lr.bottomCropFraction) || ~isscalar(lr.bottomCropFraction) || ...
        ~isreal(lr.bottomCropFraction) || ~isfinite(lr.bottomCropFraction) || ...
        lr.bottomCropFraction < 0 || lr.bottomCropFraction > 1
    error('validateConfiguration:InvalidCropFraction', ...
        'config.lowRes.bottomCropFraction must be a finite real scalar in [0, 1] (got %s).', ...
        mat2str(lr.bottomCropFraction));
end
mustBePositiveScalar(lr.scaleBarLength_um, 'lowRes.scaleBarLength_um');
mustBeValidSegmentationConfig(lr, 'lowRes.');
mustBeLogicalScalar(lr.enableWatershedSplit, 'lowRes.enableWatershedSplit');
if isfield(lr, 'preserveSegmenterInstances')
    mustBeLogicalScalar(lr.preserveSegmenterInstances, 'lowRes.preserveSegmenterInstances');
end
mustBeNonNegativeScalar(lr.watershedHMinima, 'lowRes.watershedHMinima');
mustBeNonNegativeScalar(lr.watershedMinSplitArea_px, 'lowRes.watershedMinSplitArea_px');

hr = config.highRes;
mustBePositiveScalar(hr.minCellArea_px,          'highRes.minCellArea_px');
mustBePositiveScalar(hr.minNucleusArea_px,       'highRes.minNucleusArea_px');
mustBePositiveScalarAllowInf(hr.maxNucleusArea_px, 'highRes.maxNucleusArea_px');
mustBeLogicalScalar(hr.cleanMasks,               'highRes.cleanMasks');
mustBePositiveScalar(hr.minBranchLength_um,      'highRes.minBranchLength_um');
mustBePositiveScalar(hr.perinuclearZoneWidth_um, 'highRes.perinuclearZoneWidth_um');
mustBePositiveScalar(hr.peripheralZoneWidth_um,  'highRes.peripheralZoneWidth_um');
mustBePositiveScalar(hr.scaleBarLength_um,       'highRes.scaleBarLength_um');
mustBeValidSegmentationConfig(hr, 'highRes.');
mustBeLogicalScalar(hr.enableWatershedSplit,     'highRes.enableWatershedSplit');
if isfield(hr, 'zonePartition') && ~ismember(char(hr.zonePartition), {'independent', 'exclusive'})
    error('validateConfiguration:InvalidZonePartition', ...
        'config.highRes.zonePartition must be ''independent'' or ''exclusive''.');
end
if hr.maxNucleusArea_px <= hr.minNucleusArea_px
    error('validateConfiguration:InvalidNucleusAreaRange', ...
        'config.highRes.maxNucleusArea_px must be greater than minNucleusArea_px.');
end

gr = config.grouping;
mustBeNonEmptyChar(gr, 'delimiter', 'grouping.');
mustBeNonEmptyCellstrOrChar(gr.controlKeyword, 'grouping.controlKeyword');
mustBeNonEmptyCellstrOrChar(gr.treatmentKeyword, 'grouping.treatmentKeyword');
mustBeLogicalScalar(gr.stripReplicateSuffix, 'grouping.stripReplicateSuffix');
mustBeLogicalScalar(gr.stripDonorTokens,     'grouping.stripDonorTokens');
mustBeLogicalScalar(gr.preserveWavelength,   'grouping.preserveWavelength');
if ~isfield(gr, 'treatmentOnlyComparisonTokenPatterns') || ...
        ~isCellstrOrCharAllowEmpty(gr.treatmentOnlyComparisonTokenPatterns)
    error('validateConfiguration:InvalidTreatmentOnlyComparisonTokenPatterns', ...
        ['config.grouping.treatmentOnlyComparisonTokenPatterns must be a ' ...
         'string, cellstr, or empty cell array of regular expressions.']);
end

st = config.stats;
if ~isnumeric(st.alpha) || ~isscalar(st.alpha) || ~isreal(st.alpha) || ...
        ~isfinite(st.alpha) || st.alpha <= 0 || st.alpha >= 1
    error('validateConfiguration:InvalidAlpha', ...
        'config.stats.alpha must be a finite real scalar in (0, 1) (got %s).', ...
        mat2str(st.alpha));
end
mustBeFiniteInteger(st.bootstrapIterations, 'stats.bootstrapIterations', 1);
if ~isempty(st.randomSeed) && ...
        (~isnumeric(st.randomSeed) || ~isscalar(st.randomSeed) || ~isreal(st.randomSeed) || ...
         ~isfinite(st.randomSeed) || st.randomSeed < 0 || st.randomSeed ~= round(st.randomSeed))
    error('validateConfiguration:InvalidRandomSeed', ...
        'config.stats.randomSeed must be empty or a finite, real, non-negative integer (got %s).', ...
        mat2str(st.randomSeed));
end
if ~islogical(st.removeOutliers) || ~isscalar(st.removeOutliers)
    error('validateConfiguration:InvalidRemoveOutliers', ...
        'config.stats.removeOutliers must be a logical scalar.');
end
mustBePositiveScalar(st.outlierIqrMultiplier, 'stats.outlierIqrMultiplier');
if ~isfield(st, 'testMethod') || ...
        ~(ischar(st.testMethod) || (isstring(st.testMethod) && isscalar(st.testMethod))) || ...
        ~ismember(char(st.testMethod), ...
        {'automatic', 'student-t', 'welch-t', 'mann-whitney', 'ks-two-sample'})
    error('validateConfiguration:InvalidTestMethod', ...
        ['config.stats.testMethod must be ''automatic'', ''student-t'', ' ...
         '''welch-t'', ''mann-whitney'', or ''ks-two-sample''.']);
end
if ~ismember(st.multipleComparisonCorrection, {'none', 'bonferroni', 'benjamini-hochberg'})
    error('validateConfiguration:InvalidCorrection', ...
        'config.stats.multipleComparisonCorrection must be ''none'', ''bonferroni'', or ''benjamini-hochberg''.');
end
if ~isfield(st, 'statisticalUnit') || ~ismember(st.statisticalUnit, {'cell', 'sample'})
    error('validateConfiguration:InvalidStatisticalUnit', ...
        'config.stats.statisticalUnit must be ''cell'' or ''sample''.');
end
mustBeLogicalScalar(st.includeLegacyWithinImageOmiInInference, ...
    'stats.includeLegacyWithinImageOmiInInference');

qc = config.qc;
mustBeLogicalScalar(qc.enabled, 'qc.enabled');
mustBePositiveScalar(qc.xi2WarnThreshold, 'qc.xi2WarnThreshold');
mustBePositiveScalar(qc.xi2FailThreshold, 'qc.xi2FailThreshold');
if qc.xi2FailThreshold <= qc.xi2WarnThreshold
    error('validateConfiguration:InvalidXi2Thresholds', ...
        'config.qc.xi2FailThreshold (%g) must be greater than xi2WarnThreshold (%g).', ...
        qc.xi2FailThreshold, qc.xi2WarnThreshold);
end
mustBePositiveScalar(qc.minPhotonCount, 'qc.minPhotonCount');
mustBeLogicalScalar(qc.flagOnly, 'qc.flagOnly');
if isfield(qc, 'excludeFailedFitPixels')
    mustBeLogicalScalar(qc.excludeFailedFitPixels, 'qc.excludeFailedFitPixels');
    if qc.excludeFailedFitPixels && ~qc.enabled
        error('validateConfiguration:ExclusionRequiresQc', ...
            'config.qc.excludeFailedFitPixels requires config.qc.enabled = true.');
    end
end
mustBeNonEmptyChar(qc, 'declaredOrrConvention', 'qc.');
if ~strcmp(qc.declaredOrrConvention, 'NAD(P)H/FAD')
    error('validateConfiguration:OrrConventionMismatch', ...
        ['config.qc.declaredOrrConvention must be ''NAD(P)H/FAD'', ' ...
         'because that formula is implemented by the current metric code. ' ...
         'A report label cannot override the computation.']);
end

ph = config.phasor;
mustBeLogicalScalar(ph.enabled, 'phasor.enabled');
if ~isempty(ph.laserRepRateMHz)
    mustBePositiveScalar(ph.laserRepRateMHz, 'phasor.laserRepRateMHz');
end
mustBeMemberString(ph.laserRepRateSource, {'config', 'labelToken'}, 'phasor.laserRepRateSource');
mustBeNonEmptyChar(ph, 'laserRepRateLabelPattern', 'phasor.');
if ~isnumeric(ph.referenceMonoLifetimes_ns) || ~isreal(ph.referenceMonoLifetimes_ns) || ...
        (~isempty(ph.referenceMonoLifetimes_ns) && ...
         (any(~isfinite(ph.referenceMonoLifetimes_ns)) || any(ph.referenceMonoLifetimes_ns <= 0)))
    error('validateConfiguration:InvalidReferenceMonoLifetimes', ...
        'config.phasor.referenceMonoLifetimes_ns must be numeric, with every entry positive (got %s).', ...
        mat2str(ph.referenceMonoLifetimes_ns));
end
if ph.enabled && strcmp(ph.laserRepRateSource, 'config') && isempty(ph.laserRepRateMHz)
    error('validateConfiguration:MissingLaserRepRate', ...
        ['config.phasor.enabled=true with laserRepRateSource=''config'' requires ' ...
         'config.phasor.laserRepRateMHz to be set explicitly - the laser pulse repetition rate ' ...
         'is required for the phasor transform and is never guessed.']);
end

cl = config.clustering;
mustBeLogicalScalar(cl.enabled, 'clustering.enabled');
mustBeNonEmptyCellstrOrChar(cl.branches, 'clustering.branches');
if ~all(ismember(cellstr(cl.branches), {'highres', 'lowres'}))
    error('validateConfiguration:InvalidClusteringBranches', ...
        'config.clustering.branches must be a cellstr subset of {''highres'', ''lowres''}.');
end
if ~iscell(cl.metricPanel) || ~(isempty(cl.metricPanel) || iscellstr(cl.metricPanel))
    error('validateConfiguration:InvalidMetricPanel', ...
        'config.clustering.metricPanel must be {} or a cellstr of column names.');
end
mustBeMemberString(cl.method, {'kmeans', 'gmm', 'hierarchical'}, 'clustering.method');
if ~isnumeric(cl.kRange) || numel(cl.kRange) ~= 2 || ~isreal(cl.kRange) || ...
        any(~isfinite(cl.kRange)) || ...
        any(cl.kRange ~= round(cl.kRange)) || cl.kRange(1) < 2 || cl.kRange(2) < cl.kRange(1)
    error('validateConfiguration:InvalidKRange', ...
        'config.clustering.kRange must be a 2-element vector of integers [kMin kMax] with kMin >= 2 and kMax >= kMin (got %s).', ...
        mat2str(cl.kRange));
end
mustBeMemberString(cl.criterion, {'CalinskiHarabasz', 'DaviesBouldin', 'gap', 'silhouette'}, 'clustering.criterion');
if ~isempty(cl.forcedK)
    if ~isnumeric(cl.forcedK) || ~isscalar(cl.forcedK) || ~isreal(cl.forcedK) || ...
            ~isfinite(cl.forcedK) || cl.forcedK < 2 || cl.forcedK ~= round(cl.forcedK)
        error('validateConfiguration:InvalidForcedK', ...
            'config.clustering.forcedK must be empty or an integer scalar >= 2 (got %s).', mat2str(cl.forcedK));
    end
end
if ~isempty(cl.randomSeed) && ...
        (~isnumeric(cl.randomSeed) || ~isscalar(cl.randomSeed) || ~isreal(cl.randomSeed) || ...
         ~isfinite(cl.randomSeed) || cl.randomSeed < 0 || cl.randomSeed ~= round(cl.randomSeed))
    error('validateConfiguration:InvalidClusteringRandomSeed', ...
        'config.clustering.randomSeed must be empty or a finite, real, non-negative integer (got %s).', ...
        mat2str(cl.randomSeed));
end
mustBeMemberString(cl.embeddingMethod, {'pca', 'tsne'}, 'clustering.embeddingMethod');
mustBeMemberString(cl.moduleCorrelationMethod, {'pearson', 'kendall', 'spearman'}, 'clustering.moduleCorrelationMethod');
if ~isnumeric(cl.moduleEdgeThreshold) || ~isscalar(cl.moduleEdgeThreshold) || ...
        ~isreal(cl.moduleEdgeThreshold) || ~isfinite(cl.moduleEdgeThreshold) || ...
        cl.moduleEdgeThreshold < 0 || cl.moduleEdgeThreshold > 1
    error('validateConfiguration:InvalidModuleEdgeThreshold', ...
        'config.clustering.moduleEdgeThreshold must be a numeric scalar in [0, 1] (got %s).', mat2str(cl.moduleEdgeThreshold));
end
mustBeFiniteInteger(cl.moduleMinSize, 'clustering.moduleMinSize', 1);

cf = config.classification;
mustBeLogicalScalar(cf.enabled, 'classification.enabled');
mustBeMemberString(cf.method, {'treebagger', 'fitcensemble'}, 'classification.method');
mustBeFiniteInteger(cf.numTrees, 'classification.numTrees', 1);
mustBeFiniteInteger(cf.kFolds, 'classification.kFolds', 2);
if cf.kFolds < 2
    error('validateConfiguration:InvalidKFolds', ...
        'config.classification.kFolds must be an integer >= 2 (got %g).', cf.kFolds);
end
if ~isempty(cf.randomSeed) && ...
        (~isnumeric(cf.randomSeed) || ~isscalar(cf.randomSeed) || ~isreal(cf.randomSeed) || ...
         ~isfinite(cf.randomSeed) || cf.randomSeed < 0 || cf.randomSeed ~= round(cf.randomSeed))
    error('validateConfiguration:InvalidClassificationRandomSeed', ...
        'config.classification.randomSeed must be empty or a finite, real, non-negative integer (got %s).', ...
        mat2str(cf.randomSeed));
end
mustBeFiniteInteger(cf.minCellsPerGroup, 'classification.minCellsPerGroup', 1);

ot = config.output;
mustBeLogicalScalar(ot.saveFigures,  'output.saveFigures');
mustBeLogicalScalar(ot.saveOverlays, 'output.saveOverlays');
mustBeLogicalScalar(ot.verbose,      'output.verbose');
mustBeLogicalScalar(ot.allowReuseOutputRoot, 'output.allowReuseOutputRoot');
if isfield(ot, 'saveLabelMasks')
    mustBeLogicalScalar(ot.saveLabelMasks, 'output.saveLabelMasks');
end
if isfield(config, 'registration')
    rg = config.registration;
    mustBeLogicalScalar(rg.estimate, 'registration.estimate');
    mustBePositiveScalar(rg.tolerance_px, 'registration.tolerance_px');
    mustBePositiveScalar(rg.upsampleFactor, 'registration.upsampleFactor');
    if isfield(rg, 'minPeakCorrelation') && ~(isnumeric(rg.minPeakCorrelation) && isscalar(rg.minPeakCorrelation) && ...
            rg.minPeakCorrelation >= 0 && rg.minPeakCorrelation <= 1)
        error('validateConfiguration:InvalidRegistration', ...
            'config.registration.minPeakCorrelation must be a scalar in [0, 1].');
    end
end
if isfield(config.stats, 'includeChannelIntensityEndpoints')
    mustBeLogicalScalar(config.stats.includeChannelIntensityEndpoints, ...
        'stats.includeChannelIntensityEndpoints');
end
if isfield(config, 'display')
    dp = config.display;
    if ~isstruct(dp) || ~isscalar(dp)
        error('validateConfiguration:InvalidDisplay', 'config.display must be a scalar struct.');
    end
    if isfield(dp, 'channelIntensityViews')
        mustBeLogicalScalar(dp.channelIntensityViews, 'display.channelIntensityViews');
    end
    if isfield(dp, 'lifetimeRange_ns')
        r = dp.lifetimeRange_ns;
        if ~(isnumeric(r) && isreal(r) && numel(r) == 2 && all(isfinite(r)) && r(1) >= 0 && r(2) > r(1))
            error('validateConfiguration:InvalidDisplay', ...
                'config.display.lifetimeRange_ns must be [low high] with 0 <= low < high (got %s).', mat2str(r));
        end
    end
    if isfield(dp, 'lifetimeColormap')
        cm = dp.lifetimeColormap;
        allowed = {'parula', 'turbo', 'hot', 'gray', 'jet', 'cool'};
        if ~((ischar(cm) || (isstring(cm) && isscalar(cm))) && ismember(char(cm), allowed))
            error('validateConfiguration:InvalidDisplay', ...
                'config.display.lifetimeColormap must be one of: %s.', strjoin(allowed, ', '));
        end
    end
end
if isfield(config.stats, 'acquisitionAware')
    aa = config.stats.acquisitionAware;
    mustBeLogicalScalar(aa.enabled, 'stats.acquisitionAware.enabled');
    mustBePositiveScalar(aa.bootstrapIterations, 'stats.acquisitionAware.bootstrapIterations');
    mustBePositiveScalar(aa.minAcquisitionsPerArm, 'stats.acquisitionAware.minAcquisitionsPerArm');
    mustBeLogicalScalar(aa.blockOnRepetitionRate, 'stats.acquisitionAware.blockOnRepetitionRate');
    if isfield(aa, 'dishPattern') && ~isempty(aa.dishPattern)
        if ~((ischar(aa.dishPattern) && isrow(aa.dishPattern)) || (isstring(aa.dishPattern) && isscalar(aa.dishPattern)))
            error('validateConfiguration:InvalidDishPattern', ...
                'config.stats.acquisitionAware.dishPattern must be a character vector or string scalar.');
        end
        % MATLAB's regexp does not raise errors for malformed patterns (it
        % silently matches nothing), so check bracket balance here; a
        % pattern that matches no label is reported when the table is built.
        unescaped = regexprep(char(aa.dishPattern), '\\.', '');
        if sum(unescaped == '(') ~= sum(unescaped == ')') || sum(unescaped == '[') ~= sum(unescaped == ']')
            error('validateConfiguration:InvalidDishPattern', ...
                'config.stats.acquisitionAware.dishPattern has unbalanced brackets: %s', char(aa.dishPattern));
        end
    end
end

end

function mustBeNonEmptyChar(config, fieldName, prefix)
if nargin < 3
    prefix = '';
end
val = config.(fieldName);
if ~(ischar(val) || isstring(val)) || strlength(string(val)) == 0
    error('validateConfiguration:MissingField', ...
        'config.%s%s is required and must be a non-empty string.', prefix, fieldName);
end
end

function mustBePositiveScalar(val, name)
% Ordinary physical/configuration parameters must be finite. The one
% intentional +Inf sentinel (highRes.maxNucleusArea_px) is validated by
% MUSTBEPOSITIVESCALARALLOWINF below instead of weakening this check for
% every field. Explicit finiteness is required because NaN comparisons are
% false in MATLAB and both NaN and Inf can otherwise leak into downstream
% geometry or numerical routines.
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val) || val <= 0
    error('validateConfiguration:InvalidPositiveScalar', ...
        'config.%s must be a finite, real, positive numeric scalar (got %s).', name, mat2str(val));
end
end

function mustBeNonNegativeScalar(val, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val) || val < 0
    error('validateConfiguration:InvalidNonNegativeScalar', ...
        'config.%s must be a finite, real, non-negative numeric scalar (got %s).', name, mat2str(val));
end
end

function mustBePositiveScalarAllowInf(val, name)
% The high-resolution maximum nucleus area uses +Inf as an explicit
% documented "no upper bound" sentinel. Keep that exception local and
% reject NaN, -Inf, complex, zero, and negative values.
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || isnan(val) || val <= 0
    error('validateConfiguration:InvalidPositiveScalar', ...
        'config.%s must be a positive real numeric scalar (or +Inf sentinel) (got %s).', ...
        name, mat2str(val));
end
end

function mustBeFiniteInteger(val, name, minimum)
if nargin < 3
    minimum = 1;
end
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val) || ...
        val < minimum || val ~= round(val)
    error('validateConfiguration:InvalidFiniteInteger', ...
        'config.%s must be a finite, real integer >= %g (got %s).', ...
        name, minimum, mat2str(val));
end
end

function mustBeFiniteScalar(val, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('validateConfiguration:InvalidFiniteScalar', ...
        'config.%s must be a finite numeric scalar (got %s).', name, mat2str(val));
end
end

function mustBeLogicalScalar(val, name)
if ~islogical(val) || ~isscalar(val)
    error('validateConfiguration:InvalidLogicalScalar', ...
        'config.%s must be a logical scalar (true/false) (got %s).', name, class(val));
end
end

function mustBeNonEmptyCellstrOrChar(val, name)
if (ischar(val) || isstring(val)) && strlength(string(val)) > 0
    return;
end
if iscell(val) && ~isempty(val) && all(cellfun(@(x) (ischar(x) || isstring(x)) && strlength(string(x)) > 0, val))
    return;
end
error('validateConfiguration:InvalidCellstrOrChar', ...
    'config.%s must be a non-empty string or a non-empty cellstr of non-empty strings.', name);
end

function tf = isCellstrOrCharAllowEmpty(val)
tf = (ischar(val) || (isstring(val) && isscalar(val))) || ...
    (iscell(val) && all(cellfun(@(x) ischar(x) || ...
    (isstring(x) && isscalar(x)), val)));
end

function mustBeMemberString(val, validValues, name)
%MUSTBEMEMBERSTRING New small membership-check helper (clustering plan),
%following this file's existing must-be-* style: checks VAL is a
%non-empty string/char that is a member of VALIDVALUES.
if ~(ischar(val) || isstring(val)) || strlength(string(val)) == 0 || ~ismember(char(val), validValues)
    error('validateConfiguration:InvalidMemberString', ...
        'config.%s must be one of: %s (got "%s").', name, strjoin(validValues, ', '), char(val));
end
end

function mustBeValidSegmentationConfig(segConfig, prefix)
if ~isfield(segConfig, 'segmentationMethod') || ...
        ~ismember(segConfig.segmentationMethod, {'auto', 'ai', 'classical'})
    error('validateConfiguration:InvalidSegmentationMethod', ...
        'config.%ssegmentationMethod must be ''auto'', ''ai'', or ''classical''.', prefix);
end
if isfield(segConfig, 'segmentationFcn') && ~isempty(segConfig.segmentationFcn) && ...
        ~isa(segConfig.segmentationFcn, 'function_handle')
    error('validateConfiguration:InvalidSegmentationFcn', ...
        'config.%ssegmentationFcn must be empty or a function handle.', prefix);
end
if ~isfield(segConfig, 'segmentationAdapter') || ...
        (~isempty(segConfig.segmentationAdapter) && ...
         ~isa(segConfig.segmentationAdapter, 'function_handle'))
    error('validateConfiguration:InvalidSegmentationAdapter', ...
        'config.%ssegmentationAdapter must be empty or a function handle.', prefix);
end
if ~isfield(segConfig, 'segmentationOptions') || ...
        ~(isstruct(segConfig.segmentationOptions) && isscalar(segConfig.segmentationOptions))
    error('validateConfiguration:InvalidSegmentationOptions', ...
        'config.%ssegmentationOptions must be a scalar struct.', prefix);
end
if ~isempty(segConfig.segmentationAdapter) && ...
        isfield(segConfig, 'segmentationFcn') && ~isempty(segConfig.segmentationFcn)
    error('validateConfiguration:ConflictingSegmentationCallbacks', ...
        ['config.%ssegmentationAdapter and config.%ssegmentationFcn cannot both ' ...
         'be set. Use segmentationAdapter for the common API or segmentationFcn ' ...
         'for the legacy branch-specific API.'], prefix, prefix);
end
end
