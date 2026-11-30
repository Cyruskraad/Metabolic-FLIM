function report = compareLowResHistoricalResults(originalInput, refactoredInput, varargin)
%COMPARELOWRESHISTORICALRESULTS Reproducible historical/refactored table audit.
%
% Inputs may be MainTable objects or MAT paths containing MainTable. Cell
% comparisons are made only when both implementations return the same
% number of objects and their canonicalized CellIDs form a one-to-one set.
% A count mismatch is never papered over by matching row positions.
%
% Historical low-resolution lifetime columns use a mixed output schema:
% average lifetimes are in nanoseconds while fitted component lifetimes
% are in seconds. Lifetime units are therefore validated independently for
% every historical field and converted to nanoseconds before comparison.
% Both per-cell and image-mean differences are reported. Historical result
% files contain neither masks nor
% centroids, so canonical CellID matching is explicitly weaker evidence
% than spatial/Dice matching and is disclosed in REPORT.matchingLimitation.

p = inputParser;
addParameter(p, 'OutputDir', '', @(x) ischar(x) || (isstring(x) && isscalar(x)));
addParameter(p, 'OriginalLifetimeUnit', 'auto', ...
    @(x) (ischar(x) || (isstring(x) && isscalar(x))) && ...
    ismember(char(x), {'auto', 'seconds', 'nanoseconds'}));
parse(p, varargin{:});
outputDir = char(p.Results.OutputDir);
originalLifetimeUnit = char(p.Results.OriginalLifetimeUnit);

original = loadMainTable(originalInput);
refactored = loadMainTable(refactoredInput);
validateMainTable(original, 'original');
validateMainTable(refactored, 'refactored');

originalLabels = original.Properties.RowNames;
refactoredLabels = refactored.Properties.RowNames;
commonLabels = intersect(originalLabels, refactoredLabels, 'stable');

nCommon = numel(commonLabels);
labelCol = string(commonLabels(:));
originalCount = zeros(nCommon, 1);
refactoredCount = zeros(nCommon, 1);
countMatch = false(nCommon, 1);
matchedCount = zeros(nCommon, 1);
unmatchedOriginal = zeros(nCommon, 1);
unmatchedRefactored = zeros(nCommon, 1);
matchIndexOriginal = cell(nCommon, 1);
matchIndexRefactored = cell(nCommon, 1);

for i = 1:nCommon
    label = commonLabels{i};
    originalIds = getCellIds(original, label);
    refactoredIds = getCellIds(refactored, label);
    originalCount(i) = numel(originalIds);
    refactoredCount(i) = numel(refactoredIds);
    countMatch(i) = originalCount(i) == refactoredCount(i);

    if countMatch(i)
        [idxOriginal, idxRefactored] = matchCanonicalIds(originalIds, refactoredIds);
    else
        idxOriginal = zeros(0, 1);
        idxRefactored = zeros(0, 1);
    end
    matchIndexOriginal{i} = idxOriginal;
    matchIndexRefactored{i} = idxRefactored;
    matchedCount(i) = numel(idxOriginal);
    unmatchedOriginal(i) = originalCount(i) - matchedCount(i);
    unmatchedRefactored(i) = refactoredCount(i) - matchedCount(i);
end

perSample = table(labelCol, originalCount, refactoredCount, countMatch, ...
    matchedCount, unmatchedOriginal, unmatchedRefactored, ...
    'VariableNames', {'Label', 'OriginalCellCount', 'RefactoredCellCount', ...
    'CellCountMatch', 'MatchedCellCount', 'UnmatchedOriginalCellCount', ...
    'UnmatchedRefactoredCellCount'});

mapping = lowResVariableMapping();
metricRows = repmat(emptyMetricRow(), 0, 1);
for m = 1:numel(mapping)
    originalPresent = ismember(mapping(m).original, original.Properties.VariableNames);
    refactoredPresent = ismember(mapping(m).refactored, refactored.Properties.VariableNames);
    row = emptyMetricRow();
    row.OriginalVariable = string(mapping(m).original);
    row.RefVariable = string(mapping(m).refactored);
    row.OriginalPresent = originalPresent;
    row.RefPresent = refactoredPresent;

    if mapping(m).isLifetime && originalPresent
        [metricScale, resolvedUnit] = resolveHistoricalLifetimeScale( ...
            original, mapping(m).original, originalLifetimeUnit);
    elseif mapping(m).isLifetime
        metricScale = NaN;
        resolvedUnit = "not-present";
    else
        metricScale = mapping(m).scale;
        resolvedUnit = "not-applicable";
    end
    row.OriginalScaleFactor = metricScale;
    row.OriginalUnitResolved = resolvedUnit;

    cellOriginal = zeros(0, 1);
    cellRefactored = zeros(0, 1);
    imageOriginal = zeros(0, 1);
    imageRefactored = zeros(0, 1);
    if originalPresent && refactoredPresent
        for i = 1:nCommon
            ov = getNumericVector(original, commonLabels{i}, mapping(m).original) .* metricScale;
            rv = getNumericVector(refactored, commonLabels{i}, mapping(m).refactored);

            if ~isempty(ov) && ~isempty(rv)
                imageOriginal(end+1, 1) = mean(ov, 'omitnan'); %#ok<AGROW>
                imageRefactored(end+1, 1) = mean(rv, 'omitnan'); %#ok<AGROW>
            end

            oi = matchIndexOriginal{i};
            ri = matchIndexRefactored{i};
            if ~isempty(oi) && max(oi) <= numel(ov) && max(ri) <= numel(rv)
                cellOriginal = [cellOriginal; ov(oi)]; %#ok<AGROW>
                cellRefactored = [cellRefactored; rv(ri)]; %#ok<AGROW>
            end
        end
    end

    [row.NPairs, row.MeanAbsoluteError, row.MaxAbsoluteError, row.RMSE] = ...
        differenceSummary(cellOriginal, cellRefactored);
    [row.NImagePairs, row.ImageMeanAbsoluteError, ~, row.ImageMeanRMSE] = ...
        differenceSummary(imageOriginal, imageRefactored);
    metricRows(end+1, 1) = row; %#ok<AGROW>
end

metricComparisons = struct2table(metricRows);
report = struct();
report.nOriginalSamples = height(original);
report.nRefactoredSamples = height(refactored);
report.nCommonSamples = nCommon;
report.originalOnlyLabels = setdiff(originalLabels, refactoredLabels, 'stable');
report.refactoredOnlyLabels = setdiff(refactoredLabels, originalLabels, 'stable');
report.originalSchema = original.Properties.VariableNames;
report.refactoredSchema = refactored.Properties.VariableNames;
report.perSample = perSample;
report.metricComparisons = metricComparisons;
report.originalLifetimeUnitRequested = originalLifetimeUnit;
report.outputLifetimeUnit = 'nanoseconds';
report.matchingMethod = 'canonicalized CellID, only when cell counts agree';
report.matchingLimitation = ['Historical tables contain no masks or centroids. ' ...
    'Canonical CellID matching depends on segmentation label order and is weaker ' ...
    'than spatial/overlap object matching; count-mismatched samples are not cell-matched.'];

if ~isempty(outputDir)
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    saveResults(outputDir, 'HistoricalComparison.mat', struct('comparisonReport', report));
    writetable(perSample, fullfile(outputDir, 'HistoricalComparison_PerSample.csv'));
    writetable(metricComparisons, fullfile(outputDir, 'HistoricalComparison_Metrics.csv'));
end

end

function tbl = loadMainTable(value)
if istable(value)
    tbl = value;
    return;
end
if ischar(value) || (isstring(value) && isscalar(value))
    loaded = load(char(value));
    if ~isfield(loaded, 'MainTable') || ~istable(loaded.MainTable)
        error('compareLowResHistoricalResults:MissingMainTable', ...
            'MAT file must contain a table variable named MainTable.');
    end
    tbl = loaded.MainTable;
    return;
end
error('compareLowResHistoricalResults:InvalidInput', ...
    'Inputs must be tables or MAT-file paths containing MainTable.');
end

function validateMainTable(tbl, kind)
if isempty(tbl.Properties.RowNames) || ...
        ~ismember('CellIDs', tbl.Properties.VariableNames)
    error('compareLowResHistoricalResults:InvalidTable', ...
        '%s table must have row names and a CellIDs column.', kind);
end
end

function ids = getCellIds(tbl, label)
ids = tbl.CellIDs{label};
ids = string(ids(:));
end

function [originalIdx, refactoredIdx] = matchCanonicalIds(originalIds, refactoredIds)
originalCanonical = string(matlab.lang.makeValidName(cellstr(originalIds)));
refactoredCanonical = string(matlab.lang.makeValidName(cellstr(refactoredIds)));
if numel(unique(originalCanonical)) ~= numel(originalCanonical) || ...
        numel(unique(refactoredCanonical)) ~= numel(refactoredCanonical)
    error('compareLowResHistoricalResults:IdentifierCollision', ...
        'Canonicalized CellIDs are not unique; spatial ground truth is required.');
end
[shared, originalIdx, refactoredIdx] = intersect(originalCanonical, ...
    refactoredCanonical, 'stable'); %#ok<ASGLU>
originalIdx = originalIdx(:);
refactoredIdx = refactoredIdx(:);
end

function values = getNumericVector(tbl, label, variableName)
values = tbl.(variableName){label};
while iscell(values) && isscalar(values) && isnumeric(values{1})
    values = values{1};
end
if ~isnumeric(values) && ~islogical(values)
    values = zeros(0, 1);
else
    values = double(values(:));
end
end

function [n, mae, maxAbs, rmse] = differenceSummary(a, b)
valid = isfinite(a) & isfinite(b);
a = a(valid);
b = b(valid);
n = numel(a);
if n == 0
    mae = NaN; maxAbs = NaN; rmse = NaN;
else
    delta = b - a;
    mae = mean(abs(delta));
    maxAbs = max(abs(delta));
    rmse = sqrt(mean(delta .^ 2));
end
end

function row = emptyMetricRow()
row = struct('OriginalVariable', "", 'RefVariable', "", ...
    'OriginalScaleFactor', NaN, 'OriginalUnitResolved', "", ...
    'OriginalPresent', false, 'RefPresent', false, ...
    'NPairs', 0, 'MeanAbsoluteError', NaN, 'MaxAbsoluteError', NaN, 'RMSE', NaN, ...
    'NImagePairs', 0, 'ImageMeanAbsoluteError', NaN, 'ImageMeanRMSE', NaN);
end

function mapping = lowResVariableMapping()
mapping = struct('original', {}, 'refactored', {}, 'scale', {}, 'isLifetime', {});
raw = { ...
    't_{Avg}_{Int} NAD(P)H', 'TauAvInt_NADH', 1, true; ...
    't_{Avg}_{Amp} NAD(P)H', 'TauAvAmp_NADH', 1, true; ...
    't_{Avg}_{Int} FAD', 'TauAvInt_FAD', 1, true; ...
    't_{Avg}_{Amp} FAD', 'TauAvAmp_FAD', 1, true; ...
    'ORR_0', 'ORR', 1, false; ... % historical unbounded ratio -> current ORR
    'OMI_Index', 'OMI_Index', 1, false; ...
    'NADH Met Ind', 'NADH_MetInd', 1, false; ...
    'FLIRR1', 'FLIRR1', 1, false; 'FLIRR2', 'FLIRR2', 1, false; ...
    'NADH_{t_{free}}', 'NADH_t_free', 1, true; ...
    'NADH_{t_{bound}}', 'NADH_t_bound', 1, true; ...
    'FAD_{t_{free}}', 'FAD_t_free', 1, true; ...
    'FAD_{t_{bound}}', 'FAD_t_bound', 1, true; ...
    'NADH_{a_{free}}', 'NADH_a_free', 1, false; ...
    'NADH_{a_{bound}}', 'NADH_a_bound', 1, false; ...
    'FAD_{a_{free}}', 'FAD_a_free', 1, false; ...
    'FAD_{a_{bound}}', 'FAD_a_bound', 1, false; ...
    'Area', 'Area_px', 1, false; ...
    'NAD(P)H Intensity', 'NADH_Intensity_au', 1, false; ...
    'FAD Intensity', 'FAD_Intensity_au', 1, false; ...
    'NAD(P)H X2', 'NADH_X2', 1, false; ...
    'FAD X2', 'FAD_X2', 1, false; ...
    'Eccentricity', 'Eccentricity', 1, false; ...
    'Circularity', 'Circularity', 1, false};
for i = 1:size(raw, 1)
    mapping(i) = struct('original', raw{i, 1}, 'refactored', raw{i, 2}, ...
        'scale', raw{i, 3}, 'isLifetime', raw{i, 4});
end
end

function [scale, resolvedUnit] = resolveHistoricalLifetimeScale(tbl, variableName, requestedUnit)
resolvedPerSample = strings(0, 1);
scalesPerSample = zeros(0, 1);
for rowIndex = 1:height(tbl)
    label = tbl.Properties.RowNames{rowIndex};
    values = getNumericVector(tbl, label, variableName);
    support = values(isfinite(values) & values > 0);
    if isempty(support)
        continue;
    end
    try
        [~, info] = convertLifetimeImageToNanoseconds(support, requestedUnit);
    catch ME
        error('compareLowResHistoricalResults:InvalidHistoricalLifetime', ...
            ['Cannot resolve historical lifetime units for field "%s" in ' ...
             'sample "%s": %s [%s].'], variableName, label, ...
            ME.message, ME.identifier);
    end
    resolvedPerSample(end+1, 1) = string(info.resolvedInputUnit); %#ok<AGROW>
    scalesPerSample(end+1, 1) = info.scaleToNanoseconds; %#ok<AGROW>
end

if isempty(resolvedPerSample)
    scale = NaN;
    resolvedUnit = "unresolved-no-positive-support";
    return;
end
if numel(unique(resolvedPerSample)) ~= 1 || numel(unique(scalesPerSample)) ~= 1
    error('compareLowResHistoricalResults:MixedHistoricalLifetimeUnits', ...
        ['Historical lifetime field "%s" resolves to mixed units across ' ...
         'samples (%s); a single comparison conversion is invalid.'], ...
        variableName, strjoin(cellstr(unique(resolvedPerSample)), ', '));
end
scale = scalesPerSample(1);
resolvedUnit = resolvedPerSample(1);
end
