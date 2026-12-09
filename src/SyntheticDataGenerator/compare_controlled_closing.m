function report = compare_controlled_closing(datasetRoot, outputDir, pipelineDir)
%COMPARE_CONTROLLED_CLOSING Compare the same field with and without closing.
%   REPORT = COMPARE_CONTROLLED_CLOSING(DATASETROOT, OUTPUTDIR, PIPELINEDIR)
%   selects the first alphabetically sorted Ctrl NADH field from the
%   LowRes_FLIM/Sample_Datasets layout. GroundTruthMasks/low must contain
%   the corresponding CellLabels TIFF. PIPELINEDIR may be the FLIM_Pipeline
%   directory or a backend checkout containing src/FLIM_Pipeline.
%
%   Both routes use the public backend's default configuration, TIFF pixel
%   size, preprocessing, Otsu threshold, two-pixel disk opening, labeling,
%   and shared post-filter. The second route inserts only imclose with a
%   two-pixel disk between the opening and labeling. Before writing results,
%   the independently reconstructed no-closing labels must equal those from
%   segmentLowResCellsClassical pixel for pixel.
%
%   The output contains full label TIFFs, crops around reference labels 1
%   and 2, per-field summary and per-reference match CSVs, and all positive
%   reference/prediction overlaps. Matching is the backend verifier's greedy
%   one-to-one IoU >= 0.5 rule. A selected-pair majority merge means that
%   the same prediction covers more than half of each reference object; the
%   raw overlap table permits alternative interpretations. No merge is
%   assumed. The function refuses to overwrite its output files.

arguments
    datasetRoot (1,1) string
    outputDir (1,1) string
    pipelineDir (1,1) string
end

datasetRoot = char(datasetRoot);
outputDir = char(outputDir);
pipelineDir = char(pipelineDir);
if ~isfolder(datasetRoot)
    error('compare_controlled_closing:DatasetNotFound', ...
        'Dataset root does not exist: %s', datasetRoot);
end

if isfolder(fullfile(pipelineDir, 'functions'))
    codeRoot = pipelineDir;
elseif isfolder(fullfile(pipelineDir, 'src', 'FLIM_Pipeline', 'functions'))
    codeRoot = fullfile(pipelineDir, 'src', 'FLIM_Pipeline');
else
    error('compare_controlled_closing:PipelineNotFound', ...
        'Expected FLIM_Pipeline/functions under %s.', pipelineDir);
end
[ok, info] = fileattrib(codeRoot);
if ~ok
    error('compare_controlled_closing:PipelineNotFound', ...
        'Cannot resolve pipeline directory: %s', codeRoot);
end
codeRoot = info.Name;
oldPath = path();
restorePath = onCleanup(@() path(oldPath)); %#ok<NASGU>
ioDir = fullfile(codeRoot, 'functions', 'io');
segDir = fullfile(codeRoot, 'functions', 'segmentation');
addpath(ioDir, '-begin');
addpath(segDir, '-begin');
required = {'getDefaultConfig', 'detectSpatialScale', ...
    'segmentLowResCellsClassical', 'preprocessLowResImage', ...
    'filterAndPackageLowResSegmentation'};
locations = {ioDir, ioDir, segDir, segDir, segDir};
for k = 1:numel(required)
    resolved = which(required{k});
    expected = fullfile(locations{k}, [required{k} '.m']);
    if ~strcmp(resolved, expected)
        error('compare_controlled_closing:WrongBackend', ...
            'Expected %s; MATLAB resolved %s.', expected, resolved);
    end
end

sampleRoot = fullfile(datasetRoot, 'LowRes_FLIM', 'Sample_Datasets');
nadhRoot = fullfile(sampleRoot, 'NADH');
entries = dir(fullfile(nadhRoot, 'Ctrl*'));
entries = entries([entries.isdir]);
if isempty(entries)
    error('compare_controlled_closing:NoControlField', ...
        'No Ctrl field folders found under %s.', nadhRoot);
end
names = sort(string({entries.name}));
label = char(names(1));
eventsPath = fullfile(nadhRoot, label, [label '_Events.tiff']);
refPath = fullfile(datasetRoot, 'GroundTruthMasks', 'low', ...
    [label '_CellLabels.tif']);
if ~isfile(eventsPath) || ~isfile(refPath)
    error('compare_controlled_closing:MissingInput', ...
        'Expected both %s and %s.', eventsPath, refPath);
end

intensity = imread(eventsPath);  % Same class as loadChannelImages.
ref = double(imread(refPath));
if ~isnumeric(intensity) || ~ismatrix(intensity) || ...
        ~isequal(size(intensity), size(ref)) || ...
        any(~isfinite(ref(:))) || any(ref(:) < 0) || ...
        any(ref(:) ~= fix(ref(:))) || any(ref(:) > double(intmax('uint16')))
    error('compare_controlled_closing:InvalidInput', ...
        'Events and nonnegative integer reference labels must be aligned 2-D images.');
end
selected = [1 2];
if ~all(ismember(selected, unique(ref(:))))
    error('compare_controlled_closing:MissingSelectedLabels', ...
        'Reference labels 1 and 2 are required in %s.', refPath);
end
scale = detectSpatialScale(eventsPath);
pixelSize_um = scale.pixelSize_um;
config = getDefaultConfig();
config.lowRes.segmentationMethod = 'classical';
segConfig = config.lowRes;

% Public implementation first; separately reconstruct the same no-close
% operations to prevent an accidentally different comparison route.
baseline = segmentLowResCellsClassical(intensity, label, pixelSize_um, config);
cleaned = preprocessLowResImage(intensity, segConfig.claheClipLimit, ...
    segConfig.claheTileGridSize);
threshold = graythresh(cleaned);
opened = imopen(imbinarize(cleaned, threshold), strel('disk', 2));
openedComponents = bwconncomp(opened, 8);
plain = filterAndPackageLowResSegmentation(bwlabel(opened), intensity, ...
    cleaned, label, pixelSize_um, segConfig);
if ~isequal(double(plain.labeledMask), double(baseline.labeledMask))
    error('compare_controlled_closing:BaselineMismatch', ...
        'Reconstructed no-closing labels differ from the public backend.');
end

closed = imclose(opened, strel('disk', 2));
closedComponents = bwconncomp(closed, 8);
withClosing = filterAndPackageLowResSegmentation(bwlabel(closed), intensity, ...
    cleaned, label, pixelSize_um, segConfig);
predictions = {double(baseline.labeledMask), double(withClosing.labeledMask)};
modes = {'without_closing', 'with_closing'};
scores = cell(1, 2);
for k = 1:2
    if any(predictions{k}(:) > double(intmax('uint16')))
        error('compare_controlled_closing:TooManyLabels', ...
            'Predicted labels cannot be stored losslessly as uint16.');
    end
    scores{k} = scoreLabels(ref, predictions{k}, modes{k}, 0.5, selected);
end

% The crop is based only on the selected reference objects; it is not used
% for scoring. Record inclusive MATLAB row/column bounds in the summary.
[rows, cols] = find(ismember(ref, selected));
% Use the same 28 by 28 field of view as the supplementary gap test.
firstRow = floor((min(rows) + max(rows) - 27) / 2);
firstCol = floor((min(cols) + max(cols) - 27) / 2);
cropRows = firstRow:firstRow + 27;
cropCols = firstCol:firstCol + 27;
if min(cropRows)<1 || min(cropCols)<1 || max(cropRows)>size(ref,1) || ...
        max(cropCols)>size(ref,2) || any(~ismember(rows,cropRows)) || any(~ismember(cols,cropCols))
    error('compare_controlled_closing:Layout','Choose a spaced Gallery with the reserved gap.');
end
summary = vertcat(scores{1}.summary, scores{2}.summary);
summary.field = repmat(string(label), 2, 1);
summary.pixelSize_um = repmat(pixelSize_um, 2, 1);
summary.otsuThreshold = repmat(threshold, 2, 1);
summary.componentsAfterOpening = repmat(openedComponents.NumObjects, 2, 1);
summary.componentsBeforeLabeling = [openedComponents.NumObjects; closedComponents.NumObjects];
summary.cropRowFirst = repmat(cropRows(1), 2, 1);
summary.cropRowLast = repmat(cropRows(end), 2, 1);
summary.cropColumnFirst = repmat(cropCols(1), 2, 1);
summary.cropColumnLast = repmat(cropCols(end), 2, 1);
summary.baselineEqualsBackend = true(2, 1);
summary.minCellArea_px = repmat(segConfig.minCellArea_px, 2, 1);
summary.maxCellArea_px = repmat(segConfig.maxCellArea_px, 2, 1);
summary.minCellIntensity = repmat(segConfig.minCellIntensity_au, 2, 1);
summary.maxCellIntensity = repmat(segConfig.maxCellIntensity_au, 2, 1);
summary.watershedEnabled = repmat(segConfig.enableWatershedSplit, 2, 1);
summary.watershedHMinima = repmat(segConfig.watershedHMinima, 2, 1);
summary.watershedMinSplitArea_px = repmat(segConfig.watershedMinSplitArea_px, 2, 1);
summary.pipelineDir = repmat(string(codeRoot), 2, 1);
summary.eventsPath = repmat(string(eventsPath), 2, 1);
summary.referencePath = repmat(string(refPath), 2, 1);
matches = vertcat(scores{1}.matches, scores{2}.matches);
overlaps = vertcat(scores{1}.overlaps, scores{2}.overlaps);

files = {'reference_labels.tif', 'without_closing_labels.tif', ...
    'with_closing_labels.tif', 'reference_pair_crop.tif', ...
    'without_closing_pair_crop.tif', 'with_closing_pair_crop.tif', ...
    'summary.csv', 'matches.csv', 'overlaps.csv'};
if isfile(outputDir)
    error('compare_controlled_closing:OutputIsFile', ...
        'Output path is a file: %s', outputDir);
end
if ~isfolder(outputDir)
    [created, message] = mkdir(outputDir);
    if ~created
        error('compare_controlled_closing:OutputDirectory', '%s', message);
    end
end
for k = 1:numel(files)
    if isfile(fullfile(outputDir, files{k}))
        error('compare_controlled_closing:OutputExists', ...
            'Refusing to overwrite %s.', fullfile(outputDir, files{k}));
    end
end
imwrite(uint16(ref), fullfile(outputDir, files{1}));
imwrite(uint16(predictions{1}), fullfile(outputDir, files{2}));
imwrite(uint16(predictions{2}), fullfile(outputDir, files{3}));
imwrite(uint16(ref(cropRows, cropCols)), fullfile(outputDir, files{4}));
imwrite(uint16(predictions{1}(cropRows, cropCols)), fullfile(outputDir, files{5}));
imwrite(uint16(predictions{2}(cropRows, cropCols)), fullfile(outputDir, files{6}));
writetable(summary, fullfile(outputDir, files{7}));
writetable(matches, fullfile(outputDir, files{8}));
writetable(overlaps, fullfile(outputDir, files{9}));
report = struct('field', label, 'outputDir', outputDir, ...
    'summary', summary, 'matches', matches, 'overlaps', overlaps);
end

function s = scoreLabels(ref, pred, mode, threshold, selected)
% Match exactly as scoreExampleRun('match', ...), then retain every overlap.
refIds = unique(ref(ref > 0));
predIds = unique(pred(pred > 0));
refArea = accumarray(ref(ref > 0), 1, [max(refIds) 1]);
if isempty(predIds)
    predArea = zeros(0, 1);
else
    predArea = accumarray(pred(pred > 0), 1, [max(predIds) 1]);
end
both = ref > 0 & pred > 0;
if any(both(:))
    [pairs, ~, groups] = unique([ref(both), pred(both)], 'rows');
    intersection = accumarray(groups, 1);
    iou = intersection ./ (refArea(pairs(:, 1)) + predArea(pairs(:, 2)) - intersection);
else
    pairs = zeros(0, 2);
    intersection = zeros(0, 1);
    iou = zeros(0, 1);
end
[sortedIoU, order] = sort(iou, 'descend');
usedRef = false(numel(refArea), 1);
usedPred = false(numel(predArea), 1);
accepted = false(size(iou));
for j = 1:numel(order)
    if sortedIoU(j) < threshold
        break;
    end
    q = order(j);
    r = pairs(q, 1); p = pairs(q, 2);
    if ~usedRef(r) && ~usedPred(p)
        usedRef(r) = true; usedPred(p) = true; accepted(q) = true;
    end
end

count = numel(refIds);
matchedPred = nan(count, 1); matchedIoU = nan(count, 1);
dominantPred = nan(count, 1); dominantFraction = zeros(count, 1);
dominantIoU = nan(count, 1);
for j = 1:count
    q = find(pairs(:, 1) == refIds(j));
    a = q(accepted(q));
    if ~isempty(a)
        matchedPred(j) = pairs(a, 2);
        matchedIoU(j) = iou(a);
    end
    if ~isempty(q)
        [~, best] = max(intersection(q));
        a = q(best);
        dominantPred(j) = pairs(a, 2);
        dominantFraction(j) = intersection(a) / refArea(refIds(j));
        dominantIoU(j) = iou(a);
    end
end
matches = table(repmat(string(mode), count, 1), refIds, matchedPred, ...
    matchedIoU, dominantPred, dominantFraction, dominantIoU, ...
    'VariableNames', {'mode', 'referenceLabel', 'matchedPrediction', ...
    'matchedIoU', 'dominantPrediction', 'dominantReferenceFraction', 'dominantIoU'});
overlaps = table(repmat(string(mode), size(pairs, 1), 1), pairs(:, 1), ...
    pairs(:, 2), intersection, intersection ./ refArea(pairs(:, 1)), ...
    intersection ./ predArea(pairs(:, 2)), iou, accepted, ...
    'VariableNames', {'mode', 'referenceLabel', 'predictionLabel', ...
    'intersectionPixels', 'fractionOfReference', 'fractionOfPrediction', 'iou', 'greedyMatch'});

tp = nnz(accepted); nRef = numel(refIds); nPred = numel(predIds);
fp = nPred - tp; fn = nRef - tp;
if nRef + nPred == 0
    f1 = 1;
else
    f1 = 2 * tp / (nRef + nPred);
end
if tp == 0
    medianIoU = NaN;
else
    medianIoU = median(iou(accepted));
end
[~, selectedRows] = ismember(selected, refIds);
d1 = dominantPred(selectedRows(1)); d2 = dominantPred(selectedRows(2));
c1 = dominantFraction(selectedRows(1)); c2 = dominantFraction(selectedRows(2));
sameDominant = isfinite(d1) && isfinite(d2) && d1 == d2;
majorityMerge = sameDominant && c1 > 0.5 && c2 > 0.5;
summary = table(string(mode), nRef, nPred, tp, fp, fn, f1, medianIoU, ...
    d1, d2, c1, c2, sameDominant, majorityMerge, ...
    'VariableNames', {'mode', 'referenceObjects', 'predictedObjects', ...
    'matchedObjects', 'falsePositives', 'falseNegatives', 'objectF1', ...
    'medianMatchedIoU', 'ref1DominantPrediction', 'ref2DominantPrediction', ...
    'ref1DominantCoverage', 'ref2DominantCoverage', ...
    'pairSameDominantPrediction', 'pairMajorityMerge'});
s = struct('summary', summary, 'matches', matches, 'overlaps', overlaps);
end
