function result = trainCellPhenotypeClassifier(X, cellInfo, metricNames, config)
%TRAINCELLPHENOTYPECLASSIFIER Supervised Ctrl-vs-treatment classification
%from the per-cell metric panel, with cross-validated accuracy/AUC and
%feature importance - Workstream 4 of the FLIM pipeline expansion.
%
%   RESULT = TRAINCELLPHENOTYPECLASSIFIER(X, CELLINFO, METRICNAMES, CONFIG)
%
%   X/CELLINFO/METRICNAMES are aligned per-cell measurements, normally the
%   unstandardized Xoriginal output of BUILDMETRICMATRIX.m.  This function
%   fits centering/scaling separately inside every cross-validation training
%   fold; callers must therefore not globally standardize X before calling
%   it. The prediction target is CELLINFO.GroupID, collapsed to the
%   BINARY control-vs-treatment axis via config.grouping.controlKeyword/
%   .treatmentKeyword (the same canonical-keyword convention
%   GROUPSAMPLESBYCONDITION.m already uses to build GroupID in the first
%   place - every GroupID value is guaranteed to start with its type's
%   canonical synonym, so a simple STARTSWITH check reliably recovers the
%   binary label without needing a new label scheme).
%
%   INPUTS
%       X           - nCells x nMetrics in biological units.  Each fold's
%                      train/test matrices are centered and scaled using
%                      only that fold's training cells.
%       cellInfo    - table aligned row-for-row with X: ImageLabel,
%                      CellID, GroupID.
%       metricNames - 1 x nMetrics cellstr.
%       config      - full pipeline config struct. Uses
%                      config.classification.*, config.grouping.*.
%
%   OUTPUT (RESULT struct)
%       testsPerformed  - false (with .note) if either class has fewer
%                         than config.classification.minCellsPerGroup
%                         cells or fewer than two independent ImageLabel
%                         units - matching
%                         RUNCELLPHENOTYPECLUSTERING.m's own TooFewCells
%                         guard precedent (skip with a clear log message
%                         rather than report a misleadingly precise
%                         number from too few samples).
%       controlLabel, treatmentLabel - the canonical class name strings
%                         used (config.grouping.controlKeyword{1}/
%                         treatmentKeyword{1}).
%       requestedKFolds, effectiveKFolds - requested and actually used
%                         group-aware fold counts. effectiveKFolds is
%                         reduced transparently to the number of images in
%                         the smaller class (and is never below two).
%       cvAccuracy, cvAUC - 1 x effectiveKFolds vectors.
%       meanAccuracy, meanAUC, stdAccuracy, stdAUC - scalars.
%       featureImportance - 1 x nMetrics, aligned to metricNames (from
%                         the FINAL model, fit on ALL data - a separate
%                         fit from the per-fold CV models, standard
%                         practice; CV accuracy/AUC never leak
%                         information from a fold's own test set into
%                         that fold's training).
%       model             - the final model object (TreeBagger or
%                         fitcensemble's ClassificationBaggedEnsemble,
%                         per config.classification.method), fit on ALL
%                         data after a separately recorded final scaling,
%                         for direct inspection/reporting.
%       confusionMatrix   - 2x2, POOLED across every fold's held-out test
%                         predictions (rows/cols ordered
%                         [controlLabel; treatmentLabel]).
%       foldAssignments   - one row per independent ImageLabel, including
%                         its class, cell count, and held-out fold.
%       cellFoldAssignments - one row per classifier cell, exposing its
%                         ImageLabel and fold for leakage audits.
%       foldPreprocessing, foldProvenance - fold-local centering/scaling
%                         parameters and disjoint image memberships.
%
%   See also BUILDMETRICMATRIX, RUNCELLPHENOTYPECLASSIFICATION,
%   GETDEFAULTCONFIG.

cc = config.classification;
gr = config.grouping;

validateClassifierInputs(X, cellInfo, metricNames);

controlSynonyms = cellstr(gr.controlKeyword);
treatmentSynonyms = cellstr(gr.treatmentKeyword);
controlLabel = char(controlSynonyms{1});
treatmentLabel = char(treatmentSynonyms{1});

groupID = cellstr(string(cellInfo.GroupID));
isControl = startsWith(groupID, controlLabel);
isTreatment = startsWith(groupID, treatmentLabel);

target = cell(numel(groupID), 1);
target(isControl) = {controlLabel};
target(isTreatment) = {treatmentLabel};

keepMask = isControl | isTreatment;
X = X(keepMask, :);
target = target(keepMask);
retainedCellInfo = cellInfo(keepMask, :);
retainedImageLabels = string(retainedCellInfo.ImageLabel);

nControl = sum(strcmp(target, controlLabel));
nTreatment = sum(strcmp(target, treatmentLabel));

result = struct();
result.controlLabel = controlLabel;
result.treatmentLabel = treatmentLabel;
result.classificationUnit = 'ImageLabel';
result.nCellsControl = nControl;
result.nCellsTreatment = nTreatment;
result.requestedKFolds = cc.kFolds;

if isempty(target)
    result.testsPerformed = false;
    result.note = 'Classification skipped: no rows matched the configured control or treatment keywords.';
    return;
end

if any(ismissing(retainedImageLabels) | strlength(strtrim(retainedImageLabels)) == 0)
    error('trainCellPhenotypeClassifier:InvalidImageLabel', ...
        'Every classifier row must have a nonempty ImageLabel for group-aware cross-validation.');
end

[imageLabels, ~, imageIndex] = unique(retainedImageLabels, 'stable');
imageCellCounts = accumarray(imageIndex, 1, [numel(imageLabels), 1]);
imageClass = strings(numel(imageLabels), 1);
for iImage = 1:numel(imageLabels)
    classesThisImage = unique(string(target(imageIndex == iImage)));
    if numel(classesThisImage) ~= 1
        error('trainCellPhenotypeClassifier:MixedImageTargets', ...
            ['ImageLabel "%s" maps to multiple classifier targets (%s). ' ...
             'An independent image/FOV must belong to exactly one target class.'], ...
            imageLabels(iImage), strjoin(cellstr(classesThisImage), ', '));
    end
    imageClass(iImage) = classesThisImage;
end

nControlImages = sum(imageClass == string(controlLabel));
nTreatmentImages = sum(imageClass == string(treatmentLabel));
result.nIndependentImagesControl = nControlImages;
result.nIndependentImagesTreatment = nTreatmentImages;

if nControl < cc.minCellsPerGroup || nTreatment < cc.minCellsPerGroup
    result.testsPerformed = false;
    result.note = sprintf(['Classification skipped: need >= %d cells per class (got %d %s, ' ...
        '%d %s).'], cc.minCellsPerGroup, nControl, controlLabel, nTreatment, treatmentLabel);
    return;
end

maxIndependentFolds = min(nControlImages, nTreatmentImages);
if maxIndependentFolds < 2
    result.testsPerformed = false;
    result.effectiveKFolds = 0;
    result.note = sprintf(['Classification skipped: need at least 2 independent images per class for ' ...
        'group-aware cross-validation (got %d %s images, %d %s images).'], ...
        nControlImages, controlLabel, nTreatmentImages, treatmentLabel);
    return;
end

effectiveKFolds = min(cc.kFolds, maxIndependentFolds);
result.effectiveKFolds = effectiveKFolds;
if effectiveKFolds < cc.kFolds
    result.note = sprintf(['Requested %d-fold CV reduced to %d folds because the smaller class has only ' ...
        '%d independent images.'], cc.kFolds, effectiveKFolds, maxIndependentFolds);
else
    result.note = '';
end

if ~isempty(cc.randomSeed)
    rng(cc.randomSeed);
end
imageFold = assignStratifiedImageFolds(imageClass, imageCellCounts, ...
    controlLabel, treatmentLabel, effectiveKFolds);
cellFold = imageFold(imageIndex);

sourceRowIndex = find(keepMask);
result.foldAssignments = table(imageLabels, imageClass, imageFold, imageCellCounts, ...
    'VariableNames', {'ImageLabel', 'ClassLabel', 'Fold', 'CellCount'});
result.cellFoldAssignments = table(sourceRowIndex, retainedImageLabels, string(retainedCellInfo.CellID), ...
    string(target), cellFold, 'VariableNames', ...
    {'SourceRowIndex', 'ImageLabel', 'CellID', 'ClassLabel', 'Fold'});

cvAccuracy = zeros(1, effectiveKFolds);
cvAUC = zeros(1, effectiveKFolds);
pooledActual = {};
pooledPredicted = {};
foldPreprocessing = repmat(struct('trainingCenter', [], 'trainingScale', [], ...
    'constantFeatureMask', [], 'trainingRowCount', 0, 'testRowCount', 0), effectiveKFolds, 1);
foldProvenance = repmat(struct('fold', 0, 'trainImageLabels', {{}}, 'testImageLabels', {{}}, ...
    'trainingRowCount', 0, 'testRowCount', 0, 'trainingClassCounts', [], 'testClassCounts', []), effectiveKFolds, 1);

for k = 1:effectiveKFolds
    trainMask = cellFold ~= k;
    testMask = cellFold == k;

    if numel(unique(target(trainMask))) ~= 2 || numel(unique(target(testMask))) ~= 2
        error('trainCellPhenotypeClassifier:InvalidGroupFoldAssignment', ...
            'Each group-aware fold must retain both classes in train and test partitions.');
    end

    [Xtrain, trainingCenter, trainingScale, constantFeatureMask] = standardizeUsingTrainingRows(X(trainMask, :));
    Xtest = applyStandardization(X(testMask, :), trainingCenter, trainingScale);

    [foldModel, classNames] = fitModel(Xtrain, target(trainMask), cc);
    [predLabels, scores] = predict(foldModel, Xtest);
    predLabels = cellstr(predLabels);
    actualLabels = target(testMask);

    cvAccuracy(k) = mean(strcmp(predLabels, actualLabels));

    posCol = find(strcmp(cellstr(classNames), treatmentLabel), 1);
    if isempty(posCol)
        error('trainCellPhenotypeClassifier:MissingPositiveClass', ...
            'The trained classifier did not expose the treatment class "%s".', treatmentLabel);
    end
    [~, ~, ~, aucValue] = perfcurve(actualLabels, scores(:, posCol), treatmentLabel);
    cvAUC(k) = aucValue(1);

    pooledActual = [pooledActual; actualLabels]; %#ok<AGROW>
    pooledPredicted = [pooledPredicted; predLabels]; %#ok<AGROW>
    foldPreprocessing(k) = struct( ...
        'trainingCenter', trainingCenter, ...
        'trainingScale', trainingScale, ...
        'constantFeatureMask', constantFeatureMask, ...
        'trainingRowCount', sum(trainMask), ...
        'testRowCount', sum(testMask));
    foldProvenance(k) = struct( ...
        'fold', k, ...
        'trainImageLabels', {cellstr(imageLabels(imageFold ~= k))}, ...
        'testImageLabels', {cellstr(imageLabels(imageFold == k))}, ...
        'trainingRowCount', sum(trainMask), ...
        'testRowCount', sum(testMask), ...
        'trainingClassCounts', [sum(strcmp(target(trainMask), controlLabel)), sum(strcmp(target(trainMask), treatmentLabel))], ...
        'testClassCounts', [sum(strcmp(target(testMask), controlLabel)), sum(strcmp(target(testMask), treatmentLabel))]);
end

[Xfinal, finalCenter, finalScale, finalConstantFeatureMask] = standardizeUsingTrainingRows(X);
[finalModel, ~] = fitModel(Xfinal, target, cc);
featureImportance = predictorImportanceOf(finalModel, cc.method);

result.testsPerformed = true;
result.cvAccuracy = cvAccuracy;
result.cvAUC = cvAUC;
result.meanAccuracy = mean(cvAccuracy);
result.meanAUC = mean(cvAUC);
result.stdAccuracy = std(cvAccuracy);
result.stdAUC = std(cvAUC);
result.featureImportance = featureImportance;
result.metricNames = metricNames;
result.model = finalModel;
result.finalPreprocessing = struct('trainingCenter', finalCenter, 'trainingScale', finalScale, ...
    'constantFeatureMask', finalConstantFeatureMask, 'trainingRowCount', size(X, 1));
result.foldPreprocessing = foldPreprocessing;
result.foldProvenance = foldProvenance;
result.confusionMatrix = confusionmat(pooledActual, pooledPredicted, 'Order', {controlLabel, treatmentLabel});

end

function validateClassifierInputs(X, cellInfo, metricNames)
%VALIDATECLASSIFIERINPUTS Reject malformed data before fitting a model.
if ~isnumeric(X) || ~isreal(X) || ndims(X) ~= 2 || isempty(X)
    error('trainCellPhenotypeClassifier:InvalidFeatureMatrix', ...
        'X must be a nonempty real numeric nCells-by-nMetrics matrix.');
end
if any(~isfinite(X), 'all')
    error('trainCellPhenotypeClassifier:NonFiniteFeatureMatrix', ...
        'X contains NaN or Inf. Complete-case filtering must occur before classification.');
end
if ~istable(cellInfo) || height(cellInfo) ~= size(X, 1)
    error('trainCellPhenotypeClassifier:CellInfoSizeMismatch', ...
        'cellInfo must be a table with one row per row of X.');
end
requiredColumns = {'ImageLabel', 'CellID', 'GroupID'};
if ~all(ismember(requiredColumns, cellInfo.Properties.VariableNames))
    error('trainCellPhenotypeClassifier:MissingCellInfoColumn', ...
        'cellInfo must contain ImageLabel, CellID, and GroupID columns.');
end
if numel(metricNames) ~= size(X, 2)
    error('trainCellPhenotypeClassifier:MetricNameLengthMismatch', ...
        'metricNames must have one name for every column of X.');
end
end

function imageFold = assignStratifiedImageFolds(imageClass, imageCellCounts, controlLabel, treatmentLabel, nFolds)
%ASSIGNSTRATIFIEDIMAGEFOLDS Assign whole images/FOVs to balanced CV folds.
% Randomized class-wise ordering is seeded once by the caller. Greedy
% allocation balances held-out cell counts while never splitting an image.
imageFold = zeros(numel(imageClass), 1);
for classLabel = string({controlLabel, treatmentLabel})
    classImages = find(imageClass == classLabel);
    classImages = classImages(randperm(numel(classImages)));
    [~, largestFirst] = sort(imageCellCounts(classImages), 'descend');
    classImages = classImages(largestFirst);

    foldCellCounts = zeros(nFolds, 1);
    for iImage = 1:numel(classImages)
        [~, fold] = min(foldCellCounts);
        imageFold(classImages(iImage)) = fold;
        foldCellCounts(fold) = foldCellCounts(fold) + imageCellCounts(classImages(iImage));
    end
end
end

function [Xstandardized, center, scale, constantFeatureMask] = standardizeUsingTrainingRows(Xtraining)
%STANDARDIZEUSINGTRAININGROWS Fit and apply z-score parameters on training data only.
center = mean(Xtraining, 1);
scale = std(Xtraining, 0, 1);
constantFeatureMask = scale < eps;
% A feature constant in training data contains no train-time discriminative
% information. Use unit scaling rather than eps to avoid creating arbitrary
% huge held-out values if it changes outside the training partition.
scale(constantFeatureMask) = 1;
Xstandardized = applyStandardization(Xtraining, center, scale);
end

function Xstandardized = applyStandardization(X, center, scale)
%APPLYSTANDARDIZATION Apply already-fit fold-local z-score parameters.
Xstandardized = (X - center) ./ scale;
end

function [model, classNames] = fitModel(X, target, cc)
switch cc.method
    case 'treebagger'
        model = TreeBagger(cc.numTrees, X, target, 'Method', 'classification', ...
            'OOBPredictorImportance', 'on');
        classNames = model.ClassNames;
    case 'fitcensemble'
        model = fitcensemble(X, target, 'Method', 'Bag', 'NumLearningCycles', cc.numTrees);
        classNames = cellstr(model.ClassNames);
    otherwise
        error('trainCellPhenotypeClassifier:InvalidMethod', ...
            'config.classification.method must be ''treebagger'' or ''fitcensemble'' (got "%s").', char(cc.method));
end
end

function importance = predictorImportanceOf(model, method)
switch method
    case 'treebagger'
        importance = model.OOBPermutedPredictorDeltaError;
    case 'fitcensemble'
        importance = predictorImportance(model);
end
end
