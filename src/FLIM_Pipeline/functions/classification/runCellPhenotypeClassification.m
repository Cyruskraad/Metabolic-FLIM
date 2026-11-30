function runCellPhenotypeClassification(dataTable, tableKind, groupIDs, config, outputRoot)
%RUNCELLPHENOTYPECLASSIFICATION Orchestrator: supervised Ctrl-vs-treatment
%classification from the per-cell metric panel - Workstream 4 of the FLIM
%pipeline expansion.
%
%   RUNCELLPHENOTYPECLASSIFICATION(DATATABLE, TABLEKIND, GROUPIDS, CONFIG, OUTPUTROOT)
%
%   Calls BUILDMETRICMATRIX.m and passes its unstandardized biological-unit
%   matrix to TRAINCELLPHENOTYPECLASSIFIER.m. The classifier fits scaling
%   separately inside each held-out-image CV fold; passing the globally
%   standardized matrix would leak held-out feature distributional
%   information into every fold. It writes ClassificationReport.mat/.xlsx
%   and a feature-importance bar
%   chart. Same orchestrator shape as RUNCELLPHENOTYPECLUSTERING.m.
%
%   Gated entirely behind config.classification.enabled (default false)
%   by the caller - this function itself does not check that flag.
%
%   INPUTS
%       dataTable  - 'highres': cellNetworkTable. 'lowres': mainTable.
%       tableKind  - 'highres' | 'lowres'.
%       groupIDs   - cellstr, aligned row-for-row with dataTable (see
%                    BUILDMETRICMATRIX's contract).
%       config     - full pipeline config struct (config.classification.*,
%                    plus everything BUILDMETRICMATRIX itself uses).
%       outputRoot - folder to save artifacts into (created if missing).
%
%   OUTPUTS (written to outputRoot; nothing returned)
%       ClassificationReport.mat - cellInfo, exclusionReport,
%                                  classifierResult (including fold
%                                  provenance and preprocessing).
%       ClassificationReport.xlsx - sheets: Summary (accuracy/AUC per
%                                  fold + means), FeatureImportance,
%                                  ConfusionMatrix, FoldAssignments.
%       FeatureImportance.tiff   - PLOTFEATUREIMPORTANCE.m figure (only
%                                  if config.output.saveFigures and the
%                                  classifier actually ran).
%
%   See also BUILDMETRICMATRIX, TRAINCELLPHENOTYPECLASSIFIER,
%   PLOTFEATUREIMPORTANCE, GETDEFAULTCONFIG.

logMessage(config, 'info', 'Cell phenotype classification (%s branch): building metric matrix...', tableKind);
[~, Xoriginal, metricNames, cellInfo, exclusionReport] = buildMetricMatrix(dataTable, tableKind, groupIDs, config);
logMessage(config, 'info', ...
    'Cell phenotype classification: %d/%d cells retained after complete-case filtering (%.1f%% excluded).', ...
    exclusionReport.nTotalRows - exclusionReport.nExcludedRows, exclusionReport.nTotalRows, exclusionReport.percentExcluded);

logMessage(config, 'info', 'Cell phenotype classification: training %s classifier (%d-fold CV)...', ...
    config.classification.method, config.classification.kFolds);
classifierResult = trainCellPhenotypeClassifier(Xoriginal, cellInfo, metricNames, config);

if ~classifierResult.testsPerformed
    logMessage(config, 'warning', 'runCellPhenotypeClassification:Skipped', '%s', classifierResult.note);
    return;
end
logMessage(config, 'info', 'Cell phenotype classification: meanAccuracy=%.3f meanAUC=%.3f.', ...
    classifierResult.meanAccuracy, classifierResult.meanAUC);

if ~isfolder(outputRoot)
    mkdir(outputRoot);
end

saveResults(outputRoot, 'ClassificationReport.mat', struct( ...
    'cellInfo', cellInfo, 'exclusionReport', exclusionReport, 'classifierResult', classifierResult));

writeClassificationReport(outputRoot, classifierResult);

if config.output.saveFigures
    fig = plotFeatureImportance(classifierResult.metricNames, classifierResult.featureImportance, ...
        'Title', sprintf('Feature importance (%s vs %s, %s)', ...
        classifierResult.treatmentLabel, classifierResult.controlLabel, tableKind));
    exportFlimFigure(fig, fullfile(outputRoot, 'FeatureImportance.tiff'));
    close(fig);
end

logMessage(config, 'info', 'Cell phenotype classification (%s branch) complete.', tableKind);

end

function writeClassificationReport(outputRoot, classifierResult)
%WRITECLASSIFICATIONREPORT Local helper: flatten CLASSIFIERRESULT into
%human-readable sheets of ClassificationReport.xlsx, via EXPORTTABLES.

sheets = struct();

foldIdx = (1:numel(classifierResult.cvAccuracy))';
summaryRows = table(foldIdx, classifierResult.cvAccuracy(:), classifierResult.cvAUC(:), ...
    'VariableNames', {'Fold', 'Accuracy', 'AUC'});
meanRow = table(NaN, classifierResult.meanAccuracy, classifierResult.meanAUC, ...
    'VariableNames', {'Fold', 'Accuracy', 'AUC'});
sheets.Summary = [summaryRows; meanRow];

sheets.FeatureImportance = table(classifierResult.metricNames(:), classifierResult.featureImportance(:), ...
    'VariableNames', {'MetricName', 'Importance'});
sheets.FeatureImportance = sortrows(sheets.FeatureImportance, 'Importance', 'descend');

sheets.ConfusionMatrix = array2table(classifierResult.confusionMatrix, ...
    'RowNames', {classifierResult.controlLabel, classifierResult.treatmentLabel}, ...
    'VariableNames', matlab.lang.makeValidName({classifierResult.controlLabel, classifierResult.treatmentLabel}));

% Persist the independent-unit allocation used for CV, so downstream
% review can verify that no ImageLabel/FOV appeared in both train and test.
if isfield(classifierResult, 'foldAssignments')
    sheets.FoldAssignments = classifierResult.foldAssignments;
end

exportTables(outputRoot, 'ClassificationReport.xlsx', sheets);

end
