function resultTable = runAcquisitionAwareStatistics(cellTable, variableNames, config)
%RUNACQUISITIONAWARESTATISTICS Acquisition-aware control/treatment
%contrasts for every (variable, comparison pair) in a per-cell table.
%
%   resultTable = runAcquisitionAwareStatistics(cellTable, variableNames, config)
%
%   cellTable must contain one row per cell with string columns GroupID
%   (the condition group used by FINDCOMPARISONPAIRS, e.g. 'Ctrl-50%-00h')
%   and AcquisitionID (the image/field label), plus a numeric column for
%   each entry of variableNames. An optional numeric column BlockValue
%   (for example the laser repetition rate parsed from the label) is used
%   as a fixed blocking effect when config.stats.acquisitionAware
%   .blockOnRepetitionRate is true and the block varies within a pair.
%
%   An optional string column DishID (the unit to which treatment was
%   assigned, built from config.stats.acquisitionAware.dishPattern) adds
%   dish-level columns from RUNDISHLEVELCONTRAST: cells -> field median ->
%   dish mean, a t-test on dish means (adjusted into DishPAdjusted) and a
%   nested mixed-model cross-check. Without DishID the table is unchanged.
%
%   Pairs are matched exactly as in RUNSTATISTICALANALYSIS so the
%   acquisition-aware rows line up with the cell-level rows. Raw p-values
%   are kept; the adjustment selected by
%   config.stats.multipleComparisonCorrection is applied across every
%   mixed-model test in the table and written to LmmPAdjusted.
%
%   The returned table has one row per (variable, pair) with the fields of
%   RUNACQUISITIONAWARECONTRAST flattened into columns.
%
%   See also RUNACQUISITIONAWARECONTRAST, FINDCOMPARISONPAIRS.

required = {'GroupID', 'AcquisitionID'};
missing = setdiff(required, cellTable.Properties.VariableNames);
if ~isempty(missing)
    error('runAcquisitionAwareStatistics:MissingColumns', ...
        'cellTable is missing required column(s): %s', strjoin(missing, ', '));
end
variableNames = cellstr(variableNames);

opts = struct();
aa = struct();
if isfield(config, 'stats') && isfield(config.stats, 'acquisitionAware')
    aa = config.stats.acquisitionAware;
end
opts.bootstrapIterations = getFieldOr(aa, 'bootstrapIterations', 2000);
opts.randomSeed = getFieldOr(config.stats, 'randomSeed', 42);
opts.alpha = getFieldOr(config.stats, 'alpha', 0.05);
opts.minAcquisitionsPerArm = getFieldOr(aa, 'minAcquisitionsPerArm', 2);
useBlock = getFieldOr(aa, 'blockOnRepetitionRate', true) && ...
    ismember('BlockValue', cellTable.Properties.VariableNames);
useDish = ismember('DishID', cellTable.Properties.VariableNames);
dishOpts = struct('alpha', opts.alpha, 'minDishesPerArm', 2, 'fitNestedModel', true);

groupIDs = string(cellTable.GroupID);
groupNames = cellstr(unique(groupIDs));
[pairs, ~] = findComparisonPairs(groupNames, config);

rows = {};
for p = 1:numel(pairs)
    inPair = groupIDs == string(pairs(p).controlName) | groupIDs == string(pairs(p).treatmentName);
    isTreatment = groupIDs(inPair) == string(pairs(p).treatmentName);
    acq = string(cellTable.AcquisitionID(inPair));
    if useDish
        dish = string(cellTable.DishID(inPair));
    end
    if useBlock
        opts.blockValues = double(cellTable.BlockValue(inPair));
        if all(isnan(opts.blockValues))
            opts.blockValues = [];
        end
    else
        opts.blockValues = [];
    end
    for v = 1:numel(variableNames)
        name = variableNames{v};
        if ~ismember(name, cellTable.Properties.VariableNames)
            continue;
        end
        column = cellTable.(name);
        if ~(isnumeric(column) || islogical(column)) || ~isvector(column)
            continue;
        end
        values = double(column(inPair));
        r = runAcquisitionAwareContrast(values, acq, isTreatment, opts);
        row = flattenRow(name, pairs(p), r);
        if useDish
            row = addDishColumns(row, runDishLevelContrast(values, acq, dish, isTreatment, dishOpts));
        end
        rows{end+1, 1} = row; %#ok<AGROW>
    end
end

if isempty(rows)
    resultTable = table();
    return;
end
resultTable = struct2table(vertcat(rows{:}));
method = getFieldOr(config.stats, 'multipleComparisonCorrection', 'none');
tested = ~isnan(resultTable.LmmP);
resultTable.LmmPAdjusted = NaN(height(resultTable), 1);
if any(tested)
    resultTable.LmmPAdjusted(tested) = applyMultipleComparisonCorrection(resultTable.LmmP(tested), method);
end
resultTable.CorrectionMethod = repmat(string(method), height(resultTable), 1);
if useDish
    testedDish = ~isnan(resultTable.DishP);
    resultTable.DishPAdjusted = NaN(height(resultTable), 1);
    if any(testedDish)
        resultTable.DishPAdjusted(testedDish) = applyMultipleComparisonCorrection(resultTable.DishP(testedDish), method);
    end
end
end

function row = addDishColumns(row, d)
row.DishStatus = string(d.status);
row.NDishesControl = d.nDishesControl;
row.NDishesTreatment = d.nDishesTreatment;
row.NFieldsInDishesControl = d.nFieldsControl;
row.NFieldsInDishesTreatment = d.nFieldsTreatment;
row.DishMeansControl = strjoin(compose('%.6g', d.dishMeansControl), ';');
row.DishMeansTreatment = strjoin(compose('%.6g', d.dishMeansTreatment), ';');
row.DishLabels = strjoin([d.dishLabelsControl, d.dishLabelsTreatment], ';');
row.DishEstimate = d.dishEstimate;
row.DishSE = d.dishSE;
row.DishDF = d.dishDF;
row.DishP = d.dishP;
row.DishCILower = d.dishCI(1);
row.DishCIUpper = d.dishCI(2);
row.NestedStatus = string(d.nestedStatus);
row.NestedEstimate = d.nestedEstimate;
row.NestedDF = d.nestedDF;
row.NestedP = d.nestedP;
row.NestedCILower = d.nestedCI(1);
row.NestedCIUpper = d.nestedCI(2);
row.NestedDishSD = d.nestedDishSD;
row.NestedDishVarianceAtBoundary = d.nestedDishVarianceAtBoundary;
row.NestedMessage = string(getFieldOr(d, 'nestedMessage', ""));
end

function row = flattenRow(name, pair, r)
row = struct();
row.Variable = string(name);
row.ConditionLabel = string(pair.conditionLabel);
row.ControlGroup = string(pair.controlName);
row.TreatmentGroup = string(pair.treatmentName);
row.Status = string(r.status);
row.NCellsControl = r.nCellsControl;
row.NCellsTreatment = r.nCellsTreatment;
row.NAcquisitionsControl = r.nAcqControl;
row.NAcquisitionsTreatment = r.nAcqTreatment;
row.MeanCellsPerAcquisition = r.meanCellsPerAcquisition;
row.EffectiveClusterSize = r.effectiveClusterSize;
row.LmmEstimate = r.lmmEstimate;
row.LmmSE = r.lmmSE;
row.LmmDF = r.lmmDF;
row.LmmT = r.lmmT;
row.LmmP = r.lmmP;
row.LmmCILower = r.lmmCI(1);
row.LmmCIUpper = r.lmmCI(2);
row.BetweenAcquisitionVariance = r.betweenAcqVariance;
row.WithinAcquisitionVariance = r.withinAcqVariance;
row.ICC = r.icc;
row.DesignEffect = r.designEffect;
row.BlockUsed = r.blockUsed;
row.BlockLevels = string(r.blockLevels);
row.AcqMedianControl = r.acqMedianControl;
row.AcqMedianTreatment = r.acqMedianTreatment;
row.AcqMedianDifference = r.acqMedianDifference;
row.AcqWelchP = r.acqWelchP;
row.AcqWelchDF = r.acqWelchDF;
row.ClusterBootstrapCILower = r.clusterBootstrapCI(1);
row.ClusterBootstrapCIUpper = r.clusterBootstrapCI(2);
row.Message = string(r.message);
end

function value = getFieldOr(s, name, default)
if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
    value = s.(name);
else
    value = default;
end
end
