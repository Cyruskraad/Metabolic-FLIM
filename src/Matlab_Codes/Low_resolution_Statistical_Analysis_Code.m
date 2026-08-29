% Statistical Analysis and Visualization Script
% This script performs various statistical analyses and creates visualizations
% for user-selected variables from control and treated groups across all experiment pairs.

%% Setup
clear all;
close all;
clc;

% Get the directory where the script is located
current_directory = fileparts(mfilename('fullpath'));
cd(current_directory); % Change current directory to script's directory

% Search for '.mat' files containing 'Grouped' in the current directory
matFiles = dir(fullfile(current_directory, '*Grouped*.mat'));

if ~isempty(matFiles)
    % If multiple files are found, you can prompt the user to select one.
    % For simplicity, we'll use the first one found.
    matFileName = matFiles(1).name;
    fprintf('Loading data from file: %s\n', fullfile(current_directory, matFileName));
    load(matFileName);
else
    fprintf('No .mat file containing ''Grouped'' found in directory: %s\n', current_directory);
    error('Required data file not found. Exiting script.');
end



% Define filtering specifications
criteriaSpecs = {
    struct('VariableName', "FAD X2", 'CriteriaFunc', @(x) x > 1 && x < 2), ...
    struct('VariableName', "NAD(P)H X2", 'CriteriaFunc', @(x) x > 1 && x < 2),...
         % struct('VariableName', "FAD Intensity", 'CriteriaFunc', @(x) x > 130 && x < 2000),...
      % struct('VariableName', "NAD(P)H Intensity", 'CriteriaFunc', @(x) x > 1000 && x < 4000),...
      % struct('VariableName', "Area", 'CriteriaFunc', @(x) x > 13 && x < 500),...
    };

% Apply the filtering function
GroupedTable = filterTableByMultipleCriteria(GroupedTable, criteriaSpecs);

% Display the filtered table
% disp(GroupedTable);



% Check if 'GroupedTable' exists in the loaded data
if exist('GroupedTable', 'var')
    % Remove unwanted variables from GroupedTable
    GroupedTable2 = removevars(GroupedTable, [9, 19, 15, 19]);
else
    error('Variable ''GroupedTable'' not found in the loaded .mat file.');
end


%% User Input
% Configuration for plotting
plotConfig = struct();
plotConfig.showStats = true;                % Whether to show statistics on plots
plotConfig.showMeanSD = true;               % Whether to show mean and SD on violin and box plots
plotConfig.generatePlots = true;            % Whether to generate plots at all
plotConfig.binMultiplier = 1;               % Default multiplier for bin count
plotConfig.histBinMultiplier = 1;           % Bin multiplier for regular histograms
plotConfig.histRangeAdjustFactor = 1.1;     % Range adjustment factor for regular histograms
plotConfig.bivarBinMultiplier = 200;        % Bin multiplier for bivariate histograms
plotConfig.bivarRangeAdjustFactor = 2;      % Range adjustment factor for bivariate histograms
plotConfig.errorBarType = 'SEM';            % 'SD' for standard deviation, 'SEM' for standard error of mean
plotConfig.scatterPointSize = 15;           % Size of scatter plot points
plotConfig.showGrid = true;                 % Whether to show grid on scatter plot
plotConfig.showMean = true;                 % Whether to show mean on scatter plot
plotConfig.showCorr = false;                % Whether to show correlation on scatter plot

% Plot configuration options
plotOptions = struct();
plotOptions.showHistograms = false; % Toggle histogram plots
plotOptions.showBoxPlots = false;  % Toggle box plots
plotOptions.showBarPlots = true;  % Toggle bar plots
plotOptions.showScatterPlots = false; % Toggle scatter plots (bivariate analysis)
% Add clustering configuration
clusterConfig = struct();
clusterConfig.enable = false;  % Set to false to skip clustering
clusterConfig.maxClusters = 5;  % Maximum number of clusters to try
clusterConfig.visualize3D = true;  % Enable 3D visualization when possible



% Prompt user to select variables for analysis
varNames = GroupedTable2.Properties.VariableNames;
[indx, tf] = listdlg('PromptString', 'Select variables for analysis:', ...
    'ListString', varNames, ...
    'SelectionMode', 'multiple');
if ~tf
    error('No variables selected. Exiting script.');
end
selectedVars = varNames(indx);

% Check if at least one variable is selected
numVars = length(selectedVars);
if numVars < 1
    error('At least one variable must be selected for analysis.');
end

% Select bivariate pairs for analysis if more than one variable is selected
if numVars >= 2
    bivariatePairs = selectBivariatePairs(selectedVars);
else
    bivariatePairs = [];
end

%% Data Preprocessing and Analysis
numExperiments = height(GroupedTable2);

% Initialize a cell array to store data for all variables
allData = cell(numVars, 1);

% Extract and pad data for all experiments and variables
for varIdx = 1:numVars
    varName = selectedVars{varIdx};
    varData = cell(numExperiments, 1);
    maxLength = 0;
    for i = 1:numExperiments
        varData{i} = GroupedTable2{i, varName}{1};
        maxLength = max(maxLength, length(varData{i}));
    end
    % Pad data with NaNs
    for i = 1:numExperiments
        varData{i} = padArray(varData{i}, maxLength);
    end
    allData{varIdx} = varData;
end

% Determine global min and max for each variable
globalMin = cell(numVars, 1);
globalMax = cell(numVars, 1);
for varIdx = 1:numVars
    allValues = [];
    for i = 1:numExperiments
        data = allData{varIdx}{i};
        allValues = [allValues; data(:)];
    end
    validValues = allValues(~isnan(allValues));
    if isempty(validValues)
        globalMin{varIdx} = 0;
        globalMax{varIdx} = 1;
    else
        % Use percentiles to exclude extreme outliers
        globalMin{varIdx} = prctile(validValues, 1);
        globalMax{varIdx} = prctile(validValues, 99);
        % Add a small buffer
        range = globalMax{varIdx} - globalMin{varIdx};
        globalMin{varIdx} = globalMin{varIdx} - range * 0.05;
        globalMax{varIdx} = globalMax{varIdx} + range * 0.05;
    end
end

% Determine optimal bin counts for histograms
histOptimalBinCounts = cell(numVars, 1);
for varIdx = 1:numVars
    allDataForVar = [];
    for i = 1:numExperiments
        allDataForVar = [allDataForVar; allData{varIdx}{i}];
    end
    histOptimalBinCounts{varIdx} = getOptimalBinNumber(allDataForVar, plotConfig.histBinMultiplier);
end

% Get experiment pairs
expPairs = getExperimentPairs(GroupedTable2.Row);
pairNames = cellfun(@(x) sprintf('%s vs %s', GroupedTable2.Row{x(1)}, GroupedTable2.Row{x(2)}), ...
    num2cell(expPairs, 2), 'UniformOutput', false);

[selectedPairs, ok] = listdlg('PromptString', 'Select experiment pairs to analyze:', ...
    'ListString', pairNames, ...
    'SelectionMode', 'multiple');
if ~ok
    error('No experiment pairs selected. Exiting script.');
end
expPairs = expPairs(selectedPairs, :);

% Collect indices of included experiments
includedExps = unique([expPairs(:, 1); expPairs(:, 2)]);
expNamesAll = GroupedTable2.Row; % All experiment names
expNamesIncluded = expNamesAll(includedExps); % Names of included experiments

% Initialize stats structure to store statistics
stats = struct();

% Analyze each variable
allResults = struct();
for varIdx = 1:numVars
    varName = selectedVars{varIdx};
    validVarName = matlab.lang.makeValidName(varName); % Ensure valid field name for struct
    fprintf('\nAnalyzing variable: %s\n', varName);

    % Initialize combinedData and expNames for this variable
    combinedData = {};
    expNames = {};
    allResults.(validVarName) = struct(); % Use validVarName for field

    for pairIdx = 1:size(expPairs, 1)
        ctrlIdx = expPairs(pairIdx, 1);
        pbmIdx = expPairs(pairIdx, 2);

        controlData = allData{varIdx}{ctrlIdx};
        treatedData = allData{varIdx}{pbmIdx};

        ctrlName = GroupedTable2.Row{ctrlIdx};
        pbmName = GroupedTable2.Row{pbmIdx};

        % Store data for combined plots
        combinedData{end + 1} = controlData;
        expNames{end + 1} = ctrlName;
        combinedData{end + 1} = treatedData;
        expNames{end + 1} = pbmName;

        fprintf('\nAnalyzing experiment pair: %s and %s\n', ctrlName, pbmName);

        % Create a valid field name for the comparison
        comparisonFieldName = matlab.lang.makeValidName(sprintf('%s_vs_%s', ctrlName, pbmName));

        % Perform statistical analysis
        [pairStats, statsTable] = performStatisticalAnalysis(controlData, treatedData, varName);
        pairStats.statsTable = statsTable; % Attach table for export

        allResults.(validVarName).(comparisonFieldName) = pairStats;

        % Display results
        displayResults(pairStats, varName);

        % Create individual visualizations

        if plotOptions.showHistograms
            plotHistograms(controlData, treatedData, varName, ctrlName, pbmName, ...
                stats, globalMin{varIdx}, globalMax{varIdx}, plotConfig, histOptimalBinCounts{varIdx});
        end

    end

    % Add after your main analysis loop (after the bivariate analysis section)
if clusterConfig.enable
    fprintf('\nPerforming cluster analysis on selected variables...\n');
    clusterResults = performClusterAnalysis(allData, selectedVars, expPairs, GroupedTable2, plotConfig);
    
    % Save clustering results
    save('clustering_results.mat', 'clusterResults');
end

    % Create combined plots (only once per variable)

    if plotOptions.showBoxPlots
        plotCombinedBoxPlot(combinedData, varName, expNames, ...
            globalMin{varIdx}, globalMax{varIdx}, plotConfig);
    end

    if plotOptions.showBarPlots
        plotCombinedBarPlot(combinedData, varName, expNames, ...
            globalMin{varIdx}, globalMax{varIdx}, plotConfig);
    end

    if plotOptions.showScatterPlots
        % Bivariate analysis for selected pairs
        if ~isempty(bivariatePairs)
            % Prepare expNames and includedExps for plotting
            includedExps = unique([expPairs(:,1); expPairs(:,2)]);
            expNames = GroupedTable2.Row(includedExps);
            expNames = expNames(:)'; % Ensure it's a row vector

            for pairIdx = 1:size(bivariatePairs, 1)
                var1Idx = bivariatePairs(pairIdx, 1);
                var2Idx = bivariatePairs(pairIdx, 2);
                var1Name = selectedVars{var1Idx};
                var2Name = selectedVars{var2Idx};

                fprintf('\nAnalyzing bivariate pair: %s vs %s\n', var1Name, var2Name);

                % Plot combined scatter plot (once per variable pair)
                % plotCombinedScatter(allData, [var1Idx, var2Idx], selectedVars, includedExps, expNames, globalMin, globalMax, plotConfig);

                for expPairIdx = 1:size(expPairs, 1)
                    ctrlIdx = expPairs(expPairIdx, 1);
                    pbmIdx = expPairs(expPairIdx, 2);

                    ctrlName = GroupedTable2.Row{ctrlIdx};
                    pbmName = GroupedTable2.Row{pbmIdx};

                    controlData1 = allData{var1Idx}{ctrlIdx};
                    controlData2 = allData{var2Idx}{ctrlIdx};
                    treatedData1 = allData{var1Idx}{pbmIdx};
                    treatedData2 = allData{var2Idx}{pbmIdx};

                    % Scatter plot
                    plotIndividualScatter(controlData1, controlData2, treatedData1, treatedData2, ...
                        var1Name, var2Name, ctrlName, pbmName, plotConfig, ...
                        globalMin{var1Idx}, globalMax{var1Idx}, globalMin{var2Idx}, globalMax{var2Idx});
                end
            end
        end
    end

end

% After analyzing all variables and before saving results
fprintf('\nGenerating summary visualizations...\n');

% Plot effect size heatmap
fprintf('Creating effect size heatmap...\n');
plotEffectSizeHeatmap(allResults);

% Plot correlation matrix using the variables already selected by the user
fprintf('Creating correlation matrices...\n');
plotCorrelationMatrices(GroupedTable2, selectedVars, expPairs);


% Save to file
saveResultsToFile(allResults, 'Statistical_Analysis_Results');

% Perform comprehensive PCA on all selected variables
performComprehensivePCA(allData, selectedVars, GroupedTable2.Row, includedExps, plotConfig);

%% Helper Functions
function numBins = getOptimalBinNumber(data, multiplier)
% Remove NaN values
data = data(~isnan(data));

% Use Freedman-Diaconis rule
iqr_value = iqr(data);
if iqr_value == 0
    numBins = 30; % Default if IQR is zero
else
    binWidth = 2 * iqr_value * length(data)^(-1/3);
    dataRange = max(data) - min(data);
    numBins = ceil(dataRange / binWidth);
end
numBins = min(max(round(numBins * multiplier), 10), 100); % Ensure between 10 and 100 bins
end

function paddedArray = padArray(array, desiredLength)
paddedArray = [array(:); NaN(desiredLength - length(array), 1)];
end

function expPairs = getExperimentPairs(expNames)
numExps = length(expNames);
expPairs = [];

for i = 1:numExps
    if startsWith(expNames{i}, 'Ctrl')
        % Parse the control experiment name
        parts = strsplit(expNames{i}, '-');
        confluency = parts{2};
        time = parts{3};

        % Find the matching PBM experiment
        for j = 1:numExps
            if startsWith(expNames{j}, 'PBM') && ...
                    contains(expNames{j}, confluency) && ...
                    contains(expNames{j}, time)
                expPairs = [expPairs; i j];
                break;
            end
        end
    end
end
end



function saveResultsToFile(results, outputFileName)
% Save statistical results to a human-readable file
% INPUTS:
%   results: A struct containing all statistical results
%   outputFileName: Path to save the file (without extension)

% Save as Excel file
excelFile = [outputFileName, '.xlsx'];
varNames = fieldnames(results);

for varIdx = 1:length(varNames)
    varName = varNames{varIdx};
    expPairs = fieldnames(results.(varName));

    % Create a table to consolidate results for this variable
    allTables = [];
    for pairIdx = 1:length(expPairs)
        pairName = expPairs{pairIdx};
        stats = results.(varName).(pairName);
        if isfield(stats, 'statsTable')
            statsTable = stats.statsTable;
            % Add a column for the experiment pair name
            statsTable.PairName = repmat({pairName}, height(statsTable), 1);
            allTables = [allTables; statsTable]; % Append to the combined table
        end
    end

    % Write to Excel sheet (ensure non-empty tables)
    if ~isempty(allTables)
        writetable(allTables, excelFile, 'Sheet', varName, 'WriteRowNames', false);
    end
end

fprintf('Results saved to %s\n', excelFile);

% Save as plain text file
textFile = [outputFileName, '.txt'];
fid = fopen(textFile, 'w');
for varIdx = 1:length(varNames)
    varName = varNames{varIdx};
    fprintf(fid, '\n### Results for Variable: %s ###\n', varName);

    expPairs = fieldnames(results.(varName));
    for pairIdx = 1:length(expPairs)
        pairName = expPairs{pairIdx};
        fprintf(fid, '\n** Experiment Pair: %s **\n', pairName);
        stats = results.(varName).(pairName);

        % Write stats table to text file
        if isfield(stats, 'statsTable')
            writetable(stats.statsTable, textFile, 'WriteRowNames', false, 'Delimiter', '\t');
        end
    end
end
fclose(fid);
end

function ksResult = performKSTest(controlData, treatedData)
% Performs Kolmogorov-Smirnov test for two distributions
% INPUTS:
%   controlData: Data from the control group
%   treatedData: Data from the treated group
% OUTPUT:
%   ksResult: Struct containing p-value and test conclusion

[h, p] = kstest2(controlData, treatedData);
ksResult.pValue = p;
ksResult.isSignificant = h;
end

function effectSize = calculateEffectSize(controlData, treatedData, method)
% Calculates effect size using the selected method
% INPUTS:
%   controlData: Data from the control group
%   treatedData: Data from the treated group
%   method: Effect size method ('Cohen', 'Glass', 'Hedges')
% OUTPUT:
%   effectSize: Calculated effect size

n1 = length(controlData);
n2 = length(treatedData);
meanControl = mean(controlData);
meanTreated = mean(treatedData);
sdControl = std(controlData);
sdTreated = std(treatedData);
pooledSD = sqrt(((n1 - 1) * sdControl^2 + (n2 - 1) * sdTreated^2) / (n1 + n2 - 2));

switch method
    case 'Cohen'
        effectSize = abs(meanControl - meanTreated) / pooledSD;
    case 'Glass'
        effectSize = abs(meanControl - meanTreated) / sdControl;
    case 'Hedges'
        cohenD = abs(meanControl - meanTreated) / pooledSD;
        effectSize = cohenD * (1 - (3 / (4 * (n1 + n2 - 9))));
    otherwise
        error('Invalid effect size method. Choose ''Cohen'', ''Glass'', or ''Hedges''.');
end
end

function [bootstrapCI, bootstrappedEffectSize] = performBootstrapping(controlData, treatedData, nBootstrap, effectSizeMethod)
% Performs bootstrap resampling for CI estimation and effect size calculation
% INPUTS:
%   controlData: Data from the control group
%   treatedData: Data from the treated group
%   nBootstrap: Number of bootstrap iterations
%   effectSizeMethod: Method for effect size ('Cohen', 'Glass', 'Hedges')
% OUTPUTS:
%   bootstrapCI: Confidence intervals for mean and median
%   bootstrappedEffectSize: Confidence interval for the selected effect size

% Initialize
meanDiffs = zeros(nBootstrap, 1);
medianDiffs = zeros(nBootstrap, 1);
effectSizes = zeros(nBootstrap, 1);

% Resampling with replacement
for i = 1:nBootstrap
    % Bootstrap resampling
    controlSample = datasample(controlData, length(controlData));
    treatedSample = datasample(treatedData, length(treatedData));

    % Calculate mean and median differences
    meanDiffs(i) = mean(treatedSample) - mean(controlSample);
    medianDiffs(i) = median(treatedSample) - median(controlSample);

    % Calculate effect size
    effectSizes(i) = calculateEffectSize(controlSample, treatedSample, effectSizeMethod);
end

% Calculate 95% CIs for mean and median differences
bootstrapCI.mean = prctile(meanDiffs, [2.5, 97.5]);
bootstrapCI.median = prctile(medianDiffs, [2.5, 97.5]);

% CI for effect size
bootstrappedEffectSize = prctile(effectSizes, [2.5, 97.5]);
end

function power = performPowerAnalysis(cohensD, n1, n2)
% Perform Power Analysis for the comparison
% Computes pooled power for the two groups using the harmonic mean of individual powers

% Significance level
alpha = 0.05;

% Power for each group
powerGroup1 = sampsizepwr('t2', [0, 1], cohensD, [], n1, 'Alpha', alpha);
powerGroup2 = sampsizepwr('t2', [0, 1], cohensD, [], n2, 'Alpha', alpha);

% Pooled power using harmonic mean
power = 2 / ((1 / powerGroup1) + (1 / powerGroup2));
end


function stats = getDescriptiveStats(data)
stats.mean = mean(data);
stats.std = std(data);
stats.median = median(data);
stats.iqr = iqr(data);
stats.n = length(data);
stats.sem = stats.std / sqrt(stats.n);
end


function displayResults(stats, varName)
fprintf('\nResults for %s:\n', varName);
fprintf('Control Group: Mean = %.4f, SD = %.4f, n = %d\n', stats.control.mean, stats.control.std, stats.control.n);
fprintf('Treated Group: Mean = %.4f, SD = %.4f, n = %d\n', stats.treated.mean, stats.treated.std, stats.treated.n);

if stats.testsPerformed
    fprintf('\nNormality Test (Kolmogorov-Smirnov):\n');
    fprintf('  Control: p = %.4f (Significant: %s)\n', stats.normality.control.p, string(stats.normality.control.h));
    fprintf('  Treated: p = %.4f (Significant: %s)\n', stats.normality.treated.p, string(stats.normality.treated.h));

    fprintf('\nLevene''s Test for Homogeneity of Variances:\n');
    fprintf('  p = %.4f (Significant: %s)\n', stats.leveneTest.p, string(stats.leveneTest.p < 0.05));

    fprintf('\nKolmogorov-Smirnov Test:\n');
    fprintf('  p = %.4f (Significant: %s)\n', stats.ksTest.pValue, string(stats.ksTest.isSignificant));

    fprintf('\nEffect Size (Cohen''s d):\n  d = %.4f\n', stats.effectSize);
    fprintf('  Bootstrap 95%% CI: [%.4f, %.4f]\n', stats.bootstrapEffectSizeCI(1), stats.bootstrapEffectSizeCI(2));

    fprintf('\nPower Analysis:\n  Power = %.4f\n', stats.power);

    fprintf('\nBootstrap CI for Mean Difference:\n  [%.4f, %.4f]\n', stats.bootstrapCI.mean(1), stats.bootstrapCI.mean(2));
    fprintf('Bootstrap CI for Median Difference:\n  [%.4f, %.4f]\n', stats.bootstrapCI.median(1), stats.bootstrapCI.median(2));
else
    fprintf('Statistical tests were not performed due to constant data.\n');
end
end

function plotCombinedBoxPlot(allData, varName, expNames, globalMin, globalMax, plotConfig)
if iscell(varName)
    varName = varName{1};
end

figure('Name', sprintf('Box Plot: %s', varName));

% Prepare data for boxplot and calculate means
boxData = [];
groupLabels = {};
conditionLabels = {};
treatmentLabels = {};
meanValues = containers.Map('KeyType', 'char', 'ValueType', 'double');

for i = 1:length(allData)
    if ~isempty(allData{i})
        boxData = [boxData; allData{i}];
        groupLabels = [groupLabels; repmat(expNames(i), length(allData{i}), 1)];
        parts = strsplit(expNames{i}, '-');
        treatment = parts{1};
        condition = strjoin(parts(2:end), '-');
        conditionLabels = [conditionLabels; repmat({condition}, length(allData{i}), 1)];
        treatmentLabels = [treatmentLabels; repmat({treatment}, length(allData{i}), 1)];
        meanValues(expNames{i}) = mean(allData{i}, 'omitnan');
    end
end

% Convert to categorical
groupLabels = categorical(groupLabels);
conditionLabels = categorical(conditionLabels);
treatmentLabels = categorical(treatmentLabels);

% Check if all values are constant
if all(boxData == boxData(1))
    uniqueGroups = categorical(expNames);
    bar(uniqueGroups, boxData(1) * ones(length(uniqueGroups), 1));
    title(['Constant Value Plot of ', varName]);
    ylabel(varName);
    text(1:length(uniqueGroups), repmat(boxData(1), 1, length(uniqueGroups)), ...
        num2str(boxData(1)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
else
    % Create grouped box plot
    b = boxchart(conditionLabels, boxData, 'GroupByColor', treatmentLabels,'JitterOutliers','off');
    title(['Box Chart of ', varName]);
    ylabel(varName);

    % Plot mean values
    hold on
    uniqueConditions = categories(conditionLabels);
    uniqueTreatments = categories(treatmentLabels);
    colorOrder = get(gca, 'ColorOrder');
    boxPositions = 1:length(uniqueConditions);
    boxWidth = b(1).BoxWidth;

    for i = 1:length(uniqueConditions)
        for j = 1:length(uniqueTreatments)
            expName = [char(uniqueTreatments(j)), '-', char(uniqueConditions(i))];
            if isKey(meanValues, expName)
                xPos = boxPositions(i) + (j - (length(uniqueTreatments) + 1)/2) * (boxWidth);
                plot(xPos, meanValues(expName), 'o','MarkerSize', 5,'MarkerFaceColor', colorOrder(j,:),'LineWidth', 1.5);
            end
        end
    end
    hold off
end

xlabel('Experiments');
set(gca, 'FontSize', 12, 'FontWeight', 'bold');
xtickangle(45); % Rotate x-axis labels for better readability

% Create a legend for treatment types
if exist('b', 'var')
    uniqueTreatments = categories(treatmentLabels);
    legendHandles = gobjects(1, length(uniqueTreatments));
    colorOrder = get(gca, 'ColorOrder');
    for i = 1:length(uniqueTreatments)
        legendHandles(i) = patch(NaN, NaN, colorOrder(i, :), 'FaceAlpha', 0.5);
    end
    legend(legendHandles, uniqueTreatments, 'Location', 'eastoutside');
end
end


function plotCombinedBarPlot(allData, varName, expNames, globalMin, globalMax, plotConfig)
figure('Name', sprintf('Bar Plot: %s', varName));

try
    if ~iscell(expNames)
        expNames = cellstr(expNames);
    end

    % Extract and format group labels (similar to box plot logic)
    formattedLabels = cell(size(expNames));
    for i = 1:length(expNames)
        parts = strsplit(expNames{i}, '-');
        formattedLabels{i} = strjoin(parts(2:end), '-'); % Keep only unique identifiers like '50%-00h'
    end

    % Reorder data to group related experiments
    [reorderedData, reorderedNames] = reorderExperiments(allData, expNames);

    % Update formattedLabels for reorderedNames
    reorderedLabels = cell(size(reorderedNames));
    for i = 1:length(reorderedNames)
        parts = strsplit(reorderedNames{i}, '-');
        reorderedLabels{i} = strjoin(parts(2:end), '-'); % Keep only unique identifiers
    end

    % Calculate means and errors
    means = cellfun(@(x) mean(x, 'omitnan'), reorderedData);
    if strcmpi(plotConfig.errorBarType, 'SD')
        errors = cellfun(@(x) std(x, 'omitnan'), reorderedData);
        errorBarLabel = 'SD';
    else
        errors = cellfun(@(x) std(x, 'omitnan') / sqrt(sum(~isnan(x))), reorderedData);
        errorBarLabel = 'SEM';
    end

    % Check if all values are constant
    if all(means == means(1))
        bar(categorical(reorderedLabels(1:2:end)), means(1:2:end));
        title(['Constant Value Bar Plot of ', varName]);
    else
        numGroups = length(reorderedLabels) / 2;
        x = 1:numGroups;
        b = bar(x, reshape(means, 2, [])');
        hold on;

        % Customize colors
        colors = [0.4660 0.6740 0.1880; 0.8500 0.3250 0.0980];
        for i = 1:2
            b(i).FaceColor = colors(i, :);
        end

        % Adding error bars
        errorbar(b(1).XEndPoints, means(1:2:end), errors(1:2:end), '.k', 'LineWidth', 1.5);
        errorbar(b(2).XEndPoints, means(2:2:end), errors(2:2:end), '.k', 'LineWidth', 1.5);

        set(gca, 'XTickLabel', reorderedLabels(1:2:end));

        title(['Bar Plot of ', varName, ' (', errorBarLabel, ')']);

        xlabel('Experiments');
        ylabel(varName);

        if globalMin ~= globalMax
            ylim([globalMin globalMax]);
        else
            ylim([globalMin * 0.99, globalMax * 1.01]);
        end
    end
    set(gca, 'FontSize', 12, 'FontWeight', 'bold');
    xtickangle(45);

    legend({'Control', 'PBM'}, 'Location', 'best');

catch e
    text(0.5, 0.5, sprintf('Error: %s', e.message), 'HorizontalAlignment', 'center');
    fprintf('Error in plotCombinedBarPlot: %s\n', e.message);
end

hold off;
end


function [reorderedData, reorderedNames] = reorderExperiments(allData, expNames)
if ~iscell(expNames)
    expNames = cellstr(expNames);
end

isControl = cellfun(@(x) contains(lower(x), 'ctrl') || contains(lower(x), 'control'), expNames);

controlData = allData(isControl);
controlNames = expNames(isControl);
pbmData = allData(~isControl);
pbmNames = expNames(~isControl);

minLength = min(length(controlData), length(pbmData));
controlData = controlData(1:minLength);
controlNames = controlNames(1:minLength);
pbmData = pbmData(1:minLength);
pbmNames = pbmNames(1:minLength);

reorderedData = cell(1, 2*minLength);
reorderedNames = cell(1, 2*minLength);
for i = 1:minLength
    reorderedData{2*i-1} = controlData{i};
    reorderedData{2*i} = pbmData{i};
    reorderedNames{2*i-1} = controlNames{i};
    reorderedNames{2*i} = pbmNames{i};
end
end

function plotIndividualScatter(controlData1, controlData2, treatedData1, treatedData2, var1Name, var2Name, ctrlName, pbmName, plotConfig, globalMin1, globalMax1, globalMin2, globalMax2)
figure('Name', sprintf('Scatter Plot: %s vs %s - %s and %s', var1Name, var2Name, ctrlName, pbmName));

controlColor = [0, 0.4470, 0.7410];  % Blue
treatedColor = [0.8500, 0.3250, 0.0980];  % Orange

scatter(controlData1, controlData2, plotConfig.scatterPointSize, controlColor, 'filled', 'MarkerFaceAlpha', 0.7);
hold on;
scatter(treatedData1, treatedData2, plotConfig.scatterPointSize, treatedColor, 'filled', 'MarkerFaceAlpha', 0.7);

if plotConfig.showMean
    meanControlX = mean(controlData1, 'omitnan');
    meanControlY = mean(controlData2, 'omitnan');
    meanTreatedX = mean(treatedData1, 'omitnan');
    meanTreatedY = mean(treatedData2, 'omitnan');
    plot(meanControlX, meanControlY, 'x', 'Color', controlColor, 'MarkerSize', 15, 'LineWidth', 2);
    plot(meanTreatedX, meanTreatedY, 'x', 'Color', treatedColor, 'MarkerSize', 15, 'LineWidth', 2);
end

hold off;
xlabel(var1Name);
ylabel(var2Name);
title(sprintf('%s vs %s \n%s and %s', var1Name, var2Name, ctrlName, pbmName));
legend('Control', 'Treated', 'Location', 'best');
set(gca, 'FontSize', 12, 'FontWeight', 'bold');

if plotConfig.showGrid
    grid on;
end

if globalMin1 ~= globalMax1
    xlim([globalMin1 globalMax1]);
else
    xlim([globalMin1 * 0.99, globalMax1 * 1.01]);
end
if globalMin2 ~= globalMax2
    ylim([globalMin2 globalMax2]);
else
    ylim([globalMin2 * 0.99, globalMax2 * 1.01]);
end

if plotConfig.showCorr
    [r_ctrl, p_ctrl] = corr(controlData1, controlData2, 'rows', 'complete');
    [r_treated, p_treated] = corr(treatedData1, treatedData2, 'rows', 'complete');
    annotation('textbox', [0.15, 0.95, 0.7, 0.05], ...
        'String', sprintf('Control: r = %.4f, p = %.4f | Treated: r = %.4f, p = %.4f', ...
        r_ctrl, p_ctrl, r_treated, p_treated), ...
        'EdgeColor', 'none', 'HorizontalAlignment', 'center');
end
end

function performComprehensivePCA(allData, varNames, expNamesAll, includedExps, plotConfig)
try
    % Combine all data
    combinedData = [];
    groupLabels = {};
    numExperiments = length(includedExps);

    for idx = 1:numExperiments
        i = includedExps(idx);
        varDataList = cell(length(allData), 1);
        for varIdx = 1:length(allData)
            currentData = allData{varIdx}{i};
            currentData = currentData(~isnan(currentData));
            varDataList{varIdx} = currentData;
        end
        % Find minimum length across variables
        lengths = cellfun(@length, varDataList);
        minLength = min(lengths);
        if minLength == 0
            % Skip this experiment if no data
            continue;
        end
        % Truncate data to minLength and build expData
        expData = zeros(minLength, length(allData));
        for varIdx = 1:length(allData)
            expData(:, varIdx) = varDataList{varIdx}(1:minLength);
        end
        combinedData = [combinedData; expData];
        % Corrected line: Use curly braces to create cell array of strings
        groupLabels = [groupLabels; repmat({expNamesAll{i}}, minLength, 1)];
    end

    % Remove rows with NaN values
    validIdx = ~any(isnan(combinedData), 2);
    combinedData = combinedData(validIdx, :);
    groupLabels = groupLabels(validIdx);

    % Perform PCA
    [coeff, score, latent, ~, explained] = pca(combinedData);

    % Create figure
    figure('Name', 'Comprehensive PCA Analysis');

    % Plot PCA results
    subplot(2, 2, 1);
    gscatter(score(:,1), score(:,2), groupLabels);
    xlabel(sprintf('PC1 (%.1f%%)', explained(1)));
    ylabel(sprintf('PC2 (%.1f%%)', explained(2)));
    title('PCA Score Plot (PC1 vs PC2)');
    legend('Location', 'best');

    % Plot cumulative explained variance
    subplot(2, 2, 2);
    plot(cumsum(explained), 'bo-', 'LineWidth', 1.5);
    xlabel('Number of Principal Components');
    ylabel('Cumulative Explained Variance (%)');
    title('Scree Plot');
    grid on;

    % Plot variable contributions
    subplot(2, 2, 3);
    bar(coeff(:, 1:min(2, size(coeff, 2))));
    xlabel('Variables');
    ylabel('PCA Loadings');
    title('Variable Contributions to Principal Components');
    legend('PC1', 'PC2', 'Location', 'best');
    xticks(1:length(varNames));
    xticklabels(varNames);
    xtickangle(45);

    % Biplot
    subplot(2, 2, 4);
    biplot(coeff(:,1:2), 'Scores', score(:,1:2), 'VarLabels', varNames);
    title('Biplot of PC1 and PC2');

    % Adjust font size and layout
    set(findall(gcf,'-property','FontSize'), 'FontSize', 10);
    sgtitle('Comprehensive PCA Analysis', 'FontSize', 14, 'FontWeight', 'bold');

catch ME
    fprintf('Error in PCA analysis: %s\n', ME.message);
end
end

function selectedPairs = selectBivariatePairs(varNames)
numVars = length(varNames);
if numVars < 2
    selectedPairs = [];
    return;
end
allPairs = nchoosek(1:numVars, 2);
pairNames = cellfun(@(x) sprintf('%s vs %s', varNames{x(1)}, varNames{x(2)}), ...
    num2cell(allPairs, 2), 'UniformOutput', false);

[selectedIndices, ok] = listdlg('PromptString', 'Select variable pairs for bivariate plots:', ...
    'ListString', pairNames, ...
    'SelectionMode', 'multiple');
if ~ok
    selectedPairs = [];
else
    selectedPairs = allPairs(selectedIndices, :);
end
end


function filteredTable = filterTableByMultipleCriteria(groupedTable, criteriaSpecs)
% filterTableByMultipleCriteria filters rows based on multiple variables and criteria.
%
% INPUTS:
% - groupedTable: the input table containing experimental data with array values.
% - criteriaSpecs: a cell array where each element is a structure with:
%       - VariableName: Name of the variable/column (string).
%       - CriteriaFunc: Function handle defining the filtering criteria (e.g., @(x) x > 1 && x < 2).
%
% OUTPUT:
% - filteredTable: the table with only values meeting all criteria retained in each row.

% Start with a copy of the input table to preserve structure
filteredTable = groupedTable;

% Process each filtering specification
for k = 1:length(criteriaSpecs)
    % Extract variable name and criteria function
    spec = criteriaSpecs{k};
    columnName = spec.VariableName;
    criteriaFunc = spec.CriteriaFunc;

    % Check if the column exists
    if ~ismember(columnName, groupedTable.Properties.VariableNames)
        error('Column "%s" does not exist in the table.', columnName);
    end

    % Process each row of the table
    for i = 1:height(groupedTable)
        % Extract the array data from the specified column for the current row
        targetArray = filteredTable.(columnName){i};

        % Ensure the target array is numeric
        if ~isnumeric(targetArray)
            error('Row %d in column "%s" contains non-numeric data.', i, columnName);
        end

        % Find indices of values meeting the criteria
        validIndices = arrayfun(criteriaFunc, targetArray);

        % Ensure the size of validIndices matches the array
        if length(validIndices) ~= numel(targetArray)
            error('Criteria function returned invalid size for row %d in column "%s".', i, columnName);
        end

        % Iterate through all variables in the row and filter their arrays
        for varIdx = 1:width(groupedTable)
            % Access the current variable's data for this row
            currentData = filteredTable{:, varIdx}{i};

            % Check if the variable is a cell array of arrays and numeric
            if iscell(groupedTable.(groupedTable.Properties.VariableNames{varIdx})) && isnumeric(currentData)
                % Apply filtering cumulatively by retaining only valid indices
                if numel(currentData) == numel(validIndices)
                    filteredTable{:, varIdx}{i} = currentData(validIndices);
                else
                    % Skip filtering if the sizes don't match (possible for unrelated variables)
                    filteredTable{:, varIdx}{i} = [];
                end
            end
        end
    end
end
end

function [stats, statsTable] = performStatisticalAnalysis(controlData, treatedData, varName)
    stats = struct();
    stats.varName = varName;

    % Remove NaNs
    controlData = controlData(~isnan(controlData));
    treatedData = treatedData(~isnan(treatedData));

    % Basic statistics
    stats.control = getDescriptiveStats(controlData);
    stats.treated = getDescriptiveStats(treatedData);

    % Check for constant data
    if all(controlData == controlData(1)) || all(treatedData == treatedData(1))
        stats.testsPerformed = false;
        statsTable = table(); % Create empty table for constant data case
        return;
    end

    stats.testsPerformed = true;

    % Normality test (Kolmogorov-Smirnov)
    [stats.normality.control.h, stats.normality.control.p] = kstest((controlData - mean(controlData)) / std(controlData));
    [stats.normality.treated.h, stats.normality.treated.p] = kstest((treatedData - mean(treatedData)) / std(treatedData));

    % Levene's test for homogeneity of variances
    combinedData = [controlData; treatedData];
    groups = [ones(size(controlData)); 2*ones(size(treatedData))];
    alpha = 0.05; % Significance level
    try
        stats.leveneTest.p = vartestn(combinedData, groups, 'Display', 'off', 'TestType', 'LeveneAbsolute');
        stats.leveneTest.h = stats.leveneTest.p < alpha;
    catch ME
        fprintf('Debug: Error in Levene''s test - %s\n', ME.message);
        stats.leveneTest.h = NaN;
        stats.leveneTest.p = NaN;
    end

    % T-test (assuming unequal variances, two-tailed)
    [stats.tTest.h, stats.tTest.p, ~, stats.tTest.stats] = ttest2(controlData, treatedData, 'Vartype', 'unequal');

    % Mann-Whitney U test
    [stats.mannWhitney.p, stats.mannWhitney.h, stats.mannWhitney.stats] = ranksum(controlData, treatedData);

    % Kolmogorov-Smirnov test
    stats.ksTest = performKSTest(controlData, treatedData);

    % Effect size
    stats.effectSize = calculateEffectSize(controlData, treatedData, 'Cohen');

    % Power analysis
    n1 = length(controlData);
    n2 = length(treatedData);
    stats.power = performPowerAnalysis(stats.effectSize, n1, n2);

    % Bootstrapping
    nBootstrap = 1000;
    [stats.bootstrapCI, stats.bootstrapEffectSizeCI] = performBootstrapping(controlData, treatedData, nBootstrap, 'Cohen');

    % Prepare summary table for export
    statsTable = table( ...
        {'Control'; 'Treated'}, ...
        [stats.control.mean; stats.treated.mean], ...
        [stats.control.std; stats.treated.std], ...
        [stats.normality.control.p; stats.normality.treated.p], ...
        [stats.effectSize; NaN], ...
        [stats.bootstrapCI.mean(1); stats.bootstrapCI.mean(2)], ...
        [stats.power; NaN], ...
        'VariableNames', {'Group', 'Mean', 'SD', 'NormalityPValue', 'EffectSize', 'BootstrappedCI', 'Power'});
end

function plotHistograms(controlData, treatedData, varName, ctrlName, pbmName, stats, globalMin, globalMax, plotConfig, optimalBinCount)
    figure('Name', sprintf('%s: %s vs %s', varName, ctrlName, pbmName));

    % Combine data to determine overall range
    allData = [controlData; treatedData];
    dataMin = min(allData);
    dataMax = max(allData);
    dataRange = dataMax - dataMin;

    % Adjust range based on plotConfig.histRangeAdjustFactor
    adjustedMin = dataMin - (dataRange * (plotConfig.histRangeAdjustFactor - 1) / 2);
    adjustedMax = dataMax + (dataRange * (plotConfig.histRangeAdjustFactor - 1) / 2);

    % Ensure adjusted range doesn't exceed global range
    adjustedMin = max(adjustedMin, globalMin);
    adjustedMax = min(adjustedMax, globalMax);

    % Create bins
    edges = linspace(adjustedMin, adjustedMax, optimalBinCount + 1);

    subplot(1, 2, 1);
    histogram(controlData, edges, 'Normalization', 'probability');
    title(['Control ', varName, ' (', ctrlName, ')']);
    xlabel(varName);
    ylabel('Probability');
    xlim([adjustedMin adjustedMax]);

    subplot(1, 2, 2);
    histogram(treatedData, edges, 'Normalization', 'probability');
    title(['Treated ', varName, ' (', pbmName, ')']);
    xlabel(varName);
    ylabel('Probability');
    xlim([adjustedMin adjustedMax]);

    % Add statistical information using the proper stats structure
    if isfield(stats, 'control') && isfield(stats, 'treated')
        annotation('textbox', [0.1, 0.95, 0.8, 0.05], ...
            'String', sprintf('Mean (Control): %.4f, Mean (Treated): %.4f', ...
            stats.control.mean, stats.treated.mean), ...
            'EdgeColor', 'none', 'HorizontalAlignment', 'center');
    end
end

function plotEffectSizeHeatmap(allResults)
    try
        % Debug: Print initial information
        fprintf('Starting effect size heatmap creation...\n');
        
        % Get unique variables and conditions
        variables = fieldnames(allResults);
        conditions = fieldnames(allResults.(variables{1}));
        
        % Debug: Print dimensions
        fprintf('Number of variables: %d\n', length(variables));
        fprintf('Number of conditions: %d\n', length(conditions));
        
        % Clean variable and condition names for display
        cleanVarNames = cellfun(@(x) strrep(strrep(x, '_', ' '), '{', ''), variables, 'UniformOutput', false);
        cleanCondNames = cellfun(@(x) strrep(x, '_', ' '), conditions, 'UniformOutput', false);
        
        % Create effect size matrix
        effectSizes = zeros(length(variables), length(conditions));
        pValues = zeros(length(variables), length(conditions));
        
        % Fill matrices with effect sizes and p-values
        fprintf('Filling effect size matrix...\n');
        for i = 1:length(variables)
            for j = 1:length(conditions)
                if isfield(allResults.(variables{i}).(conditions{j}), 'effectSize')
                    effectSizes(i,j) = allResults.(variables{i}).(conditions{j}).effectSize;
                    if isfield(allResults.(variables{i}).(conditions{j}), 'tTest')
                        pValues(i,j) = allResults.(variables{i}).(conditions{j}).tTest.p;
                    end
                end
            end
        end
        
        % Debug: Check matrix values
        fprintf('Effect size matrix created. Size: [%d, %d]\n', size(effectSizes));
        fprintf('Range of effect sizes: [%.2f, %.2f]\n', min(effectSizes(:)), max(effectSizes(:)));
        
        % Create figure
        figure('Name', 'Effect Size Analysis', 'Position', [100 100 1200 800]);
        
        % Create cell format strings with significance markers
        fmt = cell(size(effectSizes));
        for i = 1:size(effectSizes,1)
            for j = 1:size(effectSizes,2)
                if pValues(i,j) < 0.001
                    fmt{i,j} = sprintf('%.2f***', effectSizes(i,j));
                elseif pValues(i,j) < 0.01
                    fmt{i,j} = sprintf('%.2f**', effectSizes(i,j));
                elseif pValues(i,j) < 0.05
                    fmt{i,j} = sprintf('%.2f*', effectSizes(i,j));
                else
                    fmt{i,j} = sprintf('%.2f', effectSizes(i,j));
                end
            end
        end
        
        % Create heatmap with all specifications at once
        h = heatmap(cleanCondNames, cleanVarNames, effectSizes, ...
            'ColorMap', jet, ...
            'ColorLimits', [min(effectSizes(:)), max(effectSizes(:))], ...
            'CellLabelFormat', '%0.2f', ...
            'FontSize', 10, ...
            'Title', 'Effect Sizes Across Variables and Conditions', ...
            'XLabel', 'Experimental Conditions', ...
            'YLabel', 'Variables');
            
        % Add note about significance
        annotation('textbox', [0.7, 0.02, 0.3, 0.05], ...
            'String', '* p<0.05, ** p<0.01, *** p<0.001', ...
            'EdgeColor', 'none', ...
            'FitBoxToText', 'on');
            
        fprintf('Heatmap creation completed successfully\n');
        
    catch e
        fprintf('Error in plotEffectSizeHeatmap: %s\n', e.message);
        fprintf('Error occurred in: %s\n', e.stack(1).name);
        fprintf('Line: %d\n', e.stack(1).line);
        rethrow(e);
    end
end

function groupCorr = calculateGroupCorrelations(GroupedTable2, selectedVars, groupIdx)
    try
        fprintf('Calculating correlations for group %d...\n', groupIdx);
        
        numVars = length(selectedVars);
        corrMatrix = zeros(numVars);
        pMatrix = zeros(numVars);
        
        for i = 1:numVars
            for j = 1:numVars
                % Get data
                data1 = GroupedTable2.(selectedVars{i}){groupIdx}(:);
                data2 = GroupedTable2.(selectedVars{j}){groupIdx}(:);
                
                % Remove NaN values
                validIdx = ~isnan(data1) & ~isnan(data2);
                data1 = data1(validIdx);
                data2 = data2(validIdx);
                
                fprintf('Variable pair %d-%d: %d valid data points\n', i, j, sum(validIdx));
                
                % Calculate correlation
                if length(data1) > 1  % Need at least 2 points for correlation
                    [R, P] = corrcoef(data1, data2);
                    if ~isempty(R)
                        corrMatrix(i,j) = R(1,2);
                        pMatrix(i,j) = P(1,2);
                    end
                else
                    corrMatrix(i,j) = NaN;
                    pMatrix(i,j) = NaN;
                end
            end
        end
        
        groupCorr.corrMatrix = corrMatrix;
        groupCorr.pMatrix = pMatrix;
        
    catch e
        fprintf('\nError in calculateGroupCorrelations:\n');
        fprintf('Message: %s\n', e.message);
        fprintf('Line: %d\n', e.line);
        rethrow(e);
    end
end


function plotCorrelationMatrices(GroupedTable2, selectedVars, expPairs)
    try
        fprintf('\nStarting correlation matrix analysis...\n');
        fprintf('Variables selected: %d\n', length(selectedVars));
        fprintf('Experiment pairs: %d\n', size(expPairs, 1));
        
        % For each experimental pair
        for pairIdx = 1:size(expPairs, 1)
            ctrlIdx = expPairs(pairIdx, 1);
            pbmIdx = expPairs(pairIdx, 2);
            
            % Get condition names
            ctrlName = GroupedTable2.Row{ctrlIdx};
            pbmName = GroupedTable2.Row{pbmIdx};
            
            fprintf('\nProcessing pair %d: %s vs %s\n', pairIdx, ctrlName, pbmName);
            
            % Calculate correlations
            fprintf('Calculating control group correlations...\n');
            ctrlCorr = calculateGroupCorrelations(GroupedTable2, selectedVars, ctrlIdx);
            
            fprintf('Calculating PBM group correlations...\n');
            pbmCorr = calculateGroupCorrelations(GroupedTable2, selectedVars, pbmIdx);
            
            % Create figure
            fprintf('Creating figure for correlation matrices...\n');
            fig = figure('Name', sprintf('Parameter Correlations: %s vs %s', ctrlName, pbmName), ...
                'Position', [100 100 1200 600]);
            
            % Plot matrices
            subplot(1,2,1);
            plotSingleCorrelationMatrix(ctrlCorr.corrMatrix, ctrlCorr.pMatrix, ...
                selectedVars, sprintf('Control (%s)', ctrlName));
            
            subplot(1,2,2);
            plotSingleCorrelationMatrix(pbmCorr.corrMatrix, pbmCorr.pMatrix, ...
                selectedVars, sprintf('PBM (%s)', pbmName));
            
            % Add significance legend
            annotation('textbox', [0.35, 0.02, 0.3, 0.05], ...
                'String', '* p<0.05, ** p<0.01, *** p<0.001', ...
                'EdgeColor', 'none', ...
                'HorizontalAlignment', 'center', ...
                'FitBoxToText', 'on');
        end
        
    catch e
        fprintf('\nError in plotCorrelationMatrices:\n');
        fprintf('Message: %s\n', e.message);
        fprintf('Stack trace:\n');
        for k = 1:length(e.stack)
            fprintf('Function: %s, Line: %d\n', e.stack(k).name, e.stack(k).line);
        end
        rethrow(e);
    end
end

function plotSingleCorrelationMatrix(corrMatrix, pMatrix, varNames, titleStr)
    try
        fprintf('Creating single correlation matrix...\n');
        
        % Clean variable names
        cleanVarNames = cellfun(@(x) strrep(strrep(strrep(x, '_', ' '), '{', '('), '}', ')'), ...
            varNames, 'UniformOutput', false);
        
        fprintf('Matrix size: [%d, %d]\n', size(corrMatrix));
        fprintf('Value range: [%.2f, %.2f]\n', min(corrMatrix(:)), max(corrMatrix(:)));
        
        % Create cell labels with significance markers
        cellLabels = cell(size(corrMatrix));
        for i = 1:size(corrMatrix,1)
            for j = 1:size(corrMatrix,2)
                sig = '';
                if pMatrix(i,j) < 0.001
                    sig = '***';
                elseif pMatrix(i,j) < 0.01
                    sig = '**';
                elseif pMatrix(i,j) < 0.05
                    sig = '*';
                end
                cellLabels{i,j} = sprintf('%.2f%s', corrMatrix(i,j), sig);
            end
        end
        
        % Create heatmap with built-in labels
        h = heatmap(cleanVarNames, cleanVarNames, corrMatrix, ...
            'ColorMap', parula, ...
            'ColorLimits', [-1 1], ...
            'FontSize', 10, ...
            'CellLabelFormat', '%.2f');
        
        % Set title
        title({titleStr, 'Correlation Coefficient (r)'});
        
        fprintf('Correlation matrix created successfully\n');
        
    catch e
        fprintf('\nError in plotSingleCorrelationMatrix:\n');
        fprintf('Message: %s\n', e.message);
        fprintf('Stack trace:\n');
        for k = 1:length(e.stack)
            fprintf('Function: %s, Line: %d\n', e.stack(k).name, e.stack(k).line);
        end
        rethrow(e);
    end
end


function [matrix1_norm, matrix2_norm, normParams] = normalizeClusterData(matrix1, matrix2)
    % Combine matrices for consistent normalization
    combined = [matrix1; matrix2];
    
    % Calculate normalization parameters
    normParams.mean = mean(combined);
    normParams.std = std(combined);
    
    % Normalize both matrices using same parameters
    matrix1_norm = (matrix1 - normParams.mean) ./ normParams.std;
    matrix2_norm = (matrix2 - normParams.mean) ./ normParams.std;
    
    fprintf('Data normalized. Range - Control: [%.2f, %.2f], Treated: [%.2f, %.2f]\n', ...
        min(matrix1_norm(:)), max(matrix1_norm(:)), ...
        min(matrix2_norm(:)), max(matrix2_norm(:)));
end


function [optK, bic] = findOptimalGMMComponents(data, maxK)
    try
        fprintf('\nFinding optimal number of components...\n');
        fprintf('Data size: [%d, %d]\n', size(data, 1), size(data, 2));
        fprintf('Testing up to %d components\n', maxK);
        
        bic = zeros(maxK, 1);
        options = statset('MaxIter', 1000, 'TolFun', 1e-6);
        
        for k = 1:maxK
            fprintf('Testing %d components...\n', k);
            try
                gm = fitgmdist(data, k, 'RegularizationValue', 0.01, ...
                    'Options', options, 'Replicates', 5);
                bic(k) = gm.BIC;
                fprintf('BIC for %d components: %.2f\n', k, bic(k));
            catch e
                fprintf('Warning: Failed to fit %d components\n', k);
                bic(k) = Inf;
            end
        end
        
        [~, optK] = min(bic);
        fprintf('Optimal number of components: %d\n', optK);
        
    catch e
        fprintf('\nError in findOptimalGMMComponents:\n');
        fprintf('Message: %s\n', e.message);
        fprintf('Stack trace:\n');
        for k = 1:length(e.stack)
            fprintf('Function: %s, Line: %d\n', e.stack(k).name, e.stack(k).line);
        end
        rethrow(e);
    end
end


function clusterResults = performClusterAnalysis(allData, selectedVars, expPairs, GroupedTable, plotConfig)
    try
        fprintf('\nInitializing cluster analysis...\n');
        
        % Let user select variables for clustering visualization
        [clusterVars, varIndices] = selectClusteringVariables(selectedVars);
        if isempty(clusterVars)
            error('No variables selected for clustering visualization');
        end
        
        fprintf('Selected variables for clustering:\n');
        for i = 1:length(clusterVars)
            fprintf('  %d. %s\n', i, clusterVars{i});
        end
        
        % Initialize results structure
        clusterResults = struct();
        
        % Process each experimental pair
        for pairIdx = 1:size(expPairs, 1)
            % Extract and process data for current pair
            [clusterResults, pairResults] = processExperimentPair(allData, clusterVars, varIndices, ...
                expPairs(pairIdx,:), GroupedTable, pairIdx);
                
            % Visualize and analyze clusters
            visualizeEnhancedClusters(pairResults);
            displayClusterAnalysis(pairResults);
        end
        
    catch e
        handleError(e, 'performClusterAnalysis');
    end
end

function [clusterVars, varIndices] = selectClusteringVariables(selectedVars)
    try
        [varIndices, ok] = listdlg('PromptString', ...
            {'Select 2-3 variables for cluster visualization:', ...
             'Hold Ctrl to select multiple variables'}, ...
            'ListString', selectedVars, ...
            'SelectionMode', 'multiple', ...
            'ListSize', [300 200]);
        
        if ~ok || length(varIndices) < 2 || length(varIndices) > 3
            error('Please select 2-3 variables for clustering visualization');
        end
        
        clusterVars = selectedVars(varIndices);
        
    catch e
        handleError(e, 'selectClusteringVariables');
    end
end

function visualizeEnhancedClusters(results)
    try
        fprintf('\nCreating enhanced cluster visualization...\n');
        
        % Define distinct colors for better visibility
        distinctColors = [
            0.8500 0.3250 0.0980;  % Orange
            0.0000 0.4470 0.7410;  % Blue
            0.4660 0.6740 0.1880;  % Green
            0.4940 0.1840 0.5560;  % Purple
            0.9290 0.6940 0.1250   % Yellow
        ];
        
        figure('Position', [100 100 1200 600]);
        
        % Create subplots based on data dimensionality
        if size(results.controlMatrix, 2) == 2
            createCluster2DPlot(results, distinctColors);
        else
            createCluster3DPlot(results, distinctColors);
        end
        
        % Add cluster quality information
        addClusterQualityInfo(results);
        
    catch e
        handleError(e, 'visualizeEnhancedClusters');
    end
end

function addClusterQualityInfo(results)
    % Calculate quality metrics
    silh_ctrl = mean(silhouette(results.controlMatrix, results.controlClusters));
    silh_treat = mean(silhouette(results.treatedMatrix, results.treatedClusters));
    
    % Add text box with quality metrics
    annotation('textbox', [0.15 0.02 0.7 0.05], ...
        'String', sprintf(['Cluster Quality Metrics:\n', ...
                          'Control - Silhouette: %.3f\n', ...
                          'Treated - Silhouette: %.3f'], ...
                          silh_ctrl, silh_treat), ...
        'EdgeColor', 'none', ...
        'HorizontalAlignment', 'center');
end

function displayClusterAnalysis(results)
    fprintf('\nCluster Analysis Results:\n');
    fprintf('===========================\n');
    
    % Display control group analysis
    fprintf('\nControl Group (%s):\n', results.controlName);
    for i = 1:length(unique(results.controlClusters))
        cluster = results.controlStats.(['cluster' num2str(i)]);
        fprintf('\nCluster %d:\n', i);
        fprintf('  Size: %d cells (%.1f%%)\n', cluster.size, cluster.percentage);
        fprintf('  Mean values:\n');
        for v = 1:length(results.variables)
            fprintf('    %s: %.3f ± %.3f\n', ...
                results.variables{v}, cluster.mean(v), cluster.std(v));
        end
    end
    
    % Similar for treated group...
end

function handleError(e, functionName)
    fprintf('\nError in %s:\n', functionName);
    fprintf('Message: %s\n', e.message);
    fprintf('Stack trace:\n');
    for k = 1:length(e.stack)
        fprintf('Function: %s, Line: %d\n', e.stack(k).name, e.stack(k).line);
    end
    rethrow(e);
end

function [clusterResults, pairResults] = processExperimentPair(allData, clusterVars, varIndices, ...
    expPair, GroupedTable, pairIdx)
    try
        fprintf('\nProcessing experiment pair %d...\n', pairIdx);
        
        % Extract indices for control and treated groups
        ctrlIdx = expPair(1);
        pbmIdx = expPair(2);
        
        % Get experiment names
        ctrlName = GroupedTable.Row{ctrlIdx};
        pbmName = GroupedTable.Row{pbmIdx};
        fprintf('Analyzing: %s vs %s\n', ctrlName, pbmName);
        
        % Prepare data matrices for selected variables
        [controlMatrix, treatedMatrix] = prepareClusterData(allData, varIndices, ctrlIdx, pbmIdx);
        
        % Normalize data
        [controlMatrix_norm, treatedMatrix_norm, normParams] = normalizeClusterData(controlMatrix, treatedMatrix);
        
        % Determine optimal number of components
        maxComponents = 5;
        [optK_ctrl, bic_ctrl] = findOptimalGMMComponents(controlMatrix_norm, maxComponents);
        [optK_treated, bic_treated] = findOptimalGMMComponents(treatedMatrix_norm, maxComponents);
        
        fprintf('Optimal components - Control: %d, Treated: %d\n', optK_ctrl, optK_treated);
        
        % Fit GMM models with improved parameters
        options = statset('MaxIter', 1000, 'TolFun', 1e-6);
        gm_ctrl = fitgmdist(controlMatrix_norm, optK_ctrl, 'RegularizationValue', 0.01, ...
            'Options', options, 'Replicates', 5);
        gm_treated = fitgmdist(treatedMatrix_norm, optK_treated, 'RegularizationValue', 0.01, ...
            'Options', options, 'Replicates', 5);
        
        % Get cluster assignments and probabilities
        [controlIdx, controlProbs] = cluster(gm_ctrl, controlMatrix_norm);
        [treatedIdx, treatedProbs] = cluster(gm_treated, treatedMatrix_norm);
        
        % Calculate cluster quality metrics
        clusterMetrics = calculateClusterMetrics(controlMatrix_norm, treatedMatrix_norm, ...
            controlIdx, treatedIdx);
        
        % Store results
        pairKey = matlab.lang.makeValidName([ctrlName '_vs_' pbmName]);
        pairResults = struct();
        pairResults.controlGMM = gm_ctrl;
        pairResults.treatedGMM = gm_treated;
        pairResults.controlMatrix = controlMatrix;
        pairResults.treatedMatrix = treatedMatrix;
        pairResults.controlMatrix_norm = controlMatrix_norm;
        pairResults.treatedMatrix_norm = treatedMatrix_norm;
        pairResults.controlClusters = controlIdx;
        pairResults.treatedClusters = treatedIdx;
        pairResults.controlProbs = controlProbs;
        pairResults.treatedProbs = treatedProbs;
        pairResults.variables = clusterVars;
        pairResults.controlName = ctrlName;
        pairResults.treatedName = pbmName;
        pairResults.normParams = normParams;
        pairResults.clusterMetrics = clusterMetrics;
        
        % Calculate detailed statistics
        pairResults.controlStats = calculateDetailedStats(controlMatrix, controlIdx, clusterVars);
        pairResults.treatedStats = calculateDetailedStats(treatedMatrix, treatedIdx, clusterVars);
        
        % Store in main results structure
        clusterResults.(pairKey) = pairResults;
        
        fprintf('Experiment pair processing completed successfully\n');
        
    catch e
        handleError(e, 'processExperimentPair');
    end
end

function metrics = calculateClusterMetrics(controlMatrix, treatedMatrix, controlIdx, treatedIdx)
    try
        fprintf('Calculating cluster quality metrics...\n');
        
        metrics = struct();
        
        % Silhouette scores
        metrics.silhouette_ctrl = mean(silhouette(controlMatrix, controlIdx));
        metrics.silhouette_treated = mean(silhouette(treatedMatrix, treatedIdx));
        
        % Davies-Bouldin index
        metrics.davies_bouldin_ctrl = evalclusters(controlMatrix, controlIdx, 'DaviesBouldin').CriterionValues;
        metrics.davies_bouldin_treated = evalclusters(treatedMatrix, treatedIdx, 'DaviesBouldin').CriterionValues;
        
        fprintf('Cluster metrics calculated successfully\n');
        
    catch e
        handleError(e, 'calculateClusterMetrics');
    end
end

function stats = calculateDetailedStats(data, clusterIdx, varNames)
    try
        fprintf('Calculating detailed cluster statistics...\n');
        
        uniqueClusters = unique(clusterIdx);
        stats = struct();
        
        for k = 1:length(uniqueClusters)
            clusterData = data(clusterIdx == uniqueClusters(k), :);
            
            % Basic statistics
            stats.(['cluster' num2str(k)]) = struct(...
                'size', size(clusterData, 1), ...
                'percentage', 100 * size(clusterData, 1) / size(data, 1), ...
                'mean', mean(clusterData), ...
                'std', std(clusterData), ...
                'median', median(clusterData), ...
                'iqr', iqr(clusterData), ...
                'varNames', {varNames});
        end
        
        fprintf('Detailed statistics calculated for %d clusters\n', length(uniqueClusters));
        
    catch e
        handleError(e, 'calculateDetailedStats');
    end
end

function [controlMatrix, treatedMatrix] = prepareClusterData(allData, varIndices, ctrlIdx, pbmIdx)
    try
        fprintf('Preparing data matrices for clustering...\n');
        fprintf('Number of variables: %d\n', length(varIndices));
        
        controlMatrix = [];
        treatedMatrix = [];
        
        % Extract data for selected variables
        for i = 1:length(varIndices)
            varIdx = varIndices(i);
            fprintf('Processing variable %d/%d\n', i, length(varIndices));
            
            % Extract and verify data
            controlData = allData{varIdx}{ctrlIdx};
            treatedData = allData{varIdx}{pbmIdx};
            
            if isempty(controlData) || isempty(treatedData)
                error('Empty data found for variable index %d', varIdx);
            end
            
            % Append to matrices
            controlMatrix = [controlMatrix, controlData];
            treatedMatrix = [treatedMatrix, treatedData];
        end
        
        % Remove NaN rows
        fprintf('\nCleaning control matrix...\n');
        validControlRows = ~any(isnan(controlMatrix), 2);
        controlMatrix = controlMatrix(validControlRows, :);
        
        fprintf('\nCleaning treated matrix...\n');
        validTreatedRows = ~any(isnan(treatedMatrix), 2);
        treatedMatrix = treatedMatrix(validTreatedRows, :);
        
        % Report final sizes
        fprintf('\nFinal matrix sizes:\n');
        fprintf('Control: [%d, %d]\n', size(controlMatrix));
        fprintf('Treated: [%d, %d]\n', size(treatedMatrix));
        
        % Verify we have enough data for clustering
        if size(controlMatrix, 1) < 3 || size(treatedMatrix, 1) < 3
            error('Insufficient data points after NaN removal');
        end
        
    catch e
        handleError(e, 'prepareClusterData');
        rethrow(e);
    end
end


function createCluster2DPlot(results, colors)
    try
        fprintf('Creating 2D cluster plots...\n');
        
        % Control plot
        subplot(1,2,1);
        plotSingleClusterGroup(results.controlMatrix, results.controlClusters, ...
            results.variables, results.controlName, colors, 'Control Group');
        addClusterStatsToPlot(results.controlStats, 'northwest');
        
        % Treated plot
        subplot(1,2,2);
        plotSingleClusterGroup(results.treatedMatrix, results.treatedClusters, ...
            results.variables, results.treatedName, colors, 'Treated Group');
        addClusterStatsToPlot(results.treatedStats, 'northwest');
        
        % Add quality metrics
        addQualityMetricsToPlot(results.clusterMetrics);
        
        fprintf('2D cluster plots created successfully\n');
        
    catch e
        fprintf('Error in createCluster2DPlot: %s\n', e.message);
        rethrow(e);
    end
end

function plotSingleClusterGroup(data, clusterIndices, varNames, groupName, colors, titleText)
    try
        uniqueClusters = unique(clusterIndices);
        
        % Plot each cluster
        for i = 1:length(uniqueClusters)
            cluster_idx = clusterIndices == uniqueClusters(i);
            scatter(data(cluster_idx,1), data(cluster_idx,2), ...
                100, colors(i,:), 'filled', 'MarkerFaceAlpha', 0.7, ...
                'DisplayName', sprintf('Cluster %d', i));
            hold on;
        end
        
        % Add labels and formatting
        xlabel(varNames{1}, 'FontWeight', 'bold');
        ylabel(varNames{2}, 'FontWeight', 'bold');
        title({titleText, groupName}, 'FontWeight', 'bold');
        grid on;
        legend('show', 'Location', 'best');
        
    catch e
        fprintf('Error in plotSingleClusterGroup: %s\n', e.message);
        rethrow(e);
    end
end

function addClusterStatsToPlot(stats, position)
    try
        % Calculate text box position
        pos = getTextBoxPosition(position);
        
        % Create statistics text
        txtStr = createClusterStatsText(stats);
        
        % Add text box with statistics
        annotation('textbox', pos, ...
            'String', txtStr, ...
            'FitBoxToText', 'on', ...
            'BackgroundColor', [1 1 1 0.8], ...
            'EdgeColor', [0.7 0.7 0.7], ...
            'FontSize', 8);
        
    catch e
        fprintf('Error in addClusterStatsToPlot: %s\n', e.message);
        rethrow(e);
    end
end

function txtStr = createClusterStatsText(stats)
    txtStr = {};
    fields = fieldnames(stats);
    
    for i = 1:length(fields)
        cluster = stats.(fields{i});
        txtStr{end+1} = sprintf('Cluster %d:', i);
        txtStr{end+1} = sprintf('  Size: %d (%.1f%%)', ...
            cluster.size, cluster.percentage);
        
        % Add variable-specific statistics
        for j = 1:length(cluster.varNames)
            txtStr{end+1} = sprintf('  %s:\n    Mean ± SD: %.3f ± %.3f\n    Median: %.3f', ...
                cluster.varNames{j}, cluster.mean(j), ...
                cluster.std(j), cluster.median(j));
        end
        txtStr{end+1} = ''; % Add space between clusters
    end
end