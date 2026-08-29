%% MitoStats.m
% Statistical analysis and visualization for mitochondrial data
% Compares Control vs PBM groups with comprehensive statistics
% Now with parameter-specific outlier detection using quantile method

clear all;
close all;
clc;

%% Configuration
inputFile = 'Grouped_CellNetworkTable.mat';
outputDir = 'MitoStats_Results';
alpha = 0.05;  % Significance level for statistical tests
removeOutliers = true;  % Flag to enable/disable outlier removal
outlierThreshold = 1.5; % IQR multiplier for outlier detection (standard is 1.5)

% Create output directory if it doesn't exist
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

% Set figure defaults
set(0, 'DefaultFigureColor', 'w');
set(0, 'DefaultAxesFontSize', 12);
set(0, 'DefaultTextFontSize', 12);
set(0, 'DefaultLineLineWidth', 2);

%% Load Data
try
    data = load(inputFile);
    % Find the grouped table variable
    fields = fieldnames(data);
    groupedTable = [];
    
    % Try to find the groupedTable variable
    for i = 1:length(fields)
        if istable(data.(fields{i}))
            if height(data.(fields{i})) == 2  % Assuming 2 groups: Control and PBM
                groupedTable = data.(fields{i});
                fprintf('Found grouped table: %s\n', fields{i});
                break;
            end
        end
    end
    
    if isempty(groupedTable)
        error('Could not find a suitable grouped table in the data');
    end
catch err
    error('Error loading data: %s', err.message);
end

%% Prepare Data Structure
% Get row names (group names)
groupNames = groupedTable.Properties.RowNames;
numGroups = length(groupNames);

% Check if we have Control and PBM groups
hasControl = any(contains(lower(groupNames), 'control'));
hasPBM = any(contains(lower(groupNames), 'pbm'));

if ~(hasControl && hasPBM)
    error('Expected both Control and PBM groups in the data');
end

% Find indices for Control and PBM
controlIdx = find(contains(lower(groupNames), 'control'));
pbmIdx = find(contains(lower(groupNames), 'pbm'));

% Initialize stats structure
stats = struct();

%% Utility Functions

% Function for Parameter-Specific Outlier Detection and Removal using Quantile Method
function [cleanedData, numOutliersRemoved, outlierIndices] = removeOutliersQuantile(data, threshold)
    % Remove NaN values first
    validData = data(~isnan(data));
    
    % If we have too few data points, don't attempt outlier removal
    if length(validData) < 4
        cleanedData = data;
        numOutliersRemoved = 0;
        outlierIndices = [];
        return;
    end
    
    % Calculate quartiles
    q1 = quantile(validData, 0.25);
    q3 = quantile(validData, 0.75);
    iqr = q3 - q1;
    
    % Determine outlier bounds
    lowerBound = q1 - threshold * iqr;
    upperBound = q3 + threshold * iqr;
    
    % Find outliers in the original data (including NaN positions)
    outlierIndices = find(~isnan(data) & (data < lowerBound | data > upperBound));
    numOutliersRemoved = length(outlierIndices);
    
    % Create cleaned data by replacing outliers with NaN
    cleanedData = data;
    cleanedData(outlierIndices) = NaN;
end

% Function to pad an array with NaN values to reach the desired length
function paddedArray = padArray(array, desiredLength)
    % Pad an array with NaN values to reach the desired length
    paddedArray = [array(:); NaN(desiredLength - length(array), 1)];
end

%% Process Each Variable
% Get all variables from the table
allVars = groupedTable.Properties.VariableNames;

% Use all variables in the table
varsToAnalyze = allVars;

fprintf('Analyzing %d variables...\n', length(varsToAnalyze));

% Create table to hold all stats
statsTable = table();
% Create outlier summary table
outlierSummaryTable = table('Size', [0, 4], 'VariableTypes', {'string', 'double', 'double', 'double'}, ...
                           'VariableNames', {'Variable', 'OutliersControl', 'OutliersPBM', 'TotalOutliers'});

for v = 1:length(varsToAnalyze)
    varName = varsToAnalyze{v};
    fprintf('\n==========================================================\n');
    fprintf('Processing variable: %s\n', varName);
    fprintf('==========================================================\n');
    
    % Check if variable contains cell arrays with numeric data
    if ~iscell(groupedTable{controlIdx, varName}) || ~iscell(groupedTable{pbmIdx, varName})
        warning('Skipping variable %s as it does not contain cell arrays with data', varName);
        continue;
    end
    
    % Check if the cells contain numeric data
    if ~isnumeric(groupedTable{controlIdx, varName}{1}) || ~isnumeric(groupedTable{pbmIdx, varName}{1})
        warning('Skipping variable %s as it does not contain numeric data', varName);
        continue;
    end
    
    % Get data for control and PBM groups
    controlData = groupedTable{controlIdx, varName}{1};
    pbmData = groupedTable{pbmIdx, varName}{1};
    
    % Apply parameter-specific outlier removal using quantile method if enabled
    outlierControlCount = 0;
    outlierPBMCount = 0;
    
    if removeOutliers
        fprintf('Performing parameter-specific outlier detection for %s using quantile method (threshold = %.1f)\n', varName, outlierThreshold);
        
        % Remove outliers from control data
        [controlData, outlierControlCount, outlierControlIndices] = removeOutliersQuantile(controlData, outlierThreshold);
        if outlierControlCount > 0
            fprintf('Removed %d outliers from Control group\n', outlierControlCount);
            fprintf('Outlier indices in Control: ');
            fprintf('%d ', outlierControlIndices);
            fprintf('\n');
        end
        
        % Remove outliers from PBM data
        [pbmData, outlierPBMCount, outlierPBMIndices] = removeOutliersQuantile(pbmData, outlierThreshold);
        if outlierPBMCount > 0
            fprintf('Removed %d outliers from PBM group\n', outlierPBMCount);
            fprintf('Outlier indices in PBM: ');
            fprintf('%d ', outlierPBMIndices);
            fprintf('\n');
        end
        
        % Add to outlier summary table
        outlierSummaryTable = [outlierSummaryTable; {varName, outlierControlCount, outlierPBMCount, outlierControlCount + outlierPBMCount}];
    end
    
    % Ensure both arrays have the same length (pad the shorter one with NaNs)
    maxLength = max(length(controlData), length(pbmData));
    if length(controlData) < maxLength
        controlData = padArray(controlData, maxLength);
        fprintf('Padded Control data to %d values\n', maxLength);
    end
    if length(pbmData) < maxLength
        pbmData = padArray(pbmData, maxLength);
        fprintf('Padded PBM data to %d values\n', maxLength);
    end
    
    % Calculate basic statistics (using cleaned data)
    stats.(varName).controlMean = mean(controlData, 'omitnan');
    stats.(varName).controlSD = std(controlData, 'omitnan');
    stats.(varName).controlSEM = std(controlData, 'omitnan')/sqrt(sum(~isnan(controlData)));
    stats.(varName).controlN = sum(~isnan(controlData));
    
    stats.(varName).pbmMean = mean(pbmData, 'omitnan');
    stats.(varName).pbmSD = std(pbmData, 'omitnan');
    stats.(varName).pbmSEM = std(pbmData, 'omitnan')/sqrt(sum(~isnan(pbmData)));
    stats.(varName).pbmN = sum(~isnan(pbmData));
    
    % Store outlier information
    stats.(varName).outlierControlCount = outlierControlCount;
    stats.(varName).outlierPBMCount = outlierPBMCount;
    stats.(varName).totalOutliers = outlierControlCount + outlierPBMCount;
    
    % Calculate absolute and percent changes
    stats.(varName).absoluteChange = stats.(varName).pbmMean - stats.(varName).controlMean;
    stats.(varName).percentChange = (stats.(varName).absoluteChange / stats.(varName).controlMean) * 100;
    
    % Output basic statistics for debugging and verification
    fprintf('\nBasic Statistics for %s:\n', varName);
    fprintf('Control Group: Mean = %.4f, SD = %.4f, SEM = %.4f, n = %d\n',... 
           stats.(varName).controlMean, stats.(varName).controlSD, ...
           stats.(varName).controlSEM, stats.(varName).controlN);
    fprintf('PBM Group:    Mean = %.4f, SD = %.4f, SEM = %.4f, n = %d\n', ...
           stats.(varName).pbmMean, stats.(varName).pbmSD, ...
           stats.(varName).pbmSEM, stats.(varName).pbmN);
    fprintf('Absolute Change: %.4f, Percent Change: %.2f%%\n', ...
           stats.(varName).absoluteChange, stats.(varName).percentChange);
    
    % Calculate effect size (Cohen's d)
    % Pooled standard deviation
    n1 = stats.(varName).controlN;
    n2 = stats.(varName).pbmN;
    s1 = stats.(varName).controlSD;
    s2 = stats.(varName).pbmSD;
    
    % Pooled SD
    pooledSD = sqrt(((n1-1)*s1^2 + (n2-1)*s2^2) / (n1+n2-2));
    
    % Effect size
    stats.(varName).effectSize = abs(stats.(varName).pbmMean - stats.(varName).controlMean) / pooledSD;
    fprintf('Effect Size (Cohen''s d): %.4f\n', stats.(varName).effectSize);
    
    % Statistical tests
    % First check for normality using Shapiro-Wilk test
    fprintf('\nNormality Testing:\n');
    try
        % Remove NaN values for normality testing
        controlDataNoNaN = controlData(~isnan(controlData));
        pbmDataNoNaN = pbmData(~isnan(pbmData));
        
        [~, pControl] = swtest(controlDataNoNaN, alpha);
        [~, pPBM] = swtest(pbmDataNoNaN, alpha);
        stats.(varName).controlIsNormal = pControl > alpha;
        stats.(varName).pbmIsNormal = pPBM > alpha;
        stats.(varName).isNormallyDistributed = (pControl > alpha) && (pPBM > alpha);
        
        fprintf('  Control: p = %.4f (Normal: %s)\n', pControl, string(stats.(varName).controlIsNormal));
        fprintf('  PBM:     p = %.4f (Normal: %s)\n', pPBM, string(stats.(varName).pbmIsNormal));
        fprintf('  Combined Assessment: Data is normally distributed: %s\n', string(stats.(varName).isNormallyDistributed));
    catch
        % If Shapiro-Wilk is not available, use Lilliefors test
        try
            [~, pControl] = lillietest(controlDataNoNaN);
            [~, pPBM] = lillietest(pbmDataNoNaN);
            stats.(varName).controlIsNormal = pControl > alpha;
            stats.(varName).pbmIsNormal = pPBM > alpha;
            stats.(varName).isNormallyDistributed = (pControl > alpha) && (pPBM > alpha);
            
            fprintf('  (Using Lilliefors test instead of Shapiro-Wilk)\n');
            fprintf('  Control: p = %.4f (Normal: %s)\n', pControl, string(stats.(varName).controlIsNormal));
            fprintf('  PBM:     p = %.4f (Normal: %s)\n', pPBM, string(stats.(varName).pbmIsNormal));
            fprintf('  Combined Assessment: Data is normally distributed: %s\n', string(stats.(varName).isNormallyDistributed));
        catch
            % Default to assuming normality if tests fail
            warning('Could not perform normality test for %s, assuming normality', varName);
            stats.(varName).isNormallyDistributed = true;
            fprintf('  Warning: Could not perform normality test, assuming normal distribution\n');
        end
    end
    
    % Test for homogeneity of variances (Levene's test)
    fprintf('\nHomogeneity of Variances Testing (Levene''s test):\n');
    try
        % Remove NaN values and prepare data for Levene's test
        controlDataNoNaN = controlData(~isnan(controlData));
        pbmDataNoNaN = pbmData(~isnan(pbmData));
        combinedData = [controlDataNoNaN; pbmDataNoNaN];
        groups = [ones(size(controlDataNoNaN)); 2*ones(size(pbmDataNoNaN))];
        
        leveneP = vartestn(combinedData, groups, 'Display', 'off');
        stats.(varName).homogeneousVariances = leveneP > alpha;
        
        fprintf('  Levene''s test p-value: %.4f\n', leveneP);
        fprintf('  Variances are homogeneous: %s\n', string(stats.(varName).homogeneousVariances));
    catch
        warning('Could not perform Levene''s test for %s, assuming homogeneous variances', varName);
        stats.(varName).homogeneousVariances = true;
        fprintf('  Warning: Could not perform Levene''s test, assuming homogeneous variances\n');
    end
    
    % Perform appropriate statistical test based on normality and variance homogeneity
    fprintf('\nStatistical Significance Testing:\n');
    if stats.(varName).isNormallyDistributed
        if stats.(varName).homogeneousVariances
            % Use standard t-test for normally distributed data with equal variances
            [~, stats.(varName).pValue, ~, tStats] = ttest2(controlData, pbmData, 'Vartype', 'equal');
            stats.(varName).testUsed = 'Student''s t-test (equal variances)';
            stats.(varName).testStat = tStats.tstat;
            stats.(varName).df = tStats.df;
            
            fprintf('  Using Student''s t-test with equal variances\n');
            fprintf('  t-statistic: %.4f, degrees of freedom: %.1f\n', tStats.tstat, tStats.df);
        else
            % Use Welch's t-test for normally distributed data with unequal variances
            [~, stats.(varName).pValue, ~, tStats] = ttest2(controlData, pbmData, 'Vartype', 'unequal');
            stats.(varName).testUsed = 'Welch''s t-test (unequal variances)';
            stats.(varName).testStat = tStats.tstat;
            stats.(varName).df = tStats.df;
            
            fprintf('  Using Welch''s t-test with unequal variances\n');
            fprintf('  t-statistic: %.4f, degrees of freedom: %.1f\n', tStats.tstat, tStats.df);
        end
    else
        % Use Mann-Whitney U test (Wilcoxon rank sum) for non-normal data
        [stats.(varName).pValue, ~, wStats] = ranksum(controlData, pbmData);
        stats.(varName).testUsed = 'Mann-Whitney U test';
        stats.(varName).testStat = wStats.ranksum;
        % No df for Mann-Whitney
        stats.(varName).df = NaN;
        
        fprintf('  Using Mann-Whitney U test (non-parametric)\n');
        fprintf('  Rank sum: %.1f\n', wStats.ranksum);
    end
    
    % Determine significance
    stats.(varName).isSignificant = stats.(varName).pValue < alpha;
    
    fprintf('  p-value: %.4f\n', stats.(varName).pValue);
    if stats.(varName).pValue < 0.001
        fprintf('  Significance: p < 0.001 (***)\n');
    elseif stats.(varName).pValue < 0.01
        fprintf('  Significance: p < 0.01 (**)\n');
    elseif stats.(varName).pValue < 0.05
        fprintf('  Significance: p < 0.05 (*)\n');
    else
        fprintf('  Not significant (p > 0.05)\n');
    end
    
    % Power analysis
    fprintf('\nPower Analysis:\n');
    % Calculate observed power - using more compatible methods
    if stats.(varName).isNormallyDistributed
        % For t-test - use a simplified approximation
        try
            % Cohen's method for power approximation
            dz = stats.(varName).effectSize;
            df = n1 + n2 - 2;
            critT = tinv(1-alpha/2, df);
            ncp = dz * sqrt((n1*n2)/(n1+n2));
            
            % Calculate power using basic approximation
            beta = 0.8 * (1 - 0.5 * exp(-0.5 * ncp * ncp));
            stats.(varName).power = min(max(beta, 0), 0.95); 
        catch
            % Very simple approximation if the above fails
            if stats.(varName).effectSize < 0.2
                stats.(varName).power = 0.1;
            elseif stats.(varName).effectSize < 0.5
                stats.(varName).power = 0.3;
            elseif stats.(varName).effectSize < 0.8
                stats.(varName).power = 0.6;
            else
                stats.(varName).power = 0.8;
            end
        end
    else
        % Alternative power calculation for non-parametric tests
        try
            % Simple approximation for non-parametric tests
            effectSizeAdj = stats.(varName).effectSize * 0.95;
            if effectSizeAdj < 0.2
                stats.(varName).power = 0.1;
            elseif effectSizeAdj < 0.5
                stats.(varName).power = 0.25;
            elseif effectSizeAdj < 0.8
                stats.(varName).power = 0.5;
            else
                stats.(varName).power = 0.7;
            end
        catch
            % Fallback power value
            stats.(varName).power = 0.5;
        end
    end
    
    fprintf('  Observed Power: %.4f\n', stats.(varName).power);
    if stats.(varName).power < 0.8
        fprintf('  Warning: Power is below the recommended threshold of 0.8\n');
    end
    
    % Calculate sample size needed for 80% power
    try
        if stats.(varName).isNormallyDistributed
            % For t-test - conventional approximation
            stats.(varName).sampleSizeNeeded = ceil(2 * ((2.8 / stats.(varName).effectSize)^2));
        else
            % For non-parametric (assuming ~15% efficiency loss)
            adjustedEffectSize = stats.(varName).effectSize * 0.85;
            stats.(varName).sampleSizeNeeded = ceil(2 * ((2.8 / adjustedEffectSize)^2));
        end
    catch
        % Fallback approximation based on effect size
        d = stats.(varName).effectSize;
        stats.(varName).sampleSizeNeeded = ceil(16 / d^2);
    end
    
    fprintf('  Sample size needed for 80%% power: %d per group\n', stats.(varName).sampleSizeNeeded);
    
    % Add to stats table
    statsRow = {
        varName, ...
        sprintf('%.3f ± %.3f', stats.(varName).controlMean, stats.(varName).controlSD), ...
        sprintf('%.3f ± %.3f', stats.(varName).pbmMean, stats.(varName).pbmSD), ...
        stats.(varName).absoluteChange, ...
        stats.(varName).percentChange, ...
        stats.(varName).effectSize, ...
        stats.(varName).pValue, ...
        stats.(varName).testUsed, ...
        stats.(varName).power, ...
        stats.(varName).sampleSizeNeeded, ...
        stats.(varName).outlierControlCount, ...
        stats.(varName).outlierPBMCount, ...
        stats.(varName).totalOutliers
    };
    
    statsTable = [statsTable; statsRow];
end

% Set column names for the stats table
statsTable.Properties.VariableNames = {'Variable', 'Control_Mean_SD', 'PBM_Mean_SD', ...
    'AbsoluteChange', 'PercentChange', 'EffectSize', 'p_value', 'TestUsed', ...
    'Power', 'SampleSizeNeeded', 'OutliersControl', 'OutliersPBM', 'TotalOutliers'};

% Display the stats table
disp(statsTable);

% Display outlier summary if outlier removal was enabled
if removeOutliers
    fprintf('\nOutlier Summary (Quantile Method, Threshold = %.1f):\n', outlierThreshold);
    disp(outlierSummaryTable);
    
    % Save outlier summary to Excel
    writetable(outlierSummaryTable, fullfile(outputDir, 'Outlier_Summary.xlsx'));
end

% Save stats table to Excel with detailed information
fullStatsTable = table();

% Create a more detailed Excel file with separate sheets
% First, create a summary sheet similar to the current one
writetable(statsTable, fullfile(outputDir, 'MitoStats_Summary.xlsx'), 'Sheet', 'Summary');

% Now create a detailed sheet with more statistics
detailedStatsTable = table();
for v = 1:length(varsToAnalyze)
    varName = varsToAnalyze{v};
    
    % Skip if this variable was not analyzed
    if ~isfield(stats, varName)
        continue;
    end
    
    % Create a row for each variable with detailed statistics
    detailedRow = {
        varName, ...
        stats.(varName).controlMean, ...
        stats.(varName).controlSD, ...
        stats.(varName).controlSEM, ...
        stats.(varName).controlN, ...
        stats.(varName).pbmMean, ...
        stats.(varName).pbmSD, ...
        stats.(varName).pbmSEM, ...
        stats.(varName).pbmN, ...
        stats.(varName).absoluteChange, ...
        stats.(varName).percentChange, ...
        stats.(varName).effectSize, ...
        stats.(varName).pValue, ...
        stats.(varName).isSignificant, ...
        stats.(varName).testUsed, ...
        stats.(varName).isNormallyDistributed, ...
        stats.(varName).power, ...
        stats.(varName).sampleSizeNeeded, ...
        stats.(varName).outlierControlCount, ...
        stats.(varName).outlierPBMCount, ...
        stats.(varName).totalOutliers
    };
    
    detailedStatsTable = [detailedStatsTable; detailedRow];
end

% Set column names for the detailed stats table
detailedStatsTable.Properties.VariableNames = {
    'Variable', ...
    'Control_Mean', 'Control_SD', 'Control_SEM', 'Control_N', ...
    'PBM_Mean', 'PBM_SD', 'PBM_SEM', 'PBM_N', ...
    'AbsoluteChange', 'PercentChange', 'EffectSize', 'p_value', 'isSignificant', ...
    'TestUsed', 'isNormallyDistributed', 'Power', 'SampleSizeNeeded', ...
    'OutliersControl', 'OutliersPBM', 'TotalOutliers'
};

% Write the detailed stats table to a separate sheet
writetable(detailedStatsTable, fullfile(outputDir, 'MitoStats_Summary.xlsx'), 'Sheet', 'Detailed_Stats');

% Save the full stats structure
save(fullfile(outputDir, 'MitoStats_Results.mat'), 'stats');

% Create a table of raw data for further analysis
rawDataTable = table();
validVarNames = fieldnames(stats);

% For each analyzed variable, add the raw data to the table
for v = 1:length(validVarNames)
    varName = validVarNames{v};
    
    % Get the data (original data before outlier removal)
    controlData = groupedTable{controlIdx, varName}{1};
    pbmData = groupedTable{pbmIdx, varName}{1};
    
    % Determine the maximum length of the data
    maxLen = max(length(controlData), length(pbmData));
    
    % Pad the data to have equal lengths
    controlPadded = padArray(controlData, maxLen);
    pbmPadded = padArray(pbmData, maxLen);
    
    % Add to the raw data table
    rawDataTable.([varName '_Control']) = controlPadded;
    rawDataTable.([varName '_PBM']) = pbmPadded;
    
    % Get the cleaned data (after outlier removal)
    if removeOutliers
        % Control data with outliers removed
        [cleanedControlData, ~, ~] = removeOutliersQuantile(controlData, outlierThreshold);
        cleanedControlPadded = padArray(cleanedControlData, maxLen);
        
        % PBM data with outliers removed
        [cleanedPBMData, ~, ~] = removeOutliersQuantile(pbmData, outlierThreshold);
        cleanedPBMPadded = padArray(cleanedPBMData, maxLen);
        
        % Add to the raw data table
        rawDataTable.([varName '_Control_Clean']) = cleanedControlPadded;
        rawDataTable.([varName '_PBM_Clean']) = cleanedPBMPadded;
    end
end

% Write the raw data table to a separate sheet
writetable(rawDataTable, fullfile(outputDir, 'MitoStats_Summary.xlsx'), 'Sheet', 'Raw_Data');

%% Create Visualizations
% Define colors - using the same colors as in the 1D KDE plot from the reference code
controlColor = [0.2, 0.4, 0.7]; % Blue
pbmColor = [0.8, 0.3, 0.3];     % Red

% Create visualizations only for variables that were successfully analyzed
validVarNames = fieldnames(stats);

for v = 1:length(validVarNames)
    varName = validVarNames{v};
    
    % Get the original data
    origControlData = groupedTable{controlIdx, varName}{1};
    origPBMData = groupedTable{pbmIdx, varName}{1};
    
    % Get data after outlier removal
    if removeOutliers
        % Apply outlier removal
        [controlData, ~, ~] = removeOutliersQuantile(origControlData, outlierThreshold);
        [pbmData, ~, ~] = removeOutliersQuantile(origPBMData, outlierThreshold);
    else
        controlData = origControlData;
        pbmData = origPBMData;
    end
    
    % Pad data to equal lengths
    maxLen = max(length(controlData), length(pbmData));
    controlData = padArray(controlData, maxLen);
    pbmData = padArray(pbmData, maxLen);
    
    % Clean figure name for saving
    figName = strrep(varName, '_', '');
    
    %% 1. Bar Plot with Error Bars (SD)
    fig1 = figure('Position', [100, 100, 800, 600]);
    
    % Data for bar plot
    means = [stats.(varName).controlMean, stats.(varName).pbmMean];
    stdevs = [stats.(varName).controlSD, stats.(varName).pbmSD];
    sems = [stats.(varName).controlSEM, stats.(varName).pbmSEM];
    
    % Create the bar plot
    b = bar(means, 'FaceColor', 'flat', 'FaceAlpha', 0.7);
    b.CData(1,:) = controlColor;
    b.CData(2,:) = pbmColor;
    
    hold on;
    
    % Add error bars (SD by default)
    errorbar(1:2, means, stdevs, 'k', 'LineStyle', 'none', 'LineWidth', 1.5);
    
    % Add significance indicator if significant
    if stats.(varName).isSignificant
        % Add significance star
        sigY = max(means + stdevs) * 1.1;
        plot([1, 2], [sigY, sigY], 'k-', 'LineWidth', 1);
        
        % Add appropriate number of stars based on p-value
        if stats.(varName).pValue < 0.001
            text(1.5, sigY*1.05, '***', 'FontSize', 20, 'HorizontalAlignment', 'center');
            pString = 'p < 0.001';
        elseif stats.(varName).pValue < 0.01
            text(1.5, sigY*1.05, '**', 'FontSize', 20, 'HorizontalAlignment', 'center');
            pString = sprintf('p = %.3f', stats.(varName).pValue);
        else
            text(1.5, sigY*1.05, '*', 'FontSize', 20, 'HorizontalAlignment', 'center');
            pString = sprintf('p = %.3f', stats.(varName).pValue);
        end
        
        text(1.5, sigY*1.15, pString, 'FontSize', 14, 'HorizontalAlignment', 'center');
    end
    
    % Customize the plot
    set(gca, 'XTick', 1:2, 'XTickLabel', {'Control', 'PBM'});
    title([strrep(varName, '_', ' '), ' (Mean ± SD)'], 'FontSize', 14, 'FontWeight', 'bold');
    ylabel(varName, 'FontSize', 14);
    box on;
    grid on;
    
    % Add sample size information
    text(1, means(1)*0.1, sprintf('n = %d', stats.(varName).controlN), ...
        'HorizontalAlignment', 'center', 'FontSize', 12);
    text(2, means(2)*0.1, sprintf('n = %d', stats.(varName).pbmN), ...
        'HorizontalAlignment', 'center', 'FontSize', 12);
    
    % Add outlier information if outliers were removed
    if removeOutliers && (stats.(varName).outlierControlCount > 0 || stats.(varName).outlierPBMCount > 0)
        outlierText = sprintf('Outliers removed: Control = %d, PBM = %d', ...
            stats.(varName).outlierControlCount, stats.(varName).outlierPBMCount);
        text(0.5, 0.02, outlierText, 'Units', 'normalized', 'FontSize', 10, 'HorizontalAlignment', 'left');
    end
end