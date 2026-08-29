%% GroupMitoData_Fixed.m
% Fixed script to group mitochondrial data based on Control/PBM keywords
% This script loads a single MAT file and properly groups the data

clear all;
close all;
clc;

%% Configuration - CHANGE THESE VALUES IF NEEDED
inputFile = 'CellNetworkTable';
outputFile = 'Grouped_CellNetworkTable';
varName = 'cellNetworkTable';

%% Load the specified MAT file
try
    data = load([inputFile '.mat']);
    if isfield(data, varName)
        tableData = data.(varName);
        fprintf('Successfully loaded %s from %s.mat\n', varName, inputFile);
    else
        fields = fieldnames(data);
        if ~isempty(fields)
            varName = fields{1};
            tableData = data.(varName);
            fprintf('Using variable %s from %s.mat\n', varName, inputFile);
        else
            error('No variables found in the MAT file');
        end
    end
catch err
    error('Error loading MAT file: %s', err.message);
end

% Ensure it's a table
if ~istable(tableData)
    error('Loaded data is not a table');
end

%% Prepare data for grouping
% Identify string and numeric columns
colNames = tableData.Properties.VariableNames;
numericCols = false(1, width(tableData));
stringCols = false(1, width(tableData));

for i = 1:width(tableData)
    colData = tableData.(colNames{i});
    if iscell(colData) || isstring(colData) || ischar(colData)
        stringCols(i) = true;
    elseif isnumeric(colData)
        numericCols(i) = true;
    end
end

% Create a new table with only numeric columns
numericTable = tableData(:, numericCols);

% Find the column to use for grouping (preferably ImageLabel or CellID)
groupColName = '';
if any(strcmp(colNames, 'ImageLabel'))
    groupColName = 'ImageLabel';
elseif any(strcmp(colNames, 'CellID'))
    groupColName = 'CellID';
end

if ~isempty(groupColName)
    fprintf('Using column "%s" for grouping\n', groupColName);
else
    error('Could not find a suitable column for grouping');
end

% Create row names based on the grouping column
try
    groupCol = tableData.(groupColName);
    if iscell(groupCol)
        rowStrings = groupCol;
    elseif isstring(groupCol)
        rowStrings = cellstr(groupCol);
    else
        rowStrings = cellstr(string(groupCol));
    end
    
    % Create row names with Control or PBM
    rowNames = cell(height(numericTable), 1);
    for i = 1:height(numericTable)
        try
            currentItem = rowStrings{i};
            if iscell(currentItem)
                currentItem = currentItem{1}; % Unwrap if nested cell
            end
            if isstring(currentItem)
                currentItem = char(currentItem);
            end
            
            % Make row names unique by adding row number
            if contains(lower(currentItem), 'control')
                rowNames{i} = ['Control_' num2str(i)];
            elseif contains(lower(currentItem), 'pbm')
                rowNames{i} = ['PBM_' num2str(i)];
            else
                rowNames{i} = ['Row_' num2str(i)];
            end
        catch
            rowNames{i} = ['Row_' num2str(i)];
        end
    end
    
    % Set row names for numeric table
    numericTable.Properties.RowNames = rowNames;
    fprintf('Successfully created row names for grouping\n');
catch err
    warning('Error creating row names: %s', err.message);
    % Create simple numeric row names
    numericTable.Properties.RowNames = arrayfun(@(x) ['Row_' num2str(x)], (1:height(numericTable))', 'UniformOutput', false);
end

%% Group the data
% Define grouping options
options = struct();
options.Delimiter = '_';  % Modified to match your data structure
options.GroupingKeywords = {'Control', 'PBM'};
options.TokensToRemove = {};

% Apply the grouping function
try
    groupedTable = concatDataByGroup(numericTable, options);
    fprintf('Successfully grouped data\n');
    
    % Check if grouping worked
    fprintf('Created %d groups: %s\n', height(groupedTable), strjoin(groupedTable.Properties.RowNames, ', '));
catch err
    error('Error in grouping: %s', err.message);
end

%% Calculate means manually - avoiding row name errors
% Get unique group names
uniqueGroups = groupedTable.Properties.RowNames;

% Create a new table for means with numeric row names to avoid duplicates
meanGroupedTable = array2table(zeros(length(uniqueGroups), width(groupedTable)), ...
                               'VariableNames', groupedTable.Properties.VariableNames);

% Use numeric row names to avoid any chance of duplicates
meanGroupedTable.Properties.RowNames = arrayfun(@(x) ['Group_' num2str(x)], ...
                                                (1:length(uniqueGroups))', ...
                                                'UniformOutput', false);

% Calculate means for each group and column
for g = 1:length(uniqueGroups)
    groupName = uniqueGroups{g};
    for c = 1:width(groupedTable)
        colName = groupedTable.Properties.VariableNames{c};
        
        % Get data for this group and column
        data = groupedTable{groupName, colName};
        
        % Calculate mean depending on data type
        if iscell(data)
            % Extract numeric values from cell array
            numericData = [];
            try
                % Try to extract all numeric values
                for i = 1:numel(data)
                    if isnumeric(data{i})
                        numericData = [numericData; data{i}(:)];
                    end
                end
                
                if ~isempty(numericData)
                    meanGroupedTable{g, colName} = mean(numericData, 'omitnan');
                else
                    meanGroupedTable{g, colName} = NaN;
                end
            catch
                meanGroupedTable{g, colName} = NaN;
            end
        elseif isnumeric(data)
            % Calculate mean of numeric data
            meanGroupedTable{g, colName} = mean(data, 'omitnan');
        else
            meanGroupedTable{g, colName} = NaN;
        end
    end
end

% Add group labels as a new column for clarity
GroupNames = uniqueGroups;
meanGroupedTable.GroupNames = GroupNames;

%% Save the results
% Save MAT file
try
    save([outputFile '.mat'], 'groupedTable', 'meanGroupedTable');
    fprintf('Saved grouped data to %s.mat\n', outputFile);
    
    % Save Excel files
    writetable(groupedTable, [outputFile '.xlsx'], 'WriteRowNames', true);
    writetable(meanGroupedTable, ['Mean_' outputFile '.xlsx'], 'WriteRowNames', true);
    fprintf('Saved Excel files:\n  %s.xlsx\n  Mean_%s.xlsx\n', outputFile, outputFile);
catch saveErr
    warning('Error saving results: %s', saveErr.message);
end

fprintf('Processing complete!\n');

%% The original concatDataByGroup function as provided
function GroupedTable = concatDataByGroup(MainTable, options)
 % concatDataByGroup - Concatenate data by group based on row names
%
% Input:
% MainTable: Table containing the data to be concatenated
% options: Struct containing the following fields:
% - TokensToRemove: Cell array of regex patterns for tokens to be removed from row names
% - Delimiter: Delimiter used to split the row names
% - GroupingKeywords: Cell array of keywords used for grouping
% Set default values if not provided
if ~isfield(options, 'TokensToRemove')
 options.TokensToRemove = {'PD\d+', '_\d+$'};
end
if ~isfield(options, 'Delimiter')
 options.Delimiter = '-';
end
if ~isfield(options, 'GroupingKeywords')
 options.GroupingKeywords = {};
end
% Get variable names and sorted row names
 varNames = MainTable.Properties.VariableNames;
 RowNames = MainTable.Properties.RowNames;
% Extract keywords and create group identifiers
 numRows = numel(RowNames);
 groupIdentifiers = cell(numRows, 1);
for k = 1:numRows
% Split the row name by the specified delimiter
 tokens = strsplit(RowNames{k}, options.Delimiter);
% Initialize groupIdentifier
 groupIdentifier = '';
% Flag to check if any keyword matched
 keywordMatched = false;
% Iterate through tokens and build groupIdentifier
for i = 1:length(tokens)
 token = tokens{i};
% Check if token matches any grouping keyword
if any(strcmp(token, options.GroupingKeywords))
 groupIdentifier = [groupIdentifier, token, options.Delimiter];
 keywordMatched = true;
elseif ~isempty(regexp(token, '\d+%', 'once')) || ~isempty(regexp(token, '\d+h', 'once'))
% Special handling for percentage and hour tokens
 groupIdentifier = [groupIdentifier, token, options.Delimiter];
 keywordMatched = true;
end
end
% If no keyword matched, use the original row name
if ~keywordMatched
 groupIdentifiers{k} = RowNames{k};
else
% Remove trailing delimiter
 groupIdentifier = regexprep(groupIdentifier, ['\', options.Delimiter, '$'], '');
% Apply TokensToRemove
for i = 1:length(options.TokensToRemove)
 groupIdentifier = regexprep(groupIdentifier, options.TokensToRemove{i}, '');
end
 groupIdentifiers{k} = strtrim(groupIdentifier);
end
end
% Find unique groups and their indices
 [uniqueGroups, ~, groupIndices] = unique(groupIdentifiers);
% Preallocate a cell array to store the concatenated data for each group
 numGroups = numel(uniqueGroups);
 numVars = numel(varNames);
 concatDataByGroup = cell(numGroups, numVars);
% Iterate over each unique group and each variable
for i = 1:numGroups
% Get the indices of rows belonging to the current group
 currentGroupIndices = (groupIndices == i);
for j = 1:numVars
% Get the data for the current variable and group
 varData = MainTable{currentGroupIndices, j};
% Check if the data is a cell array
if iscell(varData)
% Concatenate the cell array elements into a single row vector array
 values = [varData{:}];
 concatDataByGroup{i, j} = values(:)'; % Convert to row vector (1xN)
else
% If not a cell array, convert to row vector
 values = varData;
 concatDataByGroup{i, j} = values(:)'; % Convert to row vector (1xN)
end
end
end
% Create a new table with the concatenated data for each group
 GroupedTable = array2table(concatDataByGroup, 'VariableNames', varNames, 'RowNames', uniqueGroups);
end