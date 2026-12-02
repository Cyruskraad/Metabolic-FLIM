function cellTable = buildAcquisitionAwareCellTable(mode, dataTable, groupIDs, variableNames, config)
%BUILDACQUISITIONAWARECELLTABLE One row per cell with GroupID,
%AcquisitionID and (optionally) BlockValue, for RUNACQUISITIONAWARESTATISTICS.
%
%   lowres:  dataTable has one row per image (RowNames = image labels) and
%            cell-valued columns holding 1xN per-cell vectors.
%   highres: dataTable has one row per cell and an ImageLabel column.
%   groupIDs is the condition group of each dataTable row.
%   BlockValue is the laser repetition rate parsed from the label with
%   config.stats.acquisitionAware.repetitionRatePattern (NaN when absent).
%   When config.stats.acquisitionAware.dishPattern is set, DishID is
%   "<GroupID>/<dish token>" with the token parsed from the label (first
%   regular-expression token, or the whole match); labels without a match
%   become "<GroupID>/unlabelled".

variableNames = cellstr(variableNames);
pattern = '(\d+)\s*MHz';
if isfield(config.stats, 'acquisitionAware') && isfield(config.stats.acquisitionAware, 'repetitionRatePattern')
    pattern = config.stats.acquisitionAware.repetitionRatePattern;
end
groupIDs = string(groupIDs(:));

switch mode
    case 'lowres'
        labels = string(dataTable.Properties.RowNames);
        parts = cell(height(dataTable), 1);
        for r = 1:height(dataTable)
            nCells = numel(dataTable.CellIDs{r});
            t = table(repmat(groupIDs(r), nCells, 1), repmat(labels(r), nCells, 1), ...
                'VariableNames', {'GroupID', 'AcquisitionID'});
            for v = 1:numel(variableNames)
                name = variableNames{v};
                if ~ismember(name, dataTable.Properties.VariableNames)
                    continue;
                end
                value = dataTable.(name){r};
                if (isnumeric(value) || islogical(value)) && numel(value) == nCells
                    t.(name) = double(value(:));
                end
            end
            parts{r} = t;
        end
        cellTable = vertcat(parts{:});
    case 'highres'
        keep = intersect(variableNames, dataTable.Properties.VariableNames, 'stable');
        isNumericVar = cellfun(@(n) isnumeric(dataTable.(n)) || islogical(dataTable.(n)), keep);
        cellTable = dataTable(:, keep(isNumericVar));
        cellTable = varfun(@double, cellTable);
        cellTable.Properties.VariableNames = keep(isNumericVar);
        cellTable.GroupID = groupIDs;
        cellTable.AcquisitionID = string(dataTable.ImageLabel);
    otherwise
        error('buildAcquisitionAwareCellTable:UnknownMode', 'Unknown mode ''%s''.', mode);
end
if isempty(cellTable)
    return;
end
rates = NaN(height(cellTable), 1);
[uniqueAcq, ~, idx] = unique(cellTable.AcquisitionID);
acqRates = NaN(numel(uniqueAcq), 1);
for a = 1:numel(uniqueAcq)
    acqRates(a) = parseLaserRepRateFromLabel(uniqueAcq(a), pattern);
end
rates(:) = acqRates(idx);
cellTable.BlockValue = rates;

dishPattern = '';
if isfield(config.stats, 'acquisitionAware') && isfield(config.stats.acquisitionAware, 'dishPattern')
    dishPattern = char(config.stats.acquisitionAware.dishPattern);
end
if ~isempty(dishPattern)
    acqToken = strings(numel(uniqueAcq), 1);
    for a = 1:numel(uniqueAcq)
        acqToken(a) = dishTokenFromLabel(uniqueAcq(a), dishPattern);
    end
    if all(acqToken == "unlabelled")
        warning('buildAcquisitionAwareCellTable:DishPatternMatchedNothing', ...
            ['dishPattern ''%s'' matched none of the %d image labels; every group ' ...
             'becomes a single dish, so no dish-level test is possible.'], dishPattern, numel(uniqueAcq));
    end
    cellTable.DishID = string(cellTable.GroupID) + "/" + acqToken(idx);
end
end

function token = dishTokenFromLabel(label, pattern)
tokens = regexp(char(label), pattern, 'tokens', 'once');
if ~isempty(tokens) && any(~cellfun(@isempty, tokens))
    token = string(strjoin(tokens(~cellfun(@isempty, tokens)), "_"));
    return;
end
match = regexp(char(label), pattern, 'match', 'once');
if ~isempty(match)
    token = string(match);
else
    token = "unlabelled";
end
end
