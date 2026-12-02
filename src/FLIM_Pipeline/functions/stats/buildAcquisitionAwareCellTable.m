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
end
