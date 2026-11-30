function [X, Xoriginal, metricNames, cellInfo, exclusionReport] = buildMetricMatrix(dataTable, tableKind, groupIDs, config)
%BUILDMETRICMATRIX Assemble a standardized per-cell metric matrix for
%clustering/modularity analysis from either resolution branch's table.
%
%   [X, XORIGINAL, METRICNAMES, CELLINFO, EXCLUSIONREPORT] = ...
%       BUILDMETRICMATRIX(DATATABLE, TABLEKIND, GROUPIDS, CONFIG)
%
%   NOTE ON OUTPUTS: the clustering plan's prose for this function
%   ("Also return the ORIGINAL (unstandardized) values ... so
%   clusterCellPhenotypes.m can report cluster centroids in real units")
%   requires XORIGINAL as an output, matching clusterCellPhenotypes.m's
%   own declared signature (clusterCellPhenotypes(X, Xoriginal,
%   metricNames, config)) - this function therefore returns 5 outputs,
%   not the 4 the plan's own header line for this function listed; that
%   line under-counted its own stated requirement, not a methodology
%   change.
%
%   INPUTS
%       dataTable - 'highres': cellNetworkTable (one row per CELL already).
%                   'lowres':  mainTable (one row per SAMPLE; flattened to
%                              per-cell rows internally via
%                              FLATTENLOWRESCELLTABLE).
%       tableKind - 'highres' | 'lowres'.
%       groupIDs  - cellstr, ALIGNED ROW-FOR-ROW WITH dataTable AS GIVEN
%                   (i.e. per-SAMPLE for 'lowres', per-CELL for 'highres'
%                   - the same granularity dataTable itself has before any
%                   flattening). Every entry is assumed non-empty/valid,
%                   matching CALCULATEGROUPMEANS.m's own documented
%                   contract - the caller is responsible for filtering out
%                   unmatched ('') entries first (run_flim_analysis.m
%                   already does this via its `validMask`, for both
%                   branches, before grouping/statistics run today).
%       config    - full pipeline config struct. Uses
%                   config.clustering.metricPanel.
%
%   OUTPUTS
%       X               - nCells x nMetrics, z-score standardized (each
%                          column has surviving-row mean 0, std 1).
%       Xoriginal       - nCells x nMetrics, same rows/columns as X, in
%                          ORIGINAL biological units (no standardization).
%       metricNames     - 1 x nMetrics cellstr, column names of X/Xoriginal.
%       cellInfo        - table, one row per surviving cell, aligned
%                          row-for-row with X/Xoriginal: ImageLabel,
%                          CellID, GroupID.
%       exclusionReport - struct: nTotalRows, nExcludedRows,
%                          percentExcluded, and perColumnNaNCount (a 1-row
%                          table, one column per candidate metric, before
%                          exclusion) - many high-res zonal/mito metrics
%                          are legitimately NaN when
%                          MitoDataAvailable/ZonalDataAvailable is false
%                          for that cell, so this makes the resulting
%                          complete-case drop auditable rather than silent.
%
%   METHOD
%       Metric panel: config.clustering.metricPanel if non-empty, else
%       auto = every numeric (or logical) column minus this branch's known
%       identifier/flag columns (CATEGORY C default - see
%       getDefaultConfig.m's config.clustering.metricPanel doc).
%       Row-wise COMPLETE-CASE filtering on the candidate panel (a row
%       with any non-finite value in ANY selected metric is dropped
%       entirely, not imputed - CATEGORY C default), then each retained
%       column is z-score standardized using ONLY the surviving rows'
%       mean/std. A column with (near-)zero variance among the surviving
%       rows is guarded against producing Inf/NaN (its std is floored at
%       eps) rather than silently poisoning every downstream distance
%       computation for that metric.
%
%   See also FLATTENLOWRESCELLTABLE, CLUSTERCELLPHENOTYPES,
%   COMPUTEMETRICMODULES, GETDEFAULTCONFIG.

if ~ismember(tableKind, {'highres', 'lowres'})
    error('buildMetricMatrix:InvalidTableKind', ...
        'tableKind must be ''highres'' or ''lowres'' (got "%s").', char(tableKind));
end

groupIDs = groupIDs(:);
if numel(groupIDs) ~= height(dataTable)
    error('buildMetricMatrix:GroupIDLengthMismatch', ...
        'groupIDs (%d entries) must have exactly one entry per row of dataTable (%d rows) for tableKind=''%s''.', ...
        numel(groupIDs), height(dataTable), tableKind);
end

switch tableKind
    case 'lowres'
        % Keep this identifier/provenance set aligned with the low-res
        % grouping boundary in run_flim_analysis.m. These fields describe
        % cells or the run itself; they are not biological metric columns.
        lowResExcludeCols = {'CellIDs', 'LegacyCellIDs', ...
            'CentroidX_px', 'CentroidY_px', 'CentroidX_um', 'CentroidY_um', ...
            'SegmentationMethodUsed', 'SegmentationFallbackReason', ...
            'SegmentationAdapterName', 'SegmentationAdapterVersion', ...
            'SegmentationModelId', 'SegmentationModelSHA256', ...
            'LifetimeInputUnitResolved', 'LifetimeScaleToNanoseconds', ...
            'CellNumber'};

        if ~isempty(config.clustering.metricPanel)
            metricCols = cellstr(config.clustering.metricPanel);
            missingCols = setdiff(metricCols, dataTable.Properties.VariableNames);
            if ~isempty(missingCols)
                error('buildMetricMatrix:UnknownMetricPanelColumn', ...
                    'config.clustering.metricPanel names column(s) not present in mainTable: %s', ...
                    strjoin(missingCols, ', '));
            end
        else
            allCols = dataTable.Properties.VariableNames;
            metricCols = {};
            for i = 1:numel(allCols)
                colName = allCols{i};
                if ismember(colName, lowResExcludeCols)
                    continue;
                end
                if isLowResNumericColumn(dataTable, colName)
                    metricCols{end+1} = colName; %#ok<AGROW>
                end
            end
        end

        cellTable = flattenLowResCellTable(dataTable, metricCols);

        labelToGroup = containers.Map(dataTable.Properties.RowNames, groupIDs);
        cellTable.GroupID = cellfun(@(lbl) labelToGroup(lbl), cellstr(cellTable.ImageLabel), 'UniformOutput', false);

    case 'highres'
        highResExcludeCols = {'CellID', 'ImageLabel', 'SegmentationMethodUsed', 'SegmentationFallbackReason', ...
            'MitoDataAvailable', 'ZonalDataAvailable'};

        if ~isempty(config.clustering.metricPanel)
            metricCols = cellstr(config.clustering.metricPanel);
            missingCols = setdiff(metricCols, dataTable.Properties.VariableNames);
            if ~isempty(missingCols)
                error('buildMetricMatrix:UnknownMetricPanelColumn', ...
                    'config.clustering.metricPanel names column(s) not present in cellNetworkTable: %s', ...
                    strjoin(missingCols, ', '));
            end
        else
            allCols = dataTable.Properties.VariableNames;
            metricCols = {};
            for i = 1:numel(allCols)
                colName = allCols{i};
                if ismember(colName, highResExcludeCols)
                    continue;
                end
                colValues = dataTable.(colName);
                if isnumeric(colValues) || islogical(colValues)
                    metricCols{end+1} = colName; %#ok<AGROW>
                end
            end
        end

        cellTable = dataTable(:, [{'CellID', 'ImageLabel'}, metricCols]);
        cellTable.CellID = string(cellTable.CellID);
        cellTable.ImageLabel = string(cellTable.ImageLabel);
        cellTable.GroupID = groupIDs;
end

if isempty(metricCols)
    error('buildMetricMatrix:NoMetricColumns', ...
        'No metric columns were selected (config.clustering.metricPanel was empty and auto-selection found none) for tableKind=''%s''.', ...
        tableKind);
end

X0 = table2array(cellTable(:, metricCols));
nRowsTotal = size(X0, 1);

rowIsComplete = all(isfinite(X0), 2);
nExcludedRows = sum(~rowIsComplete);
perColumnNaNCount = sum(~isfinite(X0), 1);

exclusionReport = struct();
exclusionReport.nTotalRows = nRowsTotal;
exclusionReport.nExcludedRows = nExcludedRows;
exclusionReport.percentExcluded = 100 * nExcludedRows / max(nRowsTotal, 1);
exclusionReport.perColumnNaNCount = array2table(perColumnNaNCount, 'VariableNames', matlab.lang.makeValidName(metricCols));

Xoriginal = X0(rowIsComplete, :);
cellInfo = cellTable(rowIsComplete, {'ImageLabel', 'CellID', 'GroupID'});
metricNames = metricCols;

colMeans = mean(Xoriginal, 1);
colStds = std(Xoriginal, 0, 1);
colStds(colStds < eps) = eps; % guard: a (near-)constant surviving column would otherwise divide-by-~0
X = (Xoriginal - colMeans) ./ colStds;

end

function tf = isLowResNumericColumn(dataTable, colName)
%ISLOWRESNUMERICCOLUMN True only for numeric/logical PER-CELL columns.
% A numeric scalar can also be run/sample-level provenance. Require every
% row to contain exactly one value per CellID so auto-selection cannot feed
% sample-level metadata into FLATTENLOWRESCELLTABLE.
tf = true;
colValues = dataTable.(colName);
for i = 1:numel(colValues)
    v = colValues{i};
    nCells = numel(dataTable.CellIDs{i});
    if ~(isnumeric(v) || islogical(v)) || numel(v) ~= nCells
        tf = false;
        return;
    end
end
end
