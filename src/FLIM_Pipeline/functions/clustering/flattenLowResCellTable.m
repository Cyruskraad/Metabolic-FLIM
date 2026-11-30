function cellTable = flattenLowResCellTable(mainTable, metricCols)
%FLATTENLOWRESCELLTABLE Unnest MAINTABLE's per-sample cell-array columns
%into one flat table with one row per CELL.
%
%   CELLTABLE = FLATTENLOWRESCELLTABLE(MAINTABLE, METRICCOLS)
%
%   Low-res-only helper (cell-phenotype clustering foundation - see the
%   clustering plan). MAINTABLE (from COMPUTELOWRESMETRICS, assembled by
%   RUN_FLIM_ANALYSIS.m's local APPENDLOWRESROW) has ONE ROW PER SAMPLE,
%   with most metric columns storing a 1xN numeric vector (N = cells in
%   that sample). Nothing in this pipeline reconstructs a per-CELL row
%   structure today - CALCULATEGROUPMEANS.m only ever concatenates values
%   into per-GROUP aggregate vectors, never a per-cell table - clustering
%   needs actual per-cell rows (every metric for one cell kept together),
%   which is exactly what this function builds.
%
%   ACCESS NOTE (verified via real execution, not assumed - see
%   APPENDLOWRESROW in run_flim_analysis.m): mainTable.(col){i} already
%   returns the real per-sample value DIRECTLY (a 1xN numeric vector, or
%   the 1xN CellIDs cellstr) - APPENDLOWRESROW's `rowTable{1,field} =
%   {metricsRow.(field)}` line is table BRACE-ASSIGNMENT syntax (which
%   requires the {}-wrapped right-hand side MATLAB itself mandates for
%   assigning into a cell-typed table column), not an extra storage
%   layer; mainTable.(col){i} == metricsRow.(field) exactly, confirmed by
%   direct MATLAB inspection, for both a numeric-vector field and a
%   cellstr field (CellIDs), including the N=1-cell edge case. No unwrap
%   step is needed or performed here - do not add one (a naive
%   "iscell&&isscalar" unwrap looks superficially plausible but silently
%   corrupts a genuine one-cell sample's CellIDs, stripping {'onlyCell'}
%   down to a bare 'onlyCell' char).
%
%   INPUTS
%       mainTable  - table, MAINTABLE (or a filtered subset of its rows),
%                    Properties.RowNames = sample/image labels. Must
%                    contain a 'CellIDs' column.
%       metricCols - cellstr (or single char) of column names in
%                    mainTable to flatten. Every named column MUST be a
%                    PER-CELL (1xN) value for every sample row - do not
%                    pass a per-sample scalar column (e.g. 'CellNumber')
%                    or an identifier column (e.g. 'CellIDs' itself,
%                    'SegmentationMethodUsed').
%
%   OUTPUT
%       cellTable  - table, one row per cell, columns:
%                    ImageLabel (string), CellID (string), then every
%                    column named in metricCols (double).
%
%   Row-length guard: for every sample, the length of EVERY metricCols
%   column and of CellIDs must agree - if they don't, this is a genuine
%   data-integrity problem (a partially-computed or corrupted sample row),
%   not something to silently misalign column-by-column, so this errors
%   clearly rather than truncating/padding to fit.
%
%   See also BUILDMETRICMATRIX, COMPUTELOWRESMETRICS.

if ischar(metricCols)
    metricCols = {metricCols};
end

if ~ismember('CellIDs', mainTable.Properties.VariableNames)
    error('flattenLowResCellTable:MissingCellIDs', ...
        'mainTable must contain a ''CellIDs'' column to tag flattened rows.');
end

nSamples = height(mainTable);
labels = mainTable.Properties.RowNames;
nMetrics = numel(metricCols);

imageLabelParts = cell(nSamples, 1);
cellIDParts = cell(nSamples, 1);
metricParts = cell(nSamples, nMetrics);

for i = 1:nSamples
    label = labels{i};
    cellIDs = mainTable.CellIDs{i};
    if ~iscell(cellIDs)
        cellIDs = cellstr(cellIDs);
    end
    nCells = numel(cellIDs);

    lengths = nan(1, nMetrics);
    values = cell(1, nMetrics);
    for c = 1:nMetrics
        v = mainTable.(metricCols{c}){i};
        values{c} = v(:)';
        lengths(c) = numel(values{c});
    end

    if any(lengths ~= nCells)
        badCols = metricCols(lengths ~= nCells);
        error('flattenLowResCellTable:LengthMismatch', ...
            ['Sample "%s" has %d CellIDs but the following metric column(s) ' ...
             'returned a different number of per-cell values: %s. This ' ...
             'indicates a corrupted or partially-computed sample row - fix ' ...
             'the upstream data rather than flattening a misaligned row.'], ...
            label, nCells, strjoin(badCols, ', '));
    end

    imageLabelParts{i} = repmat(string(label), nCells, 1);
    cellIDParts{i} = string(cellIDs(:));
    for c = 1:nMetrics
        metricParts{i, c} = values{c}(:);
    end
end

ImageLabel = vertcat(imageLabelParts{:});
CellID = vertcat(cellIDParts{:});

cellTable = table(ImageLabel, CellID);
for c = 1:nMetrics
    cellTable.(metricCols{c}) = vertcat(metricParts{:, c});
end

end
