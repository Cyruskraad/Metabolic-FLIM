function [groupedTable, meanGroupedTable] = calculateGroupMeans(dataTable, groupIDs, idColumnNames)
%CALCULATEGROUPMEANS Aggregate per-sample/per-cell data into per-group tables.
%
%   [GROUPEDTABLE, MEANGROUPEDTABLE] = CALCULATEGROUPMEANS(DATATABLE, ...
%   GROUPIDS, IDCOLUMNNAMES) groups the rows of DATATABLE by GROUPIDS
%   (typically the output of GROUPSAMPLESBYCONDITION, with any '' /
%   unmatched entries already filtered out by the caller) and builds:
%     - GROUPEDTABLE:     one row per unique group, each non-ID column
%                          holding the CONCATENATION of all that group's
%                          values (one cell per group/column).
%     - MEANGROUPEDTABLE: same shape, each non-ID column holding the
%                          scalar MEAN of that concatenated vector
%                          ('omitnan').
%   This is the single shared aggregation implementation used by BOTH the
%   low-resolution and high-resolution branches (ported from the
%   original concatDataByGroup logic - same math, generalized to be
%   callable once instead of duplicated per branch with two different
%   fixed keyword lists).
%
%   Inputs:
%       dataTable     - MATLAB table, one row per sample (or per cell).
%                       Numeric-vector-valued columns may be stored as
%                       CELL-array columns (each cell holding a 1xN
%                       numeric row vector), or as plain numeric/cellstr
%                       columns.
%       groupIDs      - cellstr, same length/row-order as dataTable. Every
%                       entry is assumed non-empty/valid (the caller is
%                       responsible for filtering out '' entries produced
%                       by GROUPSAMPLESBYCONDITION before calling this).
%       idColumnNames - cellstr of column names that are IDENTIFIERS, not
%                       data (e.g. {'CellIDs','CellID','ImageLabel'}).
%                       These columns are EXCLUDED from MEANGROUPEDTABLE
%                       entirely (never averaged, never left as NaN
%                       placeholders - simply skipped).
%
%   Outputs:
%       groupedTable     - table, RowNames = unique(groupIDs), one column
%                          per non-ID input column, each cell holding the
%                          full concatenated per-group vector.
%       meanGroupedTable - table, same RowNames, same columns, each cell
%                          holding the scalar mean of the concatenated
%                          vector (NaN-omitting).
%
%   Method:
%       1. [uniqueGroups, ~, groupIdx] = unique(groupIDs); is used rather
%          than unique(groupIDs, 'stable') - MATLAB's unique() sorts
%          alphabetically by default, and that alphabetical ordering is
%          fine/expected here and matches the original behavior. (If you
%          need insertion order instead, pass 'stable' explicitly - not
%          done here on purpose.)
%       2. For each unique group and each column NOT in idColumnNames:
%            - Cell-valued column (each row's cell holds a numeric
%              vector): concatenate ALL rows' vectors belonging to that
%              group into one long row vector via horzcat, after
%              orienting every input to a row vector with (:)'.
%            - Plain numeric column (scalar per row): collect the
%              per-row scalars for that group into a numeric row vector.
%            Either way the result is stored as ONE CELL per group/column
%            in groupedTable, matching the original GroupedTable's
%            all-cell-columns convention (uniform downstream handling).
%            Columns in idColumnNames are skipped entirely - never added
%            to groupedTable or meanGroupedTable, never averaged.
%       3. meanGroupedTable holds mean(concatenatedVector, 'omitnan') in
%          place of the full vector, per group/column. A group with only
%          one member, or a concatenated vector that is empty or entirely
%          NaN, is not special-cased beyond what mean(...,'omitnan')
%          already does (yields NaN for empty/all-NaN input).
%
%   Bug fixes (see ENGINEERING_LOG.md / HARDCODING_AUDIT.md):
%       1. ".Row" VS ".Properties.RowNames" (P0 - highest-priority fix in
%          the whole pipeline per the project audit). The original
%          downstream statistics script read SomeTable.Row - a property
%          that does NOT exist on a MATLAB table unless there happens to
%          be a literal variable named "Row" - which threw the confirmed
%          error "Unrecognized table variable name 'Row'." and crashed
%          the entire statistics stage. FIX: this function sets group
%          names ONLY via the documented mechanism,
%          groupedTable.Properties.RowNames / table(...,'RowNames',...),
%          and never creates a data column literally named "Row". Callers
%          must read group names via .Properties.RowNames, not .Row.
%       2. FRAGILE ID-COLUMN SUBSTRING MATCH. The original aggregation
%          accidentally averaged an ID-like column into a column of NaN
%          because its drop-filter used contains(name,'_CellIDs'), which
%          did not match the real column name ('CellIDs', no underscore
%          prefix). FIX: idColumnNames is now an explicit, exact name
%          list supplied by the caller - no pattern/substring matching -
%          so ID columns are reliably and only ever skipped, never
%          silently averaged into NaN.
%       3. DUPLICATED, DIVERGENT AGGREGATION LOGIC. The original
%          concatDataByGroup existed in two copies (low-res/high-res)
%          with two different fixed keyword lists for grouping. This
%          function generalizes the same concatenate-then-mean math into
%          one implementation, driven purely by the groupIDs and
%          idColumnNames it is given, so both branches share identical
%          aggregation behavior.
%
%   See also GROUPSAMPLESBYCONDITION, GETDEFAULTCONFIG.

groupedTable = table();
meanGroupedTable = table();

if isempty(groupIDs) || height(dataTable) == 0
    return;
end

groupIDs = groupIDs(:);
if ischar(idColumnNames)
    idColumnNames = {idColumnNames};
end
if isempty(idColumnNames)
    idColumnNames = {};
end

% --- Step 1: alphabetical unique groups (sorted, not 'stable') ---
[uniqueGroups, ~, groupIdx] = unique(groupIDs);
nGroups = numel(uniqueGroups);

allColNames = dataTable.Properties.VariableNames;
dataColNames = allColNames(~ismember(allColNames, idColumnNames));
nCols = numel(dataColNames);

groupedData = cell(nGroups, nCols);
meanData = cell(nGroups, nCols);

for c = 1:nCols
    colName = dataColNames{c};
    colValues = dataTable.(colName);

    for gIdx = 1:nGroups
        rowsInGroup = find(groupIdx == gIdx);

        if iscell(colValues)
            % Cell-valued column: normally each cell holds a numeric row
            % vector (or a scalar/empty). Peek at the first non-empty
            % element to decide whether concatenation is numeric (the
            % expected case) or must fall back to a plain per-group list
            % (e.g. a stray cellstr-valued data column) - this avoids
            % silently mashing strings together via char horzcat.
            sampleElem = [];
            for k = 1:numel(rowsInGroup)
                v = colValues{rowsInGroup(k)};
                if ~isempty(v)
                    sampleElem = v;
                    break;
                end
            end
            isNumericCell = isempty(sampleElem) || isnumeric(sampleElem) || islogical(sampleElem);

            if isNumericCell
                pieces = cell(1, numel(rowsInGroup));
                for k = 1:numel(rowsInGroup)
                    v = colValues{rowsInGroup(k)};
                    pieces{k} = v(:)'; % orient to row vector
                end
                concatVec = horzcat(pieces{:});
            else
                % Non-numeric cell contents: keep as a per-group cell
                % list rather than concatenating as characters.
                concatVec = colValues(rowsInGroup)';
            end
        else
            % Plain numeric (or logical) column: one scalar per row.
            concatVec = colValues(rowsInGroup);
            concatVec = concatVec(:)';
        end

        groupedData{gIdx, c} = concatVec;
        if isnumeric(concatVec) || islogical(concatVec)
            meanData{gIdx, c} = mean(double(concatVec), 'omitnan');
        else
            % Non-numeric data (e.g. cellstr) has no meaningful mean;
            % carry the concatenated values through unchanged rather
            % than silently coercing to NaN.
            meanData{gIdx, c} = concatVec;
        end
    end
end

% --- Step 3/4: build tables with RowNames via .Properties.RowNames ---
% (Bug fix 1: never a column literally named "Row".)
if nCols > 0
    % BUG FIX (found via real execution while building the cell-phenotype
    % clustering feature, which calls this function with a BALANCED
    % design - equal image counts per condition group - a realistic,
    % common experimental layout, not a contrived edge case): CELL2TABLE
    % does NOT always keep a cell-array column as a genuine cell-typed
    % table variable - per its own documented behavior, if every cell in
    % a column holds a numeric/logical value of the SAME SIZE (which
    % happens here whenever every group has the same number of members,
    % so every group's concatenated vector has equal length), CELL2TABLE
    % silently concatenates them into a plain matrix column instead. That
    % SILENTLY VIOLATES this function's own documented contract ("ONE
    % CELL per group/column" - see this file's header) and breaks every
    % downstream caller's `groupedTable{name,var}{1}` unwrap access
    % pattern (RUNGROUPCOMPARISON.m, RUNSTATISTICALANALYSIS.m,
    % EXPORTSTATISTICALRESULTS.m, GENERATEPUBLICATIONFIGURE.m all use it)
    % with a confusing "Brace indexing is not supported for variables of
    % this type" error - confirmed via direct execution, not assumed (a
    % 2-cell array of equal-length numeric row vectors reliably
    % round-trips through CELL2TABLE as a plain double matrix, not a cell
    % column). FIX: assign each column directly (T.(name) = cellColumn)
    % instead of CELL2TABLE - confirmed via direct execution to reliably
    % keep a genuine cell-typed column regardless of content-size
    % uniformity. meanGroupedTable is DELIBERATELY left on CELL2TABLE
    % unchanged: its per-group values are ALWAYS scalar means (uniformly
    % 1x1 for every numeric column, every time, not just in an edge
    % case), so CELL2TABLE's auto-flatten-to-plain-double there is
    % consistent, already-relied-upon, already-tested behavior (see
    % testGrouping.m's testCalculateGroupMeansUsesPropertiesRowNames,
    % which reads meanGroupedTable{...} WITHOUT a further {1} unwrap) -
    % changing that would be an unrelated, out-of-scope behavior change.
    groupedTable = table();
    for c = 1:nCols
        groupedTable.(dataColNames{c}) = groupedData(:, c);
    end
    meanGroupedTable = cell2table(meanData, 'VariableNames', dataColNames);
else
    % All columns were ID columns - no data columns to aggregate. Build
    % a properly-sized (nGroups x 0) table so RowNames can still be set.
    groupedTable = array2table(nan(nGroups, 0));
    meanGroupedTable = array2table(nan(nGroups, 0));
end

groupedTable.Properties.RowNames = uniqueGroups;
meanGroupedTable.Properties.RowNames = uniqueGroups;

end
