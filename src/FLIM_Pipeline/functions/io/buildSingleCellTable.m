function [cellTable, dictionary] = buildSingleCellTable(mode, perCellTable, sampleLabels, sampleGroupIDs, pixelSize_um, config, qcFlagVector, maskLinks)
%BUILDSINGLECELLTABLE One row per cell, for analysis in other software.
%
%   [CELLTABLE, DICTIONARY] = BUILDSINGLECELLTABLE(MODE, PERCELLTABLE,
%   SAMPLELABELS, SAMPLEGROUPIDS, PIXELSIZE_UM, CONFIG, QCFLAGVECTOR)
%   reshapes the canonical per-cell table of a run into a tidy table and
%   returns a data dictionary describing every column.
%
%   MODE          'lowres' (PERCELLTABLE is MainTable: one row per field,
%                 per-cell vectors in cell-valued columns) or 'highres'
%                 (PERCELLTABLE is CellNetworkTable: one row per cell).
%   SAMPLELABELS, SAMPLEGROUPIDS
%                 the field labels of the run and their condition groups
%                 (empty for fields that match no group).
%   PIXELSIZE_UM  the validated pixel size of the run.
%   QCFLAGVECTOR  optional; the per-cell flag vector of the run's QC
%                 summary (computeFitQualitySummary), in canonical cell
%                 order. Added as qc_flagged when its length matches.
%   MASKLINKS     optional table recorded while segmentation is processed,
%                 with image_name, cell_id, mask_label, and mask_path.
%                 Joined by field and ID; absent or ambiguous links are
%                 left missing rather than inferred from the row order.
%
%   The table starts with identifiers and metadata (cell_id, image_name,
%   group, dish when config.stats.acquisitionAware.dishPattern is set,
%   repetition_rate_MHz when the labels carry one, branch, pixel_size_um,
%   centroid_x_um, centroid_y_um, touches_image_border, qc_flagged) and
%   continues with the per-cell measurements in their canonical order.
%   Per-channel intensity and photon-count columns are left out unless
%   config.stats.includeChannelIntensityEndpoints is true, following the
%   reporting policy of the run (RESOLVEREPORTINGPOLICY). When the run
%   reports the ratio of summed intensities, the consensus normalized
%   redox ratio FAD/(NAD(P)H+FAD) is added after it as
%   NormalizedRedoxRatio = 1/(1 + ORR_RatioOfSums), which equals
%   sum(I_F)/(sum(I_N)+sum(I_F)) over the same valid pixels.
%
%   This function only reshapes values the run has already computed; it
%   never changes the canonical tables.
%
%   See also WRITESINGLECELLTABLE, DESCRIBESINGLECELLCOLUMN,
%   CHANNELINTENSITYENDPOINTNAMES.

if nargin < 7
    qcFlagVector = [];
end
if nargin < 8
    maskLinks = table();
end
mode = char(mode);
sampleLabels = string(sampleLabels(:));
if ~iscell(sampleGroupIDs)
    sampleGroupIDs = cellstr(string(sampleGroupIDs));
end
sampleGroupIDs = cellfun(@groupText, sampleGroupIDs(:), 'UniformOutput', false);

policy = resolveReportingPolicy(config);
excluded = {};
if ~policy.includeChannelIntensityEndpoints
    excluded = channelIntensityEndpointNames(mode);
end
% Identifier and provenance columns, recorded in the manifest or moved
% into the metadata block below.
nonMeasurement = {'CellIDs', 'LegacyCellIDs', 'CellID', 'ImageLabel', 'CellNumber', ...
    'CentroidX_px', 'CentroidY_px', 'CentroidX_um', 'CentroidY_um', ...
    'TouchesImageBorder', 'LifetimeInputUnitResolved', 'LifetimeScaleToNanoseconds', ...
    'SegmentationMethodUsed', 'SegmentationFallbackReason', ...
    'SegmentationAdapterName', 'SegmentationAdapterVersion', ...
    'SegmentationModelId', 'SegmentationModelSHA256'};
textMeasurements = {'MitoNetworkInvalidReason'};

switch mode
    case 'lowres'
        if height(perCellTable) == 0
            flat = table(strings(0, 1), strings(0, 1), 'VariableNames', {'ImageLabel', 'CellID'});
            names = {};
        else
            names = perCellColumnsLowRes(perCellTable);
            flat = flattenLowResCellTable(perCellTable, names);
        end
    case 'highres'
        flat = perCellTable;
        if height(flat) > 0 || ismember('ImageLabel', flat.Properties.VariableNames)
            flat.ImageLabel = string(flat.ImageLabel);
            flat.CellID = string(flat.CellID);
        else
            flat = table(strings(0, 1), strings(0, 1), 'VariableNames', {'ImageLabel', 'CellID'});
        end
        names = flat.Properties.VariableNames;
    otherwise
        error('buildSingleCellTable:InvalidMode', ...
            'mode must be ''lowres'' or ''highres'' (got "%s").', mode);
end

n = height(flat);
cellTable = table();
cellTable.cell_id = string(flat.CellID);
cellTable.image_name = string(flat.ImageLabel);

groupOfLabel = containers.Map('KeyType', 'char', 'ValueType', 'char');
for k = 1:numel(sampleLabels)
    groupOfLabel(char(sampleLabels(k))) = sampleGroupIDs{k};
end
groups = strings(n, 1);
for r = 1:n
    key = char(cellTable.image_name(r));
    if isKey(groupOfLabel, key)
        groups(r) = string(groupOfLabel(key));
    end
end
cellTable.group = groups;

% Match records captured at segmentation time, not apparent row position
% or a guessed suffix. This remains correct when the table is reordered.
[cellTable.mask_label, cellTable.mask_path] = resolveMaskLinks(cellTable, maskLinks, config);

aa = struct();
if isfield(config, 'stats') && isfield(config.stats, 'acquisitionAware')
    aa = config.stats.acquisitionAware;
end

dishPattern = '';
if isfield(aa, 'dishPattern')
    dishPattern = char(aa.dishPattern);
end
if ~isempty(dishPattern)
    dishes = strings(n, 1);
    for r = 1:n
        if strlength(groups(r)) > 0
            dishes(r) = groups(r) + "/" + dishTokenFromLabel(cellTable.image_name(r), dishPattern);
        end
    end
    cellTable.dish = dishes;
end
ratePattern = '(\d+)\s*MHz';
if isfield(aa, 'repetitionRatePattern')
    ratePattern = aa.repetitionRatePattern;
end
rates = NaN(n, 1);
[uniqueLabels, ~, labelIndex] = unique(cellTable.image_name);
for k = 1:numel(uniqueLabels)
    rates(labelIndex == k) = parseLaserRepRateFromLabel(uniqueLabels(k), ratePattern);
end
if any(isfinite(rates))
    cellTable.repetition_rate_MHz = rates;
end

if strcmp(mode, 'lowres')
    cellTable.branch = repmat("Large_FOV", n, 1);
else
    cellTable.branch = repmat("highres", n, 1);
end
cellTable.pixel_size_um = repmat(double(pixelSize_um), n, 1);
cellTable.centroid_x_um = numericColumn(flat, 'CentroidX_um', n);
cellTable.centroid_y_um = numericColumn(flat, 'CentroidY_um', n);
if ismember('TouchesImageBorder', flat.Properties.VariableNames)
    cellTable.touches_image_border = logical(flat.TouchesImageBorder);
end
if ~isempty(qcFlagVector) && numel(qcFlagVector) == n
    cellTable.qc_flagged = logical(qcFlagVector(:));
end

for k = 1:numel(names)
    name = names{k};
    if ismember(name, nonMeasurement) || ismember(name, excluded)
        continue;
    end
    value = flat.(name);
    if ismember(name, textMeasurements)
        cellTable.(name) = string(value);
    elseif (isnumeric(value) || islogical(value)) && size(value, 2) == 1
        if islogical(value)
            cellTable.(name) = value;
        else
            cellTable.(name) = double(value);
        end
    else
        continue;
    end
    if strcmp(name, 'ORR_RatioOfSums')
        ratio = double(value);
        normalized = 1 ./ (1 + ratio);
        normalized(~(ratio >= 0)) = NaN; % NaN, negative or missing sums
        cellTable.NormalizedRedoxRatio = normalized;
    end
end

columns = cellTable.Properties.VariableNames';
roles = strings(numel(columns), 1);
units = strings(numel(columns), 1);
definitions = strings(numel(columns), 1);
for k = 1:numel(columns)
    [roles(k), units(k), definitions(k)] = describeSingleCellColumn(columns{k}, mode);
end
dictionary = table(string(columns), roles, units, definitions, ...
    'VariableNames', {'column', 'role', 'unit', 'definition'});
end

function names = perCellColumnsLowRes(mainTable)
% Columns that hold exactly one numeric or logical value per cell in every
% field. CellNumber and other field-level values are excluded by name in
% the caller, because a field with one cell cannot tell them apart.
nCells = cellfun(@numel, mainTable.CellIDs);
names = {};
for name = mainTable.Properties.VariableNames
    column = mainTable.(name{1});
    if ~iscell(column)
        continue;
    end
    isPerCell = true;
    for r = 1:height(mainTable)
        value = column{r};
        if ~(isnumeric(value) || islogical(value)) || numel(value) ~= nCells(r)
            isPerCell = false;
            break;
        end
    end
    if isPerCell
        names{end + 1} = name{1}; %#ok<AGROW>
    end
end
end

function text = groupText(value)
if isempty(value)
    text = '';
else
    text = char(string(value));
end
end

function values = numericColumn(tbl, name, n)
if ismember(name, tbl.Properties.VariableNames)
    values = double(tbl.(name));
else
    values = NaN(n, 1);
end
end

function token = dishTokenFromLabel(label, pattern)
% Same rule as BUILDACQUISITIONAWARECELLTABLE, so the dish column matches
% the DishID of the acquisition-aware statistics.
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

function [labels, paths] = resolveMaskLinks(cells, links, config)
labels = NaN(height(cells), 1);
paths = strings(height(cells), 1);
if isempty(links)
    return;
end
required = {'image_name', 'cell_id', 'mask_label', 'mask_path'};
if ~istable(links) || ~all(ismember(required, links.Properties.VariableNames)) || ...
        ~isnumeric(links.mask_label)
    error('buildSingleCellTable:InvalidMaskLinks', 'MASKLINKS must contain image_name, cell_id, mask_label and mask_path.');
end
imageNames = string(links.image_name);
cellIDs = string(links.cell_id);
maskPaths = string(links.mask_path);
saveMasks = ~isfield(config, 'output') || ~isfield(config.output, 'saveLabelMasks') || config.output.saveLabelMasks;
for r = 1:height(cells)
    sameCell = imageNames == cells.image_name(r) & cellIDs == cells.cell_id(r);
    outputCell = cells.image_name == cells.image_name(r) & cells.cell_id == cells.cell_id(r);
    if nnz(sameCell) ~= 1 || nnz(outputCell) ~= 1
        continue;
    end
    i = find(sameCell, 1);
    value = double(links.mask_label(i));
    if ~isfinite(value) || value < 1 || value ~= fix(value) || ...
            nnz(imageNames == cells.image_name(r) & links.mask_label == value) ~= 1
        continue;
    end
    labels(r) = value;
    if saveMasks && ~ismissing(maskPaths(i))
        paths(r) = maskPaths(i);
    end
end
end
