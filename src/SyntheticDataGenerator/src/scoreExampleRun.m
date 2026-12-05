function out = scoreExampleRun(action, varargin)
%SCOREEXAMPLERUN Compare a pipeline run on a synthetic dataset with its truth.
%
%   M = SCOREEXAMPLERUN('match', REF, PRED, IOU) pairs reference and
%   predicted label images one-to-one by intersection over union, greedily
%   from the highest IoU, keeping pairs with IoU >= IOU. M has fields
%   matches ([refLabel predLabel iou] rows), tp, fp, fn, f1, medianIoU.
%
%   T = SCOREEXAMPLERUN('cells', RUNROOT, DATASETROOT, MODE, TRUTH, IOU)
%   returns one row per reference cell of every field: the matched
%   exported label, IoU and the pipeline's per-cell values next to the
%   known values. Exported masks are read from the run folder
%   (<sample>/<sample>_CellLabels.tif), values from MainTable.mat
%   (Large_FOV) or CellNetworkTable.mat (high resolution).
%
%   S = SCOREEXAMPLERUN('overlap', T) summarizes F1 and IoU per field.
%
%   See also SYNTHETICACCEPTANCECRITERIA, VERIFY_EXAMPLE_DATASETS.

switch action
    case 'match'
        out = matchLabels(varargin{:});
    case 'cells'
        out = cellTable(varargin{:});
    case 'overlap'
        out = overlapSummary(varargin{:});
    otherwise
        error('scoreExampleRun:UnknownAction', 'Unknown action %s.', action);
end
end

%% ------------------------------------------------------------------------
function m = matchLabels(ref, pred, thr)
ref = double(ref); pred = double(pred);
refIds = unique(ref(ref > 0)); predIds = unique(pred(pred > 0));
m = struct('matches', zeros(0, 3), 'tp', 0, 'fp', numel(predIds), 'fn', numel(refIds), ...
    'f1', 0, 'medianIoU', NaN, 'nRef', numel(refIds), 'nPred', numel(predIds));
if isempty(refIds) || isempty(predIds)
    if isempty(refIds) && isempty(predIds); m.f1 = 1; end
    return;
end
both = ref > 0 & pred > 0;
pairs = [ref(both), pred(both)];
[up, ~, ic] = unique(pairs, 'rows');
inter = accumarray(ic, 1);
refArea = accumarray(ref(ref > 0), 1, [max(ref(:)) 1]);
predArea = accumarray(pred(pred > 0), 1, [max(pred(:)) 1]);
iou = inter ./ (refArea(up(:, 1)) + predArea(up(:, 2)) - inter);
[iouSorted, order] = sort(iou, 'descend');
up = up(order, :);
usedR = false(max(ref(:)), 1); usedP = false(max(pred(:)), 1);
matches = zeros(0, 3);
for i = 1:numel(iouSorted)
    if iouSorted(i) < thr
        break;
    end
    r = up(i, 1); p = up(i, 2);
    if ~usedR(r) && ~usedP(p)
        usedR(r) = true; usedP(p) = true;
        matches(end + 1, :) = [r p iouSorted(i)]; %#ok<AGROW>
    end
end
m.matches = matches;
m.tp = size(matches, 1);
m.fn = numel(refIds) - m.tp;
m.fp = numel(predIds) - m.tp;
m.f1 = 2 * m.tp / (2 * m.tp + m.fp + m.fn);
if m.tp > 0
    m.medianIoU = median(matches(:, 3));
end
end

%% ------------------------------------------------------------------------
function T = cellTable(runRoot, datasetRoot, mode, truth, thr)
fieldLabels = unique(truth.fieldLabel, 'stable');
main = []; cnt = [];
switch mode
    case 'lowres'
        S = load(fullfile(runRoot, 'MainTable.mat'));
        main = S.MainTable;
    case 'highres'
        S = load(fullfile(runRoot, 'CellNetworkTable.mat'));
        cnt = S.cellNetworkTable;
end
rows = {};
for f = 1:numel(fieldLabels)
    label = char(fieldLabels(f));
    stem = matlab.lang.makeValidName(label);
    refLabels = double(imread(fullfile(fileparts(datasetRoot), 'GroundTruth', 'Masks', [label '_CellLabels.tif'])));
    exportedPath = fullfile(runRoot, stem, [stem '_CellLabels.tif']);
    if isfile(exportedPath)
        predLabels = double(imread(exportedPath));
    else
        predLabels = zeros(size(refLabels));
    end
    m = matchLabels(refLabels, predLabels, thr);
    tf = truth(truth.fieldLabel == string(label), :);
    values = perCellValues(mode, label, main, cnt);
    for i = 1:height(tf)
        r = tf.cellLabel(i);
        row = tf(i, :);
        hit = m.matches(m.matches(:, 1) == r, :);
        row.matched = ~isempty(hit);
        if row.matched
            row.predLabel = hit(2); row.iou = hit(3);
        else
            row.predLabel = NaN; row.iou = NaN;
        end
        row = appendValues(row, values, row.predLabel);
        row.fieldF1 = m.f1; row.fieldTP = m.tp; row.fieldFP = m.fp; row.fieldFN = m.fn;
        rows{end + 1} = row; %#ok<AGROW>
    end
end
T = vertcat(rows{:});
end

function values = perCellValues(mode, label, main, cnt)
% Map exported label k -> per-cell values of that acquisition.
values = struct('k', [], 'cols', struct());
switch mode
    case 'lowres'
        names = {'TauAvAmp_NADH', 'Area_px', 'ORR', 'ORR_RatioOfSums', 'NADH_X2', 'FAD_X2', ...
            'NADH_Events_mean', 'FAD_Events_mean', 'TouchesImageBorder'};
    case 'highres'
        names = {'CellArea_um2', 'NADH_Lifetime_Avg_Cyto_ns', 'NADH_Lifetime_Avg_Mito_ns', ...
            'NADH_Perinuclear_lifetime_ns', 'NADH_Peripheral_lifetime_ns', 'MitoArea_um2', ...
            'MitoFragmentCount', 'MitoNetworkLength_um', 'TouchesImageBorder'};
end
for i = 1:numel(names)
    values.cols.(names{i}) = [];
end
switch mode
    case 'lowres'
        if isempty(main) || ~ismember(label, main.Properties.RowNames)
            return;
        end
        ids = cellstr(string(main{label, 'CellIDs'}{1}));
        k = cellfun(@(s) str2double(regexp(s, '_cell(\d+)$', 'tokens', 'once')), ids);
        values.k = k(:);
        for i = 1:numel(names)
            if ismember(names{i}, main.Properties.VariableNames)
                v = main{label, names{i}}{1};
                values.cols.(names{i}) = double(v(:));
            end
        end
    case 'highres'
        if isempty(cnt)
            return;
        end
        sel = cnt.ImageLabel == string(label);
        sub = cnt(sel, :);
        ids = cellstr(sub.CellID);
        k = cellfun(@(s) str2double(regexp(s, '_Cell(\d+)$', 'tokens', 'once')), ids);
        values.k = k(:);
        for i = 1:numel(names)
            if ismember(names{i}, sub.Properties.VariableNames)
                values.cols.(names{i}) = double(sub.(names{i}));
            end
        end
end
end

function row = appendValues(row, values, predLabel)
names = fieldnames(values.cols);
idx = [];
if ~isnan(predLabel) && ~isempty(values.k)
    idx = find(values.k == predLabel, 1);
end
for i = 1:numel(names)
    if isempty(idx) || isempty(values.cols.(names{i}))
        row.(['pipeline_' names{i}]) = NaN;
    else
        row.(['pipeline_' names{i}]) = values.cols.(names{i})(idx);
    end
end
end

%% ------------------------------------------------------------------------
function S = overlapSummary(T)
[g, labels] = findgroups(T.fieldLabel);
S = table(labels, splitapply(@(x) x(1), T.fieldF1, g), ...
    splitapply(@(x) median(x, 'omitnan'), T.iou, g), splitapply(@(x) min(x), T.iou, g), ...
    splitapply(@(x) x(1), T.fieldTP, g), splitapply(@(x) x(1), T.fieldFP, g), ...
    splitapply(@(x) x(1), T.fieldFN, g), ...
    'VariableNames', {'fieldLabel', 'F1', 'medianIoU', 'minIoU', 'TP', 'FP', 'FN'});
end
