function summary = summarizeSegmentationProvenance(methods, fallbackReasons, ...
    adapterNames, adapterVersions, modelIds, modelSHA256s)
%SUMMARIZESEGMENTATIONPROVENANCE Aggregate one provenance record per sample.

values = {methods, fallbackReasons, adapterNames, adapterVersions, ...
    modelIds, modelSHA256s};
for index = 1:numel(values)
    values{index} = string(values{index}(:));
end
n = numel(values{1});
if any(cellfun(@numel, values) ~= n) || any(cellfun(@(x) any(ismissing(x)), values))
    error('summarizeSegmentationProvenance:InvalidInputs', ...
        'All provenance inputs must be nonmissing vectors of equal length.');
end
methods = values{1};
fallbackReasons = values{2};
adapterNames = values{3};
adapterVersions = values{4};
modelIds = values{5};
modelSHA256s = values{6};

uniqueMethods = unique(methods, 'stable');
summary = repmat(struct('method', '', 'count', 0, 'fallbackReasons', {{}}, ...
    'adapterNames', {{}}, 'adapterVersions', {{}}, 'modelIds', {{}}, ...
    'modelSHA256s', {{}}), numel(uniqueMethods), 1);
for index = 1:numel(uniqueMethods)
    mask = methods == uniqueMethods(index);
    summary(index) = struct( ...
        'method', char(uniqueMethods(index)), ...
        'count', sum(mask), ...
        'fallbackReasons', {nonemptyUnique(fallbackReasons(mask))}, ...
        'adapterNames', {nonemptyUnique(adapterNames(mask))}, ...
        'adapterVersions', {nonemptyUnique(adapterVersions(mask))}, ...
        'modelIds', {nonemptyUnique(modelIds(mask))}, ...
        'modelSHA256s', {nonemptyUnique(modelSHA256s(mask))});
end
end

function values = nonemptyUnique(input)
input = unique(input(input ~= ""), 'stable');
values = cellstr(input);
end
