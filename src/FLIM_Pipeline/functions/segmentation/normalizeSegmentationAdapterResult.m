function result = normalizeSegmentationAdapterResult(rawResult, context)
%NORMALIZESEGMENTATIONADAPTERRESULT Normalize the public adapter contract.
%   Derives branch-specific masks/geometry from one instance-label image,
%   validates adapter provenance, and returns the existing internal
%   segmentation result shape consumed by metric extraction.

if ~(isstruct(rawResult) && isscalar(rawResult))
    error('normalizeSegmentationAdapterResult:InvalidResult', ...
        'A segmentation adapter must return one scalar struct.');
end
required = {'instanceLabels', 'capabilities', 'provenance'};
missing = required(~isfield(rawResult, required));
if ~isempty(missing)
    error('normalizeSegmentationAdapterResult:MissingField', ...
        'Adapter output is missing required field ''%s''.', missing{1});
end
if ~(isstruct(context) && isscalar(context) && isfield(context, 'mode') && ...
        isfield(context, 'segmentationImage') && isfield(context, 'sampleLabel'))
    error('normalizeSegmentationAdapterResult:InvalidContext', ...
        'context must be produced by buildSegmentationAdapterContext.');
end

expectedSize = size(context.segmentationImage);
labels = rawResult.instanceLabels;
if ~(isnumeric(labels) || islogical(labels)) || ~isreal(labels) || ...
        ~isequal(size(labels), expectedSize)
    error('normalizeSegmentationAdapterResult:InvalidInstanceLabels', ...
        'instanceLabels must be a real numeric image matching segmentationImage.');
end
labels = double(labels);
if any(~isfinite(labels(:))) || any(labels(:) < 0) || ...
        any(labels(:) ~= fix(labels(:)))
    error('normalizeSegmentationAdapterResult:InvalidInstanceLabels', ...
        'instanceLabels must contain finite nonnegative integer labels.');
end
presentLabels = unique(labels(:));
presentLabels(presentLabels == 0) = [];
if ~isequal(presentLabels(:).', 1:numel(presentLabels))
    error('normalizeSegmentationAdapterResult:NonconsecutiveInstanceLabels', ...
        'Nonzero instanceLabels must be consecutive integers starting at 1.');
end

capabilities = normalizeCapabilities(rawResult.capabilities);
provenance = validateProvenance(rawResult.provenance);
mode = validatestring(context.mode, {'lowres', 'highres'}, mfilename, 'context.mode');

switch mode
    case 'lowres'
        if ~isequal(capabilities, {'cell'})
            error('normalizeSegmentationAdapterResult:InvalidCapabilities', ...
                'Low-resolution adapters must declare exactly {''cell''}.');
        end
        measurements = regionprops(labels, 'Area', 'Eccentricity', 'Circularity');
        result = struct();
        result.labeledMask = labels;
        result.overlay = label2rgb(labels, 'jet', 'k', 'noshuffle');
        result.numCells = numel(presentLabels);
        result.areas_px = reshape([measurements.Area], 1, []);
        result.cellIDs = arrayfun(@(index) sprintf('%s_cell%d', ...
            context.sampleLabel, index), 1:result.numCells, 'UniformOutput', false);
        result.eccentricity = reshape([measurements.Eccentricity], 1, []);
        result.circularity = reshape([measurements.Circularity], 1, []);
        result.capabilities = capabilities;
    case 'highres'
        result = struct();
        result.instanceLabels = labels;
        result.cellMask = labels > 0;
        result.capabilities = capabilities;
        result.nucleiMask = semanticMask(rawResult, 'nucleiMask', 'nucleus', ...
            capabilities, expectedSize);
        result.mitoMask = semanticMask(rawResult, 'mitoMask', 'mito', ...
            capabilities, expectedSize);
        result.cytoplasmMask = semanticMask(rawResult, 'cytoplasmMask', ...
            'cytoplasm', capabilities, expectedSize);
        semanticFields = {'nucleiMask', 'mitoMask', 'cytoplasmMask'};
        for index = 1:numel(semanticFields)
            if any(result.(semanticFields{index})(:) & ~result.cellMask(:))
                error('normalizeSegmentationAdapterResult:MaskOutsideCell', ...
                    '%s contains foreground outside instanceLabels.', semanticFields{index});
            end
        end
end

result.provenance = provenance;
result.segmentationMethodUsed = 'custom-adapter';
result.segmentationFallbackReason = '';
result = validateSegmentationResult(result, mode, expectedSize);
end

function capabilities = normalizeCapabilities(raw)
if isstring(raw) && isvector(raw) && all(~ismissing(raw))
    capabilities = cellstr(raw(:).');
elseif iscellstr(raw) && isvector(raw)
    capabilities = reshape(raw, 1, []);
else
    error('normalizeSegmentationAdapterResult:InvalidCapabilities', ...
        'capabilities must be a nonmissing string vector or cellstr.');
end
allowed = {'cell', 'nucleus', 'mito', 'cytoplasm'};
if isempty(capabilities) || ~ismember('cell', capabilities) || ...
        numel(unique(capabilities)) ~= numel(capabilities) || ...
        any(~ismember(capabilities, allowed))
    error('normalizeSegmentationAdapterResult:InvalidCapabilities', ...
        'capabilities must be a unique subset containing ''cell''.');
end
end

function provenance = validateProvenance(provenance)
if ~(isstruct(provenance) && isscalar(provenance))
    error('normalizeSegmentationAdapterResult:InvalidProvenance', ...
        'provenance must be one scalar struct.');
end
required = {'adapterName', 'adapterVersion', 'modelId', 'modelPath', ...
    'modelSHA256', 'options', 'preprocessing'};
missing = required(~isfield(provenance, required));
if ~isempty(missing)
    error('normalizeSegmentationAdapterResult:MissingProvenanceField', ...
        'Adapter provenance is missing field ''%s''.', missing{1});
end
textFields = {'adapterName', 'adapterVersion', 'modelId', 'modelPath', ...
    'modelSHA256', 'preprocessing'};
for index = 1:numel(textFields)
    value = provenance.(textFields{index});
    if ~(ischar(value) || (isstring(value) && isscalar(value) && ~ismissing(value)))
        error('normalizeSegmentationAdapterResult:InvalidProvenance', ...
            'provenance.%s must be a character vector or scalar string.', textFields{index});
    end
    provenance.(textFields{index}) = char(value);
end
if isempty(provenance.adapterName) || isempty(provenance.adapterVersion) || ...
        isempty(provenance.preprocessing)
    error('normalizeSegmentationAdapterResult:InvalidProvenance', ...
        'adapterName, adapterVersion, and preprocessing must be nonempty.');
end
if ~(isstruct(provenance.options) && isscalar(provenance.options))
    error('normalizeSegmentationAdapterResult:InvalidProvenance', ...
        'provenance.options must be a scalar struct.');
end
end

function mask = semanticMask(rawResult, fieldName, capability, capabilities, expectedSize)
declared = ismember(capability, capabilities);
if ~isfield(rawResult, fieldName)
    if declared
        error('normalizeSegmentationAdapterResult:MissingCapabilityMask', ...
            'Capability ''%s'' requires output field %s.', capability, fieldName);
    end
    mask = false(expectedSize);
    return;
end
value = rawResult.(fieldName);
if ~(isnumeric(value) || islogical(value)) || ~isreal(value) || ...
        ~isequal(size(value), expectedSize) || any(~isfinite(double(value(:)))) || ...
        any(double(value(:)) ~= 0 & double(value(:)) ~= 1)
    error('normalizeSegmentationAdapterResult:InvalidSemanticMask', ...
        '%s must be a finite binary image matching instanceLabels.', fieldName);
end
mask = logical(value);
if ~declared && any(mask(:))
    error('normalizeSegmentationAdapterResult:CapabilityMaskMismatch', ...
        '%s has foreground but capability ''%s'' was not declared.', fieldName, capability);
end
end
