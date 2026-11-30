function result = validateSegmentationResult(result, mode, expectedImageSize)
%VALIDATESEGMENTATIONRESULT Validate and normalize a segmentation contract.
%   RESULT = VALIDATESEGMENTATIONRESULT(RESULT, MODE, EXPECTEDIMAGESIZE)
%   fails before metric extraction when a built-in or custom segmentation
%   function returns malformed masks, inconsistent counts, or unsupported
%   capabilities. MODE is 'lowres' or 'highres'. EXPECTEDIMAGESIZE is the
%   two-element size of the image supplied to the segmentation function.

if ~(isstruct(result) && isscalar(result))
    error('validateSegmentationResult:InvalidResult', ...
        'Segmentation output must be a scalar struct.');
end

mode = validatestring(mode, {'lowres', 'highres'}, mfilename, 'mode');
if ~(isnumeric(expectedImageSize) && isreal(expectedImageSize) && ...
        isequal(size(expectedImageSize), [1, 2]) && ...
        all(isfinite(expectedImageSize)) && ...
        all(expectedImageSize >= 1) && ...
        all(expectedImageSize == fix(expectedImageSize)))
    error('validateSegmentationResult:InvalidExpectedImageSize', ...
        'expectedImageSize must be a 1-by-2 vector of positive integers.');
end

capabilities = validateCapabilities(result);

switch mode
    case 'lowres'
        result = validateLowResResult(result, capabilities, expectedImageSize);
    case 'highres'
        result = validateHighResResult(result, capabilities, expectedImageSize);
end
end

function capabilities = validateCapabilities(result)
if ~isfield(result, 'capabilities')
    error('validateSegmentationResult:MissingCapabilities', ...
        'Segmentation output must declare a capabilities field.');
end

raw = result.capabilities;
if isstring(raw) && isvector(raw) && all(~ismissing(raw))
    capabilities = cellstr(raw(:).');
elseif iscellstr(raw) && isvector(raw)
    capabilities = reshape(raw, 1, []);
else
    error('validateSegmentationResult:InvalidCapabilities', ...
        'capabilities must be a nonmissing string vector or cellstr vector.');
end

allowed = {'cell', 'nucleus', 'mito', 'cytoplasm'};
if isempty(capabilities) || ~ismember('cell', capabilities) || ...
        numel(unique(capabilities)) ~= numel(capabilities) || ...
        any(~ismember(capabilities, allowed))
    error('validateSegmentationResult:InvalidCapabilities', ...
        ['capabilities must contain ''cell'' and be a unique subset of ' ...
         '{''cell'',''nucleus'',''mito'',''cytoplasm''}.']);
end
end

function result = validateLowResResult(result, capabilities, expectedImageSize)
required = {'labeledMask', 'overlay', 'numCells', 'areas_px', ...
    'cellIDs', 'eccentricity', 'circularity'};
requireFields(result, required);

if ~isequal(capabilities, {'cell'})
    error('validateSegmentationResult:InvalidCapabilities', ...
        'Low-resolution segmentation capabilities must be exactly {''cell''}.');
end

mask = result.labeledMask;
if ~(isnumeric(mask) || islogical(mask)) || ~isreal(mask) || ...
        ~isequal(size(mask), expectedImageSize)
    error('validateSegmentationResult:MaskSizeMismatch', ...
        'labeledMask must be a real numeric 2-D array matching the input image size.');
end
maskDouble = double(mask);
if any(~isfinite(maskDouble(:))) || any(maskDouble(:) < 0) || ...
        any(maskDouble(:) ~= fix(maskDouble(:)))
    error('validateSegmentationResult:InvalidLabelMask', ...
        'labeledMask must contain finite, nonnegative integer labels.');
end

numCells = result.numCells;
if ~(isnumeric(numCells) && isreal(numCells) && isscalar(numCells) && ...
        isfinite(numCells) && numCells >= 0 && numCells == fix(numCells))
    error('validateSegmentationResult:InvalidCellCount', ...
        'numCells must be a finite nonnegative integer scalar.');
end
labels = unique(maskDouble(:));
labels(labels == 0) = [];
if ~isequal(labels(:).', 1:double(numCells))
    error('validateSegmentationResult:InconsistentCellCount', ...
        'labeledMask labels must be consecutive 1:numCells.');
end

validateNumericCellVector(result.areas_px, numCells, 'areas_px', true);
validateNumericCellVector(result.eccentricity, numCells, 'eccentricity', false);
validateNumericCellVector(result.circularity, numCells, 'circularity', false);

areaByLabel = arrayfun(@(k) nnz(maskDouble == k), 1:double(numCells));
if ~isequal(double(reshape(result.areas_px, 1, [])), double(areaByLabel))
    error('validateSegmentationResult:InconsistentAreas', ...
        'areas_px must equal the pixel counts encoded by labeledMask.');
end

ids = result.cellIDs;
if isstring(ids) && (isvector(ids) || isempty(ids)) && all(~ismissing(ids))
    ids = cellstr(ids(:).');
elseif iscellstr(ids) && (isvector(ids) || isempty(ids))
    ids = reshape(ids, 1, []);
else
    error('validateSegmentationResult:InvalidCellIDs', ...
        'cellIDs must be a nonmissing string vector or cellstr vector.');
end
if numel(ids) ~= numCells || any(cellfun(@isempty, ids)) || ...
        numel(unique(ids)) ~= numel(ids)
    error('validateSegmentationResult:InvalidCellIDs', ...
        'cellIDs must contain one unique, nonempty identifier per cell.');
end

overlaySize = size(result.overlay);
if ~(isnumeric(result.overlay) || islogical(result.overlay)) || ...
        ~isreal(result.overlay) || numel(overlaySize) ~= 3 || ...
        ~isequal(overlaySize(1:2), expectedImageSize) || overlaySize(3) ~= 3 || ...
        any(~isfinite(double(result.overlay(:))))
    error('validateSegmentationResult:InvalidOverlay', ...
        'overlay must be a finite RGB numeric image matching the input image size.');
end

result.labeledMask = maskDouble;
result.numCells = double(numCells);
result.areas_px = reshape(result.areas_px, 1, []);
result.eccentricity = reshape(result.eccentricity, 1, []);
result.circularity = reshape(result.circularity, 1, []);
result.cellIDs = ids;
result.capabilities = capabilities;
result.instanceLabels = maskDouble;
end

function result = validateHighResResult(result, capabilities, expectedImageSize)
maskFields = {'cellMask', 'nucleiMask', 'mitoMask', 'cytoplasmMask'};
requireFields(result, maskFields);

for i = 1:numel(maskFields)
    field = maskFields{i};
    mask = result.(field);
    if ~(isnumeric(mask) || islogical(mask)) || ~isreal(mask) || ...
            ~isequal(size(mask), expectedImageSize)
        error('validateSegmentationResult:MaskSizeMismatch', ...
            '%s must be a real binary array matching the input image size.', field);
    end
    maskDouble = double(mask);
    if any(~isfinite(maskDouble(:))) || any(maskDouble(:) ~= 0 & maskDouble(:) ~= 1)
        error('validateSegmentationResult:InvalidBinaryMask', ...
            '%s must contain only finite binary values.', field);
    end
    result.(field) = logical(mask);
end

if isfield(result, 'instanceLabels')
    instanceLabels = double(result.instanceLabels);
    if ~(isnumeric(result.instanceLabels) || islogical(result.instanceLabels)) || ...
            ~isreal(result.instanceLabels) || ~isequal(size(instanceLabels), expectedImageSize) || ...
            any(~isfinite(instanceLabels(:))) || any(instanceLabels(:) < 0) || ...
            any(instanceLabels(:) ~= fix(instanceLabels(:)))
        error('validateSegmentationResult:InvalidInstanceLabels', ...
            'instanceLabels must be finite nonnegative integers matching the input size.');
    end
    labels = unique(instanceLabels(:));
    labels(labels == 0) = [];
    if ~isequal(labels(:).', 1:numel(labels))
        error('validateSegmentationResult:InvalidInstanceLabels', ...
            'Nonzero instanceLabels must be consecutive integers starting at 1.');
    end
    if ~isequal(instanceLabels > 0, result.cellMask)
        error('validateSegmentationResult:InstanceCellMaskMismatch', ...
            'instanceLabels foreground must equal cellMask.');
    end
    result.instanceLabels = instanceLabels;
else
    result.instanceLabels = double(bwlabel(result.cellMask));
end

capabilityMasks = {
    'nucleus', 'nucleiMask';
    'mito', 'mitoMask';
    'cytoplasm', 'cytoplasmMask'};
for i = 1:size(capabilityMasks, 1)
    capability = capabilityMasks{i, 1};
    field = capabilityMasks{i, 2};
    if ~ismember(capability, capabilities) && any(result.(field)(:))
        error('validateSegmentationResult:CapabilityMaskMismatch', ...
            '%s contains foreground although capability ''%s'' was not declared.', ...
            field, capability);
    end
end
result.capabilities = capabilities;
end

function requireFields(result, required)
missing = required(~isfield(result, required));
if ~isempty(missing)
    error('validateSegmentationResult:MissingField', ...
        'Segmentation output is missing required field ''%s''.', missing{1});
end
end

function validateNumericCellVector(value, numCells, fieldName, requirePositive)
if ~(isnumeric(value) && isreal(value) && (isvector(value) || isempty(value)) && ...
        numel(value) == numCells && all(isfinite(value(:))))
    error('validateSegmentationResult:InvalidPerCellVector', ...
        '%s must contain one finite real numeric value per cell.', fieldName);
end
if requirePositive && any(value(:) <= 0)
    error('validateSegmentationResult:InvalidPerCellVector', ...
        '%s values must be positive.', fieldName);
end
end
