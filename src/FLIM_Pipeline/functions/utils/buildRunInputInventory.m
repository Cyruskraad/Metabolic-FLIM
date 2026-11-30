function inventory = buildRunInputInventory(dataset, mode)
%BUILDRUNINPUTINVENTORY Describe every exact TIFF consumed by one run.
%
%   INVENTORY = BUILDRUNINPUTINVENTORY(DATASET, MODE) enumerates the
%   validated token TIFFs for DATASET (from DISCOVERDATASET) in stable
%   label/channel/token order.  Each scalar struct records the logical
%   sample identity and the exact relative file path, byte count,
%   modification time, and SHA-256 digest.  It deliberately never scans
%   result folders: only current NADH/FAD input token TIFFs are included.
%
%   Call this only after VALIDATEINPUTDATA has succeeded.  A token that can
%   no longer be resolved is an error because a manifest must not claim an
%   input file that the run cannot actually consume.

requiredDatasetFields = {'root', 'labelDirs'};
if ~isstruct(dataset) || ~all(isfield(dataset, requiredDatasetFields))
    error('buildRunInputInventory:InvalidDataset', ...
        'dataset must be the struct returned by discoverDataset.');
end
if ~(ischar(mode) || (isstring(mode) && isscalar(mode)))
    error('buildRunInputInventory:InvalidMode', 'mode must be ''lowres'' or ''highres''.');
end
mode = char(mode);

tokens = getTokenList(mode);
channels = {'NADH', 'FAD'};
inventory = repmat(emptyInventoryEntry(), 0, 1);
entryIndex = 0;

for i = 1:numel(dataset.labelDirs)
    sample = dataset.labelDirs(i);
    if ~all(isfield(sample, {'label', 'nadhPath', 'fadPath'}))
        error('buildRunInputInventory:InvalidDataset', ...
            'dataset.labelDirs entries must contain label, nadhPath, and fadPath.');
    end
    for c = 1:numel(channels)
        channel = channels{c};
        if strcmp(channel, 'NADH')
            channelPath = sample.nadhPath;
        else
            channelPath = sample.fadPath;
        end
        filePrefix = '';
        for t = 1:numel(tokens)
            [filePath, thisPrefix] = resolveFlimTokenFile(channelPath, tokens{t}, filePrefix);
            if isempty(filePrefix)
                filePrefix = thisPrefix;
            end
            fileInfo = dir(filePath);
            if numel(fileInfo) ~= 1 || fileInfo.isdir
                error('buildRunInputInventory:InvalidInputFile', ...
                    'Could not obtain ordinary-file metadata for:\n  %s', filePath);
            end
            [sha256, sha256Available, sha256Error] = computeFileSHA256(filePath);

            entryIndex = entryIndex + 1;
            inventory(entryIndex, 1) = struct( ...
                'label', char(sample.label), ...
                'channel', channel, ...
                'token', tokens{t}, ...
                'relativePath', relativeToDatasetRoot(filePath, dataset.root), ...
                'bytes', double(fileInfo.bytes), ...
                'modifiedTime', formatModifiedTime(fileInfo.datenum), ...
                'modifiedTimePosixSeconds', datenumToPosixSeconds(fileInfo.datenum), ...
                'sha256', sha256, ...
                'sha256Available', sha256Available, ...
                'sha256Error', sha256Error);
        end
    end
end
end

function entry = emptyInventoryEntry()
entry = struct('label', '', 'channel', '', 'token', '', 'relativePath', '', ...
    'bytes', 0, 'modifiedTime', '', 'modifiedTimePosixSeconds', NaN, ...
    'sha256', '', 'sha256Available', false, 'sha256Error', '');
end

function relativePath = relativeToDatasetRoot(filePath, datasetRoot)
filePath = char(filePath);
datasetRoot = char(datasetRoot);
rootWithSeparator = [datasetRoot, filesep];
if startsWith(filePath, rootWithSeparator)
    relativePath = filePath((numel(rootWithSeparator) + 1):end);
elseif strcmp(filePath, datasetRoot)
    relativePath = '.';
else
    error('buildRunInputInventory:OutsideDatasetRoot', ...
        'Resolved input path is not below dataset.root:\n  %s', filePath);
end
end

function textValue = formatModifiedTime(fileDatenum)
timestamp = datetime(fileDatenum, 'ConvertFrom', 'datenum', ...
    'Format', "yyyy-MM-dd'T'HH:mm:ss.SSS");
textValue = char(timestamp);
end

function secondsValue = datenumToPosixSeconds(fileDatenum)
timestamp = datetime(fileDatenum, 'ConvertFrom', 'datenum');
secondsValue = seconds(timestamp - datetime(1970, 1, 1));
end
