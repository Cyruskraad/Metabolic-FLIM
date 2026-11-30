function report = validateDatasetLifetimeUnits(dataset, mode, requestedInputUnit)
%VALIDATEDATASETLIFETIMEUNITS Verify lifetime units across every sample.
%   REPORT = VALIDATEDATASETLIFETIMEUNITS(DATASET, MODE, UNIT) reads the
%   lifetime TIFFs consumed by MODE in both fluorophore channels and
%   verifies that one conversion to nanoseconds is valid for the complete
%   dataset. Mixed seconds/nanoseconds exports fail before segmentation.

mode = char(validatestring(mode, {'lowres', 'highres'}, mfilename, 'mode'));
requestedInputUnit = char(validatestring(requestedInputUnit, ...
    {'auto', 'seconds', 'nanoseconds'}, mfilename, 'requestedInputUnit'));
if ~isstruct(dataset) || ~isscalar(dataset) || ...
        ~isfield(dataset, 'labelDirs') || isempty(dataset.labelDirs)
    error('validateDatasetLifetimeUnits:InvalidDataset', ...
        'dataset.labelDirs must contain at least one discovered sample.');
end
labelDirs = dataset.labelDirs;
if ~all(isfield(labelDirs, {'label', 'nadhPath', 'fadPath'}))
    error('validateDatasetLifetimeUnits:InvalidDataset', ...
        'Each sample must contain label, nadhPath, and fadPath fields.');
end

if strcmp(mode, 'lowres')
    tokens = {'Tau[1]', 'Tau[2]', 'tau_Av_Int', 'tau_Av_Amp'};
else
    tokens = {'tau_Av_Amp'};
end

template = struct('label', '', 'channel', '', 'token', '', 'file', '', ...
    'requestedInputUnit', '', 'resolvedInputUnit', '', ...
    'scaleToNanoseconds', NaN, 'rawPositiveMedian', NaN, ...
    'convertedPositiveMedian_ns', NaN, 'positiveFinitePixelCount', 0);
records = repmat(template, numel(labelDirs) * 2 * numel(tokens), 1);
recordIndex = 0;
for sampleIndex = 1:numel(labelDirs)
    for channelIndex = 1:2
        if channelIndex == 1
            channel = 'NADH';
            channelDir = labelDirs(sampleIndex).nadhPath;
        else
            channel = 'FAD';
            channelDir = labelDirs(sampleIndex).fadPath;
        end
        prefix = '';
        for tokenIndex = 1:numel(tokens)
            token = tokens{tokenIndex};
            try
                [file, prefix] = resolveFlimTokenFile(channelDir, token, prefix);
                image = imread(file);
                [~, info] = convertLifetimeImageToNanoseconds(image, requestedInputUnit);
            catch ME
                error('validateDatasetLifetimeUnits:InvalidLifetimeInput', ...
                    ['Cannot verify lifetime units for sample "%s", channel %s, ' ...
                     'token "%s": %s [%s].'], ...
                    char(string(labelDirs(sampleIndex).label)), channel, token, ...
                    ME.message, ME.identifier);
            end
            recordIndex = recordIndex + 1;
            records(recordIndex).label = char(string(labelDirs(sampleIndex).label));
            records(recordIndex).channel = channel;
            records(recordIndex).token = token;
            records(recordIndex).file = file;
            records(recordIndex).requestedInputUnit = info.requestedInputUnit;
            records(recordIndex).resolvedInputUnit = info.resolvedInputUnit;
            records(recordIndex).scaleToNanoseconds = info.scaleToNanoseconds;
            records(recordIndex).rawPositiveMedian = info.rawPositiveMedian;
            records(recordIndex).convertedPositiveMedian_ns = ...
                info.convertedPositiveMedian_ns;
            records(recordIndex).positiveFinitePixelCount = ...
                info.positiveFinitePixelCount;
        end
    end
end

resolved = unique({records.resolvedInputUnit});
if numel(resolved) ~= 1
    unitDetails = arrayfun(@(r) sprintf('%s/%s/%s=%s', ...
        r.label, r.channel, r.token, r.resolvedInputUnit), records, ...
        'UniformOutput', false);
    error('validateDatasetLifetimeUnits:MixedUnits', ...
        ['Lifetime TIFFs resolve to mixed input units; one dataset-wide ' ...
         'conversion would be invalid: %s'], strjoin(unitDetails, '; '));
end

report = struct();
report.consistent = true;
report.mode = mode;
report.requestedInputUnit = requestedInputUnit;
report.resolvedInputUnit = resolved{1};
report.scaleToNanoseconds = records(1).scaleToNanoseconds;
report.nSamples = numel(labelDirs);
report.nFilesChecked = numel(records);
report.records = records;
report.outputUnit = 'nanoseconds';
end
