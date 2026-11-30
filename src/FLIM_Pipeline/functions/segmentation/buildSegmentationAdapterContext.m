function context = buildSegmentationAdapterContext(mode, sampleLabel, pixelSize_um, nadh, fad, branchConfig)
%BUILDSEGMENTATIONADAPTERCONTEXT Build the common custom-model input API.
%   CONTEXT is the sole input to config.lowRes/highRes.segmentationAdapter.
%   Images are the pipeline-loaded, post-crop representations used by the
%   analysis branch. Adapter output coordinates must match these pixels.

mode = validatestring(mode, {'lowres', 'highres'}, mfilename, 'mode');
if ~(ischar(sampleLabel) || (isstring(sampleLabel) && isscalar(sampleLabel)))
    error('buildSegmentationAdapterContext:InvalidSampleLabel', ...
        'sampleLabel must be a character vector or scalar string.');
end
if ~(isnumeric(pixelSize_um) && isreal(pixelSize_um) && isscalar(pixelSize_um) && ...
        isfinite(pixelSize_um) && pixelSize_um > 0)
    error('buildSegmentationAdapterContext:InvalidPixelSize', ...
        'pixelSize_um must be a finite positive scalar.');
end
if ~(isstruct(nadh) && isscalar(nadh) && isfield(nadh, 'events') && ...
        isstruct(fad) && isscalar(fad) && isfield(fad, 'events'))
    error('buildSegmentationAdapterContext:InvalidImages', ...
        'nadh and fad must be scalar loaded-channel structs containing events.');
end
if ~isequal(size(nadh.events), size(fad.events))
    error('buildSegmentationAdapterContext:ImageSizeMismatch', ...
        'NADH and FAD event images must have identical dimensions.');
end
if ~(isstruct(branchConfig) && isscalar(branchConfig) && ...
        isfield(branchConfig, 'segmentationOptions') && ...
        isstruct(branchConfig.segmentationOptions) && ...
        isscalar(branchConfig.segmentationOptions))
    error('buildSegmentationAdapterContext:InvalidBranchConfig', ...
        'branchConfig must contain scalar-struct segmentationOptions.');
end

context = struct();
context.apiVersion = '1.0';
context.mode = mode;
context.sampleLabel = char(sampleLabel);
context.pixelSize_um = double(pixelSize_um);
context.segmentationImage = nadh.events;
context.images = struct('nadh', nadh, 'fad', fad);
context.branchConfig = branchConfig;
context.options = branchConfig.segmentationOptions;
context.coordinateFrame = 'post-pipeline-crop input pixels';
end
