function result = referenceMaskSegmentationAdapter(context)
%REFERENCEMASKSEGMENTATIONADAPTER Feed a synthetic field's reference masks to the pipeline.
%
%   Use as config.highRes.segmentationAdapter or
%   config.lowRes.segmentationAdapter with
%   config.<branch>.segmentationOptions.referenceMaskRoot set to a dataset's
%   GroundTruth/Masks folder. For the acquisition named in
%   context.sampleLabel the adapter returns the reference cell labels and,
%   at high resolution, the nucleus, cytoplasm and mitochondrial masks.
%
%   This isolates measurement from segmentation: with the true masks, any
%   difference between an exported value and the dataset's known value
%   comes from pixel noise and the pipeline's arithmetic, not from mask
%   errors. It exercises the documented custom-adapter interface, records
%   itself in the run provenance, and needs no trained model.
%
%   See also GENERATEEXAMPLEDATASET, SCOREEXAMPLERUN.

root = context.options.referenceMaskRoot;
stem = fullfile(root, context.sampleLabel);
labels = double(imread([stem '_CellLabels.tif']));
if ~isequal(size(labels), size(context.segmentationImage))
    error('referenceMaskSegmentationAdapter:SizeMismatch', ...
        'Reference labels for %s do not match the image size.', context.sampleLabel);
end
% Consecutive labels 1..n, as the adapter contract requires.
[~, ~, relabelled] = unique(labels(:));
present = unique(labels(:));
if present(1) == 0
    labels(:) = relabelled - 1;
else
    labels(:) = relabelled;
end

result = struct();
result.instanceLabels = labels;
switch context.mode
    case 'lowres'
        result.capabilities = {'cell'};
    case 'highres'
        result.nucleiMask = logical(imread([stem '_NucleusMask.tif'])) & labels > 0;
        result.cytoplasmMask = logical(imread([stem '_CytoplasmMask.tif'])) & labels > 0;
        result.mitoMask = logical(imread([stem '_MitoMask.tif'])) & labels > 0;
        result.capabilities = {'cell', 'nucleus', 'mito', 'cytoplasm'};
end
result.provenance = struct( ...
    'adapterName', 'synthetic-reference-masks', ...
    'adapterVersion', '1.0.0', ...
    'modelId', 'none (reference masks of a synthetic dataset)', ...
    'modelPath', '', ...
    'modelSHA256', '', ...
    'options', context.options, ...
    'preprocessing', 'none; reads GroundTruth/Masks/<label>_*.tif');
end
