function result = customLowResSegmentationAdapter(context)
%CUSTOMLOWRESSEGMENTATIONADAPTER Minimal copy-ready low-res adapter.
%   Replace the threshold block with inference from your own model. Keep
%   the function signature and returned instanceLabels/provenance fields.

image = mat2gray(double(context.segmentationImage));
threshold = graythresh(image);
cellMask = image > threshold;
minimumArea = optionOr(context.options, 'minimumArea_px', 1);
cellMask = bwareaopen(cellMask, minimumArea);

result = struct();
result.instanceLabels = double(bwlabel(cellMask));
result.capabilities = {'cell'};
result.provenance = struct( ...
    'adapterName', 'custom-lowres-example', ...
    'adapterVersion', '1.0.0', ...
    'modelId', 'replace-with-your-model-id', ...
    'modelPath', '', ...
    'modelSHA256', '', ...
    'options', context.options, ...
    'preprocessing', 'mat2gray + Otsu example; replace with model-specific preprocessing');
end

function value = optionOr(options, fieldName, defaultValue)
if isfield(options, fieldName)
    value = options.(fieldName);
else
    value = defaultValue;
end
end
