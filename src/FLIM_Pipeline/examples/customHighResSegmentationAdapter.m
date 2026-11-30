function result = customHighResSegmentationAdapter(context)
%CUSTOMHIGHRESSEGMENTATIONADAPTER Minimal copy-ready high-res adapter.
%   This example returns cell instances only. A multiclass model may also
%   return nucleiMask, mitoMask, and cytoplasmMask and declare the matching
%   capabilities. Adjacent integer labels remain separate cells.

image = mat2gray(double(context.segmentationImage));
threshold = graythresh(image);
cellMask = image > threshold;
minimumArea = optionOr(context.options, 'minimumArea_px', 1);
cellMask = bwareaopen(cellMask, minimumArea);

result = struct();
result.instanceLabels = double(bwlabel(cellMask));
result.capabilities = {'cell'};
result.provenance = struct( ...
    'adapterName', 'custom-highres-example', ...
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
