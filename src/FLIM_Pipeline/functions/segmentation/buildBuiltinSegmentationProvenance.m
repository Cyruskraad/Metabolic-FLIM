function provenance = buildBuiltinSegmentationProvenance(mode, method, config)
%BUILDBUILTINSEGMENTATIONPROVENANCE Describe the built-in segmentation path.
%   Custom adapters provide their own provenance. This helper gives the
%   same table/manifest fields to the built-in Cellpose, U-Net, and
%   classical paths.

mode = validatestring(mode, {'lowres', 'highres'}, mfilename, 'mode');
method = validatestring(method, {'ai', 'classical', 'custom'}, mfilename, 'method');

adapterVersion = '1.0.0';
modelId = '';
modelPath = '';
modelSHA256 = '';
if strcmp(method, 'custom')
    adapterName = ['legacy-', mode, '-segmentationFcn'];
    preprocessing = 'Not declared by the legacy branch-specific callback.';
elseif strcmp(mode, 'lowres')
    if strcmp(method, 'ai')
        adapterName = 'builtin-lowres-cellpose';
        modelId = ['cellpose:', char(config.lowRes.cellposeModel)];
        preprocessing = 'Pipeline low-resolution preprocessing followed by MATLAB Cellpose.';
    else
        adapterName = 'builtin-lowres-classical';
        adapterVersion = '1.1.0';
        preprocessing = 'Low-resolution Events preprocessing, Otsu threshold and disk opening (radius 2 px) without closing.';
    end
else
    if strcmp(method, 'ai')
        adapterName = 'builtin-highres-unet';
        preprocessing = 'Provided multiclass U-Net wrapper preprocessing.';
        if isfield(config, 'segmentationModelProvenance') && ...
                isstruct(config.segmentationModelProvenance) && ...
                isscalar(config.segmentationModelProvenance)
            modelInfo = config.segmentationModelProvenance;
            if isfield(modelInfo, 'path')
                modelPath = char(string(modelInfo.path));
                [~, modelBase, modelExtension] = fileparts(modelPath);
                modelId = [modelBase, modelExtension];
            end
            if isfield(modelInfo, 'sha256')
                modelSHA256 = char(string(modelInfo.sha256));
            end
        end
        if isempty(modelId)
            modelId = 'provided-multiclass-unet';
        end
    else
        adapterName = 'builtin-highres-classical';
        preprocessing = 'Otsu and morphology whole-cell fallback.';
    end
end

provenance = struct( ...
    'adapterName', adapterName, ...
    'adapterVersion', adapterVersion, ...
    'modelId', modelId, ...
    'modelPath', modelPath, ...
    'modelSHA256', modelSHA256, ...
    'options', struct('segmentationMethod', method), ...
    'preprocessing', preprocessing);
end
