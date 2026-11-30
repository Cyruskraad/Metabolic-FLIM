function [referenceScale, report] = validateDatasetSpatialScale(dataset, varargin)
%VALIDATEDATASETSPATIALSCALE Require one physical scale across a dataset.
%
%   [REFERENCE, REPORT] = VALIDATEDATASETSPATIALSCALE(DATASET) resolves
%   the Events TIFF in every discovered sample, reads its physical scale,
%   and errors before processing if any sample is anisotropic, lacks
%   usable metadata, or disagrees with the first sample. The pipeline uses
%   one scalar pixel size for all area, length, distance, and scale-bar
%   calculations, so silently continuing with a mixed-scale dataset would
%   make those outputs scientifically invalid.
%
%   [...] = VALIDATEDATASETSPATIALSCALE(..., 'OverridePixelSize_um', PX)
%   passes the same explicit, finite positive override to every sample.
%   This is appropriate when acquisition metadata are absent but the
%   researcher has independently confirmed that all samples share PX.
%
%   REPORT contains the per-sample NADH/FAD TIFF paths, source, and pixel
%   size. On a successful return REPORT.consistent is true. Failures are
%   deliberately fatal and include the affected sample and underlying
%   metadata error.
%
%   See also DETECTSPATIALSCALE, DISCOVERDATASET, RESOLVEFLIMTOKENFILE.

p = inputParser;
addRequired(p, 'dataset', @(x) isstruct(x) && isscalar(x));
addParameter(p, 'OverridePixelSize_um', [], @(x) true);
parse(p, dataset, varargin{:});
overridePx = p.Results.OverridePixelSize_um;

if ~isempty(overridePx) && ...
        (~isnumeric(overridePx) || ~isscalar(overridePx) || ~isreal(overridePx) || ...
         ~isfinite(overridePx) || overridePx <= 0)
    error('validateDatasetSpatialScale:InvalidOverride', ...
        'OverridePixelSize_um must be a finite, real, positive numeric scalar (got %s).', ...
        mat2str(overridePx));
end

if ~isfield(dataset, 'labelDirs') || isempty(dataset.labelDirs)
    error('validateDatasetSpatialScale:NoSamples', ...
        'The discovered dataset contains no sample label directories.');
end

labelDirs = dataset.labelDirs;
requiredFields = {'label', 'nadhPath', 'fadPath'};
if ~all(isfield(labelDirs, requiredFields))
    error('validateDatasetSpatialScale:InvalidDataset', ...
        'dataset.labelDirs must contain label, nadhPath, and fadPath fields.');
end

nSamples = numel(labelDirs);
sampleTemplate = struct('label', '', 'file', '', 'fadFile', '', ...
    'pixelSize_um', NaN, 'source', '', 'sourceDetail', '', ...
    'fadSource', '', 'fadSourceDetail', '');
sampleScales = repmat(sampleTemplate, nSamples, 1);

for i = 1:nSamples
    label = char(string(labelDirs(i).label));
    try
        referenceTiff = resolveFlimTokenFile(labelDirs(i).nadhPath, 'Events');
        scaleInfo = detectSpatialScale(referenceTiff, ...
            'OverridePixelSize_um', overridePx);
        fadReferenceTiff = resolveFlimTokenFile(labelDirs(i).fadPath, 'Events');
        fadScaleInfo = detectSpatialScale(fadReferenceTiff, ...
            'OverridePixelSize_um', overridePx);
    catch ME
        error('validateDatasetSpatialScale:SampleScaleInvalid', ...
            'Cannot verify spatial scale for sample "%s": %s [%s].', ...
            label, ME.message, ME.identifier);
    end

    channelDelta = abs(scaleInfo.pixelSize_um - fadScaleInfo.pixelSize_um);
    channelTolerance = max(1e-6 * max(abs(scaleInfo.pixelSize_um), ...
        abs(fadScaleInfo.pixelSize_um)), 1e-12);
    if channelDelta > channelTolerance
        error('validateDatasetSpatialScale:ChannelScaleMismatch', ...
            ['Sample "%s" has different NADH and FAD physical scales ' ...
             '(NADH %.12g um/pixel; FAD %.12g um/pixel). Both channels ' ...
             'must share one registered physical sampling grid.'], ...
            label, scaleInfo.pixelSize_um, fadScaleInfo.pixelSize_um);
    end

    sampleScales(i).label = label;
    sampleScales(i).file = referenceTiff;
    sampleScales(i).fadFile = fadReferenceTiff;
    sampleScales(i).pixelSize_um = scaleInfo.pixelSize_um;
    sampleScales(i).source = scaleInfo.source;
    sampleScales(i).sourceDetail = scaleInfo.sourceDetail;
    sampleScales(i).fadSource = fadScaleInfo.source;
    sampleScales(i).fadSourceDetail = fadScaleInfo.sourceDetail;

    if i == 1
        referenceScale = scaleInfo;
        referenceLabel = label;
    else
        delta = abs(scaleInfo.pixelSize_um - referenceScale.pixelSize_um);
        tolerance = max(1e-6 * max(abs(scaleInfo.pixelSize_um), ...
            abs(referenceScale.pixelSize_um)), 1e-12);
        if delta > tolerance
            error('validateDatasetSpatialScale:InconsistentScale', ...
                ['Sample "%s" reports %.12g um/pixel, but reference sample "%s" ' ...
                 'reports %.12g um/pixel. One scalar scale cannot be applied ' ...
                 'safely to this mixed-scale dataset.'], ...
                label, scaleInfo.pixelSize_um, referenceLabel, ...
                referenceScale.pixelSize_um);
        end
    end
end

report = struct();
report.consistent = true;
report.nSamples = nSamples;
report.referenceSample = referenceLabel;
report.sampleScales = sampleScales;
report.toleranceRule = 'abs(delta) <= max(1e-6*max(abs(scales)), 1e-12)';

end
