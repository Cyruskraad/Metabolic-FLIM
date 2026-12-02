function written = saveSegmentationLabelMasks(outputRoot, label, segResult, mode, pixelSize_um)
%SAVESEGMENTATIONLABELMASKS Write the masks used for measurement as
%lossless label images.
%
%   written = saveSegmentationLabelMasks(outputRoot, label, segResult, mode, pixelSize_um)
%
%   Files go to <outputRoot>/<valid label>/ next to the rendered overlays:
%     lowres   <label>_CellLabels.tif      uint16 instance labels
%     highres  <label>_CellLabels.tif      uint16 instance labels
%              <label>_NucleusMask.tif     uint8 0/1
%              <label>_CytoplasmMask.tif   uint8 0/1 (if provided)
%              <label>_MitoMask.tif        uint8 0/1
%   plus <label>_LabelMasks.json with the pixel size, the label count and
%   the SHA-256 of every file. Instance numbering follows the segmentation
%   result; in the high-resolution branch, cell k is the row whose CellID
%   ends in _Cell<k>. The rendered *_Masks.tiff/*_Segmented_area.tiff
%   figures remain the visual record; these files are the measurement
%   record.
%
%   See also PROCESSLOWRESSAMPLE, PROCESSHIGHRESSAMPLE, COMPUTEFILESHA256.

sampleDir = fullfile(outputRoot, matlab.lang.makeValidName(label));
if ~isfolder(sampleDir)
    mkdir(sampleDir);
end
stem = matlab.lang.makeValidName(label);
written = struct('name', {}, 'path', {}, 'sha256', {});

switch mode
    case 'lowres'
        instances = segResult.labeledMask;
        written = writeOne(written, sampleDir, [stem '_CellLabels.tif'], toUint16(instances), pixelSize_um);
    case 'highres'
        instances = segResult.instanceLabels;
        written = writeOne(written, sampleDir, [stem '_CellLabels.tif'], toUint16(instances), pixelSize_um);
        written = writeOne(written, sampleDir, [stem '_NucleusMask.tif'], uint8(segResult.nucleiMask ~= 0), pixelSize_um);
        if isfield(segResult, 'cytoplasmMask') && ~isempty(segResult.cytoplasmMask)
            written = writeOne(written, sampleDir, [stem '_CytoplasmMask.tif'], uint8(segResult.cytoplasmMask ~= 0), pixelSize_um);
        end
        written = writeOne(written, sampleDir, [stem '_MitoMask.tif'], uint8(segResult.mitoMask ~= 0), pixelSize_um);
    otherwise
        error('saveSegmentationLabelMasks:UnknownMode', 'Unknown mode ''%s''.', mode);
end

% num2cell keeps "files" a JSON array even when a single mask is written.
sidecar = struct('label', char(label), 'mode', mode, 'pixelSize_um', pixelSize_um, ...
    'instanceCount', double(max(instances(:))), 'files', {num2cell(written)});
fid = fopen(fullfile(sampleDir, [stem '_LabelMasks.json']), 'w');
cleaner = onCleanup(@() fclose(fid));
fwrite(fid, jsonencode(sidecar, 'PrettyPrint', true));
end

function written = writeOne(written, folder, name, image, pixelSize_um)
path = fullfile(folder, name);
t = Tiff(path, 'w');
closer = onCleanup(@() t.close());
tags.ImageLength = size(image, 1);
tags.ImageWidth = size(image, 2);
tags.Photometric = Tiff.Photometric.MinIsBlack;
tags.BitsPerSample = 8 * numel(typecast(cast(0, class(image)), 'uint8'));
tags.SamplesPerPixel = 1;
tags.SampleFormat = Tiff.SampleFormat.UInt;
tags.PlanarConfiguration = Tiff.PlanarConfiguration.Chunky;
tags.Compression = Tiff.Compression.LZW;
% Physical scale in pixels per centimetre so readers recover micrometres.
tags.ResolutionUnit = Tiff.ResolutionUnit.Centimeter;
tags.XResolution = 1e4 / pixelSize_um;
tags.YResolution = 1e4 / pixelSize_um;
tags.Software = 'Metabolic FLIM Pipeline saveSegmentationLabelMasks';
t.setTag(tags);
t.write(image);
clear closer
written(end+1) = struct('name', name, 'path', name, 'sha256', computeFileSHA256(path));
end

function out = toUint16(labels)
if max(labels(:)) > intmax('uint16')
    error('saveSegmentationLabelMasks:TooManyLabels', 'More than 65535 instances.');
end
out = uint16(labels);
end
