function writeFlimParameterTiff(filePath, imageData, pixelSize_um, description)
%WRITEFLIMPARAMETERTIFF Write one FLIM parameter map as a real-format TIFF.
%
%   WRITEFLIMPARAMETERTIFF(FILEPATH, IMAGEDATA, PIXELSIZE_UM, DESCRIPTION)
%   writes IMAGEDATA (a 2-D numeric matrix) to FILEPATH as a single-
%   channel, 32-bit IEEE-float TIFF carrying the same tag set the real
%   acquisition software (SymPhoTime 64) writes into every FLIM parameter
%   TIFF in this project's real datasets:
%
%       BitsPerSample = 32, SampleFormat = IEEEFP (float, not integer)
%       Photometric   = MinIsBlack, SamplesPerPixel = 1
%       ResolutionUnit = Centimeter, XResolution/YResolution set so that
%       FLIM_Pipeline's detectSpatialScale.m recovers PIXELSIZE_UM exactly.
%
%   This uses the low-level Tiff class rather than IMWRITE, because
%   IMWRITE cannot produce a float-sample TIFF with explicit resolution
%   tags (confirmed against the real pipeline's own
%   tests/testScaleDetection.m, which uses the same Tiff-class approach
%   for the same reason).
%
%   INPUTS
%       filePath      - destination .tiff path (parent folder must exist).
%       imageData     - 2-D numeric matrix (any real class; cast to
%                       single before writing).
%       pixelSize_um  - scalar, physical pixel size in micrometers/pixel.
%                       Converted to XResolution/YResolution (pixels per
%                       centimeter) via pixelsPerCm = 1e4 / pixelSize_um,
%                       the exact inverse of FLIM_Pipeline's
%                       detectSpatialScale.m conversion.
%       description   - char/string, written as the TIFF ImageDescription
%                       tag (e.g. 'Events[Cnts]'), matching the real
%                       files' convention purely for cosmetic realism -
%                       nothing in FLIM_Pipeline reads this tag.
%
%   See also GENERATESYNTHETICDATASET, DETECTSPATIALSCALE (FLIM_Pipeline).

if size(imageData, 3) ~= 1
    error('writeFlimParameterTiff:NotSingleChannel', ...
        'imageData must be a 2-D single-channel image.');
end

parentDir = fileparts(filePath);
if ~isfolder(parentDir)
    mkdir(parentDir);
end

pixelsPerCm = 1e4 / pixelSize_um;

t = Tiff(filePath, 'w');
tagstruct = struct();
tagstruct.ImageLength         = size(imageData, 1);
tagstruct.ImageWidth          = size(imageData, 2);
tagstruct.Photometric         = Tiff.Photometric.MinIsBlack;
tagstruct.BitsPerSample       = 32;
tagstruct.SamplesPerPixel     = 1;
tagstruct.SampleFormat        = Tiff.SampleFormat.IEEEFP;
tagstruct.PlanarConfiguration = Tiff.PlanarConfiguration.Chunky;
tagstruct.Compression         = Tiff.Compression.None;
tagstruct.ResolutionUnit      = Tiff.ResolutionUnit.Centimeter;
tagstruct.XResolution         = pixelsPerCm;
tagstruct.YResolution         = pixelsPerCm;
tagstruct.ImageDescription    = char(description);
t.setTag(tagstruct);
t.write(single(imageData));
t.close();

end
