function scaleInfo = detectSpatialScale(tiffPath, varargin)
%DETECTSPATIALSCALE Determine physical pixel size (um/pixel) from TIFF metadata.
%
%   SCALEINFO = DETECTSPATIALSCALE(TIFFPATH) reads the XResolution,
%   YResolution and ResolutionUnit tags from the TIFF file at TIFFPATH
%   using MATLAB's built-in IMFINFO (no toolbox required) and returns a
%   struct describing the physical pixel size of that image.
%
%   Precedence order for determining scale (documented, most to least
%   authoritative):
%     1. 'OverridePixelSize_um' name-value pair, if supplied - an
%        explicit, user-confirmed manual value (see
%        config.pixelSizeOverride_um in getDefaultConfig.m).
%     2. TIFF XResolution/YResolution + ResolutionUnit tags - written
%        directly by the acquisition software (SymPhoTime 64, for this
%        project's data). Verified in ENGINEERING_LOG.md to exactly
%        reproduce both scale constants that were previously hardcoded
%        in the original scripts (0.4 um/px high-res, 3.3333 um/px
%        low-res), across every sample condition checked.
%     3. NONE. If neither is available or the tags are not physical
%        (ResolutionUnit = 1, "no absolute unit"), this function throws
%        a clear, descriptive error rather than guessing a scale from
%        image dimensions or any other heuristic (Phase 6 requirement -
%        do not invent a spatial scale).
%     TIFFs with any material X/Y pixel-size mismatch are rejected (only
%     round-off-level differences are tolerated), rather than averaged,
%     because downstream analyses currently accept one scalar pixel size
%     and do not propagate separate X/Y spacing.
%
%   Inputs:
%       tiffPath - path to a representative TIFF file from the dataset
%                  whose scale is being determined (typically the
%                  "Events" channel image for the sample being processed).
%
%   Name-Value pairs:
%       'OverridePixelSize_um' - positive scalar. When supplied, TIFF
%                                 metadata is not read for the pixel size
%                                 (image dimensions are still read, to
%                                 report field of view).
%
%   Output SCALEINFO fields:
%       pixelSize_um  - scalar, isotropic physical pixel size (um/pixel).
%       source        - 'override' | 'tiff-metadata'
%       sourceDetail  - human-readable string identifying exactly where
%                        the value came from, for the scale-detection
%                        report (e.g. "TIFF XResolution/YResolution tags
%                        (ExampleCells_Control2_Events.tiff)").
%       imageSize_px  - [rows, cols] of the reference TIFF.
%       fov_um        - [height, width] physical field of view in um.
%
%   Units: micrometers (um) throughout. All downstream scale-dependent
%   calculations (segmentation cell-diameter conversion, mitochondrial
%   network length, zonal-distance thresholds, scale bars) must be given
%   scaleInfo.pixelSize_um from this function rather than a local
%   constant.
%
%   See also GETDEFAULTCONFIG, VALIDATEINPUTDATA, DETECTRESOLUTIONMODE.

p = inputParser;
addRequired(p, 'tiffPath', @(x) ischar(x) || isstring(x));
addParameter(p, 'OverridePixelSize_um', [], ...
    @(x) true); % validate explicitly below for stable, descriptive IDs
parse(p, tiffPath, varargin{:});
tiffPath   = char(p.Results.tiffPath);
overridePx = p.Results.OverridePixelSize_um;

if ~isempty(overridePx) && ...
        (~isnumeric(overridePx) || ~isscalar(overridePx) || ~isreal(overridePx) || ...
         ~isfinite(overridePx) || overridePx <= 0)
    error('detectSpatialScale:InvalidOverride', ...
        ['OverridePixelSize_um must be a finite, real, positive numeric scalar ' ...
         '(um/pixel); got %s.'], mat2str(overridePx));
end

if ~isfile(tiffPath)
    error('detectSpatialScale:FileNotFound', ...
        ['Reference TIFF file not found: %s\n' ...
         'Cannot determine spatial scale without a valid image to read metadata from.'], ...
        tiffPath);
end

info = imfinfo(tiffPath);
info = info(1);

scaleInfo = struct();
scaleInfo.imageSize_px = [info.Height, info.Width];

if ~isempty(overridePx)
    scaleInfo.pixelSize_um = overridePx;
    scaleInfo.source       = 'override';
    scaleInfo.sourceDetail = sprintf('User-supplied override (pixelSizeOverride_um = %.6g um/px)', overridePx);
    scaleInfo.fov_um       = scaleInfo.imageSize_px * overridePx;
    return;
end

hasX    = isfield(info, 'XResolution')    && ~isempty(info.XResolution);
hasY    = isfield(info, 'YResolution')    && ~isempty(info.YResolution);
hasUnit = isfield(info, 'ResolutionUnit') && ~isempty(info.ResolutionUnit);

if ~(hasX && hasY && hasUnit)
    error('detectSpatialScale:NoMetadata', ...
        ['Required spatial-scale metadata (XResolution/YResolution/ResolutionUnit) ' ...
         'was not found in:\n  %s\n' ...
         'Spatial measurements cannot be calculated safely without it.\n' ...
         'If you are certain of the correct pixel size for this dataset, set ' ...
         'config.pixelSizeOverride_um explicitly and re-run.'], tiffPath);
end

% TIFF spec ResolutionUnit tag: 1 = none/unspecified, 2 = inch,
% 3 = centimeter. MATLAB's imfinfo, in this environment (R2025b),
% returns this ALREADY TRANSLATED to a human-readable char value
% ('None' | 'Inch' | 'Centimeter'), confirmed by direct execution
% against real project TIFFs - NOT the raw numeric tag code. Handle both
% representations defensively (numeric for older/other MATLAB releases
% or alternate TIFF readers, char/string for this one) rather than
% assuming one, since this was wrong on first execution here.
resUnitRaw = info.ResolutionUnit;
if isnumeric(resUnitRaw)
    switch resUnitRaw
        case 2
            cmPerUnit = 2.54;   % 1 inch = 2.54 cm
        case 3
            cmPerUnit = 1;
        otherwise
            error('detectSpatialScale:UnsupportedResolutionUnit', ...
                ['TIFF ResolutionUnit = %d in:\n  %s\n' ...
                 'is not a physical unit (1 = "no absolute unit specified"). ' ...
                 'Cannot compute a physical pixel size from this file.\n' ...
                 'Set config.pixelSizeOverride_um explicitly if you know the correct value.'], ...
                resUnitRaw, tiffPath);
    end
else
    switch lower(strtrim(char(resUnitRaw)))
        case 'inch'
            cmPerUnit = 2.54;
        case 'centimeter'
            cmPerUnit = 1;
        otherwise
            error('detectSpatialScale:UnsupportedResolutionUnit', ...
                ['TIFF ResolutionUnit = "%s" in:\n  %s\n' ...
                 'is not a recognized physical unit ("Inch" or "Centimeter" expected; ' ...
                 '"None" means no absolute unit was specified by the acquisition software). ' ...
                 'Cannot compute a physical pixel size from this file.\n' ...
                 'Set config.pixelSizeOverride_um explicitly if you know the correct value.'], ...
                char(resUnitRaw), tiffPath);
    end
end

pixelsPerCmX = resolutionTagToScalar(info.XResolution);
pixelsPerCmY = resolutionTagToScalar(info.YResolution);

if ~isfinite(pixelsPerCmX) || ~isfinite(pixelsPerCmY) || ...
        ~isreal(pixelsPerCmX) || ~isreal(pixelsPerCmY) || ...
        pixelsPerCmX <= 0 || pixelsPerCmY <= 0
    error('detectSpatialScale:InvalidResolution', ...
        ['TIFF XResolution/YResolution in %s must be finite, real, and ' ...
         'strictly positive; cannot compute pixel size.'], tiffPath);
end

pxSizeX_um = (1 / pixelsPerCmX) * cmPerUnit * 1e4;   % cm/px -> um/px
pxSizeY_um = (1 / pixelsPerCmY) * cmPerUnit * 1e4;

if ~isfinite(pxSizeX_um) || ~isfinite(pxSizeY_um) || ...
        ~isreal(pxSizeX_um) || ~isreal(pxSizeY_um) || ...
        pxSizeX_um <= 0 || pxSizeY_um <= 0
    error('detectSpatialScale:InvalidResolution', ...
        ['TIFF XResolution/YResolution in %s produce a non-finite or ' ...
         'non-positive physical pixel size; cannot compute scale safely.'], tiffPath);
end

relDiff = abs(pxSizeX_um - pxSizeY_um) / max(pxSizeX_um, pxSizeY_um);
% The scalar-scale contract cannot preserve true anisotropy. Allow only a
% tiny numerical round-off tolerance; acquisition metadata that differ by
% even a sub-percent amount must be corrected or explicitly resampled by
% the caller before entering this pipeline.
if relDiff > 1e-12
    error('detectSpatialScale:AnisotropicPixels', ...
        ['X and Y pixel sizes in %s differ by %.1f%% (X = %.4f um, Y = %.4f um). ' ...
         'This pipeline requires isotropic pixels because downstream masks and ' ...
         'physical distances accept one scalar pixel size.'], ...
        tiffPath, relDiff * 100, pxSizeX_um, pxSizeY_um);
end

scaleInfo.pixelSize_um = mean([pxSizeX_um, pxSizeY_um]);
scaleInfo.source       = 'tiff-metadata';
[~, fname, fext]       = fileparts(tiffPath);
scaleInfo.sourceDetail = sprintf('TIFF XResolution/YResolution tags (%s%s)', fname, fext);
scaleInfo.fov_um       = scaleInfo.imageSize_px * scaleInfo.pixelSize_um;

end

function v = resolutionTagToScalar(tagValue)
% MATLAB's imfinfo typically returns XResolution/YResolution as an
% already-divided double. Some TIFF variants expose the raw rational
% [numerator, denominator] pair instead; handle both defensively.
if ~isnumeric(tagValue) || ~isreal(tagValue)
    error('detectSpatialScale:InvalidResolution', ...
        'TIFF XResolution/YResolution must be real numeric values.');
elseif isscalar(tagValue)
    v = double(tagValue);
elseif numel(tagValue) == 2
    numerator = double(tagValue(1));
    denominator = double(tagValue(2));
    if ~isfinite(numerator) || ~isfinite(denominator) || denominator == 0
        error('detectSpatialScale:InvalidResolution', ...
            'TIFF XResolution/YResolution rational values must be finite with a nonzero denominator.');
    end
    v = numerator / denominator;
else
    error('detectSpatialScale:UnexpectedResolutionTagFormat', ...
        'Unexpected XResolution/YResolution tag format (%d elements).', numel(tagValue));
end
end
