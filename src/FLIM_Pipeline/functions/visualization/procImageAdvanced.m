function Ivis = procImageAdvanced(I_raw, upscaleFactor)
%PROCIMAGEADVANCED Prepare a FLIM intensity frame for publication-quality display.
%
%   Ivis = procImageAdvanced(I_raw, upscaleFactor)
%
%   Exact port of the original High_resolution_FLIM_Analysis_Code.m's
%   PROCIMAGEADVANCED (2026-08-30, added so RENDERHIGHRESMASKOVERLAY.m's
%   background image matches the original's mask-overlay figure exactly,
%   not just approximately) - robustly rescales, denoises (non-local
%   means), removes background (rolling-ball via imopen), adaptively
%   equalizes local contrast, sharpens edges, and optionally bicubic-
%   upscales. Display-only: never used for segmentation/quantitation.
%
%   Inputs:
%       I_raw         - 2-D numeric intensity image.
%       upscaleFactor - (optional) bicubic upscale factor; 1 = no
%                       upscaling (default). The original's caller used
%                       2.0 for this specific figure - see
%                       RENDERHIGHRESMASKOVERLAY.m.
%
%   Output:
%       Ivis - processed image, double, in [0,1] (upscaled if requested).

if nargin < 2 || isempty(upscaleFactor)
    upscaleFactor = 1;
end

I = double(I_raw);
if max(I(:)) < 1e-3
    I = I * 1e9;   % handle float inputs (preserved from the original)
end
I = rescale(I);
I = imnlmfilt(I);
I = adapthisteq(I, 'ClipLimit', 0.001, 'NumTiles', [8 8]);
se = strel('disk', 40);
I = I - imopen(I, se);
I(I < 0) = 0;
I = imadjust(I, stretchlim(I), []);
I = imsharpen(I, 'Radius', 1.2, 'Amount', 0.8);

if upscaleFactor > 1
    Ivis = imresize(I, upscaleFactor, 'bicubic');
else
    Ivis = I;
end

end
