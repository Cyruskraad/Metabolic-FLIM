function cleanedImage = preprocessLowResImage(intensityImage, claheClipLimit, claheTileGridSize)
%PREPROCESSLOWRESIMAGE Classical denoise/contrast pipeline shared by every
%low-res segmentation method (AI-based or classical fallback).
%
%   cleanedImage = preprocessLowResImage(intensityImage, claheClipLimit, claheTileGridSize)
%
%   Extracted from SEGMENTLOWRESCELLS.m's original inline preprocessing so
%   both the Cellpose-based adapter and the classical (Otsu+morphology)
%   fallback adapter run identical, verified preprocessing - this is not a
%   behavior change, just a factoring-out so the two segmentation methods
%   cannot silently drift apart on preprocessing while sharing everything
%   else (see SEGMENTLOWRESCELLS.m / SEGMENTLOWRESCELLSCLASSICAL.m).
%
%   Preprocessing order (preserved exactly from the original SegMent):
%   anisotropic diffusion -> rescale/imadjust -> morphological background
%   subtraction -> non-local means -> a second anisotropic-diffusion pass
%   -> adaptive histogram equalization.
%
%   Inputs:
%       intensityImage    - 2-D numeric image (NADH Events channel).
%       claheClipLimit     - scalar, config.lowRes.claheClipLimit.
%       claheTileGridSize  - [rows cols], config.lowRes.claheTileGridSize.
%
%   Output:
%       cleanedImage - 2-D double, denoised/contrast-enhanced image, ready
%                      for either Cellpose or a classical threshold-based
%                      segmentation step.
%
%   See also SEGMENTLOWRESCELLS, SEGMENTLOWRESCELLSCLASSICAL.

I = intensityImage;
[gradThresh, numIter] = imdiffuseest(I, 'ConductionMethod', 'quadratic');
I = imdiffusefilt(I, 'GradientThreshold', gradThresh, 'NumberOfIterations', numIter);
I = rescale(I);
I = imadjust(I);
I = imadjust(I, stretchlim(I), [0 1], 1);
background = imopen(I, offsetstrel('ball', 40, 5, 10));
I = I - background;
I = imnlmfilt(I, 'DegreeOfSmoothing', 0.01);
[gradThresh, numIter] = imdiffuseest(I, 'ConductionMethod', 'quadratic');
I = imdiffusefilt(I, 'GradientThreshold', gradThresh, 'NumberOfIterations', numIter);
I = adapthisteq(I, 'ClipLimit', claheClipLimit, 'NumTiles', claheTileGridSize);
cleanedImage = double(I);

end
