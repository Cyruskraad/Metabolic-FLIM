function reg = estimateChannelRegistration(referenceImage, movingImage, options)
%ESTIMATECHANNELREGISTRATION Sub-pixel translation between two channels.
%
%   reg = estimateChannelRegistration(referenceImage, movingImage)
%   reg = estimateChannelRegistration(..., options)
%
%   Estimates the rigid translation (dx, dy), in pixels, that best aligns
%   movingImage to referenceImage: movingImage(y, x) ~ referenceImage(y - dy, x - dx).
%   Positive dx means the moving channel's structures lie to the right of the
%   reference. In this pipeline the reference is the NAD(P)H intensity
%   (I_Sum) and the moving image the FAD intensity of the same acquisition.
%
%   Method: non-finite pixels are set to the image median, each image is
%   mean-subtracted and multiplied by a separable Tukey window (to suppress
%   edge discontinuities), and the cross-correlation is computed by FFT.
%   The integer peak is refined by a matrix-multiply DFT on a 1.5-pixel
%   neighbourhood upsampled by options.upsampleFactor (Guizar-Sicairos,
%   Thurman and Fienup, Opt. Lett. 33:156, 2008).
%
%   OUTPUT struct
%     dx_px, dy_px     estimated shift (pixels)
%     magnitude_px     hypot(dx, dy)
%     peakCorrelation  Pearson correlation between the windowed reference and
%                      the moving image after integer-pixel alignment; low
%                      values mean the two channels share little structure
%                      and the shift is unreliable
%     upsampleFactor   precision used (1/upsampleFactor pixel)
%
%   This is an image-similarity estimate. The two channels have different
%   contrast (different fluorophores and excitation), so it is a
%   consistency check rather than a physical calibration.
%
%   See also IMREGCORR.

if nargin < 3 || isempty(options)
    options = struct();
end
upsample = 20;
if isfield(options, 'upsampleFactor') && ~isempty(options.upsampleFactor)
    upsample = options.upsampleFactor;
end
if ~isequal(size(referenceImage), size(movingImage)) || ndims(referenceImage) ~= 2
    error('estimateChannelRegistration:SizeMismatch', ...
        'Reference and moving images must be 2-D and the same size.');
end

a = prepare(double(referenceImage));
b = prepare(double(movingImage));
[nr, nc] = size(a);
Fa = fft2(a);
Fb = fft2(b);
cross = Fb .* conj(Fa);
cc = real(ifft2(cross));
[~, idx] = max(cc(:));
[r0, c0] = ind2sub(size(cc), idx);
rShift = wrapShift(r0 - 1, nr);
cShift = wrapShift(c0 - 1, nc);

% Sub-pixel refinement around the integer peak.
if upsample > 1
    rShift = round(rShift * upsample) / upsample;
    cShift = round(cShift * upsample) / upsample;
    regionSize = ceil(upsample * 1.5);
    dftShift = fix(regionSize / 2);
    local = dftUpsample(conj(cross), regionSize, regionSize, upsample, ...
        dftShift - rShift * upsample, dftShift - cShift * upsample);
    local = conj(local);
    [~, idx] = max(abs(local(:)));
    [rl, cl] = ind2sub(size(local), idx);
    rShift = rShift + (rl - 1 - dftShift) / upsample;
    cShift = cShift + (cl - 1 - dftShift) / upsample;
end

aligned = circshift(b, -round([rShift, cShift]));
coeff = corrcoef(a(:), aligned(:));

reg = struct('dx_px', cShift, 'dy_px', rShift, 'magnitude_px', hypot(cShift, rShift), ...
    'peakCorrelation', coeff(1, 2), 'upsampleFactor', upsample);
end

function img = prepare(img)
finiteMask = isfinite(img);
if ~any(finiteMask(:))
    error('estimateChannelRegistration:NoFiniteData', 'Image contains no finite pixels.');
end
img(~finiteMask) = median(img(finiteMask));
img = img - mean(img(:));
[nr, nc] = size(img);
img = img .* (tukey(nr, 0.25) * tukey(nc, 0.25)');
end

function s = wrapShift(s, n)
if s > fix(n / 2)
    s = s - n;
end
end

function w = tukey(n, ratio)
% Local Tukey window to avoid a Signal Processing Toolbox dependency.
if n == 1
    w = 1;
    return;
end
x = (0:n-1)' / (n - 1);
w = ones(n, 1);
edge = ratio / 2;
lower = x < edge;
upper = x > 1 - edge;
w(lower) = 0.5 * (1 + cos(pi * (2 * x(lower) / ratio - 1)));
w(upper) = 0.5 * (1 + cos(pi * (2 * x(upper) / ratio - 2 / ratio + 1)));
end

function out = dftUpsample(in, nor, noc, usfac, roff, coff)
% Upsampled DFT by matrix multiplication (Guizar-Sicairos et al., 2008).
[nr, nc] = size(in);
kernc = exp((-1i * 2 * pi / (nc * usfac)) * (ifftshift(0:nc-1).' - floor(nc / 2)) * ((0:noc-1) - coff));
kernr = exp((-1i * 2 * pi / (nr * usfac)) * ((0:nor-1).' - roff) * (ifftshift(0:nr-1) - floor(nr / 2)));
out = kernr * in * kernc;
end
