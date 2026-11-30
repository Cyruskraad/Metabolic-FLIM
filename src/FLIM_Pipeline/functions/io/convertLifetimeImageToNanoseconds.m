function [convertedImage, info] = convertLifetimeImageToNanoseconds(image, requestedInputUnit)
%CONVERTLIFETIMEIMAGETONANOSECONDS Validate and convert a lifetime image.
%   [IMAGE_NS, INFO] = CONVERTLIFETIMEIMAGETONANOSECONDS(IMAGE, UNIT)
%   accepts UNIT 'seconds', 'nanoseconds', or fail-closed 'auto'. AUTO
%   distinguishes the orders of magnitude used by the project's raw real
%   TIFFs (~1e-9 seconds) and synthetic TIFFs (~1 nanosecond), but rejects
%   the intervening ambiguous range instead of silently guessing.

if ~(isnumeric(image) && isreal(image) && ismatrix(image))
    error('convertLifetimeImageToNanoseconds:InvalidImage', ...
        'Lifetime image must be a real numeric 2-D array.');
end
requestedInputUnit = char(validatestring(requestedInputUnit, ...
    {'auto', 'seconds', 'nanoseconds'}, mfilename, 'requestedInputUnit'));

imageDouble = double(image);
if any(isinf(imageDouble(:))) || any(imageDouble(:) < 0)
    error('convertLifetimeImageToNanoseconds:InvalidLifetimeValues', ...
        'Lifetime images may contain finite nonnegative values and NaN only.');
end
support = imageDouble(isfinite(imageDouble) & imageDouble > 0);
if isempty(support)
    error('convertLifetimeImageToNanoseconds:NoPositiveFiniteSupport', ...
        'Lifetime image contains no positive finite pixels from which to verify units.');
end

rawMedian = median(support);
if strcmp(requestedInputUnit, 'auto')
    if rawMedian <= 1e-6
        resolvedInputUnit = 'seconds';
    elseif rawMedian >= 1e-3 && rawMedian <= 1e3
        resolvedInputUnit = 'nanoseconds';
    else
        error('convertLifetimeImageToNanoseconds:AmbiguousAutoUnit', ...
            ['Positive-pixel median %.12g lies in an ambiguous or implausible ' ...
             'range. Set config.lifetimeInputUnit explicitly after verifying ' ...
             'the acquisition export units.'], rawMedian);
    end
else
    resolvedInputUnit = requestedInputUnit;
end

if strcmp(resolvedInputUnit, 'seconds')
    scaleToNanoseconds = 1e9;
else
    scaleToNanoseconds = 1;
end
convertedImage = imageDouble .* scaleToNanoseconds;
convertedSupport = convertedImage(isfinite(convertedImage) & convertedImage > 0);
convertedMedian = median(convertedSupport);
if convertedMedian < 1e-3 || convertedMedian > 1e3
    error('convertLifetimeImageToNanoseconds:ImplausibleConvertedLifetime', ...
        ['After interpreting input as %s, the positive-pixel median is ' ...
         '%.12g ns (accepted audit range: 0.001 to 1000 ns). Verify the ' ...
         'configured input unit and source TIFF.'], ...
        resolvedInputUnit, convertedMedian);
end

info = struct();
info.requestedInputUnit = requestedInputUnit;
info.resolvedInputUnit = resolvedInputUnit;
info.scaleToNanoseconds = scaleToNanoseconds;
info.rawPositiveMedian = rawMedian;
info.convertedPositiveMedian_ns = convertedMedian;
info.positiveFinitePixelCount = numel(support);
info.autoSecondsUpperBound = 1e-6;
info.autoNanosecondsLowerBound = 1e-3;
info.plausibleConvertedMedianRange_ns = [1e-3, 1e3];
end
