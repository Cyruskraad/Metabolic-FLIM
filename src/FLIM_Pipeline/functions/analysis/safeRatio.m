function ratio = safeRatio(numerator, denominator)
%SAFERATIO Compute a biologically interpretable ratio without eps inflation.
%
%   RATIO = SAFERATIO(NUMERATOR, DENOMINATOR) returns NUMERATOR ./
%   DENOMINATOR where both values are finite and DENOMINATOR is strictly
%   positive. Every unsupported value (non-finite numerator or denominator,
%   zero denominator, or negative denominator) is returned as NaN.
%
%   This policy deliberately does not add EPS to a denominator. EPS avoids
%   MATLAB Inf values but turns an unsupported positive/zero measurement
%   into a very large finite number that can silently dominate summaries,
%   statistical tests, or colour scales. A measured zero numerator over a
%   positive finite denominator remains a valid zero.
%
%   Inputs may be same-sized numeric arrays or one scalar plus one numeric
%   array. Negative denominators are invalid for the intensity, amplitude,
%   density, and zonal ratios used by this pipeline. The output is double
%   and has the expanded input size.
%
%   See also COMPUTELOWRESMETRICS, COMPUTEMETABOLICFORMULAIMAGES,
%   ANALYZEZONALMETABOLISM.

if ~isnumeric(numerator) || ~isreal(numerator) || ~isnumeric(denominator) || ~isreal(denominator)
    error('safeRatio:InvalidInput', ...
        'Numerator and denominator must be real numeric arrays.');
end

if isscalar(numerator)
    numerator = repmat(numerator, size(denominator));
elseif isscalar(denominator)
    denominator = repmat(denominator, size(numerator));
elseif ~isequal(size(numerator), size(denominator))
    error('safeRatio:SizeMismatch', ...
        'Inputs must have the same size or one input must be scalar.');
end

numerator = double(numerator);
denominator = double(denominator);
ratio = NaN(size(numerator));

valid = isfinite(numerator) & isfinite(denominator) & denominator > 0;
ratio(valid) = numerator(valid) ./ denominator(valid);

end
