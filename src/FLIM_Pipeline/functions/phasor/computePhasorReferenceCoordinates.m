function [g, s] = computePhasorReferenceCoordinates(referenceLifetimes_ns, laserRepRateMHz)
%COMPUTEPHASORREFERENCECOORDINATES Place mono-exponential references.
%
%   [G, S] = COMPUTEPHASORREFERENCECOORDINATES(LIFETIMES_NS, RATE_MHZ)
%   returns universal-semicircle coordinates for mono-exponential lifetime
%   references. LIFETIMES_NS is in nanoseconds and RATE_MHZ is the laser
%   repetition rate in MHz. The conversion from ns to s is explicit before
%   multiplying by angular frequency in rad/s.
%
%   See also PLOTPHASORPLOT, COMPUTEPHASORCOORDINATES.

if ~isnumeric(referenceLifetimes_ns) || ~isreal(referenceLifetimes_ns) || ...
        ~isnumeric(laserRepRateMHz) || ~isreal(laserRepRateMHz) || ...
        ~isscalar(laserRepRateMHz) || ~isfinite(laserRepRateMHz) || laserRepRateMHz <= 0
    error('computePhasorReferenceCoordinates:InvalidInput', ...
        'Reference lifetimes must be real numeric values and laserRepRateMHz must be a positive finite scalar.');
end

referenceLifetimes_ns = double(referenceLifetimes_ns);
g = NaN(size(referenceLifetimes_ns));
s = NaN(size(referenceLifetimes_ns));
valid = isfinite(referenceLifetimes_ns) & referenceLifetimes_ns >= 0;

omega = 2 * pi * double(laserRepRateMHz) * 1e6; % rad/s
wt = omega .* (referenceLifetimes_ns(valid) .* 1e-9); % ns -> s
g(valid) = 1 ./ (1 + wt.^2);
s(valid) = wt ./ (1 + wt.^2);

end
