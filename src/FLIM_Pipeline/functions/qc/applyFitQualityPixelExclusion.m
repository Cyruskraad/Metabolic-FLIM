function [nadh, fad, info] = applyFitQualityPixelExclusion(nadh, fad, nadhXi2, fadXi2, failThreshold)
%APPLYFITQUALITYPIXELEXCLUSION Remove failed pixel fits from the fitted maps.
%   [NADH, FAD, INFO] = APPLYFITQUALITYPIXELEXCLUSION(NADH, FAD, NADHXI2,
%   FADXI2, FAILTHRESHOLD) sets to NaN, channel by channel, every fitted map
%   of the channel structures at pixels whose chi-squared is at or above
%   FAILTHRESHOLD. The photon-count image ('events') and the chi-squared map
%   itself are left unchanged, so segmentation, the photon-count QC and the
%   chi-squared summaries are unaffected. Per-cell means omit NaN pixels and
%   ratios propagate them, so lifetimes, amplitudes and ratios exclude the
%   failed pixels while mask areas are unchanged.
%
%   Called after segmentation when config.qc.excludeFailedFitPixels is true
%   (default false, which leaves every output of version 1.0.0 unchanged
%   apart from the chi-squared summaries). INFO records the number of
%   excluded pixels per channel; the per-cell fractions are exported as
%   NADH_X2_FracFail and FAD_X2_FracFail.

nadhFail = isfinite(nadhXi2) & nadhXi2 >= failThreshold;
fadFail = isfinite(fadXi2) & fadXi2 >= failThreshold;
nadh = maskChannel(nadh, nadhFail);
fad = maskChannel(fad, fadFail);
info = struct('nadhExcludedPixels', nnz(nadhFail), 'fadExcludedPixels', nnz(fadFail), ...
    'failThreshold', failThreshold);
end

function s = maskChannel(s, failMask)
names = fieldnames(s);
for k = 1:numel(names)
    name = names{k};
    if any(strcmp(name, {'events', 'xi2'}))
        continue;
    end
    value = s.(name);
    if isnumeric(value) && isequal(size(value), size(failMask)) && any(failMask(:))
        if ~isfloat(value)
            value = double(value);
        end
        value(failMask) = NaN;
        s.(name) = value;
    end
end
end
