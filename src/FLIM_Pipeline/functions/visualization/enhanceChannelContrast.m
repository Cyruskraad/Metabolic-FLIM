function enhancedChannel = enhanceChannelContrast(img)
%ENHANCECHANNELCONTRAST Percentile contrast stretch + gamma, ImageJ-style.
%
%   enhancedChannel = enhanceChannelContrast(img)
%
%   Exact port of the original High_resolution_FLIM_Analysis_Code.m's
%   ENHANCECHANNELCONTRAST (used as the final display-contrast step for
%   the high-res mask-overlay figure - see RENDERHIGHRESMASKOVERLAY.m,
%   2026-08-30, added specifically so that figure's colors/background
%   match the original exactly rather than approximately). Stretches the
%   non-zero pixels between their 0.5th and 99.5th percentiles to [0,1],
%   clips, then applies a 1.2 gamma to brighten - "similar to ImageJ's
%   Auto or Enhanced Contrast," per the original's own comment. This is a
%   display-only transform; it is never used for segmentation/quantitation.
%
%   Input/output: 2-D numeric image in, double image in [0,1] out (same
%   size).

nonZeroValues = img(img > 0);
if isempty(nonZeroValues)
    enhancedChannel = zeros(size(img));
    return;
end

lowVal = prctile(nonZeroValues, 0.5);
highVal = prctile(nonZeroValues, 99.5);

enhancedChannel = (img - lowVal) / (highVal - lowVal);
enhancedChannel(enhancedChannel < 0) = 0;
enhancedChannel(enhancedChannel > 1) = 1;

gamma = 1.2;
enhancedChannel = enhancedChannel .^ gamma;

end
