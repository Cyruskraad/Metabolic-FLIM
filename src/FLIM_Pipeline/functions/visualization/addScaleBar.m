function addScaleBar(ax, imageSize_px, pixelSize_um, barLength_um, position, color)
%ADDSCALEBAR Draw a physical-scale bar on an existing image axes.
%
%   addScaleBar(ax, imageSize_px, pixelSize_um, barLength_um, position, color)
%   draws a horizontal scale bar plus a text label (e.g. "20 um") near one
%   corner of the axes 'ax', which is assumed to already display an image
%   whose pixel dimensions are given by imageSize_px.
%
%   INPUTS
%     ax             - handle to the axes containing the displayed image.
%     imageSize_px   - [rows, cols], the size of the displayed image in
%                       pixels (i.e. size(img) or size(img,[1 2])).
%     pixelSize_um   - physical size of one image pixel, in micrometers
%                       (um/pixel).
%     barLength_um   - desired physical length of the scale bar, in
%                       micrometers (um). This is an explicit, named
%                       parameter (not a literal baked into this
%                       function) - see "Bug fix" note below.
%     position       - (optional) string, one of:
%                         'bottom-right' (default), 'bottom-left',
%                         'top-right', 'top-left'
%                       selecting which corner of the image the bar and
%                       label are drawn near.
%     color          - (optional) MATLAB color spec for the bar/text,
%                       e.g. 'white', 'k', [1 1 1]. Default: 'white'.
%
%   OUTPUTS
%     none - this function modifies the given axes in place (adds a line
%     and a text object) and does not return a value.
%
%   Bug fix: the original codebase's OMI-overlay scale-bar code had a
%   stale comment claiming "100 um scale bar" directly above a line that
%   actually drew a bar using a hard-coded literal of 20 - the comment
%   and the code had drifted out of sync, which could mislead someone
%   trying to verify a publication figure's scale bar against its
%   caption. This function takes barLength_um as an explicit, named
%   input argument instead of a magic-number literal, so the drawn
%   length and any documentation of it can never independently drift
%   out of sync again.
%
%   Example:
%     imshow(img); addScaleBar(gca, size(img), 0.5, 20, 'bottom-right', 'white');

    if nargin < 5 || isempty(position)
        position = 'bottom-right';
    end
    if nargin < 6 || isempty(color)
        color = 'white';
    end

    rows = imageSize_px(1);
    cols = imageSize_px(2);

    barLength_px = round(barLength_um / pixelSize_um);

    marginX = round(0.05 * cols);
    marginY = round(0.05 * rows);

    switch lower(position)
        case 'bottom-right'
            x2 = cols - marginX;
            x1 = x2 - barLength_px;
            y  = rows - marginY;
            textY = y - marginY * 0.6;
        case 'bottom-left'
            x1 = marginX;
            x2 = x1 + barLength_px;
            y  = rows - marginY;
            textY = y - marginY * 0.6;
        case 'top-right'
            x2 = cols - marginX;
            x1 = x2 - barLength_px;
            y  = marginY;
            textY = y + marginY * 0.6;
        case 'top-left'
            x1 = marginX;
            x2 = x1 + barLength_px;
            y  = marginY;
            textY = y + marginY * 0.6;
        otherwise
            error('addScaleBar:InvalidPosition', ...
                'Unknown position ''%s''. Valid options: bottom-right, bottom-left, top-right, top-left.', position);
    end

    xText = (x1 + x2) / 2;

    line(ax, [x1 x2], [y y], 'Color', color, 'LineWidth', 3);
    text(ax, xText, textY, sprintf('%g \\mum', barLength_um), ...
        'Color', color, 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle', 'FontWeight', 'bold');
end
