function [lme, warningText] = fitMixedModelQuietly(tbl, formula)
%FITMIXEDMODELQUIETLY Fit a REML linear mixed model and return its warnings.
%   [lme, warningText] = fitMixedModelQuietly(tbl, formula) calls
%   fitlme(tbl, formula, 'FitMethod', 'REML') without printing to the
%   command window. fitlme warns, for example, when the residual standard
%   deviation is estimated as almost zero (a nearly perfect fit, common
%   when fields hold one or two cells) or when a matrix is close to
%   singular. Those warnings are returned as text, distinct messages joined
%   by ' | ', so that the caller can record them next to the estimate they
%   qualify instead of printing them once per variable. warningText is ''
%   when fitlme raised no warning. Errors propagate unchanged.
%
%   The captured command-window text is parsed because fitlme resets
%   lastwarn internally, so lastwarn alone misses some warnings.

[previousMessage, previousId] = lastwarn;
lastwarn('', '');
lme = []; %#ok<NASGU>
printed = evalc('lme = fitlme(tbl, formula, ''FitMethod'', ''REML'');');
messages = parseWarnings(printed);
[lastMessage, lastId] = lastwarn;
if ~isempty(lastMessage)
    messages{end + 1} = strtrim(regexprep(lastMessage, '\s+', ' '));
end
messages = unique(messages(~cellfun(@isempty, messages)), 'stable');
warningText = strjoin(messages, ' | ');
if isempty(lastMessage) && isempty(lastId)
    lastwarn(previousMessage, previousId);
end
end

function messages = parseWarnings(printed)
% Warning blocks start with "Warning:" (optionally preceded by "[" and a
% backspace colour marker) and end at the backtrace ("> In ...") or a blank
% line.
messages = {};
printed = strrep(printed, char(8), '');   % the desktop's colour markers
lines = regexp(printed, '\r?\n', 'split');
k = 1;
while k <= numel(lines)
    line = strtrim(lines{k});
    tok = regexp(line, '^\[?Warning:\s*(.*)$', 'tokens', 'once');
    if isempty(tok)
        k = k + 1;
        continue;
    end
    parts = {tok{1}};
    k = k + 1;
    while k <= numel(lines)
        next = strtrim(lines{k});
        if isempty(next) || ~isempty(regexp(next, '^\[?>\s*In\s', 'once')) || ...
                ~isempty(regexp(next, '^\[?Warning:', 'once'))
            break;
        end
        parts{end + 1} = next; %#ok<AGROW>
        k = k + 1;
    end
    text = strtrim(regexprep(strjoin(parts, ' '), '\s+', ' '));
    text = regexprep(text, '\]\s*$', '');
    messages{end + 1} = strtrim(text); %#ok<AGROW>
end
end
