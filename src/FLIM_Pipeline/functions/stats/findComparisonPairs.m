function [pairs, unpairedControls] = findComparisonPairs(groupRowNames, config)
%FINDCOMPARISONPAIRS Pair control-type and treatment-type group IDs by
%matching condition suffix, with an explicit rule for treatment-only
%condition tokens such as wavelength when controls are not wavelength-
%labeled.
%
%   [pairs, unpairedControls] = findComparisonPairs(groupRowNames, config)
%
%   Ported and generalized from the original low-resolution script's
%   getExperimentPairs, with two confirmed bug fixes (see below).
%
%   INPUTS
%       groupRowNames - cellstr of group identifiers, typically
%                       groupedTable.Properties.RowNames from
%                       calculateGroupMeans.m, e.g.
%                       {'Ctrl-50%-00h','PBM-50%-00h','Ctrl-90%-18h','PBM-90%-18h'}.
%                       IMPORTANT: always obtained via
%                       groupedTable.Properties.RowNames - NEVER via
%                       groupedTable.Row, which does not exist and was a
%                       confirmed bug in the original code
%                       ("Unrecognized table variable name 'Row'.").
%       config        - config struct; uses config.grouping.controlKeyword
%                       and config.grouping.treatmentKeyword (default
%                       'Ctrl'/'PBM') to identify which rows are
%                       control-type vs. treatment-type. A group ID is
%                       considered to start with its type token, e.g.
%                       startsWith(groupRowNames{i}, config.grouping.controlKeyword).
%
%   OUTPUTS
%       pairs            - struct array, one element per matched pair,
%                           with fields:
%                             .controlIdx     - index into groupRowNames
%                             .treatmentIdx   - index into groupRowNames
%                             .controlName    - control group ID string
%                             .treatmentName  - treatment group ID string
%                             .conditionLabel - the shared condition
%                                               suffix string (e.g.
%                                               '50%-00h')
%       unpairedControls - cellstr of control-type group names for which
%                           no valid treatment comparator was found.
%
%   BUG FIXES vs. the original
%       1. Exact-suffix-match fix: the original matched the remaining
%          condition tokens using contains(), which risks substring
%          collisions (e.g. a condition suffix "5%" would incorrectly
%          match "50%"). This implementation instead requires an EXACT
%          string match (strcmp) between the control row's condition
%          suffix (the group name with the control keyword + '-' prefix
%          stripped via extractAfter) and the treatment row's condition
%          suffix, eliminating that collision risk.
%       2. Unpaired-controls reporting fix: the original silently
%          dropped any control row for which no matching treatment row
%          was found, with no way for a caller to know pairs were
%          missing. This implementation collects such control-row names
%          into the unpairedControls output so the caller can report or
%          warn about them instead of a fully-silent drop.
%       3. Treatment-only wavelength regression: preserving "808nm" in
%          treatment group identity correctly prevents pooling different
%          treatment wavelengths, but exact-only pairing then dropped the
%          project's 90%% comparisons because the shared controls have no
%          wavelength token. Configured treatment-only token patterns now
%          affect comparator matching only, never grouping: a shared
%          wavelength-unspecified control can be compared separately with
%          every wavelength-specific treatment. Exact matching always has
%          priority, and a wavelength-specific control never cross-matches.
%
%   UNITS
%       N/A (string/index bookkeeping only).

    % config.grouping.controlKeyword/treatmentKeyword may be a single
    % string or a cell array of synonyms (see GETDEFAULTCONFIG.m and
    % GROUPSAMPLESBYCONDITION.m, which fixed a real "Ctrl" vs "Control"
    % terminology mismatch between the low-res and high-res label
    % conventions). GROUPSAMPLESBYCONDITION.m always emits group IDs
    % using the CANONICAL (first) synonym, so groupRowNames here will
    % only ever start with that canonical form - take the first entry.
    controlSynonyms = cellstr(config.grouping.controlKeyword);
    treatmentSynonyms = cellstr(config.grouping.treatmentKeyword);
    controlKeyword = controlSynonyms{1};
    treatmentKeyword = treatmentSynonyms{1};

    if isfield(config.grouping, 'treatmentOnlyComparisonTokenPatterns')
        treatmentOnlyPatterns = cellstr( ...
            config.grouping.treatmentOnlyComparisonTokenPatterns);
    else
        treatmentOnlyPatterns = {};
    end

    pairs = struct('controlIdx', {}, 'treatmentIdx', {}, 'controlName', {}, ...
        'treatmentName', {}, 'conditionLabel', {}, 'matchingRule', {}, ...
        'ignoredTreatmentTokens', {});
    unpairedControls = {};

    for i = 1:numel(groupRowNames)
        name = groupRowNames{i};
        if startsWith(name, controlKeyword)
            conditionSuffix = extractAfter(name, [controlKeyword, '-']);

            treatmentCandidates = find(startsWith(groupRowNames, treatmentKeyword));
            exactCandidates = zeros(0, 1);
            for j = treatmentCandidates(:)'
                otherSuffix = extractAfter(groupRowNames{j}, [treatmentKeyword, '-']);
                if strcmp(conditionSuffix, otherSuffix)
                    exactCandidates(end+1, 1) = j; %#ok<AGROW>
                end
            end

            matched = false;
            % A control that itself carries one of these tokens is
            % condition-specific; only exact matches are scientifically
            % defensible. The fallback below is for shared controls only.
            controlTokens = strsplit(conditionSuffix, '-');
            controlHasTreatmentOnlyToken = any(cellfun( ...
                @(tok) matchesAnyPattern(tok, treatmentOnlyPatterns), controlTokens));

            if ~isempty(exactCandidates)
                candidates = exactCandidates;
                matchingRule = 'exact-condition-suffix';
            elseif ~controlHasTreatmentOnlyToken && ~isempty(treatmentOnlyPatterns)
                candidates = zeros(0, 1);
                for j = treatmentCandidates(:)'
                    otherSuffix = extractAfter(groupRowNames{j}, [treatmentKeyword, '-']);
                    otherTokens = strsplit(otherSuffix, '-');
                    ignoredMask = cellfun( ...
                        @(tok) matchesAnyPattern(tok, treatmentOnlyPatterns), otherTokens);
                    if any(ignoredMask) && strcmp(conditionSuffix, ...
                            strjoin(otherTokens(~ignoredMask), '-'))
                        candidates(end+1, 1) = j; %#ok<AGROW>
                    end
                end
                matchingRule = 'shared-control-treatment-only-token';
            else
                candidates = zeros(0, 1);
                matchingRule = '';
            end

            for j = candidates(:)'
                otherSuffix = extractAfter(groupRowNames{j}, [treatmentKeyword, '-']);
                otherTokens = strsplit(otherSuffix, '-');
                if strcmp(matchingRule, 'shared-control-treatment-only-token')
                    ignoredTokens = otherTokens(cellfun( ...
                        @(tok) matchesAnyPattern(tok, treatmentOnlyPatterns), otherTokens));
                else
                    ignoredTokens = {};
                end
                % The treatment suffix is used as the condition label so
                % multiple wavelength arms remain distinct result fields.
                pairs(end+1) = struct( ...
                    'controlIdx', i, ...
                    'treatmentIdx', j, ...
                    'controlName', name, ...
                    'treatmentName', groupRowNames{j}, ...
                    'conditionLabel', otherSuffix, ...
                    'matchingRule', matchingRule, ...
                    'ignoredTreatmentTokens', {ignoredTokens}); %#ok<AGROW>
                matched = true;
            end

            if ~matched
                unpairedControls{end+1} = name; %#ok<AGROW>
            end
        end
    end
end

function tf = matchesAnyPattern(token, patterns)
tf = any(cellfun(@(pattern) ~isempty(regexpi(token, pattern, 'once')), patterns));
end
