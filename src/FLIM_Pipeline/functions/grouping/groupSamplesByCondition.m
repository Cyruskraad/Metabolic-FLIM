function [groupIDs, warnings] = groupSamplesByCondition(labels, config)
%GROUPSAMPLESBYCONDITION Classify sample labels into experimental-condition groups.
%
%   [GROUPIDS, WARNINGS] = GROUPSAMPLESBYCONDITION(LABELS, CONFIG) tokenizes
%   each entry of the cellstr LABELS (one SAMPLE-level label per image/
%   dataset, e.g. "Ctrl-PD1-50%-00h_1", "PBM-PD2-90%-808nm-17h_1",
%   "ExampleCells_Control2", "ExampleCells_PBM_2nd_PD8") and builds a group identity
%   string from the tokens that identify the experimental condition,
%   using CONFIG.grouping (see GETDEFAULTCONFIG). This is the SINGLE
%   shared grouping implementation used by BOTH the low-resolution and
%   high-resolution branches, replacing two separate, independently
%   buggy implementations from the original pipeline.
%
%   ADAPTING THIS FOR YOUR OWN EXPERIMENT'S LABELING CONVENTION
%   (2026-08-30): most differently-labeled datasets need ZERO code
%   changes here. The DEFAULT behavior (preserveWavelength=true) keeps
%   any token it doesn't specifically recognize as noise - so a condition
%   token this project never saw (a different timepoint, dose, wavelength,
%   whatever) is preserved into the group key automatically, with no
%   enumeration required anywhere. What you may actually need to change:
%     1. config.grouping.controlKeyword / .treatmentKeyword (in
%        GETDEFAULTCONFIG.m, or override per-run) - the synonym list(s)
%        that identify which token names your two experimental arms
%        (e.g. this project's {'Ctrl','Control'} / {'PBM'}). This is
%        already fully config-driven - just supply your own words, no
%        code edit needed.
%     2. The donor/passage-marker "noise" patterns below (lines ~251,
%        262, 272 as of this writing: the `^PD\d+$` regex, the bare
%        `'PD'` token, and the `^\d+(st|nd|rd|th)$` ordinal-marker
%        regex) ARE hardcoded to THIS project's specific convention
%        (donor IDs like "PD1", ordinal batch markers like "2nd") - if
%        your labels use a different scheme for donor/batch/replicate
%        identifiers that should be dropped from the group key (rather
%        than kept as a real condition dimension), edit these three
%        conditions directly. They are the ONLY project-specific
%        hardcoding in this function's default path; everything else
%        (tokenization, TYPE-keyword matching, wavelength/condition
%        preservation) is already dataset-convention-agnostic.
%     3. If your convention isn't token-based at all (e.g. strictly
%        positional, like "condition_replicate_timepoint" where position
%        alone carries meaning rather than recognizable keywords), this
%        function's whole approach may not fit - write your own grouping
%        logic and call it in place of this function in
%        RUN_FLIM_ANALYSIS.m rather than trying to force a positional
%        scheme through a keyword classifier.
%
%   Inputs:
%       labels - cellstr, one label per sample.
%       config - full pipeline config struct (see GETDEFAULTCONFIG). Uses
%                config.grouping with fields:
%                  .delimiter            informational only - NOT used to
%                                         restrict tokenization (see Method).
%                  .controlKeyword       string or cellstr of synonyms,
%                                         e.g. {'Ctrl','Control'} (real
%                                         low-res labels use "Ctrl", real
%                                         high-res labels use "Control" -
%                                         see Bug fix 4 below). Matched as
%                                         a case-insensitive TOKEN PREFIX.
%                  .treatmentKeyword     string or cellstr of synonyms,
%                                         e.g. {'PBM'}.
%                  .stripReplicateSuffix logical
%                  .stripDonorTokens     logical
%                  .preserveWavelength   logical (default true - see Bug fix 1)
%                  .treatmentOnlyComparisonTokenPatterns is consumed by
%                                         FINDCOMPARISONPAIRS, not here:
%                                         it can match a shared control
%                                         to wavelength-specific arms
%                                         without deleting wavelength
%                                         from these group identities.
%
%   Outputs:
%       groupIDs - cellstr, same length as labels. Each entry is a
%                  '-'-joined group identity string (e.g. "Ctrl-50%-00h",
%                  "PBM-90%-808nm-17h"), or '' if the label could not be
%                  classified (see step 3/4 below).
%       warnings - cellstr (possibly empty, 0x1), one human-readable entry
%                  per unmatched or ambiguous label.
%
%   Method:
%       1. Tokenize each label by splitting on any run of characters that
%          are NOT alphanumeric or '%', via
%              regexp(label, '[^a-zA-Z0-9%]+', 'split')
%          then drop resulting empty strings. This splits on '-', '_',
%          whitespace, etc. simultaneously (see Bug fix 2), but does not
%          split "50%" apart since '%' is not treated as a delimiter.
%       2. Classify each token in order (first match wins per rule; a
%          token cannot become both a TYPE token and a modifier):
%            a. Case-insensitive PREFIX match against any synonym in
%               config.grouping.controlKeyword (see Bug fix 4) -> label
%               TYPE = the CANONICAL synonym (first entry in the list),
%               not the casing/spelling found in the label. Prefix (not
%               exact) matching is what correctly classifies a
%               replicate-fused token like "Control2" as control-type.
%            b. Case-insensitive PREFIX match against any synonym in
%               config.grouping.treatmentKeyword -> label TYPE = the
%               canonical treatment synonym.
%            c. If stripDonorTokens: token matches ^PD\d+$ (case-insensitive)
%               -> dropped (donor ID).
%            d. If stripReplicateSuffix AND token is the LAST token in the
%               split AND matches ^\d+$ -> dropped (trailing replicate index).
%            e. If stripDonorTokens: token matches ^\d+(st|nd|rd|th)$
%               (case-insensitive, e.g. "2nd") -> dropped (ordinal donor/
%               batch marker seen in some high-res labels).
%            f. If config.grouping.preserveWavelength is FALSE (legacy
%               reproduction mode only - see Bug fix 1): drop any token
%               that is not an exact case-insensitive match to
%               {'PBM','Ctrl','50%','90%','00','17','20'} and does not
%               match regex '\d+%$' or '\d+h$'. This exactly reproduces
%               the ORIGINAL narrow keyword+regex matching, wavelength
%               bug included.
%            g. Otherwise (default, preserveWavelength = true): KEEP the
%               token as a modifier, in encountered order. Nothing needs
%               to be enumerated for this to work correctly - any token
%               not specifically recognized as noise above (donor ID,
%               replicate suffix, ordinal marker, TYPE keyword) survives.
%       3. If neither the control nor the treatment keyword was found,
%          the label is UNMATCHED: groupIDs{i} = '' and a warning is
%          appended explaining that the label matched neither keyword.
%       4. If BOTH the control and treatment keyword are found (malformed/
%          ambiguous data), the label is also UNMATCHED, with a warning
%          explaining the ambiguity. The original "Control silently wins"
%          behavior is NOT reproduced under any config setting.
%       5. For every successfully classified label:
%              groupIDs{i} = strjoin([{TYPE}, modifierTokens], '-')
%          '-' is always used as the OUTPUT join character, regardless of
%          which delimiter(s) the input label actually used, so both
%          branches produce group IDs in one consistent convention.
%
%   Bug fixes (see ENGINEERING_LOG.md / HARDCODING_AUDIT.md):
%       1. WAVELENGTH SILENTLY DROPPED FROM GROUP IDENTITY. The original
%          low-res grouping matched tokens only against a fixed keyword
%          list {'PBM','Ctrl','50%','90%','00','17','20'} plus regexes for
%          \d+% and \d+h. A token like "808nm" matched none of these and
%          was silently excluded from the group key, so two samples
%          differing only in wavelength were pooled into the same group.
%          FIX: default behavior (preserveWavelength=true) KEEPS any token
%          not specifically recognized as noise, so wavelength (and any
%          other future condition token) is preserved automatically -
%          no keyword enumeration required. preserveWavelength=false
%          reproduces the original bug and exists ONLY for regression
%          comparison against historical results - it is never a
%          recommended setting for new analyses.
%       2. DELIMITER/SANITIZATION MISMATCH BROKE HIGH-RES GROUPING. The
%          original high-res CellID strings had every '-' replaced with
%          '_' upstream (via matlab.lang.makeValidName) before being
%          handed to a grouping function that only split on '-' - so it
%          never found a delimiter and every cell became its own group.
%          FIX: this tokenizer splits on ANY run of non-alphanumeric
%          (excluding '%') characters - '-', '_', whitespace, etc. all at
%          once - so it works regardless of which convention a given
%          label uses.
%       3. HIGH-RES GROUPING DISCARDED CONFLUENCY/TIME/DONOR/REPLICATE
%          IDENTITY, collapsing everything into exactly 2 global groups
%          ("Control"/"PBM") via simple substring matching (P0 priority
%          fix per project audit: "Preserve experimental hierarchy in
%          high-resolution grouping"). FIX: every condition-identifying
%          token (percentage, timepoint, wavelength, or any other
%          unrecognized token) is preserved as part of the group identity,
%          for BOTH branches consistently, via this one shared function.
%          Only tokens specifically recognized as noise (donor IDs,
%          replicate suffixes, ordinal markers, the TYPE keyword itself)
%          are stripped.
%       4. "Ctrl" VS "Control" TERMINOLOGY MISMATCH (found during test
%          authoring, cross-checked against the real checked-in dataset
%          labels - not present in the original code, which never had a
%          single shared grouping function to expose this). Real
%          low-resolution sample labels use "Ctrl" (e.g.
%          "Ctrl-PD1-50%-00h_1"); real high-resolution sample FOLDER
%          names use the different word "Control", often fused directly
%          with the replicate number with no delimiter at all (e.g.
%          "ExampleCells_Control2", "ExampleCells_Control10"). A single exact-match
%          keyword could not classify both. FIX: controlKeyword (and
%          treatmentKeyword, for symmetry/future-proofing) accepts a
%          cellstr of synonyms, and TYPE matching uses a case-insensitive
%          PREFIX check (not exact match) against every synonym, so
%          "Control2" is correctly classified as control-type without
%          needing to separately tokenize the fused replicate digit.
%
%   Example:
%       cfg = getDefaultConfig();
%       % Low-res-style label:
%       [g, w] = groupSamplesByCondition({'Ctrl-PD1-50%-00h_1'}, cfg);
%       % g{1} == 'Ctrl-50%-00h'   (PD1 stripped as donor, "_1" stripped
%       %                           as replicate suffix)
%
%       % High-res-style label (note the wavelength token, and that the
%       % original label used underscores where a low-res label would
%       % have used hyphens):
%       [g, w] = groupSamplesByCondition({'PBM-PD2-90%-808nm-17h_1'}, cfg);
%       % g{1} == 'PBM-90%-808nm-17h'  (wavelength preserved - Bug fix 1)
%
%       % Sanitized high-res label (all '-' replaced with '_' upstream):
%       [g, w] = groupSamplesByCondition({'ExampleCells_PBM_2nd_PD8'}, cfg);
%       % g{1} == 'PBM-ExampleCells'  (order-preserved: 'ExampleCells' kept as a
%       %                       modifier since it is not a recognized
%       %                       keyword; '2nd' and 'PD8' stripped as
%       %                       donor/ordinal markers - Bug fix 2 & 3)
%
%       % Replicate-number-fused high-res label (real dataset convention):
%       [g, w] = groupSamplesByCondition({'ExampleCells_Control2'}, cfg);
%       % g{1} == 'Ctrl-ExampleCells'  ("Control2" recognized as control-type via
%       %                        prefix match, canonical output 'Ctrl' -
%       %                        Bug fix 4)
%
%   See also CALCULATEGROUPMEANS, GETDEFAULTCONFIG.

groupIDs = {};
warnings = {};

if isempty(labels)
    return;
end

if ischar(labels)
    labels = {labels};
end

g = config.grouping;
nLabels = numel(labels);
groupIDs = cell(nLabels, 1);
warnings = {};

legacyKeywordList = {'PBM', 'Ctrl', '50%', '90%', '00', '17', '20'};

% ADDITIONAL FIX (found during test-writing, cross-checked against the
% real checked-in dataset labels): controlKeyword/treatmentKeyword may be
% given as a single string OR a cell array of synonyms. This is required
% in practice - low-resolution sample labels use "Ctrl" (e.g.
% "Ctrl-PD1-50%-00h_1") while high-resolution sample FOLDER names use the
% different word "Control" (e.g. "ExampleCells_Control2", where the replicate
% number is fused directly onto the word with no delimiter at all).
% GETDEFAULTCONFIG.m defaults controlKeyword to {'Ctrl','Control'} for
% exactly this reason. Matching is done as a case-insensitive TOKEN
% PREFIX (not just an exact whole-token match) specifically so a fused
% token like "Control2" is still recognized as the control type - the
% remaining "2" is simply absorbed into the type classification and does
% not need separate stripping, which is correct: replicate identity
% should not be part of the condition GROUP key.
controlSynonyms = cellstr(g.controlKeyword);
treatmentSynonyms = cellstr(g.treatmentKeyword);
canonicalControlLabel = controlSynonyms{1};
canonicalTreatmentLabel = treatmentSynonyms{1};

for i = 1:nLabels
    label = labels{i};

    % --- Step 1: tokenize on any run of non-alphanumeric, non-'%' chars ---
    rawTokens = regexp(label, '[^a-zA-Z0-9%]+', 'split');
    rawTokens = rawTokens(~cellfun(@isempty, rawTokens));
    nTokens = numel(rawTokens);

    typeToken = '';        % '' | 'Ctrl' | 'PBM'
    isAmbiguous = false;
    modifierTokens = {};

    for t = 1:nTokens
        tok = rawTokens{t};

        % --- Step 2a/2b: TYPE keyword classification (prefix match against
        % every configured synonym, case-insensitive - see fix note above) ---
        isControl = any(cellfun(@(k) startsWith(tok, k, 'IgnoreCase', true), controlSynonyms));
        isTreatment = any(cellfun(@(k) startsWith(tok, k, 'IgnoreCase', true), treatmentSynonyms));

        if isControl || isTreatment
            thisType = '';
            if isControl
                thisType = canonicalControlLabel;
            end
            if isTreatment
                if ~isempty(thisType)
                    % Same token can't be both unless keyword lists
                    % collide; this branch is effectively unreachable in
                    % practice but handled for completeness.
                    isAmbiguous = true;
                end
                thisType = canonicalTreatmentLabel;
            end

            if isempty(typeToken)
                typeToken = thisType;
            elseif ~strcmpi(typeToken, thisType)
                % A different TYPE keyword already found earlier in this
                % label -> ambiguous (Bug fix: no silent "Control wins").
                isAmbiguous = true;
            end
            continue; % TYPE tokens are never included as modifiers
        end

        % --- Step 2c: donor ID token ---
        if g.stripDonorTokens && ~isempty(regexpi(tok, '^PD\d+$', 'once'))
            continue;
        end
        % A bare "PD" token (donor marker with its number tokenized
        % separately elsewhere, e.g. "PD_80 MHz" -> tokens "PD","80","MHz")
        % is also stripped: found via real execution against a second real
        % dataset (ExampleCells-P6-90P-00h) whose labels use this convention. Safe
        % because a token identical across every label in a dataset carries
        % no discriminating information either way - stripping it only
        % changes the printed group name's readability, never which
        % samples get pooled together.
        if g.stripDonorTokens && strcmpi(tok, 'PD')
            continue;
        end

        % --- Step 2d: trailing replicate index ---
        if g.stripReplicateSuffix && t == nTokens && ~isempty(regexp(tok, '^\d+$', 'once'))
            continue;
        end

        % --- Step 2e: ordinal donor/batch marker ---
        if g.stripDonorTokens && ~isempty(regexpi(tok, '^\d+(st|nd|rd|th)$', 'once'))
            continue;
        end

        % --- Step 2f: legacy narrow keyword/regex mode (reproduces bug 1) ---
        if isfield(g, 'preserveWavelength') && ~g.preserveWavelength
            matchesLegacyKeyword = any(strcmpi(tok, legacyKeywordList));
            matchesPercentRegex = ~isempty(regexp(tok, '\d+%$', 'once'));
            matchesHourRegex = ~isempty(regexp(tok, '\d+h$', 'once'));
            if ~matchesLegacyKeyword && ~matchesPercentRegex && ~matchesHourRegex
                continue; % dropped - reproduces the original wavelength-drop bug
            end
        end

        % --- Step 2g: default - keep as modifier ---
        modifierTokens{end+1} = tok; %#ok<AGROW>
    end

    if isAmbiguous
        groupIDs{i} = '';
        warnings{end+1} = sprintf( ...
            ['Label "%s" matched BOTH a control keyword (%s) and a ' ...
             'treatment keyword (%s) - ambiguous, excluded from grouping.'], ...
            label, strjoin(controlSynonyms, '/'), strjoin(treatmentSynonyms, '/')); %#ok<AGROW>
        continue;
    end

    if isempty(typeToken)
        groupIDs{i} = '';
        warnings{end+1} = sprintf( ...
            ['Label "%s" matched neither a control keyword (%s) nor a ' ...
             'treatment keyword (%s) - excluded from grouping.'], ...
            label, strjoin(controlSynonyms, '/'), strjoin(treatmentSynonyms, '/')); %#ok<AGROW>
        continue;
    end

    groupIDs{i} = strjoin([{typeToken}, modifierTokens], '-');
end

groupIDs = groupIDs(:);
warnings = warnings(:);

end
