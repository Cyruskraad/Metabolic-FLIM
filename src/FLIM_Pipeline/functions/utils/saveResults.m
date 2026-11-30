function saveResults(outputDir, filename, data, varargin)
%SAVERESULTS Thin, safe wrapper around MATLAB's save for pipeline outputs.
%
%   saveResults(outputDir, filename, data)
%   saveResults(outputDir, filename, data, 'VariableName', varName)
%
%   Ensures outputDir exists, builds the full save path via fullfile, and
%   saves 'data' to it. If data is a struct, each field is saved as its
%   own top-level variable (save(..., '-struct', 'data')); otherwise data
%   is saved as a single variable (default name 'data', overridable via
%   the 'VariableName' name-value pair).
%
%   This function centralizes the original codebase's repeated, slightly
%   inconsistent save-path-building logic - scattered patterns such as
%   fullfile(save_dir, [name, '.mat']) were duplicated many times across
%   both original scripts, with no single place ensuring the output
%   directory existed first. This function is that single place.
%
%   INPUTS
%     outputDir - folder to save into; created via mkdir if it does not
%                 already exist.
%     filename  - name of the .mat file to write (e.g. 'results.mat').
%     data      - either a struct (each field saved as a top-level
%                 variable) or any other MATLAB value (saved as a single
%                 variable).
%     'VariableName' - (optional name-value) name to use for the saved
%                 variable when data is NOT a struct. Default: 'data'.
%                 Ignored when data is a struct.
%
%   OUTPUTS
%     none - writes a .mat file to disk.

    p = inputParser;
    addParameter(p, 'VariableName', 'data', @(x) ischar(x) || isstring(x));
    parse(p, varargin{:});
    variableName = char(p.Results.VariableName);

    if ~isfolder(outputDir)
        mkdir(outputDir);
    end

    fullPath = fullfile(outputDir, filename);

    if isstruct(data)
        save(fullPath, '-struct', 'data');
    else
        s.(variableName) = data;
        save(fullPath, '-struct', 's');
    end
end
