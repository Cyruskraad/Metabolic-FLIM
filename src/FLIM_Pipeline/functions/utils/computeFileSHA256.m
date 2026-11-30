function [digestHex, isAvailable, errorMessage] = computeFileSHA256(filePath)
%COMPUTEFILESHA256 Stream a file through SHA-256 without loading it all at once.
%
%   [DIGESTHEX, ISAVAILABLE, ERRORMESSAGE] = COMPUTEFILESHA256(FILEPATH)
%   returns a lower-case 64-character SHA-256 digest for FILEPATH.  Files
%   are read in 1 MiB chunks so provenance capture remains practical for
%   large FLIM TIFF exports and segmentation-model files.  Hash failures
%   are reported to the caller rather than aborting a scientific run;
%   callers must record ISAVAILABLE/ERRORMESSAGE in their provenance.

digestHex = '';
isAvailable = false;
errorMessage = '';

if ~(ischar(filePath) || (isstring(filePath) && isscalar(filePath))) || isempty(filePath)
    error('computeFileSHA256:InvalidPath', 'filePath must be a nonempty character vector or scalar string.');
end
filePath = char(filePath);
if ~isfile(filePath)
    error('computeFileSHA256:FileNotFound', 'File not found:\n  %s', filePath);
end

fileId = -1;
try
    fileId = fopen(filePath, 'r');
    if fileId == -1
        error('computeFileSHA256:CannotOpenFile', 'Could not open file for hashing:\n  %s', filePath);
    end

    digest = java.security.MessageDigest.getInstance('SHA-256');
    while true
        bytes = fread(fileId, 1024 * 1024, '*uint8');
        if isempty(bytes)
            break;
        end
        % Java byte is signed. TYPECAST preserves every raw byte while
        % changing only MATLAB's interpretation of values >= 128.
        digest.update(typecast(bytes, 'int8'));
    end
    fclose(fileId);
    fileId = -1;

    digestBytes = typecast(digest.digest(), 'uint8');
    digestHex = lower(reshape(dec2hex(digestBytes, 2).', 1, []));
    isAvailable = true;
catch ME
    if fileId ~= -1
        fclose(fileId);
    end
    errorMessage = ME.message;
end
end
