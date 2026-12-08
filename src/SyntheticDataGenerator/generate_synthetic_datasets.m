function report = generate_synthetic_datasets(varargin)
%GENERATE_SYNTHETIC_DATASETS Create paired HUVEC-style maps at both scales.
%   REPORT = GENERATE_SYNTHETIC_DATASETS() uses a fresh folder and 800
%   expected photons per pixel in each full channel image. Configure with
%   (outputDir, pythonExe, seed, fields, decays, runSelfCheck, meanPhotons).
%   The previous effect and QC script is now generate_validation_datasets.
%   See also GENERATE_REALISTIC_DATASETS, GENERATE_VALIDATION_DATASETS.
report = generate_realistic_datasets(varargin{:});
end
