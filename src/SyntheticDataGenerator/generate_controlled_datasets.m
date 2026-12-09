function report = generate_controlled_datasets(outputDir, pythonExe, options)
%GENERATE_CONTROLLED_DATASETS Generate controlled synthetic FLIM datasets.
%   REPORT = GENERATE_CONTROLLED_DATASETS(OUTPUTDIR, PYTHONEXE, Name=Value)
%   invokes the adjacent realistic/generate.py controls command. OUTPUTDIR
%   must be a new path. PYTHONEXE defaults to python3 on PATH; OUTPUTDIR
%   defaults to a unique name in TEMPDIR. The wrapper uses a POSIX shell.
%
%   Name-value options, with the generator's current defaults:
%     Preset           "all"     all, gallery, dish, or sweep
%     Decays           false     also generate TCSPC histograms
%     Negatives        false     include deliberately invalid input copies
%     Profile          ""        empty uses the bundled calibration profile
%     Seed             20261208  random seed
%     MeanPhotons      800       expected photons/pixel per whole channel image
%     Dishes           4         dish-design dishes per arm
%     Fields           2         fields per dish
%     EffectNs         0.05      dish-design PBM effect (ns)
%     GalleryEffectNs  0.04      gallery PBM effect (ns)
%     DishSdNs         0.020     dish random-effect SD (ns)
%     FieldSdNs        0.015     field random-effect SD (ns)
%     ShiftRows        1         FAD registration shift, rows
%     ShiftCols        0         FAD registration shift, columns
%     ShiftField       3         one-based field to shift in the dish design
%     LowFraction      0.04      probability of injected low-photon cells
%     FailFraction     0.04      probability of injected failed-fit cells
%     LowPhotons       74.4      expected photon level for low-photon cells
%     FailedChi2       4.0       injected failed-fit chi-squared
%     Gap              2         selected-pair gap in pixels
%     SweepProfile     "image"   image or s1
%     Layout           "spaced"  spaced or native
%     Condition        "P6_50P_00h"  one of the four HUVEC conditions
%
%   Example:
%     r = generate_controlled_datasets(fullfile(tempdir, 'controls_seed42'), ...
%         'python3', Preset="gallery", Seed=42, Gap=2, MeanPhotons=800);
%
%   REPORT contains the output and SYNTHETIC.json paths, parsed manifest,
%   selected options and captured generator output. Generation does not run
%   segmentation or analyses. A failed generation can leave an incomplete
%   destination marked SYNTHETIC_INCOMPLETE.txt for inspection.

arguments
    outputDir (1,1) string = string([tempname '_HUVEC_FLIM_controls'])
    pythonExe (1,1) string = "python3"
    options.Preset (1,1) string {mustBeMember(options.Preset, ["all", "gallery", "dish", "sweep"])} = "all"
    options.Decays (1,1) logical = false
    options.Negatives (1,1) logical = false
    options.Profile (1,1) string = ""
    options.Seed (1,1) {mustBeNumeric, mustBeReal, mustBeFinite, mustBeInteger, mustBeNonnegative} = 20261208
    options.MeanPhotons (1,1) {mustBeNumeric, mustBeReal, mustBeFinite, mustBePositive} = 800
    options.Dishes (1,1) {mustBeNumeric, mustBeReal, mustBeFinite, mustBeInteger, mustBePositive} = 4
    options.Fields (1,1) {mustBeNumeric, mustBeReal, mustBeFinite, mustBeInteger, mustBePositive} = 2
    options.EffectNs (1,1) {mustBeNumeric, mustBeReal, mustBeFinite} = 0.05
    options.GalleryEffectNs (1,1) {mustBeNumeric, mustBeReal, mustBeFinite} = 0.04
    options.DishSdNs (1,1) {mustBeNumeric, mustBeReal, mustBeFinite, mustBeNonnegative} = 0.020
    options.FieldSdNs (1,1) {mustBeNumeric, mustBeReal, mustBeFinite, mustBeNonnegative} = 0.015
    options.ShiftRows (1,1) {mustBeNumeric, mustBeReal, mustBeFinite, mustBeInteger} = 1
    options.ShiftCols (1,1) {mustBeNumeric, mustBeReal, mustBeFinite, mustBeInteger} = 0
    options.ShiftField (1,1) {mustBeNumeric, mustBeReal, mustBeFinite, mustBeInteger} = 3
    options.LowFraction (1,1) {mustBeNumeric, mustBeReal, mustBeFinite} = 0.04
    options.FailFraction (1,1) {mustBeNumeric, mustBeReal, mustBeFinite} = 0.04
    options.LowPhotons (1,1) {mustBeNumeric, mustBeReal, mustBeFinite, mustBePositive} = 74.4
    options.FailedChi2 (1,1) {mustBeNumeric, mustBeReal, mustBeFinite} = 4.0
    options.Gap (1,1) {mustBeNumeric, mustBeReal, mustBeFinite, mustBeInteger} = 2
    options.SweepProfile (1,1) string {mustBeMember(options.SweepProfile, ["image", "s1"])} = "image"
    options.Layout (1,1) string {mustBeMember(options.Layout, ["spaced", "native"])} = "spaced"
    options.Condition (1,1) string {mustBeMember(options.Condition, ["P6_50P_00h", "P6_50P_18h", "P6_90P_00h", "P6_90P_18h"])} = "P6_50P_00h"
end

if ispc
    error('generate_controlled_datasets:UnsupportedShell', ...
        'This wrapper uses POSIX-safe quoting and requires macOS or Linux.');
end
outputDir = char(outputDir);
pythonExe = char(pythonExe);
if isempty(strtrim(outputDir)) || isempty(strtrim(pythonExe))
    error('generate_controlled_datasets:EmptyArgument', ...
        'outputDir and pythonExe must be nonempty.');
end
validateShellValue(outputDir);
validateShellValue(pythonExe);
outputDir = absolutePath(outputDir);
if isfolder(outputDir) || isfile(outputDir)
    error('generate_controlled_datasets:OutputExists', ...
        'Refusing to overwrite the existing output path: %s', outputDir);
end

integerValues = {options.Seed, options.Dishes, options.Fields, ...
    options.ShiftRows, options.ShiftCols, options.ShiftField, options.Gap};
for k = 1:numel(integerValues)
    if ~exactIntegerForPython(integerValues{k})
        error('generate_controlled_datasets:IntegerOutOfRange', ...
            'Integer options must be exactly representable as MATLAB doubles.');
    end
end
if double(options.MeanPhotons) > 2^24 || double(options.LowPhotons) >= 100 || ...
        double(options.LowFraction) < 0 || double(options.LowFraction) > 1 || ...
        double(options.FailFraction) < 0 || double(options.FailFraction) > 1 || ...
        double(options.FailedChi2) < 3 || ...
        double(options.Gap) < 1 || double(options.Gap) > 5 || ...
        abs(double(options.ShiftRows)) >= 300 || abs(double(options.ShiftCols)) >= 300
    error('generate_controlled_datasets:InvalidDesign', ...
        ['Require mean photons <= 2^24; low photons < 100; QC fractions in ' ...
         '[0,1]; failed chi-squared >= 3; gap 1 to 5; and shifts below 300 pixels.']);
end
if ismember(options.Preset, ["all", "dish"]) && ...
        (double(options.ShiftField) < 1 || ...
         double(options.ShiftField) > 2 * double(options.Dishes) * double(options.Fields))
    error('generate_controlled_datasets:InvalidShiftField', ...
        'ShiftField must identify a field in the dish design.');
end
if options.Negatives && ~ismember(options.Preset, ["all", "gallery"])
    error('generate_controlled_datasets:InvalidNegatives', ...
        'Negative input fixtures require Preset="all" or "gallery".');
end

toolDir = fileparts(mfilename('fullpath'));
generatorPath = fullfile(toolDir, 'realistic', 'generate.py');
if ~isfile(generatorPath)
    error('generate_controlled_datasets:GeneratorNotFound', ...
        'Expected the Python generator at: %s', generatorPath);
end
if contains(pythonExe, '/') && ~isfile(pythonExe)
    error('generate_controlled_datasets:PythonNotFound', ...
        'Python executable was not found at: %s', pythonExe);
end
if strlength(options.Profile) == 0
    profilePath = fullfile(toolDir, 'realistic', 'huvec_v2.npz');
else
    profilePath = char(options.Profile);
    if isempty(strtrim(profilePath))
        error('generate_controlled_datasets:EmptyProfile', ...
            'Profile must be a file path or an empty string for the bundled profile.');
    end
    validateShellValue(profilePath);
    profilePath = absolutePath(profilePath);
end
if ~isfile(profilePath)
    error('generate_controlled_datasets:ProfileNotFound', ...
        'Calibration profile was not found at: %s', profilePath);
end

args = {shellQuote(pythonExe), shellQuote(generatorPath), 'controls', ...
    '--output', shellQuote(outputDir), '--profile', shellQuote(profilePath), ...
    shellQuote(['--preset=' char(options.Preset)]), ...
    shellQuote(['--sweep-profile=' char(options.SweepProfile)]), ...
    shellQuote(['--layout=' char(options.Layout)]), ...
    shellQuote(['--condition=' char(options.Condition)])};
integerArgs = {'--seed', options.Seed; '--dishes', options.Dishes; ...
    '--fields', options.Fields; '--shift-rows', options.ShiftRows; ...
    '--shift-cols', options.ShiftCols; '--shift-field', options.ShiftField; ...
    '--gap', options.Gap};
for k = 1:size(integerArgs, 1)
    args{end + 1} = sprintf('%s=%.0f', integerArgs{k, 1}, double(integerArgs{k, 2})); %#ok<AGROW>
end
floatArgs = {'--mean-photons', options.MeanPhotons; ...
    '--effect-ns', options.EffectNs; '--gallery-effect-ns', options.GalleryEffectNs; ...
    '--dish-sd-ns', options.DishSdNs; '--field-sd-ns', options.FieldSdNs; ...
    '--low-fraction', options.LowFraction; '--fail-fraction', options.FailFraction; ...
    '--low-photons', options.LowPhotons; '--failed-chi2', options.FailedChi2};
for k = 1:size(floatArgs, 1)
    args{end + 1} = sprintf('%s=%.17g', floatArgs{k, 1}, double(floatArgs{k, 2})); %#ok<AGROW>
end
if options.Decays
    args{end + 1} = '--decays';
end
if options.Negatives
    args{end + 1} = '--negatives';
end
command = [strjoin(args, ' ') ' 2>&1'];
[status, commandOutput] = system(command);
if status ~= 0
    error('generate_controlled_datasets:PythonFailed', ...
        ['Python generator exited with status %d. An incomplete destination ' ...
         'may exist at %s. Output:\n%s'], status, outputDir, commandOutput);
end

manifestPath = fullfile(outputDir, 'SYNTHETIC.json');
if ~isfile(manifestPath) || isfile(fullfile(outputDir, 'SYNTHETIC_INCOMPLETE.txt'))
    error('generate_controlled_datasets:IncompleteOutput', ...
        'The generator did not leave a completed manifest in %s.', outputDir);
end
try
    manifest = jsondecode(fileread(manifestPath));
catch ME
    error('generate_controlled_datasets:InvalidManifest', ...
        'Cannot parse %s: %s', manifestPath, ME.message);
end
if ~isfield(manifest, 'schema') || ~strcmp(manifest.schema, 'huvec-controls/1')
    error('generate_controlled_datasets:InvalidManifest', ...
        'Unexpected control manifest schema in %s.', manifestPath);
end
report = struct();
report.outputDir = string(outputDir);
report.manifestPath = string(manifestPath);
report.manifest = manifest;
report.generatorPath = string(generatorPath);
report.profilePath = string(profilePath);
report.pythonExecutable = string(pythonExe);
report.options = options;
report.commandOutput = string(commandOutput);
end

function tf = exactIntegerForPython(value)
% A uint64/int64 may round during conversion, so compare in its own class.
if isa(value, 'uint64')
    tf = value <= uint64(flintmax);
elseif isa(value, 'int64')
    tf = value >= -int64(flintmax) && value <= int64(flintmax);
else
    tf = abs(double(value)) <= flintmax;
end
end

function value = absolutePath(value)
if strcmp(value, '~') || startsWith(value, '~/')
    userHome = getenv('HOME');
    if isempty(userHome)
        error('generate_controlled_datasets:HomeUnavailable', ...
            'Cannot expand a tilde without a home directory.');
    end
    if strcmp(value, '~')
        value = userHome;
    else
        value = fullfile(userHome, value(3:end));
    end
elseif startsWith(value, '~')
    error('generate_controlled_datasets:UnsupportedTilde', ...
        'Use an absolute path instead of a named-user tilde.');
end
if ~startsWith(value, filesep)
    value = fullfile(pwd, value);
end
end

function validateShellValue(value)
if any(value == char(0)) || contains(value, newline) || contains(value, char(13))
    error('generate_controlled_datasets:UnsafeArgument', ...
        'Paths and executable names cannot contain NUL or newline characters.');
end
end

function quoted = shellQuote(value)
value = char(value);
validateShellValue(value);
quoteBreak = [char(39), '"', char(39), '"', char(39)];
quoted = [char(39), strrep(value, char(39), quoteBreak), char(39)];
end
