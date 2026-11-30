classdef testLifetimeUnits < matlab.unittest.TestCase
    %TESTLIFETIMEUNITS Fail-closed lifetime-unit conversion and preflight.

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)
        function testAutoSecondsConvertsToNanoseconds(testCase)
            raw = [0, 0.4e-9; 1.2e-9, 3.5e-9];
            [converted, info] = convertLifetimeImageToNanoseconds(raw, 'auto');

            testCase.verifyEqual(converted, raw .* 1e9, 'AbsTol', 1e-12);
            testCase.verifyEqual(info.resolvedInputUnit, 'seconds');
            testCase.verifyEqual(info.scaleToNanoseconds, 1e9);
        end

        function testAutoNanosecondsIsUnchanged(testCase)
            raw = [0, 0.4; 1.2, 3.5];
            [converted, info] = convertLifetimeImageToNanoseconds(raw, 'auto');

            testCase.verifyEqual(converted, raw, 'AbsTol', 0);
            testCase.verifyEqual(info.resolvedInputUnit, 'nanoseconds');
            testCase.verifyEqual(info.scaleToNanoseconds, 1);
        end

        function testAutoAmbiguousMagnitudeFails(testCase)
            raw = ones(4) .* 1e-5;
            testCase.verifyError(@() convertLifetimeImageToNanoseconds(raw, 'auto'), ...
                'convertLifetimeImageToNanoseconds:AmbiguousAutoUnit');
        end

        function testExplicitWrongUnitFailsPlausibilityCheck(testCase)
            rawNanoseconds = ones(4) .* 2;
            testCase.verifyError(@() convertLifetimeImageToNanoseconds( ...
                rawNanoseconds, 'seconds'), ...
                'convertLifetimeImageToNanoseconds:ImplausibleConvertedLifetime');
        end

        function testNoPositiveFiniteSupportFails(testCase)
            testCase.verifyError(@() convertLifetimeImageToNanoseconds( ...
                [0, NaN; 0, NaN], 'auto'), ...
                'convertLifetimeImageToNanoseconds:NoPositiveFiniteSupport');
        end

        function testInfiniteOrNegativeLifetimeFails(testCase)
            testCase.verifyError(@() convertLifetimeImageToNanoseconds( ...
                [1, Inf], 'nanoseconds'), ...
                'convertLifetimeImageToNanoseconds:InvalidLifetimeValues');
            testCase.verifyError(@() convertLifetimeImageToNanoseconds( ...
                [1, -0.1], 'nanoseconds'), ...
                'convertLifetimeImageToNanoseconds:InvalidLifetimeValues');
        end

        function testDatasetMixedUnitsFailsPreflight(testCase)
            root = testCase.applyFixture( ...
                matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            sample1Nadh = fullfile(root, 's1_nadh');
            sample1Fad = fullfile(root, 's1_fad');
            sample2Nadh = fullfile(root, 's2_nadh');
            sample2Fad = fullfile(root, 's2_fad');
            mkdir(sample1Nadh); mkdir(sample1Fad);
            mkdir(sample2Nadh); mkdir(sample2Fad);
            writeFloatTiff(fullfile(sample1Nadh, 's1_tau_Av_Amp.tiff'), ...
                single(ones(4) .* 1e-9));
            writeFloatTiff(fullfile(sample1Fad, 's1_tau_Av_Amp.tiff'), ...
                single(ones(4) .* 1e-9));
            imwrite(uint16(ones(4) .* 2), ...
                fullfile(sample2Nadh, 's2_tau_Av_Amp.tiff'));
            imwrite(uint16(ones(4) .* 2), ...
                fullfile(sample2Fad, 's2_tau_Av_Amp.tiff'));
            labelDirs = struct('label', {'s1', 's2'}, ...
                'nadhPath', {sample1Nadh, sample2Nadh}, ...
                'fadPath', {sample1Fad, sample2Fad});
            dataset = struct('labelDirs', labelDirs);

            testCase.verifyError(@() validateDatasetLifetimeUnits( ...
                dataset, 'highres', 'auto'), ...
                'validateDatasetLifetimeUnits:MixedUnits');
        end

        function testInvalidConfiguredLifetimeUnitFails(testCase)
            config = getDefaultConfig();
            config.datasetRoot = tempdir;
            config.lifetimeInputUnit = 'milliseconds';
            testCase.verifyError(@() validateConfiguration(config), ...
                'validateConfiguration:InvalidLifetimeInputUnit');
        end
    end
end

function writeFloatTiff(path, image)
t = Tiff(path, 'w');
cleanup = onCleanup(@() close(t)); %#ok<NASGU>
tags.ImageLength = size(image, 1);
tags.ImageWidth = size(image, 2);
tags.Photometric = Tiff.Photometric.MinIsBlack;
tags.BitsPerSample = 32;
tags.SampleFormat = Tiff.SampleFormat.IEEEFP;
tags.SamplesPerPixel = 1;
tags.RowsPerStrip = size(image, 1);
tags.PlanarConfiguration = Tiff.PlanarConfiguration.Chunky;
tags.Compression = Tiff.Compression.None;
t.setTag(tags);
t.write(image);
end
