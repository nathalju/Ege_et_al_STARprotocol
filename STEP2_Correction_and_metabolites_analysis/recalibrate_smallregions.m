%% recalibrate_smallregions
% Recalibrates the small-region spectra 
% with the calibration curve that MALDI_recalibrate_function fitted for the same
% slide (CalInfo, Step 1a of MALDI_metabolites_analysis). The curve is not fitted
% again: calibrated m/z = raw m/z - fitted m/z error of that slide.
% Slides that were combined use the curve of the combined sample: Slide_12278 and
% Slide_12280 -> Slide_12278_12280, Slide_24 -> Slide_24_24_2.
%
% Needs in the workspace: SmallRegions and CalInfo.
%
% SmallRegions_recal, one row per small-region spectrum (slide and region):
%   column 1: slide          column 2: table with m/z (calibrated) and intensities
%   column 3: ion mode       column 4: region      column 5: file
%   column 6: sample whose calibration curve was used (CalInfo name)

SmallRegions_recal = cell(size(SmallRegions, 1), 6);
calNames = {CalInfo.name};

for k = 1:size(SmallRegions, 1)
    slide = SmallRegions{k, 1};                          % e.g. 'Slide_12280'
    number = regexp(slide, '\d+', 'match', 'once');

    % calibration of the same slide: the CalInfo sample whose name contains this
    % slide number (Slide_12280 -> Slide_12278_12280)
    iCal = find(cellfun(@(n) any(strcmp(regexp(n, '\d+', 'match'), number)), calNames));
    if numel(iCal) ~= 1
        error('No unique calibration for %s in CalInfo.', slide);
    end
    if sign(CalInfo(iCal).mode) ~= sign(SmallRegions{k, 3})
        error('%s: ion mode differs from the calibration of %s.', slide, calNames{iCal});
    end

    % m/z and intensities only; m/z corrected with the slide's fitted curve
    % (same polynomial as in MALDI_recalibrate_function: u = (m/z - 500) / 500)
    T = SmallRegions{k, 2};
    mz = double(T{:, 1});
    c = CalInfo(iCal).coef(:);
    mzErr = (((mz - 500) / 500) .^ (0:numel(c) - 1)) * c;
    spectrum = table(mz - mzErr, double(T{:, 2}), 'VariableNames', {'m/z', 'intensities'});

    SmallRegions_recal(k, :) = {slide, spectrum, SmallRegions{k, 3}, SmallRegions{k, 4}, ...
        SmallRegions{k, 5}, calNames{iCal}};
    fprintf('%-12s calibrated with the curve of %-18s (shift %+.1f to %+.1f ppm)\n', slide, ...
        calNames{iCal}, min(-mzErr ./ mz * 1e6), max(-mzErr ./ mz * 1e6));
end
