%% MALDI_metabolites_analysis_v2
% Master script, Ege et al, STAR protocol
% Author: Nathalie Jurisch-Yaksi

%   Step 0: load the combined, RMS-normalised mean spectra into one
%           variable
%   Step 1: recalibrate every sample with MALDI_recalibrate_function (anchors, peaks from
%           mspeaks) and draw the anchor figure
%   Step 2: METASPACE metabolites (metaspace_annotations_negative.csv / _positive.csv)
%           searched in every spectrum (mspeaks peaks), Excel list
%   Step 3: isotope patterns of the ions at m/z 174.04, 478.29 and 734.57 in small
%           ROIs (three slides each), recalibrated with the curves of Step 1a
%
% Requires the Bioinformatics Toolbox (mspeaks, msbackadj).

baseDir = '/Users/nathajiu/Documents/claude/MALDI/revision_STARprotocol/for github';
outDir  = fullfile(baseDir, 'output');
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% Step 0: load data
% AllSamples_normalized_combined: one row per sample {name, table [m/z intensity], mode}
load(fullfile(baseDir, 'normalized_spectra_combined.mat'));

%% Step 1a: recalibration 
[AllSamples_recal, CalInfo, CalSummary] = MALDI_recalibrate_function(AllSamples_normalized_combined, ...
    'SNR', 3, 'PolyDeg', 4, 'OutDir', outDir);
disp(CalSummary)

%% Step 1b: anchor figure, A4 page (top: positive, bottom: negative); .png, and .eps
% A/F anchor table, B/G calibration curves, C-E/H-J three anchors on the raw and the
% calibrated m/z axis. Change the examples with 'ExamplesPos' / 'ExamplesNeg'.
[~, AnchorTables] = make_anchor_figure(AllSamples_normalized_combined, AllSamples_recal, CalInfo, fullfile(outDir, 'anchor_figure'), ...
    'ExamplesPos', {'DHB+H', 'LPC16:0+H', 'PC34:1+H'}, 'ExamplesNeg', {'taurine', 'LPE22:6', 'PE40:6'});

%% Step 2: METASPACE metabolites found in the spectra
% Targeted search (annotate_metaspace_peaks): every METASPACE ion (all datasets of the
% export combined, one entry per formula + adduct) is searched in every recalibrated
% spectrum of its ion mode separately; no consensus peak list, 13C isotope peaks kept.
%   Peaks     the peaks detected in Step 1a (CalInfo.peaks: msbackadj + mspeaks,
%             S/N >= 3) at their calibrated m/z; not picked again.
%   Matching  tallest peak within 30 ppm above m/z 300 and 50 ppm at m/z <= 300
%             (about the worst leave-one-out calibration error, calibration_summary.csv).
%   Found     the ion has a peak in >= 50% of the samples of that ion mode.
% Writes metabolites_metaspace.xlsx:
%   README       METASPACE metadata (export date, search link, databases, FDR,
%                datasets with links to their METASPACE pages) and the method
%   metabolites_negative, metabolites_positive
%                all METASPACE ions of that ion mode (m/z, ion, formula, adduct, names,
%                IDs, datasets), number of samples with a peak, median peak m/z,
%                error (ppm) and S/N; found ions: matched = yes
% The per-sample values (ions x samples) are in Met.(mode).peakMz / .errPpm / .snr.

csvFiles = struct('negative', fullfile(baseDir, 'metaspace_annotations_negative.csv'), ...
                  'positive', fullfile(baseDir, 'metaspace_annotations_positive.csv'));
Met = annotate_metaspace_peaks(CalInfo, csvFiles, fullfile(outDir, 'metabolites_metaspace.xlsx'), ...
    'TolPpm', 30, 'TolPpmLow', 50, 'MinFraction', 0.5, 'SNR', 3);


%% Step 3: isotope patterns of three ions in small ROIs
% Small regions of interest (SCiLS Lab mean spectra, RMS-normalised), each from three
% slides: high_for_mz174, high_for_mz478, high_for_mz734.
%   1. load SmallRegions (normalized_small_ROIs_combined.mat): one row per slide and
%      region {slide, table [m/z intensities variances skyline], mode, region, file}
%   2. recalibrate every region spectrum with the curve fitted in Step 1a for the same
%      slide (recalibrate_smallregions; needs CalInfo; Slide_12278 and Slide_12280 use
%      Slide_12278_12280, Slide_24 uses Slide_24_24_2) -> SmallRegions_recal
%   3. plot the isotope pattern of each ion in its region, all slides (grey, #1-#3)
%      with the theoretical M, M+1, M+2 in red (plot_isotopes_smallregions)
% Neutral formulas + adducts give the ions:
%   m/z 174.04  C6H8NO5-     from C6H9NO5     [M-H]-
%   m/z 478.29  C23H45NO7P-  from C23H46NO7P  [M-H]-
%   m/z 734.57  C40H81NO8P+  from C40H80NO8P  [M+H]+
% Writes isotopes_smallregions.eps (vector), panels side by side, A4 wide.
if ~exist('CalInfo', 'var')
    error('Run Step 1a first: the small regions are recalibrated with CalInfo.');
end
load(fullfile(baseDir, 'normalized_small_ROIs_combined.mat'), 'SmallRegions');    % 1. load
run(fullfile(baseDir, 'recalibrate_smallregions.m'));                               % 2. -> SmallRegions_recal
selFormula = {'C6H9NO5', 'C23H46NO7P', 'C40H80NO8P'};
selAdduct  = {'M-H', 'M-H', 'M+H'};
selRegion  = {'high_for_mz174', 'high_for_mz478', 'high_for_mz734'};
plot_isotopes_smallregions(SmallRegions_recal, selRegion, selFormula, selAdduct, ...
    fullfile(outDir, 'isotopes_smallregions.eps'));                                % 3. plot
