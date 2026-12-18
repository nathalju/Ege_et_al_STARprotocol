function fig = plot_spectrum_peaks(AllSamples_recal, CalInfo, sampleName, outFile, varargin)
%PLOT_SPECTRUM_PEAKS  Recalibrated spectrum of one sample with its peaks marked, in one panel.
%
%   fig = plot_spectrum_peaks(AllSamples_recal, CalInfo, 'Slide_12289', ...
%       fullfile(outDir, 'Slide_12289_recalibrated_peaks'), 'MinHeight', 0.3)
%
%   AllSamples_recal  recalibrated spectra (output of MALDI_recalibrate_function)
%   CalInfo           calibration info (output of MALDI_recalibrate_function): its
%                     peaks (CalInfo.peaks: calibrated m/z mz_cal) are marked, the
%                     anchors used are shown
%   sampleName        name of the sample, e.g. 'Slide_12289'
%   outFile           file name without extension ('' = no file); writes
%                     outFile.png (300 dpi) and/or outFile.eps (see 'Formats')
%
%   Options
%   'MinHeight'  only peaks whose spectrum intensity (y axis, RMS-normalised)
%                is higher than this are marked                          (0.3)
%   'Size'       figure size [width height] in cm                        ([40 15])
%   'Formats'    '.png' and/or '.eps'                                    ({'.png'})
%
%   The whole spectrum (RMS-normalised intensity, not baseline-corrected) in one
%   panel. Every peak above MinHeight: red triangle on the spectrum, labelled with
%   its calibrated m/z. Dotted blue lines: calibration anchors used.
%
%   Standalone: does not change or call the other functions of the package.
%   Requires MATLAB R2020b or newer.

p = inputParser;
addParameter(p, 'MinHeight', 0.3);
addParameter(p, 'Size', [40 15]);
addParameter(p, 'Formats', {'.png'});
parse(p, varargin{:});
opt = p.Results;

% ---- the sample: spectrum, peaks and anchors -----------------------------------
iSpec = find(strcmp(cellfun(@char, AllSamples_recal(:, 1), 'UniformOutput', false), sampleName), 1);
iCal = find(strcmp({CalInfo.name}, sampleName), 1);
if isempty(iSpec) || isempty(iCal)
    error('Sample "%s" is not in AllSamples_recal and CalInfo.', sampleName);
end
X = sortrows(double(AllSamples_recal{iSpec, 2}{:, 1:2}));   % [calibrated m/z, intensity]
mz = X(:, 1);  I = X(:, 2);
peakMz = CalInfo(iCal).peaks.mz_cal;
peakY = interp1(mz, I, peakMz);                          % marker on the drawn spectrum
keep = peakY > opt.MinHeight;                            % only peaks higher than MinHeight
peakMz = peakMz(keep);  peakY = peakY(keep);
A = CalInfo(iCal).anchors;
A = A(strcmp(A.status, 'used'), :);

% ---- figure: one panel -----------------------------------------------------------
ink = [0.17 0.17 0.17];  red = [0.78 0.21 0.17];  blue = [0.12 0.44 0.82];
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 opt.Size], 'Visible', 'off');
ax = axes(fig);  hold(ax, 'on');
plot(ax, mz, I, '-', 'Color', ink, 'LineWidth', 0.5);
top = max(I);
plot(ax, peakMz, peakY + 0.01 * top, 'v', 'MarkerSize', 3, 'MarkerFaceColor', red, 'MarkerEdgeColor', 'none');
for k = 1:numel(peakMz)
    text(ax, peakMz(k), peakY(k) + 0.025 * top, sprintf('%.3f', peakMz(k)), 'Rotation', 90, ...
        'FontSize', 4.5, 'Color', ink, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
end
for k = 1:height(A)
    xline(ax, A.theo(k), ':', 'Color', blue, 'LineWidth', 0.6);
    text(ax, A.theo(k), 1.28 * top, [' ' A.anchor{k}], 'Color', blue, 'FontSize', 5, 'Rotation', 90, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'Interpreter', 'none');
end
xlim(ax, [min(mz) max(mz)]);  ylim(ax, [0 1.3 * top]);
set(ax, 'FontSize', 8, 'Box', 'off', 'TickDir', 'out');
xlabel(ax, 'calibrated m/z');  ylabel(ax, 'intensity (RMS-normalised)');
title(ax, sprintf(['%s, recalibrated spectrum: %d peaks with intensity > %g (red, labelled with ' ...
    'calibrated m/z); dotted blue = calibration anchors'], sampleName, numel(peakMz), opt.MinHeight), ...
    'FontSize', 9, 'FontWeight', 'normal', 'Interpreter', 'none');

% ---- save --------------------------------------------------------------------
if ~isempty(outFile)
    [d, f] = fileparts(outFile);  base = fullfile(d, f);
    set(fig, 'PaperUnits', 'centimeters', 'PaperSize', opt.Size, 'PaperPositionMode', 'manual', ...
        'PaperPosition', [0 0 opt.Size]);
    vec = '-vector';  if isMATLABReleaseOlderThan('R2022b'), vec = '-painters'; end
    for fmt = cellstr(opt.Formats)
        switch lower(fmt{1})
            case '.png', print(fig, [base '.png'], '-dpng', '-r300');
            case '.eps', print(fig, [base '.eps'], '-depsc', vec, '-loose');
            otherwise, error('Unknown format %s (use .png or .eps).', fmt{1});
        end
        fprintf('Saved %s%s\n', base, fmt{1});
    end
end
fig.Visible = 'on';
end
