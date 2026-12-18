function [fig, AnchorTables] = make_anchor_figure(AllSamples, AllSamples_recal, CalInfo, outFile, varargin)
%Figure of the calibration anchors: table, calibration curves, examples.
%
%   [fig, AnchorTables] = make_anchor_figure(AllSamples, AllSamples_recal, CalInfo, outFile, ...
%       'ExamplesPos', {'DHB+H', 'LPC16:0+H', 'PC34:1+H'}, ...
%       'ExamplesNeg', {'taurine', 'LPE22:6', 'PE40:6'}, 'Window', 0.3)
%
%   AllSamples           spectra before recalibration (input of MALDI_recalibrate_function)
%   AllSamples_recal     recalibrated spectra (output of MALDI_recalibrate_function)
%   CalInfo              calibration info (output of MALDI_recalibrate_function)
%                        The three must contain the same samples in the same
%                        order (checked). Negative mode = mode < 0, positive
%                        mode = otherwise, as in MALDI_recalibrate_function.
%   outFile              file name without extension; writes outFile.png (300 dpi)
%                        and outFile.eps (vector), A4 (21 x 29.7 cm); '' = no files
%   'ExamplesPos/Neg'    anchor names of the three example panels per polarity
%   'Window'             half-width of the example panels in m/z (0.3)
%
%   A4 page, top half positive mode, bottom half negative mode. Per half:
%   A/F  table: m/z error (ppm) of every anchor (sorted by m/z) and sample
%        before (grey) and after calibration (white); - = not found;
%        (value) in grey = rejected anchor, not used in the calibration and
%        not included in the means; last row / last column pair = mean
%        |error| of the anchors used
%   B/G  calibration curves: raw m/z error (ppm) of each sample over its
%        anchor range; dots = anchors used
%   C-E/H-J  three example anchors: spectra around the theoretical m/z
%        (dotted line) on the raw (top) and calibrated m/z axis (bottom)
%   Samples are labelled #1, #2, ... per polarity.
%
%   AnchorTables.positive, AnchorTables.negative: the tables of panels A and F
%   as MATLAB tables. One row per anchor (anchor, theo_mz; sorted by m/z) plus a last row
%   'mean |error|'; columns <sample>_before / <sample>_after (ppm, NaN = not
%   found; rejected anchors are included without mark, unlike in the figure)
%   and mean_before / mean_after (mean |error| of the anchors used).
%
%   Requires MATLAB R2020b or newer (nested tiledlayout).

p = inputParser;
addParameter(p, 'ExamplesPos', {'DHB+H', 'LPC16:0+H', 'PC34:1+H'});
addParameter(p, 'ExamplesNeg', {'taurine', 'LPE22:6', 'PE40:6'});
addParameter(p, 'Window', 0.3);
parse(p, varargin{:});
opt = p.Results;

% the three inputs must hold the same samples in the same order
calNames = {CalInfo.name};
sameSamples = @(Spec) isequal(cellfun(@char, Spec(:, 1)', 'UniformOutput', false), calNames);
if ~sameSamples(AllSamples) || ~sameSamples(AllSamples_recal)
    error(['AllSamples, AllSamples_recal and CalInfo must contain the same samples in the same order ' ...
        '(use the input and both outputs of the same MALDI_recalibrate_function run).']);
end

pal = [42 120 214; 235 104 52; 27 175 122; 237 161 0; 232 123 164; 0 131 0; 98 80 214; 102 102 102; 154 99 36] / 255;
a4 = [21 29.7];                                   % cm
% built invisible at full A4 size (a visible figure may be shrunk to the screen)
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 a4], 'Visible', 'off');
% grid 4 x 5; per half (2 rows): table in columns 1-3, curves at (1,4),
% examples at (1,5), (2,4), (2,5)
tl = tiledlayout(fig, 4, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
tile = @(row, col) (row - 1) * 5 + col;

modes = [1 -1];  modeName = {'Positive mode', 'Negative mode'};
examples = {opt.ExamplesPos, opt.ExamplesNeg};
exPos = [1 5; 2 4; 2 5];
letters = 'ABCDEFGHIJ';  L = 0;
modeField = {'positive', 'negative'};  AnchorTables = struct();

for half = 1:2
    idx = find(([CalInfo.mode] < 0) == (modes(half) < 0));   % negative = mode < 0, as in the recalibration
    C = CalInfo(idx);  S = AllSamples(idx, :);  Srecal = AllSamples_recal(idx, :);
    col = pal(mod(0:numel(idx) - 1, size(pal, 1)) + 1, :);
    lab = arrayfun(@(j) sprintf('#%d', j), 1:numel(idx), 'UniformOutput', false);
    r0 = 2 * (half - 1);

    ax = nexttile(tl, tile(r0 + 1, 1), [2 3]);
    AnchorTables.(modeField{half}) = anchorTable(ax, C, lab);
    L = L + 1;  panelTitle(ax, letters(L), [modeName{half} ': anchor \itm/z\rm error before and after calibration (ppm)']);

    ax = nexttile(tl, tile(r0 + 1, 4));
    calibrationCurves(ax, C, col, lab);
    L = L + 1;  panelTitle(ax, letters(L), 'Calibration curves');

    for e = 1:3                                  % each example: 2 x 1 layout, before / after
        t2 = tiledlayout(tl, 2, 1, 'TileSpacing', 'none', 'Padding', 'none');
        t2.Layout.Tile = tile(r0 + exPos(e, 1), exPos(e, 2));
        axB = nexttile(t2);  axA = nexttile(t2);
        ylabel(t2, 'intensity', 'FontSize', 7);
        theo = exampleAnchor(axB, axA, S, Srecal, C, col, examples{half}{e}, opt.Window);
        L = L + 1;  panelTitle(axB, letters(L), sprintf('\\itm/z\\rm %.2f', theo));
    end
end


if ~isempty(outFile)                             % both as full A4 pages
    [d, f] = fileparts(outFile);  base = fullfile(d, f);
    set(fig, 'PaperUnits', 'centimeters', 'PaperSize', a4, 'PaperPositionMode', 'manual', 'PaperPosition', [0 0 a4]);
    vec = '-vector';  if isMATLABReleaseOlderThan('R2022b'), vec = '-painters'; end   % vector renderer
    print(fig, [base '.png'], '-dpng', '-r300');
    print(fig, [base '.eps'], '-depsc', vec, '-loose');
    fprintf('Saved %s.png and %s.eps\n', base, base);
end
fig.Visible = 'on';
end

% =========================================================================
function errTable = anchorTable(ax, cal, sampleLabels)
% Table of the anchor errors (ppm). Rows: header, anchors, mean |error|.
% Columns: before / after per sample, then before / after mean |error| per anchor.
% cal = CalInfo of the samples of one polarity (same anchor list in every sample).
anchors = cal(1).anchors;
[~, ord] = sort(anchors.theo);  anchors = anchors(ord, :);   % rows sorted by m/z
nAnchors = height(anchors);  nSamples = numel(cal);
nRows = nAnchors + 2;  nCols = 2 * (nSamples + 1);
% one column of an anchor table for every sample -> matrix anchors x samples
bySample = @(field) cell2mat(arrayfun(@(ci) ci.anchors.(field)(ord), cal, 'UniformOutput', false));
hasStatus = @(st) cell2mat(arrayfun(@(ci) strcmp(ci.anchors.status(ord), st), cal, 'UniformOutput', false));
isUsed = hasStatus('used');  isRejected = hasStatus('rejected');

% errors, before / after interleaved (NaN = not found), and |error| of the anchors used only
err = nan(nAnchors, 2 * nSamples);
err(:, 1:2:end) = bySample('raw_error_ppm');
err(:, 2:2:end) = bySample('residual_after_ppm');
absErrUsed = abs(err);  absErrUsed(~repelem(isUsed, 1, 2)) = NaN;
before = absErrUsed(:, 1:2:end);  after = absErrUsed(:, 2:2:end);
% cell values (header row excluded): errors + mean per anchor; last row: mean per sample + overall
cellValues = [err, mean(before, 2, 'omitnan'), mean(after, 2, 'omitnan');
              mean(absErrUsed, 1, 'omitnan'), mean(before, 'all', 'omitnan'), mean(after, 'all', 'omitnan')];

% background ('before' columns grey) and grid lines
imagesc(ax, repmat(mod(1:nCols, 2), nRows, 1), [0 1]);
colormap(ax, [1 1 1; 0.91 0.91 0.91]);
hold(ax, 'on');
greyLineX = [0.5:2:2 * nSamples - 1.5, nCols + 0.5];   % between samples, right edge
plot(ax, [greyLineX; greyLineX], repmat([0.5; nRows + 0.5], 1, numel(greyLineX)), '-', ...
    'Color', [0.75 0.75 0.75], 'LineWidth', 0.6);
plot(ax, [nCols - 1.5, 0.5, 0.5; nCols - 1.5, nCols + 0.5, nCols + 0.5], ...        % black: before the means,
    [0.5, 1.5, nRows - 0.5; nRows + 0.5, 1.5, nRows - 0.5], 'k-', 'LineWidth', 0.6);   % below header, above summary

% numbers: before 0 decimals, after 1, - = not found; summary row and columns bold
cellText = compose('%.0f', cellValues);
textAfter = compose('%.1f', cellValues);
cellText(:, 2:2:end) = textAfter(:, 2:2:end);
cellText(isnan(cellValues)) = {'-'};
% rejected anchors: value in brackets, grey (cells of the sample columns only)
isRejCell = [repelem(isRejected, 1, 2), false(nAnchors, 2); false(1, nCols)];
cellText(isRejCell) = strcat('(', cellText(isRejCell), ')');
[colIdx, rowIdx] = meshgrid(1:nCols, 2:nRows);
hNumbers = text(ax, colIdx(:), rowIdx(:), cellText(:), 'HorizontalAlignment', 'center', 'FontSize', 6);   % table numbers: 6 pt
set(hNumbers(rowIdx(:) == nRows | colIdx(:) > nCols - 2), 'FontWeight', 'bold');
set(hNumbers(isRejCell(:)), 'Color', [0.55 0.55 0.55]);
text(ax, 1:nCols, ones(1, nCols), repmat({'before', 'after'}, 1, nSamples + 1), ...
    'HorizontalAlignment', 'center', 'FontSize', 6, 'FontAngle', 'italic');

rowLabels = [{''}; compose('%s  %.2f', string(anchors.anchor), anchors.theo); {'mean |error|'}];
set(ax, 'XTick', 1.5:2:nCols, 'XTickLabel', [sampleLabels, {'mean |error|'}], 'XAxisLocation', 'top', ...
    'YTick', 1:nRows, 'YTickLabel', cellstr(rowLabels), 'TickLength', [0 0], ...
    'TickLabelInterpreter', 'none', 'FontSize', 7, 'Box', 'off');
xtickangle(ax, 0);

% the same values as a MATLAB table, columns named after the samples
sampleNames = matlab.lang.makeValidName({cal.name});
colNames = [reshape([strcat(sampleNames, '_before'); strcat(sampleNames, '_after')], 1, []), ...
    {'mean_before', 'mean_after'}];
errTable = [table([anchors.anchor; {'mean |error|'}], [anchors.theo; NaN], 'VariableNames', {'anchor', 'theo_mz'}), ...
    array2table(cellValues, 'VariableNames', colNames)];
end

% =========================================================================
function calibrationCurves(ax, C, col, lab)
% Raw m/z error (ppm of the theoretical m/z, as raw_error_ppm) of each sample's
% calibration curve within the m/z range of its anchors; dots = anchors used.
hold(ax, 'on');
for s = 1:numel(C)
    A = C(s).anchors;  used = strcmp(A.status, 'used');
    mm = linspace(min(A.obs_raw(used)), max(A.obs_raw(used)), 400)';
    errDa = C(s).errorAt(mm);                  % the curve used by MALDI_recalibrate_function
    plot(ax, mm, errDa ./ (mm - errDa) * 1e6, '-', 'Color', col(s, :), 'LineWidth', 1.2, 'DisplayName', lab{s});
    scatter(ax, A.obs_raw(used), A.raw_error_ppm(used), 10, col(s, :), 'filled', 'HandleVisibility', 'off');
end
yline(ax, 0, 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
xlabel(ax, '\itm/z');  ylabel(ax, 'error before calibration (ppm)');
lg = legend(ax, 'Location', 'best', 'Box', 'off', 'FontSize', 5.5);
lg.ItemTokenSize = [8 6];
set(ax, 'FontSize', 7, 'Box', 'off', 'TickDir', 'out');
end

% =========================================================================
function theo = exampleAnchor(axB, axA, S, Srecal, C, col, name, win)
% spectra around one anchor: S before recalibration (axB, raw m/z) and
% Srecal after recalibration (axA, calibrated m/z)
k = find(strcmp(C(1).anchors.anchor, name), 1);
if isempty(k), error('Anchor "%s" is not in the anchor list of this polarity.', name); end
theo = C(1).anchors.theo(k);
hold(axB, 'on');  hold(axA, 'on');
yMax = 0;
for s = 1:numel(C)
    X  = double(S{s, 2}{:, 1:2});                % raw m/z, intensity
    Xc = double(Srecal{s, 2}{:, 1:2});           % calibrated m/z, intensity
    inR = abs(X(:, 1) - theo) <= win;   inC = abs(Xc(:, 1) - theo) <= win;
    plot(axB, X(inR, 1),  X(inR, 2),  '-', 'Color', col(s, :), 'LineWidth', 0.8);
    plot(axA, Xc(inC, 1), Xc(inC, 2), '-', 'Color', col(s, :), 'LineWidth', 0.8);
    yMax = max([yMax; X(inR, 2); Xc(inC, 2)]);
end
for ax = [axB axA]
    xline(ax, theo, ':', 'Color', [0.2 0.2 0.2]);
    xlim(ax, theo + [-win win]);
    if yMax > 0, ylim(ax, [0 1.15 * yMax]); end
    set(ax, 'FontSize', 7, 'Box', 'off', 'TickDir', 'out');
end
set(axB, 'XTickLabel', []);
xlabel(axA, '\itm/z');
text(axB, 0.02, 0.97, 'raw \itm/z', 'Units', 'normalized', 'FontSize', 6.5, 'VerticalAlignment', 'top');
text(axA, 0.02, 0.97, 'calibrated', 'Units', 'normalized', 'FontSize', 6.5, 'VerticalAlignment', 'top');
end

% =========================================================================
function panelTitle(ax, letter, txt)
title(ax, sprintf('\\bf%s\\rm  %s', letter, txt), 'FontSize', 8, 'Interpreter', 'tex');
ax.TitleHorizontalAlignment = 'left';
end
