function plot_isotopes_smallregions(Regions, regionNames, formulas, adducts, files)
%PLOT_ISOTOPES_SMALLREGIONS  Isotope pattern (M, M+1, M+2) of each ion in its small region, all slides.
%
%   plot_isotopes_smallregions(SmallRegions_recal, {'high_for_mz174', 'high_for_mz478'}, ...
%       {'C6H9NO5', 'C23H46NO7P'}, {'M-H', 'M-H'}, 'iso_regions.eps')
%
%   Regions      recalibrated small-region spectra {slide, table [m/z intensities], mode, region, ...}
%   regionNames  one per ion: its region; all slides of that region are plotted
%   formulas     neutral formulas;  adducts: 'M-H', 'M+Cl', 'M+H', 'M+Na' or 'M+K'
%   files        .eps and/or .png file(s) ('' = none)
%
%   One row of panels, exactly A4 wide (21 x 10 cm). Grey: the region spectra of
%   all slides (baseline-corrected), legend #1, #2, ... Red sticks: theoretical M,
%   M+1, M+2, scaled to the mean height of M, labelled with their % of M. Heading:
%   theoretical m/z of the ion and ion formula.
%   Requires the Bioinformatics Toolbox and MATLAB R2020b or newer.

formulas = cellstr(formulas);  adducts = cellstr(adducts);  regionNames = cellstr(regionNames);
n = numel(formulas);
regionKey = @(r) regexprep(r, '^.*?mz_?(\d+).*$', '$1');   % high_for_mz174 = high_for_mz_174 -> '174'
allRegions = regionKey(cellfun(@char, Regions(:, 4), 'UniformOutput', false));
figSize = [21 10];                                       % cm, A4 wide
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 figSize], 'Visible', 'off');
tl = tiledlayout(fig, 1, n, 'TileSpacing', 'compact', 'Padding', 'tight');

for c = 1:n
    % theoretical pattern of the ion (neutral pattern minus z electrons)
    [counts, z] = ionCounts(formulas{c}, adducts{c});
    [tMz, tAb] = isotopePattern(counts);
    tMz = tMz - z * 0.00054857990946;

    rows = find(strcmp(allRegions, regionKey(regionNames{c})));
    if isempty(rows), error('No spectra for region %s.', regionNames{c}); end
    if any(sign(cell2mat(Regions(rows, 3))) ~= z), error('Region %s has the other ion mode.', regionNames{c}); end

    % spectra in grey; height of M, M+1, M+2 = highest point within +/-50 ppm
    ax = nexttile(tl);  hold(ax, 'on');
    xl = tMz(1) + [-0.3 2.5];
    h = nan(numel(rows), 3);
    hS = gobjects(numel(rows), 1);
    yTop = 0;                                            % highest point drawn
    for j = 1:numel(rows)
        X = sortrows(double(Regions{rows(j), 2}{:, 1:2}));
        [mz, iu] = unique(X(:, 1));
        I = msbackadj(mz, X(iu, 2), 'WindowSize', 50, 'StepSize', 50, 'ShowPlot', false);
        for i = 1:3
            hi = max(I(abs(mz - tMz(i)) <= 50e-6 * tMz(i)));
            if ~isempty(hi) && hi > 0, h(j, i) = hi; end
        end
        in = mz >= xl(1) & mz <= xl(2);
        hS(j) = plot(ax, mz(in), I(in), 'Color', (j - 1) / max(numel(rows) - 1, 1) * 0.6 * [1 1 1], 'LineWidth', 1.5);
        yTop = max([yTop; I(in)]);                       % grey: black ... light grey
    end

    % theoretical sticks; labels right of each peak (M hangs down, M+1/M+2 stand on it)
    stickH = mean(h(:, 1), 'omitnan') * tAb / 100;
    hT = stem(ax, tMz, stickH, 'Color', [0.85 0.1 0.1], 'LineWidth', 1.5, 'Marker', 'none');
    lab = {'M', 'M+1', 'M+2'};  vAlign = {'top', 'bottom', 'bottom'};
    for i = 1:3
        text(ax, tMz(i) + 0.04 * diff(xl), max([stickH(i); h(:, i); 0.03 * yTop], [], 'omitnan'), ...
            {lab{i}, sprintf('%.1f%%', tAb(i))}, 'Color', [0.8 0 0], 'FontSize', 11, 'VerticalAlignment', vAlign{i});
    end

    xlim(ax, xl);  ylim(ax, [0 1.05 * max(yTop, stickH(1))]);
    set(ax, 'FontSize', 11, 'Box', 'off', 'TickDir', 'out');
    title(ax, sprintf('{\\bf\\itm/z}\\bf %.4f\\rm   %s', tMz(1), ionText(counts, z)), 'FontSize', 12, 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
    xlabel(ax, '\itm/z');
    if c == 1, ylabel(ax, 'intensity (baseline-corrected)'); end
    lg = legend(ax, [hS; hT], [compose('#%d', 1:numel(rows)), {'theoretical'}], 'Location', 'east', 'Box', 'off', 'FontSize', 10);
    lg.ItemTokenSize = [10 6];
end

% save at exactly figSize
set(fig, 'PaperUnits', 'centimeters', 'PaperSize', figSize, 'PaperPositionMode', 'manual', 'PaperPosition', [0 0 figSize]);
vec = '-vector';  if isMATLABReleaseOlderThan('R2022b'), vec = '-painters'; end
for f = cellstr(files)
    if endsWith(f{1}, '.eps', 'IgnoreCase', true), print(fig, f{1}, '-depsc', vec, '-loose');
    elseif endsWith(f{1}, '.png', 'IgnoreCase', true), print(fig, f{1}, '-dpng', '-r300');
    elseif ~isempty(f{1}), error('Unknown figure format: %s (use .eps or .png).', f{1});
    end
end
fig.Visible = 'on';
end

% =========================================================================
function [counts, z] = ionCounts(formula, adduct)
% element counts of the ion (neutral formula + adduct) and its charge
counts = struct();
for t = regexp(formula, '([A-Z][a-z]?)(\d*)', 'tokens')
    k = str2double(t{1}{2});  if isnan(k), k = 1; end
    if isfield(counts, t{1}{1}), counts.(t{1}{1}) = counts.(t{1}{1}) + k; else, counts.(t{1}{1}) = k; end
end
switch regexprep(adduct, '[\[\]]', '')
    case {'M-H', 'M-H-'},   el = 'H';  d = -1;  z = -1;
    case {'M+Cl', 'M+Cl-'}, el = 'Cl'; d = 1;   z = -1;
    case {'M+H', 'M+H+'},   el = 'H';  d = 1;   z = 1;
    case {'M+Na', 'M+Na+'}, el = 'Na'; d = 1;   z = 1;
    case {'M+K', 'M+K+'},   el = 'K';  d = 1;   z = 1;
    otherwise, error('Adduct %s not supported (M-H, M+Cl, M+H, M+Na, M+K).', adduct);
end
if isfield(counts, el), counts.(el) = counts.(el) + d; else, counts.(el) = d; end
end

function [mz, ab] = isotopePattern(counts)
% m/z (neutral) and abundance (% of M) of M, M+1, M+2, atom by atom (convolution)
iso = struct('H', [1.00782503207 0.999885; 2.0141017778 0.000115], 'C', [12 0.9893; 13.0033548378 0.0107], ...
    'N', [14.0030740048 0.99636; 15.0001088982 0.00364], 'O', [15.99491461956 0.99757; 16.99913170 0.00038; 17.9991610 0.00205], ...
    'P', [30.97376163 1], 'S', [31.97207100 0.9499; 32.97145876 0.0075; 33.96786690 0.0425], ...
    'Na', [22.9897692809 1], 'K', [38.96370668 0.932581; 39.96399848 0.000117; 40.96182576 0.067302], ...
    'Cl', [34.96885268 0.7576; 36.96590259 0.2424]);
p = 1;  S = 0;                                           % probability and probability x mass per peak
for el = fieldnames(counts)'
    X = iso.(el{1});
    sh = round(X(:, 1) - X(1, 1)) + 1;
    a = zeros(1, max(sh));  m = a;  a(sh) = X(:, 2);  m(sh) = X(:, 1);
    for k = 1:counts.(el{1})
        S = conv(S, a) + conv(p, a .* m);  p = conv(p, a);
        p = p(1:min(3, end));  S = S(1:min(3, end));
    end
end
p(end + 1:3) = 0;  S(end + 1:3) = 0;
mz = S ./ p;  ab = 100 * p / p(1);
end

function s = ionText(counts, z)
% ion formula in Hill order with TeX charge, e.g. C6H8NO5^-
el = fieldnames(counts);  el = el(cellfun(@(x) counts.(x) > 0, el));
el = [reshape(intersect({'C', 'H'}, el, 'stable'), [], 1); reshape(sort(setdiff(el, {'C', 'H'})), [], 1)];
s = '';
for k = 1:numel(el)
    if counts.(el{k}) == 1, s = [s el{k}]; else, s = sprintf('%s%s%d', s, el{k}, counts.(el{k})); end   %#ok<AGROW>
end
if z < 0, s = [s '^-']; else, s = [s '^+']; end
end
