function [AllSamples_recal, CalInfo, CalSummary] = MALDI_recalibrate_function(AllSamples, varargin)
%Internal recalibration of MALDI-TOF mean spectra with known reference ions.
%
%   [AllSamples_recal, CalInfo, CalSummary] = MALDI_recalibrate_function(AllSamples, ...
%       'SNR', 3, 'PolyDeg', 4, 'OutDir', folder)
%
%   AllSamples   cell array, one row per sample: {name, spectrum, mode (-1
%                negative, +1 positive)}; spectrum = table with m/z in column 1
%                and intensity in column 2, m/z strictly increasing and no NaN
%                (as exported from SCiLS Lab; not checked here)
%   'SNR'        minimum signal-to-noise ratio of a peak             (default 3)
%   'PolyDeg'    degree of the polynomial of the m/z error           (default 4)
%   'OutDir'     folder for the CSV outputs; '' = write nothing      (default '')
%
%   AllSamples_recal  same cell array, m/z of every spectrum replaced by the
%                     calibrated m/z (intensities, names and modes unchanged)
%   CalInfo           per sample: name, mode, coef (polynomial), errorAt
%                     (function: errorAt(mz) = fitted m/z error at raw m/z,
%                     the correction subtracted from the spectrum), anchors
%                     (table) and peaks (table, raw and calibrated m/z)
%   CalSummary        per sample: anchors used / rejected / not found, mean
%                     |error| (ppm) before and after, leave-one-out (LOO)
%                     errors above and below m/z 300, coefficients
%
%   Method
%   1. Peaks: msbackadj (baseline) + mspeaks; kept if height >= SNR x noise.
%   2. Pass 1: tallest peak in a wide window around each anchor's theoretical
%      m/z; fit the error (observed - theoretical) as a polynomial of m/z;
%      remove outliers and refit (3 rounds).
%   3. Pass 2: tallest peak in a narrow window around the position predicted
%      by pass 1; remove anchors too far from the curve and refit (2 rounds).
%   4. Subtract the fitted error from every m/z. LOO error of each anchor =
%      its error when the curve is fitted without it (realistic accuracy).
%   Anchors, windows and limits (ppm) per polarity: see anchorList.
%
%   Requires the Bioinformatics Toolbox.

p = inputParser;
addParameter(p, 'SNR', 3);
addParameter(p, 'PolyDeg', 4);
addParameter(p, 'OutDir', '');
parse(p, varargin{:});
opt = p.Results;
if ~isempty(opt.OutDir) && ~exist(opt.OutDir, 'dir'), mkdir(opt.OutDir); end

nS = size(AllSamples, 1);
AllSamples_recal = AllSamples;
CalInfo = struct('name', {}, 'mode', {}, 'coef', {}, 'errorAt', {}, 'anchors', {}, 'peaks', {});
rows = cell(nS, 12);

for s = 1:nS
    name = char(AllSamples{s, 1});  T = AllSamples{s, 2};  pol = AllSamples{s, 3};
    X = double(T{:, 1:2}); 

    % peaks 
    P = pickPeaks(X(:, 1), X(:, 2), opt.SNR);

    % calibration curve from the anchors, then: calibrated m/z = raw m/z - fitted error
    [c, A] = calibrate(P, pol, opt.PolyDeg);
    mzCal = X(:, 1) - offset(c, X(:, 1));
    T{:, 1} = mzCal;
    AllSamples_recal{s, 2} = T;
    P.mz_cal = P.mz - offset(c, P.mz);

    % summary row; LOO errors reported separately above and below the low-mass cutoff (m/z 300)
    used = strcmp(A.status, 'used');  hi = used & A.theo >= lowMassCut;  lo = used & A.theo < lowMassCut;
    rows(s, :) = {name, pol, sum(used), sum(strcmp(A.status, 'rejected')), sum(strcmp(A.status, 'not found')), ...
        meanAbs(A.raw_error_ppm(used)), meanAbs(A.residual_after_ppm(used)), ...
        meanAbs(A.loo_ppm(hi)), maxAbs(A.loo_ppm(hi)), meanAbs(A.loo_ppm(lo)), maxAbs(A.loo_ppm(lo)), sprintf('%.6f ', c)};
    fprintf('%-18s %+d: %4d peaks, %2d anchors used, mean |error| %.1f -> %.1f ppm\n', ...
        name, pol, height(P), sum(used), rows{s, 6}, rows{s, 7});
    CalInfo(s) = struct('name', name, 'mode', pol, 'coef', c, 'errorAt', @(m) offset(c, m), 'anchors', A, 'peaks', P);

    if ~isempty(opt.OutDir)
        fn = matlab.lang.makeValidName(name);
        writetable(P, fullfile(opt.OutDir, [fn '_peaks_calibrated.csv']));
        writetable(A, fullfile(opt.OutDir, [fn '_anchors.csv']));
    end
end

CalSummary = cell2table(rows, 'VariableNames', {'sample', 'mode', 'anchors_used', ...
    'anchors_rejected', 'anchors_not_found', 'mean_abs_error_before_ppm', 'mean_abs_error_after_ppm', ...
    'LOO_mean_abs_ppm_above300', 'LOO_max_abs_ppm_above300', ...
    'LOO_mean_abs_ppm_below300', 'LOO_max_abs_ppm_below300', 'coefficients'});
if ~isempty(opt.OutDir), writetable(CalSummary, fullfile(opt.OutDir, 'calibration_summary.csv')); end

% mean |error| per polarity over all anchors used in all samples
polName = {'Negative', 'Positive'};
for k = 1:2
    A = vertcat(CalInfo(([CalInfo.mode] > 0) == (k == 2)).anchors);
    if isempty(A), continue; end
    A = A(strcmp(A.status, 'used'), :);  hi = A.theo >= lowMassCut;
    fprintf(['%s mode: mean |error| %.1f -> %.1f ppm (m/z < %d: %.1f -> %.1f ppm; ' ...
        'm/z >= %d: %.1f -> %.1f ppm; n = %d)\n'], polName{k}, ...
        meanAbs(A.raw_error_ppm), meanAbs(A.residual_after_ppm), lowMassCut, meanAbs(A.raw_error_ppm(~hi)), ...
        meanAbs(A.residual_after_ppm(~hi)), lowMassCut, meanAbs(A.raw_error_ppm(hi)), meanAbs(A.residual_after_ppm(hi)), height(A));
end
end

%% ========================================================================
function P = pickPeaks(mz, I, snr)
% Peaks [m/z, height, S/N, FWHM]. Baseline: msbackadj in 50-m/z windows.
% Noise: robust SD of the point-to-point differences (MAD x 1.4826 / sqrt(2)).
Ib = msbackadj(mz, I, 'WindowSize', 50, 'StepSize', 50, 'ShowPlot', false);
d = diff(Ib);
noise = 1.4826 * median(abs(d - median(d))) / sqrt(2);
[pk, w] = mspeaks(mz, Ib, 'HeightFilter', snr * noise, 'ShowPlot', false);
if isempty(pk), pk = zeros(0, 2); w = zeros(0, 2); end
P = table(pk(:, 1), pk(:, 2), pk(:, 2) / noise, w(:, 2) - w(:, 1), ...
    'VariableNames', {'mz', 'height', 'snr', 'fwhm'});
end

%% ========================================================================
function [c, A] = calibrate(P, pol, deg)
% Calibration curve (coefficients c) and anchor table A of one spectrum.
[names, theo, S] = anchorList(pol);

% pass 1: wide windows around the theoretical m/z. Rejected: residual above the
% hard limit, or (at or above lowMassCut) above outlierSD robust SDs of the
% residuals, but never below outlierMin ppm
w = S.win1 * ones(size(theo));  w(theo < S.lowMassCut) = S.win1Low;
obs = matchPeaks(P, theo, w .* theo * 1e-6);
reject = @(res, used) (res > max(S.outlierSD * 1.4826 * median(res(used)), S.outlierMin) & theo >= S.lowMassCut) ...
    | res > S.hardLimit;
c = fitWithRejection(obs, theo, deg, 3, reject);

% pass 2: narrow windows around the m/z predicted by pass 1; every anchor
% gets a new chance. Rejected: residual above tol2 (lowMassTol at low m/z).
% Predicted position: the observed m/z m at which the pass-1 curve gives the
% theoretical m/z, i.e. m - offset(c, m) = theo (the curve is a function of the
% observed m/z); solved by substitution, which converges in a few steps.
pred = theo;
for i = 1:3, pred = theo + offset(c, pred); end
w = S.win2 * ones(size(theo));  w(theo < S.lowMassCut) = S.win2Low;
obs = matchPeaks(P, pred, w .* theo * 1e-6);
tol = S.tol2 * ones(size(theo));  tol(theo < S.lowMassCut) = S.lowMassTol;
[c, used] = fitWithRejection(obs, theo, deg, 2, @(res, ~) res > tol);

% leave-one-out error of every anchor used
loo = nan(size(theo));
for k = find(used)'
    oth = used;  oth(k) = false;
    if sum(oth) >= deg + 2, loo(k) = residualPpm(fitPoly(obs(oth), theo(oth), deg), obs(k), theo(k)); end
end

status = repmat({'not found'}, size(theo));
status(~isnan(obs)) = {'rejected'};
status(used) = {'used'};
A = table(names, theo, obs, (obs - theo) ./ theo * 1e6, residualPpm(c, obs, theo), status, loo, ...
    'VariableNames', {'anchor', 'theo', 'obs_raw', 'raw_error_ppm', 'residual_after_ppm', 'status', 'loo_ppm'});
end

function [c, used] = fitWithRejection(obs, theo, deg, nRounds, rejectFun)
% fit, drop the anchors rejectFun flags, repeat nRounds times, fit once more
used = ~isnan(obs);
for r = 1:nRounds
    c = fitPoly(obs(used), theo(used), deg);
    used = used & ~rejectFun(abs(residualPpm(c, obs, theo)), used);
end
c = fitPoly(obs(used), theo(used), deg);
end

function obs = matchPeaks(P, target, w)
% m/z of the tallest peak within +/- w of each target (NaN = none)
obs = nan(size(target));
for a = 1:numel(target)
    k = find(abs(P.mz - target(a)) <= w(a));
    if ~isempty(k), [~, j] = max(P.height(k)); obs(a) = P.mz(k(j)); end
end
end

function c = fitPoly(obs, theo, deg)
% least-squares fit of the error (observed - theoretical) against observed m/z
if numel(obs) < deg + 2
    error('Only %d reference ions available; need at least %d for a degree-%d fit.', numel(obs), deg + 2, deg);
end
c = polyX(obs, deg) \ (obs(:) - theo(:));
end

function y = offset(c, m)
% fitted error (m/z units) at m/z values m
y = reshape(polyX(m, numel(c) - 1) * c(:), size(m));
end

function V = polyX(m, deg)
% design matrix: powers 0..deg of u = (m/z - 500)/500 (rescaled for numerical stability)
V = ((m(:) - 500) / 500) .^ (0:deg);
end

function r = residualPpm(c, obs, theo)
% error after calibration, ppm
r = (obs - theo - offset(c, obs)) ./ theo * 1e6;
end

%% ========================================================================
function [names, theo, S] = anchorList(pol)
% Anchors {name, neutral formula, ion} and settings per polarity. Units: all
% windows and limits in ppm of the m/z; lowMassCut in m/z; outlierSD a count.
%   lowMassCut       low-mass cutoff (m/z) for all windows and limits, both
%                    polarities (= lowMassCut(), also used in the summary)
%   win1 / win1Low   pass-1 window above / below lowMassCut (ppm, e.g. 300 ppm
%                    in negative mode, not to be confused with m/z 300)
%   outlierSD        pass-1 outlier rule at or above lowMassCut: rejected if the
%   outlierMin       residual > outlierSD robust SDs of all residuals, but never
%                    below outlierMin ppm
%   hardLimit        pass-1 rejection limit at any m/z
%   win2 / win2Low   pass-2 window above / below lowMassCut
%   tol2 / lowMassTol pass-2 rejection limit above / below lowMassCut
%                    (window = limit above lowMassCut: an anchor can be found as
%                    far from the predicted m/z as it is allowed to be)
if pol < 0
    anc = {
        'taurine',      'C2H7NO3S',    'M-H'
        'glutamine',    'C5H10N2O3',   'M-H'
        'glutamate',    'C5H9NO4',     'M-H'
        'hexose+Cl',    'C6H12O6',     'M+Cl'
        'LPE16:0',      'C21H44NO7P',  'M-H'
        'LPE20:4',      'C25H44NO7P',  'M-H'
        'LPE22:6',      'C27H44NO7P',  'M-H'
        'PE34:1',       'C39H76NO8P',  'M-H'
        'PA40:6',       'C43H73O8P',   'M-H'
        'PE38:6',       'C43H74NO8P',  'M-H'
        'PE38:4',       'C43H78NO8P',  'M-H'
        'PE40:6',       'C45H78NO8P',  'M-H'
        'PS40:6',       'C46H78NO10P', 'M-H'
        'PI38:5',       'C47H81O13P',  'M-H'
        'PI38:4',       'C47H83O13P',  'M-H'
        };
    % ppm, except lowMassCut (m/z) and outlierSD (number of SDs)
    S = struct('win1', 200, 'win1Low', 300, 'hardLimit', 40, 'outlierSD', 4, 'outlierMin', 12, ...
        'win2', 30, 'win2Low', 50, 'tol2', 30, 'lowMassCut', lowMassCut, 'lowMassTol', 40);
else
    anc = {
        'DHB+H',             'C7H6O4',       'M+H'
        'DHB+Na',            'C7H6O4',       'M+Na'
        'carnitine',         'C7H15NO3',     'M+H'
        'acetylcarnitine',   'C9H17NO4',     'M+H'
        'heme b',            'C34H32FeN4O4', 'M+'
        'DHB+K',             'C7H6O4',       'M+K'
        'AMP+H',             'C10H14N5O7P',  'M+H'
        'cholesterol+H-H2O', 'C27H46O',      'M+H-H2O'
        'LPC16:0+H',         'C24H50NO7P',   'M+H'
        'SM34:1+H',          'C39H79N2O6P',  'M+H'
        'PC34:1+H',          'C42H82NO8P',   'M+H'
        'PC36:1+H',          'C44H86NO8P',   'M+H'
        'PC34:1+K',          'C42H82NO8P',   'M+K'
        'PC38:6+H',          'C46H80NO8P',   'M+H'
        'PC40:6+H',          'C48H84NO8P',   'M+H'
        'PC38:6+K',          'C46H80NO8P',   'M+K'
        'PC40:6+K',          'C48H84NO8P',   'M+K'
        };
    % ppm, except lowMassCut (m/z) and outlierSD (number of SDs)
    S = struct('win1', 200, 'win1Low', 2000, 'hardLimit', 150, 'outlierSD', 4, 'outlierMin', 12, ...
        'win2', 30, 'win2Low', 60, 'tol2', 30, 'lowMassCut', lowMassCut, 'lowMassTol', 60);
end
names = anc(:, 1);
theo = cellfun(@ionMass, anc(:, 2), anc(:, 3));
end

function m = ionMass(formula, ion)
% monoisotopic m/z of a singly charged ion (neutral formula + ion type)
el = struct('C', 12, 'H', 1.00782503207, 'N', 14.0030740048, 'O', 15.99491461956, ...
    'P', 30.97376163, 'S', 31.97207100, 'Cl', 34.96885268, 'Na', 22.9897692809, ...
    'K', 38.96370668, 'Fe', 55.9349375);
e = 0.00054857990946;                       % electron mass
M = 0;
for t = regexp(formula, '([A-Z][a-z]?)(\d*)', 'tokens')
    n = str2double(t{1}{2});  if isnan(n), n = 1; end
    M = M + el.(t{1}{1}) * n;
end
switch ion                                  % cations lost an electron, anions gained one
    case 'M-H',     m = M - el.H + e;
    case 'M+Cl',    m = M + el.Cl + e;
    case 'M+H',     m = M + el.H - e;
    case 'M+Na',    m = M + el.Na - e;
    case 'M+K',     m = M + el.K - e;
    case 'M+',      m = M - e;
    case 'M+H-H2O', m = M - el.H - el.O - e;
end
end

function m = lowMassCut
% m/z below which the calibration is less accurate (wider windows and limits;
% LOO errors reported separately). Same value as the m/z 300 split of the
% METASPACE search tolerance in annotate_metaspace_peaks.
m = 300;
end

function v = meanAbs(x), x = abs(x(~isnan(x))); if isempty(x), v = NaN; else, v = mean(x); end, end
function v = maxAbs(x),  x = abs(x(~isnan(x))); if isempty(x), v = NaN; else, v = max(x);  end, end
