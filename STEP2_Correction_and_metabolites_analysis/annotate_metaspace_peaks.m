function Res = annotate_metaspace_peaks(CalInfo, csvFiles, xlsxFile, varargin)
%ANNOTATE_METASPACE_PEAKS  Which METASPACE ions are found as peaks in each spectrum.
%
%   Res = annotate_metaspace_peaks(CalInfo, csvFiles, xlsxFile, ...
%       'TolPpm', 30, 'TolPpmLow', 50, 'MinFraction', 0.5, 'SNR', 3)
%
%   CalInfo      output of MALDI_recalibrate_function (name, mode < 0 = negative,
%                peaks with calibrated m/z mz_cal, height and snr); the peaks are
%                not picked again, so calibration and search use one peak list
%   csvFiles     METASPACE exports (CSV): struct with fields 'negative'/'positive'
%   xlsxFile     Excel file ('' = none): README sheet and metabolites_<mode> sheets
%                (found ions: matched = yes)
%   'TolPpm'     m/z tolerance (ppm) above m/z 300 (default 30); 'TolPpmLow' at
%                m/z <= 300 (default 50). Set both to about the worst leave-one-out
%                calibration error (calibration_summary.csv).
%   'MinFraction'  share of the samples that must have the peak (default 0.5)
%   'SNR'        extra filter on the peaks' S/N (default 3, as in the calibration)
%
%   Each METASPACE ion (formula + adduct, all datasets combined) is matched in
%   every sample of its ion mode to the tallest peak within the tolerance, as the
%   calibration anchors; found if it has a peak in >= MinFraction of the samples.
%
%   Res.(mode): list (metabolites table, as the Excel sheet plus ion_mode), meta
%   (METASPACE metadata), samples, and peakMz, errPpm, snr (ions x samples, NaN =
%   no peak). Requires MATLAB R2020b or newer.

p = inputParser;
addParameter(p, 'TolPpm', 30);
addParameter(p, 'TolPpmLow', 50);
addParameter(p, 'MinFraction', 0.5);
addParameter(p, 'SNR', 3);
parse(p, varargin{:});
opt = p.Results;

Res = struct();
for modeCell = fieldnames(csvFiles)'
    modeName = modeCell{1};
    if ~ismember(modeName, {'negative', 'positive'})
        error('csvFiles field "%s": use the field names ''negative'' and ''positive''.', modeName);
    end
    modeCal = CalInfo(([CalInfo.mode] < 0) == strcmp(modeName, 'negative'));   % as in the recalibration
    nSamples = numel(modeCal);
    [ions, meta] = readMetaspace(csvFiles.(modeName));
    tolPpm = opt.TolPpm + (opt.TolPpmLow - opt.TolPpm) * (ions.mz <= 300);

    % every ion in every sample: the tallest peak within the tolerance
    [peakMz, errPpm, snr] = deal(nan(height(ions), nSamples));
    for iSample = 1:nSamples
        pk = modeCal(iSample).peaks;
        pk = pk(pk.snr >= opt.SNR, :);
        if isempty(pk), continue; end
        err = (pk.mz_cal' - ions.mz) ./ ions.mz * 1e6;  % ions x peaks, + = peak above the ion
        h = repmat(pk.height', height(ions), 1);
        h(~(abs(err) <= tolPpm)) = -Inf;
        [hBest, iBest] = max(h, [], 2);
        hit = hBest > -Inf;
        peakMz(hit, iSample) = pk.mz_cal(iBest(hit));
        errPpm(hit, iSample) = err(sub2ind(size(err), find(hit), iBest(hit)));
        snr(hit, iSample) = pk.snr(iBest(hit));
    end

    % summary per ion (medians over the samples with a peak); "- 1e-9" absorbs rounding
    nWithPeak = sum(~isnan(errPpm), 2);
    isFound = nWithPeak / max(nSamples, 1) >= opt.MinFraction - 1e-9 & nWithPeak > 0;
    ions.matched = repmat({''}, height(ions), 1);  ions.matched(isFound) = {'yes'};
    ions.n_samples = nWithPeak;
    ions.peak_mz = round(median(peakMz, 2, 'omitnan'), 4);
    ions.error_ppm = round(median(errPpm, 2, 'omitnan'), 1);
    ions.snr = round(median(snr, 2, 'omitnan'), 1);
    ions.mz = round(ions.mz, 4);
    [~, byMz] = sort(ions.mz);
    meta.file = csvFiles.(modeName);
    Res.(modeName) = struct('list', [table(repmat({modeName}, height(ions), 1), 'VariableNames', {'ion_mode'}), ...
        ions(byMz, :)], 'meta', meta, 'samples', {{modeCal.name}'}, ...
        'peakMz', peakMz(byMz, :), 'errPpm', errPpm(byMz, :), 'snr', snr(byMz, :));
    fprintf('%s: %d samples, %d METASPACE ions, %d with a peak in >= %.0f%% of the samples (%d in at least one)\n', ...
        modeName, nSamples, height(ions), sum(isFound), 100 * opt.MinFraction, sum(nWithPeak > 0));
end
if ~isempty(xlsxFile), writeList(xlsxFile, Res, opt); end
end

% =========================================================================
function writeList(file, Res, opt)
% Excel file with writecell / writetable: sheet README (METASPACE metadata per ion
% mode, method) and one sheet metabolites_<mode> per ion mode (found: matched = yes)
readme = {'Metabolites from METASPACE found in the recalibrated spectra', '';
          'Created', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')); '', ''};
modes = fieldnames(Res)';
for m = modes
    R = Res.(m{1});  meta = R.meta;  ions = R.list;
    readme = [readme; {[upper(m{1}(1)) m{1}(2:end) ' ion mode'], '';
        'METASPACE export file', meta.file;
        'Exported from METASPACE', meta.generated;
        'METASPACE search (link)', meta.url;
        'Annotation database (molecule IDs)', meta.database;
        'FDR of the exported annotations', sprintf('<= %.0f%%', 100 * meta.maxFdr);
        'Annotations exported', sprintf('%d rows, %d unique ions (formula + adduct)', meta.nRows, height(ions));
        'Samples (spectra) searched', numel(R.samples)}];   %#ok<AGROW>
    for i = 1:height(meta.datasets)
        ds = meta.datasets(i, :);
        readme = [readme; {sprintf('Dataset %d', i), ds.name{1};
            '   dataset ID (link)', ['https://metaspace2020.org/dataset/' ds.id{1}];
            '   group', ds.group{1}; '   annotations', ds.n}];   %#ok<AGROW>
    end
    readme = [readme; {'Ions found as a peak in our spectra', sprintf(['%d of %d in >= %.0f%% of the %d samples ' ...
        '(matched = yes in sheet metabolites_%s); %d in at least one sample'], sum(strcmp(ions.matched, 'yes')), ...
        height(ions), 100 * opt.MinFraction, numel(R.samples), m{1}, sum(ions.n_samples > 0)); '', ''}];   %#ok<AGROW>
end
readme = [readme; {'Method', '';
    'Peaks', sprintf(['peaks of every spectrum detected during the recalibration (msbackadj + mspeaks, ' ...
        'height >= %g x noise), at their calibrated m/z; no consensus peak list, 13C isotope peaks not removed.'], opt.SNR);
    'Matching', sprintf(['each METASPACE ion is searched in every spectrum of the same ion mode and matched to the ' ...
        'tallest peak within %g ppm (above m/z 300) or %g ppm (m/z <= 300); found (matched = yes) if it has a peak in ' ...
        '>= %.0f%% of the samples.'], opt.TolPpm, opt.TolPpmLow, 100 * opt.MinFraction);
    'mz', 'theoretical m/z of the METASPACE ion';
    'names / ids', 'METASPACE molecule names (double-bond positions removed) and IDs; isomers cannot be distinguished by mass';
    'n_samples', 'number of samples of that ion mode in which the ion has a peak';
    'peak_mz, error_ppm, snr', ['median over the samples with a peak; error_ppm = (peak m/z - METASPACE m/z) / ' ...
        'METASPACE m/z x 1e6; snr = peak height / noise']}];
writecell(readme, file, 'Sheet', 'README', 'WriteMode', 'replacefile');   % new file, no old sheets left
for m = modes
    writetable(removevars(Res.(m{1}).list, 'ion_mode'), file, 'Sheet', ['metabolites_' m{1}]);
end
fprintf('Saved %s\n', file);
end

function [ions, meta] = readMetaspace(file)
% METASPACE export (one row per annotation) -> one row per ion (formula + adduct)
% with all datasets that annotated it, and the export metadata
txt = fileread(file);
meta.generated = char(regexp(txt, 'Generated at ([\d\- :]+\d)', 'tokens', 'once'));
meta.url = char(regexp(txt, 'URL:\s*(\S+)', 'tokens', 'once'));
textCols = {'group', 'datasetName', 'datasetId', 'formula', 'adduct', 'ion', 'moleculeNames', 'moleculeIds'};
o = detectImportOptions(file, 'FileType', 'text', 'Delimiter', ',', 'CommentStyle', '#', 'VariableNamingRule', 'preserve');
o = setvartype(o, intersect(textCols, o.VariableNames), 'char');
A = readtable(file, o);
for col = textCols                                       % text columns as char, '' if empty or missing
    if ~ismember(col{1}, A.Properties.VariableNames), A.(col{1}) = repmat({''}, height(A), 1); end
    A.(col{1})(~cellfun(@ischar, A.(col{1}))) = {''};
end
A.moleculeNames = regexprep(A.moleculeNames, '\((\d+[EZ],?)+\)', '');   % drop double-bond positions
[~, first, ionOfRow] = unique(strcat(A.formula, '|', A.adduct), 'stable');
ions = table(A.mz(first), A.ion(first), A.formula(first), ...
    strcat('[', A.adduct(first), ']', regexprep(A.ion(first), '^.*([+-])$', '$1')), ...   % e.g. [M-H]-
    A.moleculeNames(first), A.moleculeIds(first), ...
    accumarray(ionOfRow, (1:height(A))', [], @(r) {strjoin(unique(A.datasetName(r), 'stable'), '; ')}), ...
    'VariableNames', {'mz', 'ion', 'formula', 'adduct', 'names', 'ids', 'datasets'});
[~, first, dataOfRow] = unique(strcat(A.datasetName, '|', A.datasetId), 'stable');
meta.datasets = table(A.datasetName(first), A.datasetId(first), A.group(first), accumarray(dataOfRow, 1), ...
    'VariableNames', {'name', 'id', 'group', 'n'});
db = regexp(strjoin(A.moleculeIds, ', '), '([A-Za-z]+)\d', 'tokens');   % HMDB0000812 -> HMDB, C00001 -> KEGG
db = regexprep(cellfun(@(t) t{1}, db, 'UniformOutput', false), {'^C$', '^msmls$'}, {'KEGG', 'MSMLS'});
[dbName, ~, k] = unique(db);  nIds = accumarray(k(:), 1);
meta.database = strjoin(compose('%s (%d IDs)', string(dbName(:)), nIds), ', ');
meta.nRows = height(A);  meta.maxFdr = max(A.fdr);
end
