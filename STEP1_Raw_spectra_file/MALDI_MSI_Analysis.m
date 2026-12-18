%% Analysis of MALDI-TOF Mass Spectrometry Imaging Spectra
% =========================================================================
% Author: Mert Ege
%
% Associated manuscript:
% "Standardized MALDI-TOF Imaging for Region-Specific Metabolite Mapping
% in Zebrafish Brain"
% STAR Protocols
%
% DESCRIPTION
% This script was developed to process, analyze, and visualize spectral
% data obtained from MALDI-TOF mass spectrometry imaging (MSI) experiments
% on zebrafish whole-head tissue sections.
%
% The analysis workflow includes:
%   1. Import of original spectral data exported from SCiLS Lab.
%   2. Import of RMS-normalized spectral data.
%   3. Import of reference matrix spectra.
%   4. Combination of recordings from the same biological sample.
%   5. Peak-based spectral similarity and correlation analysis.
%   6. Three-dimensional visualization of spectral profiles.
%
% SOFTWARE AND DEPENDENCIES
%   MATLAB R2024a
%   MATLAB Signal Processing Toolbox
%   SCiLS Lab v. 13.01.17218 (used for spectral processing and export)
%   SciColorMaps-MATLAB (Scientific Colour Maps by Fabio Crameri;
%   specifically the 'vik' diverging colormap)
%
% EXECUTION INSTRUCTIONS
% Open this script in the MATLAB Editor and execute the sections
% sequentially, starting with the path initialization section.
%
% The script uses relative file paths. The accompanying Data and Functions
% directories must remain in the same directory as this script, and their
% internal folder structures must be preserved.
%
% Refer to the accompanying README.txt for detailed documentation of the
% analysis workflow, input data, dependencies, and output variables.
% =========================================================================


%% Initialize analysis paths

% Identify the directory containing the active MATLAB script
script_path = fileparts(matlab.desktop.editor.getActiveFilename);

% Add the external functions directory and its subdirectories
% to the MATLAB path
addpath(genpath(fullfile(script_path, 'Functions')));

%% Collecting and Storing Normalized Spectra from each Sample
% Define the directory containing the RMS-normalized spectral exports
normalized_path = fullfile(script_path, 'Data', 'Normalized Spectra');

% Get a list of all CSV files in the normalized data folder
all_csv_files = dir(fullfile(normalized_path, '*.csv'));

% Keep only normalized whole-spectrum files
is_normalized_file = false(length(all_csv_files), 1);

% Suppress warnings related to automatic modification of CSV column headers
warning('off', 'MATLAB:table:ModifiedAndSavedVarnames');

for i = 1:length(all_csv_files)
    if contains(all_csv_files(i).name, 'Regions-Root Mean Square', 'IgnoreCase', true)
        is_normalized_file(i) = true;
    end
end

normalized_csv_files = all_csv_files(is_normalized_file);

% Extract numeric index from the beginning of each file name and sort accordingly
file_order = nan(length(normalized_csv_files), 1);

for i = 1:length(normalized_csv_files)
    file_name = normalized_csv_files(i).name;
    order_info = regexp(file_name, '^(\d+)_', 'tokens', 'once');
    
    if ~isempty(order_info)
        file_order(i) = str2double(order_info{1});
    else
        warning('Could not extract file order index from file name: %s', file_name);
    end
end

[~, sort_idx] = sort(file_order);
normalized_csv_files = normalized_csv_files(sort_idx);

% Initialize the cell array for all normalized samples
AllSamples_normalized = cell(length(normalized_csv_files), 3); 
% 1st column for slide names, 2nd for data, 3rd for acquisition mode

% Loop through each CSV file
for i = 1:length(normalized_csv_files)
    % Get the file name
    file_name = normalized_csv_files(i).name;
    
    % Remove file extension for easier parsing
    [~, file_name_no_ext, ~] = fileparts(file_name);
    
    % Extract sample number and acquisition mode from file name
    % Expected format:
    % INDEX_ME_YYYYMMDD_SAMPLENUMBER_pos/neg_Regions-Root Mean Square
    % where sample number can be, for example: 24, 12213, or 24_2
    parsed_info = regexpi(file_name_no_ext, '^\d+_ME_\d{8}_(\d{2,5}(?:_\d+)?)_(pos|neg)_Regions-Root Mean Square$', 'tokens', 'once');
    
    if ~isempty(parsed_info)
        sample_number = parsed_info{1};
        acquisition_mode_text = lower(parsed_info{2});
        
        % Create sample variable name consistent with original naming style
        slide_var_name = ['Slide_' sample_number];
        
        % Read the CSV file
        % Try default import first
        opts = detectImportOptions(fullfile(normalized_path, file_name));
        normalized_data = readtable(fullfile(normalized_path, file_name), opts);
        
        % If the file was incorrectly read as a single column, retry with common delimiters
        if width(normalized_data) == 1
            delimiter_list = {',', ';', '\t'};
            
            for delimiter_idx = 1:length(delimiter_list)
                opts = detectImportOptions(fullfile(normalized_path, file_name), ...
                    'Delimiter', delimiter_list{delimiter_idx});
                normalized_data = readtable(fullfile(normalized_path, file_name), opts);
                
                if width(normalized_data) >= 4
                    break;
                end
            end
        end
        
        % Check that the imported table has the expected width
        if width(normalized_data) < 4
            warning('File %s was imported with only %d column(s). Please check delimiter/format.', file_name, width(normalized_data));
        end
        
        % Keep the full normalized table (m/z, intensity, variance, skyline)
        normalized_data = normalized_data(:, 1:min(4, width(normalized_data)));
        
        % Encode acquisition mode
        if strcmp(acquisition_mode_text, 'pos')
            acquisition_mode = 1;
        elseif strcmp(acquisition_mode_text, 'neg')
            acquisition_mode = -1;
        else
            warning('Could not determine acquisition mode from file: %s', file_name);
            acquisition_mode = NaN;
        end
        
        % Store the extracted information in AllSamples_normalized
        AllSamples_normalized{i, 1} = slide_var_name;   % Store sample name
        AllSamples_normalized{i, 2} = normalized_data;  % Store normalized data table
        AllSamples_normalized{i, 3} = acquisition_mode; % Store acquisition mode
        
    else
        warning('File name does not match expected format: %s', file_name);
    end
end

% Restore column header modification warnings
warning('on', 'MATLAB:table:ModifiedAndSavedVarnames');

% Clear temporary variables that won't be used later
clear normalized_path normalized_csv_files file_name file_name_no_ext parsed_info ...
      sample_number acquisition_mode_text slide_var_name normalized_data acquisition_mode ...
      opts delimiter_list delimiter_idx i file_order order_info sort_idx ...
      all_csv_files is_normalized_file;

%% Collecting and Storing the Reference Matrix Spectra
% Define the directory containing the reference matrix spectra
matrix_base_path = fullfile(script_path, 'Data', 'Matrix Spectra');

% Define matrix spectrum folder names
matrix_folder_names = {
    '2026-04-14 DHB_with_Mert_method'
    '2026-04-14 DHB_with_Mert_method_lowerLP'
    '2026-04-14 NEDC_mert_method'
    '2026-04-14 NEDC_with_Mert_method'
    };

% Define matrix spectrum names
matrix_sample_names = {
    'Matrix_DHB_1'
    'Matrix_DHB_2'
    'Matrix_NEDC_1'
    'Matrix_NEDC_2'
    };

% Define acquisition mode for each matrix spectrum
% DHB = positive mode, NEDC = negative mode
matrix_acquisition_modes = [1; 1; -1; -1];

% Initialize cell array for matrix spectra
MatrixSpectra = cell(length(matrix_folder_names), 3); % 1st column for name, 2nd for data, 3rd for acquisition mode

% Loop through each matrix folder
for matrix_idx = 1:length(matrix_folder_names)
    
    % Define current folder path
    current_matrix_folder = fullfile(matrix_base_path, matrix_folder_names{matrix_idx});
    
    % Get txt files in the current folder
    matrix_txt_files = dir(fullfile(current_matrix_folder, '*.txt'));
    
    % If no .txt extension is found, look for all files in the folder
    if isempty(matrix_txt_files)
        matrix_txt_files = dir(current_matrix_folder);
        matrix_txt_files = matrix_txt_files(~[matrix_txt_files.isdir]);
    end
    
    % Check that a file was found
    if isempty(matrix_txt_files)
        warning('No matrix spectrum file found in folder: %s', current_matrix_folder);
        continue;
    end
    
    % Use the first file in the folder
    matrix_file_name = matrix_txt_files(1).name;
    matrix_file_path = fullfile(current_matrix_folder, matrix_file_name);
    
    % Try default text import first
    opts = detectImportOptions(matrix_file_path, 'FileType', 'text');
    
    % Ignore possible comment lines beginning with '#', if present
    opts.CommentStyle = '#';
    
    matrix_data = readtable(matrix_file_path, opts);
    
    % If the file was incorrectly read as a single column, retry with common delimiters
    if width(matrix_data) == 1
        delimiter_list = {'\t', ',', ';', ' '};
        
        for delimiter_idx = 1:length(delimiter_list)
            opts = detectImportOptions(matrix_file_path, ...
                'FileType', 'text', ...
                'Delimiter', delimiter_list{delimiter_idx});
            
            opts.CommentStyle = '#';
            matrix_data = readtable(matrix_file_path, opts);
            
            if width(matrix_data) >= 2
                break;
            end
        end
    end
    
    % Check that the imported table has at least two columns
    if width(matrix_data) < 2
        warning('Matrix file %s was imported with only %d column(s). Please check delimiter/format.', matrix_file_name, width(matrix_data));
        continue;
    end
    
    % Keep only the first two columns as m/z and intensity
    mz_values = matrix_data{:, 1};
    intensity_values = matrix_data{:, 2};
    
    % Convert to numeric if needed
    if iscell(mz_values)
        mz_values = str2double(mz_values);
    end
    if iscell(intensity_values)
        intensity_values = str2double(intensity_values);
    end
    if isstring(mz_values)
        mz_values = str2double(mz_values);
    end
    if isstring(intensity_values)
        intensity_values = str2double(intensity_values);
    end
    
    % Keep only valid numeric rows
    valid_rows = ~isnan(mz_values) & ~isnan(intensity_values);
    mz_values = mz_values(valid_rows);
    intensity_values = intensity_values(valid_rows);
    
    % Store as a standardized matrix spectrum table
    matrix_spectrum_data = table(mz_values, intensity_values, ...
        'VariableNames', {'m_z', 'intensity'});
    
    % Store the extracted information
    MatrixSpectra{matrix_idx, 1} = matrix_sample_names{matrix_idx};      % Store matrix name
    MatrixSpectra{matrix_idx, 2} = matrix_spectrum_data;                % Store matrix spectrum
    MatrixSpectra{matrix_idx, 3} = matrix_acquisition_modes(matrix_idx); % Store acquisition mode
end

% Clear temporary variables that won't be used later
clear matrix_base_path matrix_folder_names matrix_sample_names matrix_acquisition_modes ...
      matrix_idx current_matrix_folder matrix_txt_files matrix_file_name matrix_file_path ...
      opts matrix_data delimiter_list delimiter_idx ...
      mz_values intensity_values valid_rows matrix_spectrum_data;

%% Combining Normalized Spectra for Biological Samples Split Across Slides / Runs
% Create combined variables at the biological sample level.
% Combining:
% Slide_12278 + Slide_12280
% Slide_24 + Slide_24_2
%
% This creates:
% AllSamples_normalized_combined -> combined normalized spectra

% Define how samples should be grouped
combined_sample_groups = {
    {'Slide_12213'}
    {'Slide_12214'}
    {'Slide_12278', 'Slide_12280'}
    {'Slide_12281'}
    {'Slide_12289'}
    {'Slide_24', 'Slide_24_2'}
    {'Slide_25'}
    {'Slide_27'}
    {'Slide_28'}
    };

% Define names for the combined output variables
combined_sample_names = {
    'Slide_12213'
    'Slide_12214'
    'Slide_12278_12280'
    'Slide_12281'
    'Slide_12289'
    'Slide_24_24_2'
    'Slide_25'
    'Slide_27'
    'Slide_28'
    };

% Initialize the combined cell array
AllSamples_normalized_combined = cell(length(combined_sample_groups), 3);

% Loop through each biological sample group
for group_idx = 1:length(combined_sample_groups)
    
    current_group = combined_sample_groups{group_idx};
    combined_sample_name = combined_sample_names{group_idx};
    
    % Find rows in AllSamples_normalized corresponding to the current group
    matching_rows_normalized = find(ismember(AllSamples_normalized(:, 1), current_group));
    
    if isempty(matching_rows_normalized)
        warning('Could not find any matching normalized-spectrum rows for combined sample: %s', combined_sample_name);
    else
        % Extract acquisition mode and check consistency
        acquisition_modes_normalized = [AllSamples_normalized{matching_rows_normalized, 3}];
        
        if length(unique(acquisition_modes_normalized)) > 1
            warning('Acquisition mode mismatch in normalized spectra for combined sample: %s', combined_sample_name);
        else
            acquisition_mode_normalized = acquisition_modes_normalized(1);
            
            % Collect m/z and intensity values from each normalized spectrum
            spectrum_mz_cell = cell(length(matching_rows_normalized), 1);
            spectrum_intensity_cell = cell(length(matching_rows_normalized), 1);
            
            for row_idx = 1:length(matching_rows_normalized)
                spectrum_table = AllSamples_normalized{matching_rows_normalized(row_idx), 2};
                
                if isempty(spectrum_table) || ~istable(spectrum_table)
                    warning('Invalid or empty normalized spectrum encountered for sample: %s', AllSamples_normalized{matching_rows_normalized(row_idx), 1});
                    continue;
                end
                
                mz_values = spectrum_table{:, 1};
                intensity_values = spectrum_table{:, 2};
                
                mz_values = double(mz_values(:));
                intensity_values = double(intensity_values(:));
                
                valid_rows = ~isnan(mz_values) & ~isnan(intensity_values);
                mz_values = mz_values(valid_rows);
                intensity_values = intensity_values(valid_rows);
                
                [mz_values, sort_order] = sort(mz_values);
                intensity_values = intensity_values(sort_order);
                
                [mz_values, unique_idx] = unique(mz_values);
                intensity_values = intensity_values(unique_idx);
                
                spectrum_mz_cell{row_idx} = mz_values;
                spectrum_intensity_cell{row_idx} = intensity_values;
            end
            
            % Remove empty spectra, if any
            valid_spectra = ~cellfun(@isempty, spectrum_mz_cell) & ~cellfun(@isempty, spectrum_intensity_cell);
            spectrum_mz_cell = spectrum_mz_cell(valid_spectra);
            spectrum_intensity_cell = spectrum_intensity_cell(valid_spectra);
            
            if isempty(spectrum_mz_cell)
                warning('No valid normalized spectra found for combined sample: %s', combined_sample_name);
            else
                % Build a common m/z axis using the overlapping m/z range
                mz_min_values = zeros(length(spectrum_mz_cell), 1);
                mz_max_values = zeros(length(spectrum_mz_cell), 1);
                
                for spectrum_idx = 1:length(spectrum_mz_cell)
                    mz_min_values(spectrum_idx) = min(spectrum_mz_cell{spectrum_idx});
                    mz_max_values(spectrum_idx) = max(spectrum_mz_cell{spectrum_idx});
                end
                
                common_mz_min = max(mz_min_values);
                common_mz_max = min(mz_max_values);
                
                % Use the first spectrum in the group as the reference m/z grid
                reference_mz = spectrum_mz_cell{1};
                common_mz = reference_mz(reference_mz >= common_mz_min & reference_mz <= common_mz_max);
                
                if isempty(common_mz)
                    warning('No overlapping m/z range found for combined normalized spectrum: %s', combined_sample_name);
                else
                    % Interpolate all spectra onto the common m/z axis
                    interpolated_intensity_matrix = nan(length(common_mz), length(spectrum_mz_cell));
                    
                    for spectrum_idx = 1:length(spectrum_mz_cell)
                        interpolated_intensity_matrix(:, spectrum_idx) = interp1( ...
                            spectrum_mz_cell{spectrum_idx}, ...
                            spectrum_intensity_cell{spectrum_idx}, ...
                            common_mz, ...
                            'linear', ...
                            NaN);
                    end
                    
                    % Average intensities across split runs / slides
                    mean_intensity = mean(interpolated_intensity_matrix, 2, 'omitnan');
                    
                    % Store as a standardized combined normalized spectrum table
                    combined_normalized_data = table(common_mz, mean_intensity, ...
                        'VariableNames', {'m_z', 'intensities'});
                    
                    % Store the extracted information in AllSamples_normalized_combined
                    AllSamples_normalized_combined{group_idx, 1} = combined_sample_name;
                    AllSamples_normalized_combined{group_idx, 2} = combined_normalized_data;
                    AllSamples_normalized_combined{group_idx, 3} = acquisition_mode_normalized;
                end
            end
        end
    end
end

% Clear temporary variables that won't be used later
clear combined_sample_groups combined_sample_names ...
      group_idx current_group combined_sample_name ...
      matching_rows_normalized acquisition_modes_normalized acquisition_mode_normalized ...
      row_idx spectrum_table spectrum_mz_cell spectrum_intensity_cell ...
      mz_values intensity_values valid_rows sort_order unique_idx valid_spectra ...
      mz_min_values mz_max_values spectrum_idx ...
      common_mz_min common_mz_max reference_mz common_mz ...
      interpolated_intensity_matrix mean_intensity combined_normalized_data;

%% Peak-Based Similarity Analysis on Z-Scored Spectra Including Matrix Controls
% This analysis follows Nathalie's peak-based approach, with an added
% z-score normalization step so that biological and matrix spectra can be
% included together despite having very different raw intensity scales.
%
% Workflow:
% 1. Collect normalized biological spectra and matrix spectra for each mode
% 2. Interpolate all spectra onto a shared m/z grid
% 3. Z-score normalize each spectrum independently
% 4. Average the z-scored spectra, including matrix controls
% 5. Detect peaks on the averaged z-scored spectrum
% 6. Broaden peak intervals to tolerate residual m/z jitter
% 7. Extract average z-score intensity within each peak interval
% 8. Run correlation analysis on peak-interval values
% 9. Store and summarize the number of peaks used for correlation

% Parameters for peak detection on z-scored average spectra
min_peak_prominence_negative = 0.5;
min_peak_prominence_positive = 0.5;

% Minimum distance between detected peaks in Da
min_peak_distance_negative = 0.3;
min_peak_distance_positive = 0.3;

% Peak interval broadening parameter
peak_width_multiplier = 2;

% Define acquisition modes
mode_values = [-1, 1];
mode_names = {'negative', 'positive'};
mode_titles = {'Negative Mode', 'Positive Mode'};

% Initialize results structure
PeakBasedResults_ZScore = struct();

% Initialize table to summarize number of peaks used
PeakBasedPeakCountSummary = table('Size', [length(mode_values), 4], ...
    'VariableTypes', {'string', 'double', 'double', 'double'}, ...
    'VariableNames', {'Acquisition_Mode', 'Number_of_Biological_Samples', 'Number_of_Matrix_Controls', 'Number_of_Peaks_Used'});

% Loop through negative and positive modes
for mode_idx = 1:length(mode_values)
    
    current_mode = mode_values(mode_idx);
    current_mode_name = mode_names{mode_idx};
    current_mode_title = mode_titles{mode_idx};
    
    % Set mode-specific peak detection parameters
    if current_mode == -1
        min_peak_prominence = min_peak_prominence_negative;
        min_peak_distance = min_peak_distance_negative;
    else
        min_peak_prominence = min_peak_prominence_positive;
        min_peak_distance = min_peak_distance_positive;
    end
    
    % Collect biological and matrix spectra for the current acquisition mode
    biological_rows = find([AllSamples_normalized_combined{:, 3}] == current_mode);
    matrix_rows = find([MatrixSpectra{:, 3}] == current_mode);
    
    if isempty(biological_rows)
        warning('No biological spectra found for %s.', current_mode_title);
        continue;
    end
    
    if isempty(matrix_rows)
        warning('No matrix spectra found for %s.', current_mode_title);
    end
    
    num_biological = length(biological_rows);
    num_matrix = length(matrix_rows);
    num_total = num_biological + num_matrix;
    
    spectrum_names = cell(num_total, 1);
    spectrum_type = cell(num_total, 1);
    spectrum_mz_cell = cell(num_total, 1);
    spectrum_intensity_cell = cell(num_total, 1);
    
    % Add biological spectra
    for sample_idx = 1:num_biological
        source_row = biological_rows(sample_idx);
        spectrum_table = AllSamples_normalized_combined{source_row, 2};
        
        spectrum_names{sample_idx} = AllSamples_normalized_combined{source_row, 1};
        spectrum_type{sample_idx} = 'Biological';
        
        if istable(spectrum_table)
            mz_values = spectrum_table{:, 1};
            intensity_values = spectrum_table{:, 2};
        else
            mz_values = spectrum_table(:, 1);
            intensity_values = spectrum_table(:, 2);
        end
        
        mz_values = double(mz_values(:));
        intensity_values = double(intensity_values(:));
        
        valid_rows = ~isnan(mz_values) & ~isnan(intensity_values);
        mz_values = mz_values(valid_rows);
        intensity_values = intensity_values(valid_rows);
        
        [mz_values, sort_order] = sort(mz_values);
        intensity_values = intensity_values(sort_order);
        
        [mz_values, unique_idx] = unique(mz_values);
        intensity_values = intensity_values(unique_idx);
        
        spectrum_mz_cell{sample_idx} = mz_values;
        spectrum_intensity_cell{sample_idx} = intensity_values;
    end
    
    % Add matrix spectra
    for matrix_idx = 1:num_matrix
        source_row = matrix_rows(matrix_idx);
        storage_idx = num_biological + matrix_idx;
        spectrum_table = MatrixSpectra{source_row, 2};
        
        spectrum_names{storage_idx} = MatrixSpectra{source_row, 1};
        spectrum_type{storage_idx} = 'Matrix';
        
        mz_values = spectrum_table.m_z;
        intensity_values = spectrum_table.intensity;
        
        mz_values = double(mz_values(:));
        intensity_values = double(intensity_values(:));
        
        valid_rows = ~isnan(mz_values) & ~isnan(intensity_values);
        mz_values = mz_values(valid_rows);
        intensity_values = intensity_values(valid_rows);
        
        [mz_values, sort_order] = sort(mz_values);
        intensity_values = intensity_values(sort_order);
        
        [mz_values, unique_idx] = unique(mz_values);
        intensity_values = intensity_values(unique_idx);
        
        spectrum_mz_cell{storage_idx} = mz_values;
        spectrum_intensity_cell{storage_idx} = intensity_values;
    end
    
    % Build a shared m/z axis using the overlapping m/z range of all spectra
    mz_min_values = zeros(num_total, 1);
    mz_max_values = zeros(num_total, 1);
    
    for sample_idx = 1:num_total
        mz_min_values(sample_idx) = min(spectrum_mz_cell{sample_idx});
        mz_max_values(sample_idx) = max(spectrum_mz_cell{sample_idx});
    end
    
    common_mz_min = max(mz_min_values);
    common_mz_max = min(mz_max_values);
    
    reference_mz = spectrum_mz_cell{1};
    common_mz = reference_mz(reference_mz >= common_mz_min & reference_mz <= common_mz_max);
    
    if isempty(common_mz)
        warning('No overlapping m/z range found for %s.', current_mode_title);
        continue;
    end
    
    % Interpolate all spectra onto the shared m/z axis
    interpolated_intensity_matrix = nan(length(common_mz), num_total);
    
    for sample_idx = 1:num_total
        interpolated_intensity_matrix(:, sample_idx) = interp1( ...
            spectrum_mz_cell{sample_idx}, ...
            spectrum_intensity_cell{sample_idx}, ...
            common_mz, ...
            'linear', ...
            NaN);
    end
    
    % Z-score normalize each spectrum independently
    zscore_intensity_matrix = nan(size(interpolated_intensity_matrix));
    
    for sample_idx = 1:num_total
        current_intensity = interpolated_intensity_matrix(:, sample_idx);
        
        current_mean = mean(current_intensity, 'omitnan');
        current_std = std(current_intensity, 'omitnan');
        
        if current_std > 0
            zscore_intensity_matrix(:, sample_idx) = (current_intensity - current_mean) ./ current_std;
        else
            zscore_intensity_matrix(:, sample_idx) = zeros(size(current_intensity));
        end
    end
    
    % Calculate average z-scored spectrum including biological and matrix spectra
    average_zscore_spectrum = mean(zscore_intensity_matrix, 2, 'omitnan');
    
    % Find peaks on the average z-scored spectrum and define broadened intervals
    [pks, locs, widths] = findpeaks(average_zscore_spectrum, common_mz, ...
        'MinPeakProminence', min_peak_prominence, ...
        'MinPeakDistance', min_peak_distance, ...
        'WidthReference', 'halfheight');
    
    left = locs - peak_width_multiplier * widths / 2;
    right = locs + peak_width_multiplier * widths / 2;
    
    num_peaks = numel(locs);
    
    fprintf('%s: %d peaks detected and used for correlation analysis.\n', current_mode_title, num_peaks);
    
    % Extract average z-score intensity within each peak interval for each spectrum
    avg_in_peak_intervals = nan(num_total, num_peaks);
    
    for sample_idx = 1:num_total
        current_intensity = zscore_intensity_matrix(:, sample_idx);
        
        for peak_idx = 1:num_peaks
            interval_idx = common_mz >= left(peak_idx) & common_mz <= right(peak_idx);
            
            if any(interval_idx)
                avg_in_peak_intervals(sample_idx, peak_idx) = mean(current_intensity(interval_idx), 'omitnan');
            else
                avg_in_peak_intervals(sample_idx, peak_idx) = NaN;
            end
        end
    end
    
    % Compare biological and matrix peak behavior in z-score space
    biological_peak_values = avg_in_peak_intervals(1:num_biological, :);
    
    if num_matrix > 0
        matrix_peak_values = avg_in_peak_intervals(num_biological + 1:end, :);
        mean_biological_peak_zscore = mean(biological_peak_values, 1, 'omitnan');
        mean_matrix_peak_zscore = mean(matrix_peak_values, 1, 'omitnan');
        matrix_minus_biological_zscore = mean_matrix_peak_zscore - mean_biological_peak_zscore;
    else
        matrix_peak_values = [];
        mean_biological_peak_zscore = mean(biological_peak_values, 1, 'omitnan');
        mean_matrix_peak_zscore = nan(1, num_peaks);
        matrix_minus_biological_zscore = nan(1, num_peaks);
    end
    
    % Correlation analysis on peak interval z-score intensities
    peak_correlation_matrix = corrcoef(avg_in_peak_intervals.', 'Rows', 'pairwise');
    
    % Create display version with NaN diagonal for visualization
    peak_correlation_matrix_display = peak_correlation_matrix;
    peak_correlation_matrix_display(logical(eye(size(peak_correlation_matrix_display)))) = NaN;
    
    % Plot z-scored spectra with detected peak intervals
    figure;
    title(['Peak Detection on Average Z-Scored Spectrum Including Matrix Controls - ', current_mode_title]);
    hold on;
    
    for sample_idx = 1:num_total
        if strcmp(spectrum_type{sample_idx}, 'Matrix')
            plot(common_mz, zscore_intensity_matrix(:, sample_idx), '--', 'LineWidth', 1.0);
        else
            plot(common_mz, zscore_intensity_matrix(:, sample_idx), 'LineWidth', 0.5);
        end
    end
    
    plot(common_mz, average_zscore_spectrum, 'k', 'LineWidth', 2);
    plot(locs, pks, 'ro', 'MarkerFaceColor', 'r');
    
    yl = ylim;
    
    for peak_idx = 1:num_peaks
        patch( ...
            [left(peak_idx) right(peak_idx) right(peak_idx) left(peak_idx)], ...
            [yl(1) yl(1) yl(2) yl(2)], ...
            'r', ...
            'FaceAlpha', 0.15, ...
            'EdgeColor', 'none');
    end
    
    xlabel('m/z');
    ylabel('Z-scored intensity');
    legend_entries = [spectrum_names; {'Average z-scored spectrum'; 'Detected peaks'}];
    legend(legend_entries, 'Interpreter', 'none', 'Location', 'best');
    hold off;
    
    % Plot correlation matrix including matrix controls
    figure;
    h = imagesc(peak_correlation_matrix_display);
    
    % Make NaN values transparent
    set(h, 'AlphaData', ~isnan(peak_correlation_matrix_display));
    
    % Set axes background color (visible only through NaNs)
    set(gca, 'Color', 'k');
    
    axis square;
    colorbar;
    
    caxis([-1 1]);
    colormap(gca, vik);
        
    xticks(1:num_total);
    yticks(1:num_total);
    xticklabels(spectrum_names);
    yticklabels(spectrum_names);
    xtickangle(45);
    set(gca, 'TickLabelInterpreter', 'none');
    
    title(['Peak-Based Correlation Matrix on Z-Scored Peak Intensities - ', current_mode_title]);
    xlabel('Dataset');
    ylabel('Dataset');
    
    for row_idx = 1:size(peak_correlation_matrix_display, 1)
        for col_idx = 1:size(peak_correlation_matrix_display, 2)
            if row_idx == col_idx
                continue;
            end
            
            text(col_idx, row_idx, sprintf('%.2f', peak_correlation_matrix(row_idx, col_idx)), ...
                'HorizontalAlignment', 'center', ...
                'FontSize', 9);
        end
    end
    
    % Store results
    PeakBasedResults_ZScore.(current_mode_name).sample_names = spectrum_names;
    PeakBasedResults_ZScore.(current_mode_name).sample_type = spectrum_type;
    PeakBasedResults_ZScore.(current_mode_name).common_mz = common_mz;
    PeakBasedResults_ZScore.(current_mode_name).interpolated_intensity_matrix = interpolated_intensity_matrix;
    PeakBasedResults_ZScore.(current_mode_name).zscore_intensity_matrix = zscore_intensity_matrix;
    PeakBasedResults_ZScore.(current_mode_name).average_zscore_spectrum = average_zscore_spectrum;
    PeakBasedResults_ZScore.(current_mode_name).pks = pks;
    PeakBasedResults_ZScore.(current_mode_name).locs = locs;
    PeakBasedResults_ZScore.(current_mode_name).widths = widths;
    PeakBasedResults_ZScore.(current_mode_name).left = left;
    PeakBasedResults_ZScore.(current_mode_name).right = right;
    PeakBasedResults_ZScore.(current_mode_name).num_peaks = num_peaks;
    PeakBasedResults_ZScore.(current_mode_name).avg_in_peak_intervals = avg_in_peak_intervals;
    PeakBasedResults_ZScore.(current_mode_name).peak_correlation_matrix = peak_correlation_matrix;
    PeakBasedResults_ZScore.(current_mode_name).mean_biological_peak_zscore = mean_biological_peak_zscore;
    PeakBasedResults_ZScore.(current_mode_name).mean_matrix_peak_zscore = mean_matrix_peak_zscore;
    PeakBasedResults_ZScore.(current_mode_name).matrix_minus_biological_zscore = matrix_minus_biological_zscore;
    PeakBasedResults_ZScore.(current_mode_name).min_peak_prominence = min_peak_prominence;
    PeakBasedResults_ZScore.(current_mode_name).min_peak_distance = min_peak_distance;
    PeakBasedResults_ZScore.(current_mode_name).peak_width_multiplier = peak_width_multiplier;
    
    % Store peak-count summary
    PeakBasedPeakCountSummary.Acquisition_Mode(mode_idx) = string(current_mode_title);
    PeakBasedPeakCountSummary.Number_of_Biological_Samples(mode_idx) = num_biological;
    PeakBasedPeakCountSummary.Number_of_Matrix_Controls(mode_idx) = num_matrix;
    PeakBasedPeakCountSummary.Number_of_Peaks_Used(mode_idx) = num_peaks;
end

% Display peak-count summary table
disp(PeakBasedPeakCountSummary);

% Clear temporary variables that won't be used later
clear min_peak_prominence_negative min_peak_prominence_positive ...
      min_peak_distance_negative min_peak_distance_positive ...
      peak_width_multiplier ...
      mode_values mode_names mode_titles mode_idx current_mode current_mode_name current_mode_title ...
      min_peak_prominence min_peak_distance ...
      biological_rows matrix_rows num_biological num_matrix num_total ...
      spectrum_names spectrum_type spectrum_mz_cell spectrum_intensity_cell ...
      sample_idx source_row spectrum_table mz_values intensity_values valid_rows ...
      sort_order unique_idx matrix_idx storage_idx ...
      mz_min_values mz_max_values common_mz_min common_mz_max reference_mz common_mz ...
      interpolated_intensity_matrix zscore_intensity_matrix current_intensity current_mean current_std ...
      average_zscore_spectrum ...
      pks locs widths left right num_peaks ...
      avg_in_peak_intervals peak_idx interval_idx ...
      biological_peak_values matrix_peak_values mean_biological_peak_zscore ...
      mean_matrix_peak_zscore matrix_minus_biological_zscore ...
      peak_correlation_matrix peak_correlation_matrix_display ...
      yl row_idx col_idx legend_entries;

%% Visualizing normalized spectra for the entire sample including matrix controls

% Prompt user for input
acquisition_mode = input('Enter acquisition mode (positive or negative): ', 's');

% Define colors for biological samples
biological_colors = [
    51 34 136
    17 119 51
    68 170 153
    136 204 238
    221 204 119
    204 102 119
    170 68 153
    136 34 85
    ] ./ 255;

% Define colors for matrix controls
matrix_colors = [
    0.10 0.10 0.10
    0.45 0.45 0.45
    ];

% Determine the maximum number of plotted spectra across acquisition modes
num_negative_traces = sum([AllSamples_normalized_combined{:, 3}] == -1) + sum([MatrixSpectra{:, 3}] == -1);
num_positive_traces = sum([AllSamples_normalized_combined{:, 3}] == 1) + sum([MatrixSpectra{:, 3}] == 1);
max_num_traces = max(num_negative_traces, num_positive_traces);

% Select acquisition mode
if strcmpi(acquisition_mode, 'negative')
    current_mode = -1;
    current_mode_title = 'Negative Mode';
    
elseif strcmpi(acquisition_mode, 'positive')
    current_mode = 1;
    current_mode_title = 'Positive Mode';
    
else
    disp('Invalid acquisition mode entered.');
    return;
end

% Find biological and matrix spectra for the selected acquisition mode
matching_samples = find([AllSamples_normalized_combined{:, 3}] == current_mode);
matching_matrix = find([MatrixSpectra{:, 3}] == current_mode);

% Check if any matching biological samples exist
if isempty(matching_samples)
    disp(['No ', acquisition_mode, ' mode samples found in AllSamples_normalized_combined.']);
    return;
end

% Determine number of traces
num_biological = length(matching_samples);
num_matrix = length(matching_matrix);
num_total_traces = num_biological + num_matrix;

% Evenly distribute spectra across the shared sample-axis range
sample_positions = linspace(1, max_num_traces, num_total_traces);

% Collect biological intensity maximum for display scaling
biological_max_values = nan(num_biological, 1);

for sample_idx = 1:num_biological
    spectrum_data = AllSamples_normalized_combined{matching_samples(sample_idx), 2};
    
    if istable(spectrum_data)
        spectrum_data = table2array(spectrum_data);
    end
    
    if isnumeric(spectrum_data) && size(spectrum_data, 2) >= 2
        biological_max_values(sample_idx) = max(spectrum_data(:, 2), [], 'omitnan');
    end
end

display_matrix_max = median(biological_max_values, 'omitnan');
display_zmax = max(biological_max_values, [], 'omitnan') * 1.10;

% Plot spectra
figure;
hold on;
title([current_mode_title, ': 3D Stacked Normalized Whole-Sample Spectra with Matrix Controls']);
xlabel('m/z');
ylabel('Sample / matrix control');
zlabel('Intensity');
xlim([0 1000]);
ylim([0.5 max_num_traces + 0.5]);
zlim([0 display_zmax]);

% Plot biological spectra
for sample_idx = 1:num_biological
    spectrum_data = AllSamples_normalized_combined{matching_samples(sample_idx), 2};
    
    if istable(spectrum_data)
        spectrum_data = table2array(spectrum_data);
    end
    
    if isnumeric(spectrum_data) && size(spectrum_data, 2) >= 2
        sample_position = sample_positions(sample_idx) * ones(size(spectrum_data(:, 1)));
        
        plot3(spectrum_data(:, 1), ...
              sample_position, ...
              spectrum_data(:, 2), ...
              'Color', biological_colors(sample_idx, :), ...
              'LineWidth', 1.2, ...
              'DisplayName', AllSamples_normalized_combined{matching_samples(sample_idx), 1});
    else
        warning(['Sample ', num2str(matching_samples(sample_idx)), ' does not have valid numeric spectra data.']);
    end
end

% Plot display-scaled matrix spectra
for matrix_idx = 1:num_matrix
    spectrum_data = MatrixSpectra{matching_matrix(matrix_idx), 2};
    
    mz_values = spectrum_data.m_z;
    intensity_values = spectrum_data.intensity;
    
    mz_values = double(mz_values(:));
    intensity_values = double(intensity_values(:));
    
    valid_rows = ~isnan(mz_values) & ~isnan(intensity_values);
    mz_values = mz_values(valid_rows);
    intensity_values = intensity_values(valid_rows);
    
    if ~isempty(intensity_values) && max(intensity_values) > 0
        intensity_values = intensity_values ./ max(intensity_values);
        intensity_values = intensity_values .* display_matrix_max;
    end
    
    trace_idx = num_biological + matrix_idx;
    sample_position = sample_positions(trace_idx) * ones(size(mz_values));
    
    plot3(mz_values, ...
          sample_position, ...
          intensity_values, ...
          'Color', matrix_colors(matrix_idx, :), ...
          'LineWidth', 1.5, ...
          'DisplayName', MatrixSpectra{matching_matrix(matrix_idx), 1});
end

% Add sample and matrix labels
trace_labels = [
    AllSamples_normalized_combined(matching_samples, 1)
    MatrixSpectra(matching_matrix, 1)
    ];

yticks(sample_positions);
yticklabels(trace_labels);
set(gca, 'TickLabelInterpreter', 'none');

view([34.0372 34.4000]);
grid on;
box on;
legend('show', 'Location', 'northeast', 'Interpreter', 'none');
set(gcf, 'Renderer', 'painters');
set(gcf, 'InvertHardcopy', 'off');
hold off;

% Clear variables created in this section
clear acquisition_mode biological_colors matrix_colors ...
      num_negative_traces num_positive_traces max_num_traces ...
      current_mode current_mode_title matching_samples matching_matrix ...
      num_biological num_matrix num_total_traces sample_positions ...
      biological_max_values sample_idx spectrum_data display_matrix_max display_zmax ...
      sample_position matrix_idx mz_values intensity_values valid_rows trace_idx trace_labels;

