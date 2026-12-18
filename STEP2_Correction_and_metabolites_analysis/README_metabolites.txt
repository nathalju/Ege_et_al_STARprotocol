================================================================================
                  ZEBRAFISH BRAIN MALDI-TOF MSI
              METABOLITE ANALYSIS - MATLAB PACKAGE 
================================================================================

Associated article:
Standardized MALDI-TOF Imaging for Region-Specific Metabolite Mapping
in Zebrafish Brain

Journal: STAR Protocols

Author: Nathalie Jurisch-Yaksi, Q4-2026

--------------------------------------------------------------------------------
TABLE OF CONTENTS
--------------------------------------------------------------------------------

  1. Overview
  2. Software requirements
  3. Package organization
  4. Running the analysis
  5. Description of the analysis workflow
     5.1. Loading the combined RMS-normalized spectra
     5.2. Internal mass recalibration
     5.3. Visualization of the calibration anchors
     5.4. Targeted search for METASPACE metabolites
     5.5. Isotope patterns in small regions of interest
  6. Analysis outputs
  7. Adapting the analysis to other datasets
  8. Important analytical considerations
  9. External resources and acknowledgments
 10. Citation

================================================================================
1. OVERVIEW
================================================================================

This analysis package accompanies the STAR Protocols article entitled
"Standardized MALDI-TOF Imaging for Region-Specific Metabolite Mapping in
Zebrafish Brain".

The MATLAB code recalibrates the m/z axis of the whole-sample MALDI-TOF MSI
spectra and checks which metabolites annotated by METASPACE for zebrafish
tissue are present as peaks in these spectra. It starts from the combined,
RMS-normalized spectra produced by the spectral analysis package
(AllSamples_normalized_combined; see the README of that package).

The main objectives of the analysis are to:

  - Correct the m/z drift of each spectrum by internal recalibration with
    reference ions ("anchors") in positive and negative ion mode.
  - Report the mass accuracy before and after correction of the spectral shifts.
  - Visualize the anchors, correction curves and example anchor
    peaks before and after correction.
  - Search every METASPACE-annotated ion in every recalibrated spectrum of the
    same ion mode and list the ions found as peaks in an Excel file.
  - Compare the observed and theoretical isotope patterns (M, M+1, M+2) of
    three ions in small regions of interest (ROIs) with enriched level of those 
    specific metabolites, each taken from three slides and corrected for spectral 
    shift.

The code is organized into MATLAB sections (Step 0 to Step 3) that are executed
sequentially in one MATLAB session: Steps 1b, 2 and 3 use the results of
Step 1a.

================================================================================
2. SOFTWARE REQUIREMENTS
================================================================================

  MATLAB                      MathWorks numerical computing environment,
                              R2020b or newer (nested tiledlayout)
  Bioinformatics Toolbox      Required for the msbackadj and mspeaks
                              functions

No other toolboxes or external functions are required. The Excel output is
written with writecell / writetable; no Excel installation is needed.

================================================================================
3. PACKAGE ORGANIZATION
================================================================================

Preserve the filenames below; the master script refers to them by name.

for github/
|
|-- README_metabolites.txt
|-- MALDI_metabolites_analysis.m
|
|-- MALDI_recalibrate_function.m
|-- make_anchor_figure.m
|-- annotate_metaspace_peaks.m
|-- recalibrate_smallregions.m
|-- plot_isotopes_smallregions.m
|
|-- normalized_spectra_combined.mat
|-- normalized_small_ROIs_combined.mat
|-- metaspace_annotations_negative.csv
|-- metaspace_annotations_positive.csv
|
`-- output/                    (created by the script)

MALDI_metabolites_analysis_v2.m
-------------------------------
The master script. It loads the data, runs the correction step, draws the anchor
figure, searches the METASPACE metabolites and plots the isotope patterns in
the small ROIs.

MALDI_recalibrate_function.m
----------------------------
Correction of spectral shift for every spectrum (section 5.2).

make_anchor_figure.m
--------------------
A4 figure of the calibration anchors and correction applied (section 5.3).

annotate_metaspace_peaks.m
--------------------------
Targeted search of the METASPACE ions in the recalibrated spectra and Excel
list of the results (section 5.4).

recalibrate_smallregions.m
--------------------------
Script that correct the spectral shift for the small-ROI spectra with the correction
curve of the same slide (section 5.5).

plot_isotopes_smallregions.m
----------------------------
Observed versus theoretical isotope patterns of the ions in their small ROIs
(section 5.5).

normalized_spectra_combined.mat
-------------------------------
Contains AllSamples_normalized_combined, the RMS-normalized whole-sample
spectra combined at the biological sample level (nine samples: three in
negative and six in positive ion mode).

normalized_small_ROIs_combined.mat
----------------------------------
Contains SmallRegions, the RMS-normalized mean spectra of small ROIs exported
from SCiLS Lab: one row per slide and ROI (nine spectra: three ROIs, each from
three slides; section 5.5).

metaspace_annotations_negative.csv, metaspace_annotations_positive.csv
----------------------------------------------------------------------
Annotation exports from METASPACE (metaspace2020.org) for zebrafish datasets
acquired in negative ion mode (NEDC matrix) and positive ion mode (DHB matrix).
The first lines of each file contain the export date and the URL of the
METASPACE search; both are copied into the Excel output.

================================================================================
4. RUNNING THE ANALYSIS
================================================================================

  1. Copy the complete package into a directory of your choice.
  2. Ensure that the filenames are preserved and all files are in one folder.
  3. Open MATLAB and make this folder the current folder (or add it to the
     MATLAB path).
  4. Open MALDI_metabolites_analysis.m.
  5. Set baseDir at the top of the script to the folder of the package.
     The current value is an absolute path on the authors' computer.
  6. Ensure that the Bioinformatics Toolbox is installed.
  7. Execute the script sections sequentially in one MATLAB session,
     beginning with Step 0.

All files are written to the output folder inside baseDir, which is created
if it does not exist. Existing files with the same names are overwritten.
The results are also kept in the MATLAB workspace (section 6).

================================================================================
5. DESCRIPTION OF THE ANALYSIS WORKFLOW
================================================================================

5.1. LOADING THE COMBINED RMS-NORMALIZED SPECTRA (STEP 0)
--------------------------------------------------------------------------------

The script loads AllSamples_normalized_combined from
normalized_spectra_combined.mat. This cell array has one row per biological
sample:

  Column 1 : Sample identifier (e.g. Slide_12213, Slide_12278_12280)
  Column 2 : Spectrum, table with m/z (column 1) and intensity (column 2)
  Column 3 : Ion acquisition mode

  Acquisition mode:  1 = positive; -1 = negative

The intensities are the RMS-normalized intensities exported from SCiLS Lab.
They are not modified by this package. The m/z values of every spectrum must be
strictly increasing and contain no missing values (NaN), as in the SCiLS Lab
exports.

5.2. CORRECTION OF SPECTRAL SHIFTS (STEP 1a)
--------------------------------------------------------------------------------

Function: MALDI_recalibrate_function

The m/z error of a TOF instrument is not constant but drifts smoothly with m/z.
Known ions present in every spectrum (anchors) are used to measure this drift
in each spectrum, and a smooth curve through the measured errors is subtracted
from every data point. Each sample is corrected independently.

Analysis steps:

  1. Remove the baseline with msbackadj (the background in windows of 50 m/z
     units is estimated and subtracted).
  2. Estimate the noise level of the spectrum as the robust standard deviation
     of the point-to-point intensity differences (median absolute deviation
     x 1.4826 / sqrt(2)).
  3. Detect peaks with mspeaks and keep those with a height of at least
     SNR x noise.
  4. Pass 1 (rough search): for every anchor, take the tallest peak within a
     wide window around its theoretical m/z. Fit the mass error (observed minus
     theoretical m/z) as a 4th-degree polynomial of m/z; remove outliers and
     refit (3 rounds).
  5. Pass 2 (precise search): use the pass-1 curve to predict the observed m/z
     at which each anchor should appear (the curve is a function of the
     observed m/z, so the prediction is solved iteratively), take the tallest
     peak within a narrow window around that position, remove anchors too far
     from the curve and refit (2 rounds). Every anchor gets a new chance in
     pass 2, including those rejected in pass 1. The last fit is the
     calibration.
  6. Subtract the mass error predicted by the curve from every m/z value of the
     spectrum. Intensities are unchanged.

For numerical stability the polynomial is fitted in the rescaled variable
u = (m/z - 500) / 500.

Calibration parameters
----------------------

Parameter                         Negative mode         Positive mode
--------------------------------  --------------------  --------------------
Minimum signal-to-noise (SNR)     3                     3
Polynomial degree                 4                     4
Low-mass cutoff                   m/z 300               m/z 300
Pass-1 window, m/z >= 300         +/-200 ppm            +/-200 ppm
Pass-1 window, m/z < 300          +/-300 ppm            +/-2000 ppm
Pass-1 hard rejection limit       40 ppm                150 ppm
Pass-1 outlier rule, m/z >= 300   4 robust SDs,         4 robust SDs,
                                  at least 12 ppm       at least 12 ppm
Pass-2 window, m/z >= 300         +/-30 ppm             +/-30 ppm
Pass-2 window, m/z < 300          +/-50 ppm             +/-60 ppm
Pass-2 rejection limit, >= 300    30 ppm                30 ppm
Pass-2 rejection limit, < 300     40 ppm                60 ppm

All windows and limits are in ppm of the m/z. One low-mass cutoff (m/z 300) is
used for both passes, both ion modes, the summary of the leave-one-out errors
and the METASPACE search tolerance (section 5.4): below it the correction is
markedly less accurate (section 8). 

Correction anchors
-------------------

Negative mode (15 ions):
  taurine [M-H]-, glutamine [M-H]-, glutamate [M-H]-, hexose [M+Cl]-,
  LPE 16:0, LPE 20:4, LPE 22:6, PE 34:1, PA 40:6, PE 38:6, PE 38:4,
  PE 40:6, PS 40:6, PI 38:5, PI 38:4 (all lipids as [M-H]-)

Positive mode (17 ions):
  DHB [M+H]+, DHB [M+Na]+, DHB [M+K]+, carnitine [M+H]+,
  acetylcarnitine [M+H]+, heme b [M]+, AMP [M+H]+,
  cholesterol [M+H-H2O]+, LPC 16:0 [M+H]+, SM 34:1 [M+H]+,
  PC 34:1 [M+H]+, PC 36:1 [M+H]+, PC 38:6 [M+H]+, PC 40:6 [M+H]+,
  PC 34:1 [M+K]+, PC 38:6 [M+K]+, PC 40:6 [M+K]+

The theoretical m/z values are computed from the neutral formulas,
monoisotopic masses and the electron mass. The anchor lists and all windows,
limits and outlier settings are defined in the subfunction anchorList; the
low-mass cutoff in the subfunction lowMassCut.

Each anchor receives one of three statuses: used (in the final fit), rejected
(found but outside the limits) or not found (no peak in the pass-2 window).

5.3. VISUALIZATION OF THE CALIBRATION ANCHORS (STEP 1b)
--------------------------------------------------------------------------------

Function: make_anchor_figure

Inputs: the spectra before correction (AllSamples_normalized_combined), the
Corrected spectra (AllSamples_recal) and CalInfo, all three from the same
Correction run. The function stops with an error if they do not contain the
same samples in the same order. Samples are assigned to the ion modes as in the
Correction step (negative: mode < 0; positive: otherwise). The script generates
one A4 portrait figure (21 x 29.7 cm). The top half shows positive mode, the
bottom half negative mode. Each half contains:

  A / F    Anchor table: for every anchor and sample, the m/z error before
           correction (light grey columns) and after correction (white
           columns), in ppm. Anchors are sorted by m/z (theoretical m/z with
           two decimals); - = not found; values in grey brackets = rejected
           anchors, not used in the correction and not included in the
           means. The last row gives the mean |error| per sample, the last
           column pair the mean |error| per anchor, and the bottom-right cell
           the mean over all anchors used.
  B / G    Curves used for correction of the spectral shift: raw m/z error 
           (ppm of the theoretical m/z) of each sample's curve over the m/z 
           range covered by its anchors; dots = anchors used. The curve is the 
           one applied to the spectra (CalInfo.errorAt).
  C-E /    Three example anchors. Each panel shows the spectra of all samples
  H-J      around the theoretical m/z (dotted line) before recalibration
           (top row, raw m/z) and after correction (bottom row, taken from
           AllSamples_recal).

Default example anchors:
  Positive mode : DHB [M+H]+, LPC 16:0 [M+H]+, PC 34:1 [M+H]+
  Negative mode : taurine [M-H]-, LPE 22:6 [M-H]-, PE 40:6 [M-H]-

Samples are labelled #1, #2, ... in the order of the input, numbered
separately per ion mode. Intensities are the RMS-normalized intensities
and are not rescaled. 

The values of tables A and F are also returned as MATLAB tables
(AnchorTables, section 6).

5.4. TARGETED SEARCH FOR METASPACE METABOLITES (STEP 2)
--------------------------------------------------------------------------------

Function: annotate_metaspace_peaks

METASPACE annotates putative metabolites in imaging datasets at a controlled false
discovery rate (FDR). The exported annotations for zebrafish tissue are used
here as a list of candidate ions, and every candidate is searched in every
recalibrated spectrum of the same ion mode.

Analysis steps:

  1. Read the METASPACE exports. Annotations of the same ion (same formula and
     adduct) from different datasets are combined into one entry, listing all
     datasets that annotated it. Double-bond positions are removed from the
     molecule names.
  2. Use the peaks detected in every spectrum during the recalibration
     (section 5.2: msbackadj + mspeaks, height >= 3 x noise; CalInfo.peaks) at
     their calibrated m/z, so calibration and search use one peak list. No
     consensus peak list is formed and 13C isotope peaks are not removed.
  3. In every spectrum, match each METASPACE ion to the tallest peak within
     the m/z tolerance (the same rule as for the calibration anchors).
     Samples are assigned to the ion modes.
  4. An ion is considered found if it has a matching peak in at least half of
     the samples of that ion mode.

Search parameters
-----------------

Parameter                         Value
--------------------------------  ----------------------------------------
m/z tolerance, m/z > 300          30 ppm
m/z tolerance, m/z <= 300         50 ppm
Minimum signal-to-noise           3
Minimum fraction of samples       0.5 (2 of 3 negative, 3 of 6 positive)


5.5. ISOTOPE PATTERNS IN SMALL REGIONS OF INTEREST (STEP 3)
--------------------------------------------------------------------------------

Script: recalibrate_smallregions; function: plot_isotopes_smallregions

The isotope patterns of three ions are shown in small ROIs, drawn in SCiLS Lab
where each ion is intense. Each ROI is exported from three slides as an
RMS-normalized mean spectrum:

  ROI             Ion          Adduct  m/z       Slides #1, #2, #3
  --------------  -----------  ------  --------  -----------------
  high_for_mz174  C6H8NO5-     [M-H]-  174.0408  12213 12214 12278
  high_for_mz478  C23H45NO7P-  [M-H]-  478.2939  12213 12214 12280
  high_for_mz734  C40H81NO8P+  [M+H]+  734.5694  12281 12289 24

Analysis steps:

  1. Load SmallRegions from normalized_small_ROIs_combined.mat. One row per
     slide and ROI:
  2. Recalibrate every ROI spectrum (recalibrate_smallregions) with the curve
     that MALDI_recalibrate_function fitted in Step 1a for the same slide
     (CalInfo). 
  3. Calculate the theoretical M, M+1 and M+2 peaks of each ion (exact masses
     and natural isotopic abundances of every element, combined atom by atom;
     minus or plus the electron mass).
  4. Baseline-correct every ROI spectrum (msbackadj, 50-m/z windows) and take
     the height of M, M+1 and M+2 as the highest point within +/-50 ppm of the
     theoretical m/z.
  5. Plot (plot_isotopes_smallregions).

The figure has one panel per ion, side by side.
Grey lines (black to light grey) are the baseline-corrected ROI spectra of the
three slides, labelled #1, #2, #3 in the order of the table above; red sticks
are the theoretical pattern, scaled to the mean observed height of M and
labelled with their percentage of M just to the right of each peak. The panel
heading gives the theoretical m/z of the ion (m/z in italics) and the ion
formula. 

================================================================================
6. ANALYSIS OUTPUTS
================================================================================

Principal MATLAB workspace variables:

  AllSamples_normalized_combined
      Input spectra (section 5.1).

  AllSamples_recal
      Recalibrated spectra; same structure as the input, with the m/z column
      of every spectrum replaced by the calibrated m/z.

  CalInfo
      Structure array, one element per sample: sample name, ion mode,
      polynomial coefficients, errorAt (function giving the fitted m/z error
      at a raw m/z, i.e. the correction subtracted from the spectrum), anchor
      table and table of detected peaks (raw and calibrated m/z). errorAt
      refers to a function inside MALDI_recalibrate_function and may not work
      after CalInfo is saved and reloaded in another session; coef remains
      usable.

  AnchorTables
      The tables of panels A and F (AnchorTables.positive,
      AnchorTables.negative): one row per anchor (anchor, theo_mz; sorted by
      m/z) plus a last row 'mean |error|'; columns <sample>_before and
      <sample>_after (ppm, NaN = not found; rejected anchors are included
      without mark) and mean_before / mean_after (mean |error| of the anchors
      used).

  CalSummary
      Table, one row per sample: number of anchors used, rejected and not
      found; mean |error| before and after calibration; leave-one-out mean
      and maximum |error| above and below m/z 300; polynomial coefficients.

  Met
      Results of the METASPACE search, per ion mode (Met.negative,
      Met.positive): the metabolite table (list), METASPACE metadata (meta),
      sample names (samples) and, for every ion and sample, the matched peak
      m/z (peakMz), error in ppm (errPpm) and signal-to-noise ratio (snr);
      NaN = no peak.

  SmallRegions
      Small-ROI spectra as loaded (section 5.5, step 1).

  SmallRegions_recal
      Recalibrated small-ROI spectra: slide, table (calibrated m/z,
      intensities), ion mode, ROI, file and the CalInfo sample whose
      calibration curve was used.

Files written to output:

  <sample>_peaks_calibrated.csv
      Detected peaks of each sample: m/z, height, signal-to-noise ratio, full
      width at half maximum and calibrated m/z.

  <sample>_anchors.csv
      Anchors of each sample: theoretical and observed m/z, error before
      calibration, residual after calibration, status and leave-one-out
      error.

  calibration_summary.csv
      CalSummary (see above).

  anchor_figure.png, anchor_figure.eps
      Anchor figure (section 5.3); PNG at 300 dpi, EPS as vector graphics.

  metabolites_metaspace.xlsx
      README sheet: METASPACE metadata per ion mode (export file and date,
      link to the METASPACE search, annotation databases, FDR, datasets with
      links to their METASPACE pages, number of ions found) and the method.
      metabolites_negative, metabolites_positive sheets: every METASPACE ion
      of that mode with its m/z, ion, formula, adduct, molecule names and IDs,
      datasets, number of samples with a peak, median peak m/z, error (ppm)
      and signal-to-noise ratio. Ions found in at least half of the samples
      have matched = yes.

  isotopes_smallregions.eps
      Isotope patterns in the small ROIs (section 5.5), vector graphics.


================================================================================
7. EXTERNAL RESOURCES AND ACKNOWLEDGMENTS
================================================================================

METASPACE
---------
Metabolite annotations were obtained from METASPACE, an open platform for
metabolite annotation of imaging mass spectrometry data.

METASPACE: https://metaspace2020.org/

Reference:
Palmer, A., Phapale, P., Chernyavsky, I., Lavigne, R., Fay, D., Tarasov, A.,
Kovalev, V., Fuchser, J., Nikolenko, S., Pineau, C., Becker, M., and
Alexandrov, T. (2017). FDR-controlled metabolite annotation for
high-resolution imaging mass spectrometry. Nature Methods, 14, 57-60.
https://doi.org/10.1038/nmeth.4072

The datasets from which the annotations were exported, with their submitters
and links, are listed in the README sheet of metabolites_metaspace.xlsx.

MATLAB
------
MATLAB and the Bioinformatics Toolbox are developed by MathWorks.
https://www.mathworks.com/

================================================================================
8. CITATION
================================================================================

When using or adapting the accompanying analysis code, please cite the
associated STAR Protocols article:

Standardized MALDI-TOF Imaging for Region-Specific Metabolite Mapping in
Zebrafish Brain

Full article citation and DOI: [To be added when available]
Corresponding author/contact: [To be confirmed]

Please also acknowledge METASPACE and the contributors of the METASPACE
datasets used for the annotations.

================================================================================
                              END OF README
================================================================================
