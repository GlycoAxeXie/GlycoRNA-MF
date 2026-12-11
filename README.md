<img src="application/glycanextract/assets/GlycoRNA-MF_icon_lavender.png" alt="GlycoRNA-MF" width="144">

# GlycoRNA-MF

GlycoRNA-MF is a Windows desktop application for finding and quantifying glycans, nucleosides and glyco-nucleoside candidates in LC–MS/MS data. It combines MS1 isotope patterns and chromatographic peaks with MS2 fragment evidence from DDA or DIA acquisitions.

[Download for Windows x64](https://github.com/GlycoAxeXie/GlycoRNA-MF/releases/download/v2026.12.11/GlycoRNA-MF-Windows-x64-2026.12.11.zip) · [Release notes and checksum](https://github.com/GlycoAxeXie/GlycoRNA-MF/releases/tag/v2026.12.11)

## Analysis modes

| Mode | What it does |
| --- | --- |
| **Glycan** | Matches MS1 features to glycan library compositions and checks MS2 scans for diagnostic ions. Reports peak area and volume for individual features, and relative abundance by glycan subtype. |
| **RNA** | Searches a nucleoside library for canonical and modified nucleosides. Uses precursor and library product-ion evidence to assess assignments, and reports peak area relative to a same-sample reference nucleoside when available. |
| **Glyco-nucleoside** | Searches a library of glycan–nucleoside conjugates. A candidate must have an attributable MS2 scan containing both RNA and glycan diagnostic ions to pass the evidence filter. The results include the matched ions and MS1 peak measurements for review. |

## Workflow

[![GlycoRNA-MF workflow from mzML preparation and mode selection through peak detection, MS2 matching, review and export](docs/workflow.png)](docs/workflow.pdf)

## Quick start

1. Extract the entire Windows ZIP and open `GlycoRNA-MF.exe`. Keep `application` and `runtime` beside the executable.
2. Open one or more `.mzML` files. Select the analysis mode, DDA or DIA acquisition, and the appropriate library. For glyco-nucleosides, import the [696-entry library](Glyco-nucleoside_CombinedLibrary_plus_acp3U-GlcNAc.csv) or fill in the [five-column template](Glyco-nucleoside_Input_Template.csv).
3. Run the analysis, inspect the chromatograms and spectra, then export the results and abundance tables. For batch runs, `Batch_Status.csv` records the outcome for each input file.

## Source and libraries

[Application entry point](application/app.py) · [Analysis code](application/glycanextract/core/) · [Desktop interface](application/glycanextract/gui/) · [Bundled libraries](application/glycan_libraries/)
