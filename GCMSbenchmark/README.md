# GCMSbenchmark

Compare GC/MS deconvolution workflows on common ANDI-MS input files.
The package collects timings, component calls, spectra, total-ion area
equivalents and exported elution profiles. Native exports are retained.

## Installation

~~~r
remotes::install_github("tomwenseleers/GCMSprime", subdir="GCMSbenchmark")
library(GCMSbenchmark)
~~~

The [installation guide](INSTALL.md) covers all R packages, external engines
and platform requirements. AMDIS execution requires Windows.

## Matrix and tensor methods on a chromatographic window

Install the companion package to run R ALS, the MATLAB MCR-ALS 2.0 Toolbox,
nonnegative CANDECOMP/PARAFAC (CP) or flexible PARAFAC2. CANDECOMP and
PARAFAC name the same decomposition. Select these adapters explicitly by
name. The original seven full-chromatogram workflows remain available through
`method = "all"`. [NMFbenchmarks installation and examples](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks)

~~~r
remotes::install_github("tomwenseleers/logconNMF", subdir = "NMFbenchmarks",
                        dependencies = TRUE)
NMFbenchmarks::installNMFtoolbox("MCR-ALS")  # once, if using MATLAB
cfg <- list(time_range = c(10.0, 10.5), rank = "parallel_cor", unimodal = TRUE)
result <- GCMSbenchmark(files, tempfile(), method = c("ALS", "MCR-ALS"),
                        control = list(ALS = cfg, `MCR-ALS` = cfg))
~~~

Use retention times in minutes for your own acquisition. Set a numeric
rank to reproduce an analyst's SVD or EFA choice. The summary records a
supplied count as `shared` and a data-estimated count as `estimated_rank`.
Each method directory contains its fitted factors as well as the standard
peak, spectrum and total-ion profile records.

## Benchmark on 16 full chromatograms

We simulated **16 full chromatograms** of **10,000 scans × 550 ion channels** (m/z 30–579), about 50 minutes per injection. Each of the **1,000 compounds** occurred in eight randomly chosen samples, giving **8,000 peaks** in total. Of these compounds, 990 had exponentially modified Gaussian (EMG) peaks and ten had shark-fin acid peaks. Both broadened with increasing concentration. The simulation included overdispersed counts, a smooth background, up to 2.93 seconds of retention drift and about 2% variation in scan spacing.

**GCMSprime recovered all 1,000 compounds at the correct shared rank and called all 8,000 peaks with zero false positives**, including all 80 acid peaks. Each fitted identity matched the same compound in all eight injections in which it occurred. On a 64 GB Windows laptop with eight physical cores and 16 logical processors, the fit took **29.03 seconds per sample** for the 88 million ion measurements and peaked at **6.77 GiB** of sampled process-tree working memory.

GCMSprime and GNPS/MSHub estimate rank by counting fitted spectral factors. GNPS/MSHub estimated 1,414, or 41.4% above the true rank. For mzmine, the estimated rank is the number of aligned feature groups in its quantification table before library matching. A dash marks workflows for which we report only sample-level peak recovery.

| Workflow | Seconds/sample | Estimated rank (true 1,000) | True compounds recovered / 1,000 | TP (sensitivity) | FP | FN | Acid TP / 80 | Median absolute area error, % [P25, P75] |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GCMSprime | 29.03 | **1,000 (exact)** | 1,000 | 8,000 (100%) | 0 | 0 | 80 / 80 | 0.095 [0.041, 0.197] |
| MS-DIAL | 16.02 | — | 1,000 | 7,728 (96.6%) | 11,685 | 272 | 73 / 80 | 13.94 [5.86, 26.39] |
| mzmine GC-EI (Wavelet) | 5.50 | 854 (aligned groups) | 596 | 4,372 (54.65%) | 264 | 3,628 | 43 / 80 | 2.96 [1.18, 7.49] |
| mzmine GC-EI (Local minimum) | 6.92 | 768 (aligned groups) | 594 | 4,202 (52.5%) | 185 | 3,798 | 29 / 80 | 6.41 [2.51, 14.23] |
| eRah | 25.94 | — | 1,000 | 7,172 (89.7%) | 5,615 | 828 | 70 / 80 | 12.03 [5.62, 25.70] |
| AMDIS | 28.99 | — | 1,000 | 7,878 (98.5%) | 9,122 | 122 | 80 / 80 | 20.74 [14.34, 33.82] |
| xcms + CAMERA | 4.22 | — | 998 | 7,261 (90.8%) | 890 | 739 | 31 / 80 | 29.70 [23.15, 38.41] |
| MSHub | 15.05 | 1,414 | 928 | 7,179 (89.7%) | 12,184 | 821 | 50 / 80 | 15.42 [5.96, 35.47] |

A compound counts as recovered if it matched correctly in at least one of the 16 samples. Of mzmine Wavelet’s 854 aligned groups, 612 had a correct match and 242 had none. Sixteen compounds each matched two groups, giving **596 distinct true compounds recovered**. The tables include both resolvers. The figures use Wavelet, which recovered more true peaks in every sample.

For each correctly matched peak we calculated the absolute difference between estimated and true area as a percentage of its true area. Brackets give the 25th and 75th percentiles across those peaks.

Each recovered spectrum competes against all 1,000 references, including compounds absent from that sample. A true positive requires a reciprocal best match with spectral cosine ≥0.70, within ±30 simulated RI units, to a compound present in that sample. The score allows one credit per sample and reference. Extra calls, including duplicates, count as false positives. Sensitivity uses all 8,000 occurrences as its denominator. Acid recovery uses all 80.

Each program was timed in isolation, on the same 64 GB Windows laptop with eight physical cores and 16 logical processors. Seconds per sample means wall time divided by 16 for the whole batch. The comparison includes any required input conversion or staging and the program’s native analysis. GCMSprime’s time includes reading and fitting an independent PSF standard, the coupled fit and native results export. Simulation, common-format result extraction and accuracy scoring are outside the timed comparison. One run per configuration gives a descriptive timing for these files and this machine.

Install the programs and set their local executable paths in the named list `control`. The included R recipe generates the common CDFs and their scoring key, fits the programs sequentially, then scores the saved fits. [Engine setup and control list](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/INSTALL.md).

```r
bench <- system.file("benchmarks", package = "GCMSbenchmark", mustWork = TRUE)
source(file.path(bench, "simulated-16.R"))
directory <- "full-chromatograms"
prepareFullBenchmark(directory)
methods <- c("GCMSprime", "MS-DIAL", "mzmine", "mzmine-local-minimum", "MSHub", "AMDIS", "xcms+CAMERA", "eRah")
control[["mzmine-local-minimum"]] <- control[["mzmine"]][c("exe", "user_file")]
for (m in methods) fitFullBenchmark(directory, m, control[[m]], ncores = 16L)
for (m in methods) scoreFullBenchmark(directory, m)
collectFullBenchmark(directory, methods, file.path(directory, "results"))
source(file.path(bench, "plot-simulated-16.R"))
plotBenchmark16(file.path(directory, "results"), file.path(directory, "figures"))
```

[CDF checksums](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/inputs.csv) · [Reference spectra](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/reference-library.rds) · [Occurrence and area matrices](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/settings.rds) · [Summary and timing components](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/benchmark.csv) · [Matched peaks](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/matches.csv) · [Per-acid recovery](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/acid-by-compound.csv) · [Recovery by abundance quartile](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/sensitivity-by-area.csv) · [Software versions](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/versions.csv) · [Serial run log](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/run-order.csv). The numerical input hashes cover scan times, masses and intensities. The whole-file hashes also include the CDF export timestamp.

[All figures](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html).

## Engine setup

| Method | Requirements and controls |
| --- | --- |
| `GCMSprime` | Install GCMSprime and logconNMF. Pass `gcmsDeco()` options such as `precluster`, `baseline_df` and `psf_control` through `...`. |
| `MS-DIAL` | Set `control[["MS-DIAL"]]` to a list with `exe` and optionally `powershell` (PowerShell 7 worked with the Windows console distribution), `method_file` or named `parameters`. The default input is mzML. For direct CDF use `format = "cdf"` and add the official NetCDF runtime through `netcdf` if needed. |
| `mzmine` | Set `control$mzmine$exe` to `mzmine_console.exe` and `user_file` to the existing machine-bound `.mzuser4` file when the CLI requires it. The default mzmine 4.11 GC-EI batch uses the Wavelet resolver and exports the quantification CSV and spectral MGF locally. The Local minimum batch is also included in `inst/extdata/mzmine-gcei-local-minimum.mzbatch`. Supply a different `.mzbatch` with `batch`. |
| `eRah` | Install eRah and optionally future for multiple samples. Use `control$eRah$deconvolution` and `control$eRah$alignment` to set the arguments to `setDecPar()` and `setAlPar()`. |
| `AMDIS` | On Windows, set `control$AMDIS$exe` to `AMDIS_32.exe`. The adapter stages mzXML and runs serially. To rescore existing files, supply one `.ELU` in `control$AMDIS$elu` for each CDF in the same order. |
| `xcms+CAMERA` | Install both Bioconductor packages. xcms detects ion peaks with a matched filter and CAMERA groups them within each sample by coelution and EIC correlation. It returns summed ion integrals, pseudospectra, and representative-ion traces. Use `control[["xcms+CAMERA"]]` to set `detection` (for example `fwhm` in seconds or `snthresh`), `fwhm_grouping` (arguments to `CAMERA::groupFWHM()`), `grouping` (arguments to `CAMERA::groupCorr()`, or `FALSE` for FWHM grouping alone), or `min_ions` (default 3). |
| `MSHub` | For a batch of at least 10 samples, set `control$MSHub$exe` to Python and `source` to the standalone [MSHub repository](https://bitbucket.org/iAnalytica/mshub_process/src/master/). The runtime needs NumPy, SciPy, h5py, scikit-learn and netCDF4. An optional `pythonpath` selects an isolated dependency directory. |

## Full-benchmark GIC diagnostic

After generating the 16 files with `prepareFullBenchmark(directory)`, use a separate output directory to record the ordinary fit and the fit initialised from the generating profiles. With logconNMF 0.1.0.9015 or later, the reference fit continues for at least as many profile and spectral sweeps as the blind fit, even if it reaches the usual stopping tolerance sooner.

```r
source(file.path(bench, "full-gic.R"))
gap <- runFullBenchmarkGIC(directory, file.path(directory, "diagnostic"), ncores = 16L)
plotFullBenchmarkGIC(gap$trace, file.path(directory, "diagnostic", "full-benchmark-gic-gap.png"))
```

## Supply simulation truth

Each truth record contains `id`, `apex` in minutes, `area` in integrated
counts and a logical `acid` indicator. Supply `H` with scans as rows,
`P` with compounds as rows, and the original `time` and `mass` grids.
Key the records by input-file basename without its extension.

The default `matching="assignment"` maximizes the number of one-to-one
matches within `rt_tolerance` and above `min_cosine`, then total cosine.
For RI-constrained reciprocal scoring, use `matching="reciprocal"` and
`ri_tolerance=30`. Supply a full `reference` library with `id`, `P`, `mass`
and `ri`, plus an increasing `time`/`ri` calibration data frame as
`ri_calibration` in each truth record. Aligned outputs also need
`reference_ri_calibration`. The benchmark retains every call's best
eligible library hit and reciprocal flag in `identifications`.

Profile cosine compares shapes on the original time grid. Ordinary adjusted R² comes from a least-squares regression on the positive matched log₁₀ areas. The field `area_pairs` gives the number of pairs. Duplicate calls are not summed into a matched area.
The summary reports their count alongside total false positives.
