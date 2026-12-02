# Benchmarks against other software

## Automatic rank recovery on full chromatograms

We simulated **16 full chromatograms** of **10,000 scans × 550 ion
channels** (m/z 30–579), about 50 minutes per injection. Each of the
**1,000 compounds** occurred in eight randomly chosen samples, giving
**8,000 peaks** in total. Of these compounds, 990 had exponentially
modified Gaussian (EMG) peaks and ten had shark-fin acid peaks. Both
broadened with increasing concentration. The simulation included
overdispersed counts, a smooth background, up to 2.93 seconds of
retention drift and about 2% variation in scan spacing.

**GCMSprime recovered all 1,000 compounds at the correct shared rank and
called all 8,000 peaks with zero false positives**, including all 80
acid peaks. Each fitted identity matched the same compound in all eight
injections in which it occurred. On a 64 GB Windows laptop with eight
physical cores and 16 logical processors, the fit took **29.03 seconds
per sample** for the 88 million ion measurements and peaked at **6.77
GiB** of sampled process-tree working memory.

GCMSprime and GNPS/MSHub estimate rank by counting fitted spectral
factors. GNPS/MSHub estimated 1,414, or 41.4% above the true rank. For
mzmine, the estimated rank is the number of aligned feature groups in
its quantification table before library matching. A dash marks workflows
for which we report only sample-level peak recovery.

| Workflow | Seconds/sample | Estimated rank (true 1,000) | True compounds recovered / 1,000 | TP (sensitivity) | FP | FN | Acid TP / 80 | Median absolute area error, % \[P25, P75\] |
|----|---:|---:|---:|---:|---:|---:|---:|---:|
| GCMSprime | 29.03 | **1,000 (exact)** | 1,000 | 8,000 (100%) | 0 | 0 | 80 / 80 | 0.095 \[0.041, 0.197\] |
| MS-DIAL | 16.02 | — | 1,000 | 7,728 (96.6%) | 11,685 | 272 | 73 / 80 | 13.94 \[5.86, 26.39\] |
| mzmine GC-EI (Wavelet) | 5.50 | 854 (aligned groups) | 596 | 4,372 (54.65%) | 264 | 3,628 | 43 / 80 | 2.96 \[1.18, 7.49\] |
| mzmine GC-EI (Local minimum) | 6.92 | 768 (aligned groups) | 594 | 4,202 (52.5%) | 185 | 3,798 | 29 / 80 | 6.41 \[2.51, 14.23\] |
| eRah | 25.94 | — | 1,000 | 7,172 (89.7%) | 5,615 | 828 | 70 / 80 | 12.03 \[5.62, 25.70\] |
| AMDIS | 28.99 | — | 1,000 | 7,878 (98.5%) | 9,122 | 122 | 80 / 80 | 20.74 \[14.34, 33.82\] |
| xcms + CAMERA | 4.22 | — | 998 | 7,261 (90.8%) | 890 | 739 | 31 / 80 | 29.70 \[23.15, 38.41\] |
| MSHub | 15.05 | 1,414 | 928 | 7,179 (89.7%) | 12,184 | 821 | 50 / 80 | 15.42 \[5.96, 35.47\] |

A compound counts as recovered if it matched correctly in at least one
of the 16 samples. Of mzmine Wavelet’s 854 aligned groups, 612 had a
correct match and 242 had none. Sixteen compounds each matched two
groups, giving **596 distinct true compounds recovered**. The tables
include both resolvers. The figures use Wavelet, which recovered more
true peaks in every sample.

For each correctly matched peak we calculated the absolute difference
between estimated and true area as a percentage of its true area.
Brackets give the 25th and 75th percentiles across those peaks.

Of MSHub’s 1,414 deconvolved components, 1,072 contributed at least one
correctly matched occurrence. [Occurrence-to-factor
assignments](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/factor-matches.csv)

Each program was timed in isolation on the same 64 GB Windows laptop
with eight physical cores and 16 logical processors. Seconds per sample
means wall time divided by 16 for the whole batch. The comparison
includes any required input conversion or staging and the program’s
native analysis. GCMSprime’s time includes reading and fitting an
independent PSF standard, the coupled fit and native results export.
Simulation, common-format result extraction and accuracy scoring are
outside the timed comparison. One run per configuration gives a
descriptive timing for these files and this machine.

[![Time per sample, sensitivity and precision for all seven
workflows](../reference/figures/simulated-16-performance.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-performance.png)

### Timing boundaries

| Workflow | Native analysis (s/sample) | Input conversion or staging (s/sample) | Through result extraction (s/sample) |
|----|---:|---:|---:|
| GCMSprime | 29.03 | — | 29.51 |
| MS-DIAL | 12.26 | 3.76 | 17.40 |
| mzmine GC-EI (Wavelet) | 2.32 | 3.18 | 5.53 |
| mzmine GC-EI (Local minimum) | 3.51 | 3.41 | 6.93 |
| eRah | 25.94 | — | 26.46 |
| AMDIS | 25.75 | 3.24 | 29.57 |
| xcms + CAMERA | 4.22 | — | 4.99 |
| MSHub | 14.99 | 0.06 | 15.38 |

The headline time adds native analysis and separately timed input
conversion or staging. A dash means the workflow read its inputs
directly. The last column also includes extracting peak tables and
spectra into the common in-memory representation, before saving that
record or comparing it with truth.

### Simulation and scoring

Individual chromatograms contain 479–517 true peaks. The L0glm library
supplies spectra on m/z 41–298. The selected spectra have compound
signal in 245 of the 550 recorded channels. A smoothly varying
background fitted to the measured gcmsData2 window supplies the
background on m/z 41–298. The additional channels carry low background.
Counts have quasi-Poisson variance proportional to the mean, with
dispersion 783.18 estimated from gcmsData2. Measured on the recorded
scan grids, the median within-compound Spearman correlation between area
and half-height width was 0.86 for EMGs and 0.94 for acids. The nominal
compound centres follow a regular grid with one deliberately close pair.
Concentration-dependent broadening and the subset present in each
injection determine the actual overlap. The retention-index (RI) scale
is synthetic and time-calibrated for each injection. Reference spectra,
occurrence labels and true rank are used in scoring.

GCMSprime calibrated the time-varying PSF on a separately generated
20-peak standard. It used a 16-thread budget with up to eight
simultaneous sample initialisations, 32 pooled mass-channel groups and
the final local rank search
(`batch = list(workers = 8L, coupling = list(penalty_search = TRUE))`).
The search compares changes to the original-ion GIC. It receives neither
the expected number of compounds nor their spectra. The other programs
used their local GC–EI workflows. The settings and software versions
accompany the results.

mzmine 4.11.0 processed the same chromatograms with two feature
resolvers. Wavelet used a signal-to-noise threshold of 3, the standard
deviation for noise, the mean of the peak edges for baseline, a minimum
height of zero and at least four scans. Double-peak re-splitting, the
dip filter and advanced settings were disabled. All other batch steps
and scoring settings were identical. Wavelet gained 185 true occurrences
and lost 15 recovered by Local minimum. It called 79 more false
positives. Across the 4,187 occurrences recovered by both, median
absolute area error fell from 6.39% to 2.86%. [Wavelet
settings](https://mzmine.github.io/mzmine_documentation/latest/module_docs/featdet_resolver_wavelet/wavelet_resolver.html)
· [Paired resolver
results](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/mzmine-resolvers.csv)

eRah used a minimum peak width of 2 seconds. The xcms matched filter
used a 2.6-second FWHM and a signal-to-noise threshold of 1.5. CAMERA
grouped peaks by FWHM with `perfwhm = 0.8` and required four ions. AMDIS
used `PEAKWIDTH = 16`, `SENSIT = 60`, `RESOLUTION = 0` and
`PEAKSHAPE = 0`. MSHub used its standalone deconvolution workflow. The
original CDFs were generated with logconNMF and GCMSprime 0.1.0.9012.
The disk-backed fit used GCMSprime 0.1.0.9015 and logconNMF 0.1.0.9016
on those same files.

Each recovered spectrum competes against all 1,000 references, including
compounds absent from that sample. A true positive requires a reciprocal
best match with spectral cosine ≥0.70, within ±30 simulated RI units, to
a compound present in that sample. The score allows one credit per
sample and reference. Extra calls, including duplicates, count as false
positives. Sensitivity uses all 8,000 occurrences as its denominator.
Acid recovery uses all 80.

Here the shared rank counts distinct compounds across injections. At a
detection height of 1% of each peak’s own apex, the median number of
co-eluting peaks per scan was one, the 95th percentile was three and the
maximum was five. The fitted model separates compounds by their elution
times as well as their spectra. The unrestricted nonnegative rank of the
stacked scan-by-ion matrix is at most 550, its number of ion columns.

### Quantification and spectral recovery

| Workflow | Area adjusted R² | Median absolute area error, % \[P25, P75\] | Median spectral cosine | Mean ion-support F1 | Median profile cosine |
|----|---:|---:|---:|---:|---:|
| GCMSprime | 0.999982 | 0.095 \[0.041, 0.197\] | 0.9999995 | 0.995 | 0.999994 |
| MS-DIAL | 0.700129 | 13.94 \[5.86, 26.39\] | 0.9925397 | 0.901 | 0.996864 |
| mzmine GC-EI (Wavelet) | 0.982809 | 2.96 \[1.18, 7.49\] | 0.9998949 | 0.980 | — |
| mzmine GC-EI (Local minimum) | 0.966560 | 6.41 \[2.51, 14.23\] | 0.9975148 | 0.874 | — |
| eRah | 0.853212 | 12.03 \[5.62, 25.70\] | 0.9957392 | 0.794 | 0.001678 |
| AMDIS | 0.499773 | 20.74 \[14.34, 33.82\] | 0.9972175 | 0.894 | 0.970942 |
| xcms + CAMERA | 0.951953 | 29.70 \[23.15, 38.41\] | 0.9807221 | 0.604 | 0.971638 |
| MSHub | 0.305059 | 15.42 \[5.96, 35.47\] | 0.9857457 | 0.913 | — |

Among GCMSprime’s 8,000 matched occurrences, the median absolute peak
area error was **0.095% \[0.041%, 0.197%\]** and ordinary adjusted R² on
the log₁₀ scale was **0.999982**. The area panels use ordinary
least-squares regression with pointwise 95% prediction intervals. Square
axes span 7.5 to 10.5 on both log₁₀ scales. The fits include every
positive matched pair, including observations outside the displayed
limits. The dashed diagonal marks exact area recovery.

[![Estimated versus true total-ion areas across all seven
workflows](../reference/figures/simulated-16-area-predictions.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-area-predictions.png)

Areas use each program’s exported ion intensities and its acquisition
clock to convert to integrated total-ion equivalents. Accuracy is
conditional on a correct match. The first table gives the missed and
extra calls alongside it.

[![Reciprocal reference spectrum matches across the 16
chromatograms](../reference/figures/simulated-16-spectral-violin.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-spectral-violin.png)

[![Ion-support recovery across the seven
workflows](../reference/figures/simulated-16-spectral-support.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-spectral-support.png)

The first distribution includes all reciprocal library hits. Crosses
identify hits to references absent from the sample. All cosines use
their measured values on the logit scale. Of the 8,000 GCMSprime
spectra, 5,656 scored above 0.999999 and the maximum was 0.9999999913.
Exact ion-support matches occupy a separate position at 1, with the
violin showing the remaining observations. Ion-support F1 compares the
nonzero ions at or above 0.1% of each spectrum’s own base peak and is
averaged over correct matches.

To compare whole elution profiles, we chose the EMG compound and the
acid with the largest total simulated area in their respective classes
before examining any fit. Solid curves show fitted profiles and dashed
curves the simulated profiles, in total-ion intensity per scan. Colours
run from low to high simulated area. Each compound occurred in eight
samples and had zero true intensity in the other eight. The mean profile
cosine includes all eight positive occurrences, with a missed peak
scoring zero.

[![Recovered and simulated profiles for the selected EMG
compound](../reference/figures/simulated-16-regular-profiles.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-regular-profiles.png)

[![Recovered and simulated profiles for the selected shark-fin
acid](../reference/figures/simulated-16-acid-profiles.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-acid-profiles.png)

CAMERA supplies a representative-ion trace scaled to the grouped area.
The mzmine and MSHub exports provide spectra and areas without a
sample-specific profile in this workflow.

### Recovery of all ten shark-fin acids

For each acid and workflow, the first line gives the number of correctly
identified peaks out of eight. Below it are the median absolute area
error and its \[25th, 75th\] percentiles, all in percent of the true
area. A dash means that no occurrence matched. The downloadable
per-compound table also gives the median estimated-to-true area ratio
and mean matched profile cosine where available.

[TABLE]

### Convergence behaviour

On the 16 chromatograms the blind fit showed smooth, monotonic descent
in the original-ion GIC over eight sweeps. Its final GIC differed by
only **0.19%** from that of a second fit started at the true elution
profiles and compound identities and run for the same eight sweeps. Both
fits estimated spectra, areas, elution profiles and background from the
observed counts.

[![Original-ion GIC over eight sweeps of the blind fit on 16 full
chromatograms](../reference/figures/full-benchmark-gic-gap.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/full-benchmark-gic-gap.png)

The curve joins 29 recorded updates. Several can occur within a sweep as
the active set changes. The percentage gap is the absolute difference in
final GIC divided by the magnitude of the truth-initialised fit’s GIC.

[Block-level GIC
trace](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gic-trace.csv)
· [Final GIC
values](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gic-gap.csv).

## Reproduce the benchmark

Install the programs and set their local executable paths in the named
list `control`. The included R recipe generates the common CDFs and
their scoring key, fits the programs sequentially, then scores the saved
fits. [Engine setup and control
list](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/INSTALL.md).

``` r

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

[CDF
checksums](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/inputs.csv)
· [Reference
spectra](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/reference-library.rds)
· [Occurrence and area
matrices](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/settings.rds)
· [Summary and timing
components](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/benchmark.csv)
· [Matched
peaks](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/matches.csv)
· [Per-acid
recovery](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/acid-by-compound.csv)
· [Recovery by abundance
quartile](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/sensitivity-by-area.csv)
· [Software
versions](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/versions.csv)
· [Serial run
log](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/run-order.csv).
The numerical input hashes cover scan times, masses and intensities. The
whole-file hashes also include the CDF export timestamp.

## Comparison with other software

In the seven workflows tested, GCMSprime obtained the highest
sensitivity, the fewest false-positive calls and the most accurate peak
areas. Across its 8,000 true positives, GCMSprime’s median absolute area
error was **0.095% \[0.041%, 0.197%\]**. AMDIS recovered 7,878 peaks
with an error of 20.74% \[14.34%, 33.82%\] and called 9,122 extra peaks.
Among the other six programs, mzmine GC-EI with the Wavelet resolver had
the lowest median area error, 2.96% \[1.18%, 7.49%\], across its 4,372
true positives (adjusted R² = 0.982809).

GNPS/MSHub estimated **1,414 components**, a **41.4% overestimate**. Of
those, 342 had no correctly matched occurrence. At the level of
individual samples it made **12,184 false-positive calls** and missed
821 true occurrences. mzmine returned 854 aligned groups with Wavelet
and 768 with Local minimum, respectively 14.6% and 23.2% below the true
compound count. The five per-sample workflows detected or grouped peaks
within individual injections. Their sensitivity ranged from **52.5% to
98.5%**, and each made between **185 and 11,685 false-positive calls**.
The published settings and reciprocal-match rule apply to all counts
below. [Benchmark design and scoring](#simulation-and-scoring) · [Factor
assignments](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/factor-matches.csv)

| Workflow | Which choices affect peak recovery? | Result on the 16 chromatograms | Median absolute area error, % \[P25, P75\] |
|:---|:---|:---|---:|
| **MS-DIAL** | Model peaks are detected within each chromatogram before alignment. Smoothing, peak-detection thresholds and the deconvolution window affect which weak or overlapping components yield spectra. [MS-DIAL GC–MS tutorial](https://github.com/systemsomicslab/mtbinfo.github.io/blob/master/MS-DIAL/tutorial.md) | 96.6% sensitivity and 11,685 false-positive calls. | 13.94 \[5.86, 26.39\] |
| **mzmine GC-EI (Wavelet)** | Resolves ion peaks by a wavelet transform before GC-EI grouping by retention time and shape. [Wavelet resolver](https://mzmine.github.io/mzmine_documentation/latest/module_docs/featdet_resolver_wavelet/wavelet_resolver.html) | 4,372 correct occurrences, 264 false positives and 3,628 missed peaks. | 2.96 \[1.18, 7.49\] |
| **mzmine GC-EI (Local minimum)** | Uses local minima to resolve each ion trace before the same GC-EI grouping. [GC-EI module](https://mzmine.github.io/mzmine_documentation/latest/module_docs/featdet_spectraldeconvolutiongc/spectraldeconvolutiongc.html) | 4,202 correct occurrences and the fewest false positives among the alternatives (185), with 3,798 missed peaks. | 6.41 \[2.51, 14.23\] |
| **eRah** | Filters and resolves each sample before aligning compounds. Minimum peak width and detection thresholds influence which local spectra survive deconvolution. [eRah manual](https://cran.r-project.org/web/packages/erah/vignettes/erah-manual.html) | Missed 828 true occurrences and made 5,615 false-positive calls. | 12.03 \[5.62, 25.70\] |
| **AMDIS** | Representative ion traces supply the model peak shapes. Component width, resolution, sensitivity and shape settings affect splitting in crowded intervals. [NIST user guide](https://chemdata.nist.gov/mass-spc/amdis/docs/amdis.pdf) | Closest to GCMSprime on sensitivity (98.5%), with 122 missed occurrences and 9,122 false-positive calls. | 20.74 \[14.34, 33.82\] |
| **xcms + CAMERA** | The matched filter detects individual ion peaks with a specified width and signal-to-noise cutoff. CAMERA then groups detected ions into pseudospectra. Peak detection errors can therefore propagate into spectral grouping. [CAMERA](https://doi.org/10.1021/ac202450g) | Missed 739 occurrences and made 890 false-positive calls. | 29.70 \[23.15, 38.41\] |
| **GNPS/MSHub** | NMF separates compounds using aligned peak integrals across samples. Integration discards the scan-by-scan shapes that can help distinguish co-eluting compounds. [Aksenov et al.](https://doi.org/10.1038/s41587-020-0700-3) · [GNPS workflow](https://ccms-ucsd.github.io/GNPSDocumentation/gc-ms-deconvolution/) | Estimated 414 more batch components than the true 1,000. Sample-level sensitivity was 89.7%. | 15.42 \[5.96, 35.47\] |

### Matrix and tensor factorisation approaches

| Matrix or tensor method | How rank enters the fit | Limitation for these chromatograms |
|:---|:---|:---|
| **MCR-ALS, conventional GC–MS NMF and unimodal NMF** | The analyst supplies the component count, often after an exploratory analysis. | Nonnegativity allows multiple maxima within a profile. Unimodality rules those out but still allows irregular shoulders and tails. [Unimodal NMF](https://doi.org/10.1109/ICASSP39728.2021.9414631) · [MCR-ALS](https://doi.org/10.6028/jres.124.018) · [GC–MS NMF](https://doi.org/10.1016/j.talanta.2004.09.017) |
| **Simultaneous NMF** | A common factor links datasets at a specified rank. | Sharing spectra helps across samples. The basic factorisation leaves each compound’s elution shape unrestricted and supplies no chromatographic rule to choose between one broad peak and two neighbouring factors. [Lee et al.](https://doi.org/10.1371/journal.pone.0048238) |
| **Global parametric GC–MS analysis** | Candidate compound models are specified and fitted jointly. | The chosen peak family must describe the peaks in every sample. A good exponentially modified Gaussian model for a regular peak can leave a systematic residual at the sharp trailing edge of a shark-fin acid. [Van Stokkum et al.](https://doi.org/10.1016/j.chemolab.2008.10.004) |
| **PARAFAC and shifted PARAFAC** | Diagnostics such as core consistency compare specified ranks. | Standard trilinearity fixes each compound’s elution shape across samples up to amplitude. Allowing a retention shift moves the peak, while its width and asymmetry remain fixed. The simulated peaks broaden with concentration. [Core consistency](https://doi.org/10.1002/cem.801) · [Shifted factor models](https://three-mode.leidenuniv.nl/pdf/h/harshmanhonglundy2003i.pdf) |
| **Classical PARAFAC2 and PARADISe** | PARADISe compares candidate ranks within retention intervals. A later automated workflow also selects and evaluates models. | PARAFAC2 lets profiles move, but their cross-products after scaling must agree across samples. Differential broadening changes how much neighbouring peaks overlap and can violate that condition. Choosing an interval model also leaves the task of assigning unique compounds across the chromatogram. [Automated PARADISe](https://doi.org/10.1016/j.trac.2021.116451) · [PARADISe](https://doi.org/10.1016/j.chroma.2017.04.052) |
| **Flexible and fully constrained PARAFAC2** | Both cited formulations fit a specified number of components. | Flexible coupling relaxes the cross-product condition. AO-ADMM can impose sparsity, smoothness or nonnegativity on all modes. The analyst still specifies the rank and relevant regularisation settings in these least-squares fits. [Cohen and Bro](https://doi.org/10.1007/978-3-319-93764-9_9) · [Roald et al.](https://doi.org/10.1137/21M1450033) |
| **Shift-invariant trilinearity and PARAFAC2×N** | Both fit a chosen model order. | A shifted copy of a common peak cannot reproduce concentration-dependent broadening. PARAFAC2×N accommodates drift in multiple separation dimensions. Its coupling constraints still leave the number of compounds to be selected. [Shift-invariant trilinearity](https://doi.org/10.1002/cem.3501) · [PARAFAC2×N](https://doi.org/10.1016/j.aca.2023.340909) |

Ion-count variance in this simulation rises with the mean. Unweighted
least squares assigns the same cost to an absolute residual at every
intensity. Poisson MCR and KL-based NMF allow for signal-dependent
variance. GCMSprime also estimates overdispersion, which determines how
large a gain in fit must be to justify another profile or fragment ion.
[Cichocki et al.](https://doi.org/10.1002/9780470747278) · [Lavoie et
al.](https://doi.org/10.1016/j.chemolab.2016.02.006)

### Multiset MCR and tensor fits on the same chromatographic window

How much does a compound gain from sharing its spectrum across
injections? We cut scans 2,445–2,594 from each of the 16 full benchmark
chromatograms around the first shark-fin acid (compound 250). These 150
scans include 550 ions, **15 distinct compounds with an apex in the
window and 120 occurrences**, plus tails from neighbouring compounds.
Sample 002 is the first injection containing the acid. Eight compounds
have their apex inside its window. The simulation determined which
window to study. Rank estimation and data-only initialisation used only
the observed counts in the selected injections.

In chemometric terminology, the shared-spectrum fit is a form of
**multiset multivariate curve resolution**. It estimates a separate
elution profile on each sample’s scan grid and a common mass spectrum
per compound. Historical names for this approach to resolving mixtures
include *self-modelling curve resolution* (SMCR) and *self-modelling
mixture analysis* (SMMA). The fit here uses log-concave profiles, allows
retention-time drift and selects compounds, sample occurrences and
spectral ions by GIC. These simulated counts use quasi-Poisson noise.
[Camp](https://pages.nist.gov/pyMCR/) · [Lawton &
Sylvestre](https://doi.org/10.1080/00401706.1971.10488823)

**CANDECOMP (canonical decomposition) and PARAFAC (parallel factor
analysis) are two names for the same tensor decomposition**, usually
abbreviated CP. Each compound contributes one time profile, one spectrum
and an injection-specific amplitude. Flexible PARAFAC2 allows
sample-specific profiles and penalises deviations from a common profile
matrix after orthogonal transformation. [Cohen &
Bro](https://doi.org/10.1007/978-3-319-93764-9_9) · [Kolda &
Bader](https://doi.org/10.1137/07070111X)

The R ALS package takes starting concentrations. Its data-only runs here
used NNDSVD and the package’s spectra-first update and stopping
tolerance. The original MATLAB toolbox gives the analyst SVD and EFA
diagnostics for choosing the rank. Its data-only runs used the authors’
pure-variable initialisation. Both MCR solvers used nonnegativity and
per-injection unimodality. For a reproducible automatic comparison we
applied the same permutation rule to both. We permuted scan order
independently within each sample and ion 19 times and retained
consecutive singular values above their pointwise 95th-percentile null
values. We compared the covariance and correlation versions. Channel
standardisation affects only this rank diagnostic. [R ALS
manual](https://cran.r-project.org/web/packages/ALS/ALS.pdf) · [MCR-ALS
2.0 toolbox](https://mcrals.wordpress.com/download/mcr-als-2-0-toolbox/)

#### Sample 002 on its own

| Rank and start | Solver | Rank | Interior TP | Real tails | Unassigned (FP) | Median absolute area error, % \[P25, P75\] | Range, % | Acid area / truth | Seconds |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| Automatic, calibrated PSF | GCMSprime | 8 | 8/8 | 0 | 0 | 1.73 \[1.19, 2.82\] | 0.193–9.66 | 98.34% | — |
| Covariance, data-only | R ALS | 4 | 4/8 | 0 | 0 | 32.79 \[25.38, 71.93\] | 4.89–187.58 | 0.00% | 0.33 |
| Covariance, data-only | MCR-ALS 2.0 | 4 | 4/8 | 0 | 0 | 19.78 \[7.63, 60.07\] | 3.72–148.43 | 0.00% | 31.45 |
| Correlation, data-only | R ALS | 7 | 6/8 | 0 | 1 | 29.11 \[11.15, 30.99\] | 4.06–147.76 | 0.00% | 0.50 |
| Correlation, data-only | MCR-ALS 2.0 | 7 | 7/8 | 0 | 0 | 4.09 \[1.99, 13.80\] | 0.702–30.54 | 0.00% | 31.92 |
| Interior count supplied, data-only | R ALS | 8 | 7/8 | 0 | 1 | 30.22 \[15.14, 32.20\] | 1.86–136.96 | 66.61% | 0.14 |
| Interior count supplied, data-only | MCR-ALS 2.0 | 8 | 8/8 | 0 | 0 | 7.14 \[2.64, 9.20\] | 0.920–110.77 | 210.77% | 27.05 |

Area errors are percentages of the true area for the correctly detected
interior peaks in the TP column. Brackets give the 25th and 75th
percentiles. The range gives the smallest and largest errors. Real tails
come from identified compounds with an apex outside the window. The
single-sample GCMSprime run overlapped a website build, so its time is
omitted.

The pure-variable MCR-ALS fit identified all eight compounds when given
the interior count. It assigned **211% of the true acid area** to the
acid factor, with a second contribution on its leading edge. Neither
automatic rank diagnostic recovered the acid in this single injection.

With the interior rank supplied and data-only starts, R ALS recovered
seven of the eight peaks in sample 002 with a median absolute area error
of **30.22% \[15.14%, 32.20%\]**. MCR-ALS 2.0 recovered all eight with
**7.14% \[2.64%, 9.20%\]**. GCMSprime selected rank eight automatically,
recovered all eight with zero unassigned calls, and gave **1.73%
\[1.19%, 2.82%\] median absolute area error** and **98.34% acid area
recovery**.

#### All 16 samples fitted together

| Rank and start | Solver | Rank | Interior TP | Real tails | Unassigned (FP) | Median absolute area error, % \[P25, P75\] | Range, % | Acid area / truth | Seconds |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| Automatic, calibrated PSF | GCMSprime | 19 | 120/120 | 21 | 0 | 0.160 \[0.078, 0.408\] | 0.0013–2.11 | 99.74% | 331.73 |
| Covariance, data-only | R ALS | 6 | 48/120 | 0 | 45 | 24.43 \[7.06, 69.56\] | 0.529–571.78 | 0.00% | 13.09 |
| Covariance, data-only | MCR-ALS 2.0 | 6 | 48/120 | 0 | 45 | 21.71 \[14.19, 44.85\] | 0.315–399.49 | 0.00% | 36.56 |
| Correlation, data-only | R ALS | 16 | 120/120 | 11 | 57 | 2.68 \[0.812, 4.89\] | 0.035–34.78 | 101.62% | 80.98 |
| Correlation, data-only | MCR-ALS 2.0 | 16 | 120/120 | 5 | 16 | 2.03 \[1.18, 4.27\] | 0.118–16.04 | 101.95% | 89.55 |
| Interior count supplied, data-only | R ALS | 15 | 120/120 | 7 | 49 | 2.40 \[1.10, 5.41\] | 0.039–35.35 | 102.88% | 59.95 |
| Interior count supplied, data-only | MCR-ALS 2.0 | 15 | 120/120 | 4 | 13 | 1.99 \[1.09, 3.82\] | 0.023–16.10 | 102.57% | 84.91 |

Standardising ion variances before rank selection changed the estimated
count from **6 to 16**. Both MCR implementations then recovered all
**120** interior occurrences. R ALS also called **57** occurrences
without a corresponding interior compound or identifiable tail. For the
MATLAB toolbox this count was **16**. With the interior rank of 15
supplied, their median absolute area errors were **2.40% \[1.10%,
5.41%\]** for R ALS and **1.99% \[1.09%, 3.82%\]** for MCR-ALS. Some
factors can account for genuine signal from beyond either window
boundary.

For comparison, the calibrated GCMSprime fit selected **19** factors,
recovered **120/120** interior occurrences and assigned its **21**
additional calls to identifiable tails, leaving **zero unassigned
calls**. Median absolute area error was **0.160% \[0.078%, 0.408%\]
across all 120 interior occurrences**, and median acid area recovery
across the eight positive injections was **99.74%**. Scoring just the
same eight peaks in sample 002 gives **0.636%** area error in the joint
fit, compared with **1.73%** when that injection was analysed alone.
With data-only starting factors and the interior count supplied, the
corresponding joint-fit errors for those same eight peaks were **4.09%
for R ALS** and **1.738% for MCR-ALS 2.0**. The latter matches the
accuracy of the automatic single-sample GCMSprime fit on this window.
Reading the window CDFs, estimating the dictionary, fitting and
exporting the batch took **331.73 s**, with another **5.63 s** to
calibrate the independent PSF standard. [Reference fits, settings and
timing
scopes](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks/inst/benchmarks)

![Fitted and true shark-fin profiles for the same injection, analysed
alone and jointly using data-only starts and the supplied interior
ranks.](figures/window-acid-mcr.png)

Fitted and true shark-fin profiles for the same injection, analysed
alone and jointly using data-only starts and the supplied interior
ranks.

Both panels show the same acid in sample 002. Sharing the spectra across
injections changed the recovered area from 66.61% to 110.33% for R ALS
and from 210.77% to 102.40% for MCR-ALS 2.0. The tables summarise the
acid ratio across the positive injections in each fit. We matched shared
spectra to interior identities one-to-one at cosine ≥0.70, then called
an occurrence above 1% of that factor’s largest area across the selected
injections. In the single sample this includes each positive factor. An
extra call counted as a real tail if both its spectral and temporal
cosines reached 0.70 against a distinct outside-window compound
contributing at least one count. Area accuracy is scored on
true-positive interior occurrences. Acid area recovery is scored across
all injections in which the acid was present. Timings are single serial
measurements on the benchmark laptop (R 4.5.0, ALS 0.0.7, MATLAB R2025b,
four MATLAB computational threads). They include rank diagnostics for
automatic runs and process startup for MATLAB. [Per-occurrence results
and solver-only
timings](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks/inst/benchmarks)

#### Solver controls using GCMSprime initialisation

How much does the choice of starting spectrum and background affect the
subsequent fit? For this control, GCMSprime supplied the starting
factors. For sample 002 it used an independently measured PSF standard
and the observed counts of that injection alone. Its grouped PSF fit
(`splogconNMF`) produced **eight candidate spectra**, their elution
profiles and an estimated background. All eight spectra were passed to
the MCR methods. For the batch, GCMSprime constructed **27 cross-sample
candidates** before shared-factor refinement. We supplied **19** to each
solver, choosing successively by total area times the squared length of
the unit spectrum after projection away from the spectra already chosen.
Simulated spectra and true areas were used only for scoring.

Each solver fitted the observed counts after subtracting the GCMSprime
background. R ALS used the prepared spectra and profiles and updated
profiles first. MCR-ALS 2.0 started from the prepared spectra. The
tensor controls used the spectra and profiles to initialise their
factors. The times below start with the prepared factors. Constructing
them took **219.76 s for sample 002** and **283.99 s for the batch** in
the instrumented run, with the PSF standard already calibrated.

| Data passed to GCMSprime | Refinement solver | Rank supplied | Interior TP | Real tails | Unassigned (FP) | Median absolute area error, % \[P25, P75\] | Range, % | Acid area / truth | Refinement (s) |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| Sample 002 | R ALS | 8 | 8/8 | 0 | 0 | 1.91 \[0.244, 3.50\] | 0.080–8.55 | 104.69% | 0.06 |
| Sample 002 | MCR-ALS 2.0 | 8 | 8/8 | 0 | 0 | 0.440 \[0.166, 1.66\] | 0.110–8.80 | 100.52% | 23.72 |
| 16 samples | R ALS | 19 | 120/120 | 22 | 34 | 1.36 \[0.633, 2.72\] | 0.016–18.29 | 98.35% | 8.12 |
| 16 samples | MCR-ALS 2.0 | 19 | 120/120 | 20 | 15 | 1.21 \[0.711, 2.68\] | 0.020–56.27 | 96.94% | 54.08 |
| 16 samples | CP | 19 | 115/120 | 5 | 29 | 8.62 \[4.40, 17.08\] | 0.157–93.76 | 74.40% | 4.50 |
| 16 samples | Flexible PARAFAC2 | 19 | 111/120 | 5 | 56 | 17.63 \[7.98, 28.41\] | 0.565–94.35 | 76.07% | 12.59 |

In sample 002, **GCMSprime followed by MCR-ALS** recovered all eight
compounds with **0.44%** median absolute area error and **100.52%** acid
area recovery. The corresponding figures for MCR-ALS started from its
own pure-variable estimates at the same rank were **7.14%** and
**210.77%**. The control measures how well each solver refines an
already resolved set of spectra, given the GCMSprime background and
component count. The raw-data results above measure performance with
each method’s data-only initialisation.

#### Covering a full chromatogram

A 10,000-scan chromatogram takes **133 windows** of 150 scans at a
stride of 75, placing the last window flush with the chromatogram end.
At the measured data-only, supplied-rank rates, fitting one injection at
rank eight would take **19 s with R ALS or 60 min with MCR-ALS 2.0**.
Fitting the entire 16-injection batch jointly at rank 15 would take
**2.21 h or 3.14 h**, respectively. These are serial projections from
one acid-containing window. They exclude window reconciliation and
assume the same rank, overlap and convergence time in every window. The
MATLAB projection includes a fresh process per window. Using just its
measured pure-variable initialisation and numerical solve gives **18
min** for one injection and **2.44 h** for the joint batch before I/O
and stitching.

We also timed a complete **10,000 × 550** chromatogram (sample 002)
directly. With rank **100** and the spectrum of the brightest scan in
each of 100 equal scan intervals as a start, **both R ALS and MCR-ALS
2.0 exceeded a 60-second fitting deadline** on this machine. The clock
began with the observed matrix and starting spectra already in memory.
The MATLAB measurement includes startup. [Deadline results and
reproducible
test](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks/inst/benchmarks)

There is a separate algebraic limit to rank selection by SVD. Stacking
16 chromatograms gives a **160,000 × 550** matrix with at most **550**
singular directions. Tauler’s toolbox uses the requested number of
columns of the economy SVD in its PCA reproduction step. Asking its
original `pcarep` for rank 1,000 on a 600 × 550 matrix failed when the
requested index range exceeded 550. The same dimension bound holds on
the full stack. Local elution support and cross-sample matching can
distinguish **1,000 chemical identities** even when the augmented matrix
has at most 550 independent spectral directions. This bound applies
specifically to an SVD-derived count and to this toolbox PCA step. It
places no universal ceiling of 550 on a structured, overcomplete
factorisation. [Recorded toolbox
diagnostic](https://github.com/tomwenseleers/logconNMF/blob/master/NMFbenchmarks/inst/benchmarks/toolbox-pca-rank-limit.txt)

#### Reproduce the window comparisons in R

``` r

remotes::install_github("tomwenseleers/logconNMF", subdir = "NMFbenchmarks",
                        dependencies = TRUE)
library(NMFbenchmarks)
one <- benchmarkNMFWindow(2,    "ALS", rank = "parallel_cor", unimodal = TRUE)
joint <- benchmarkNMFWindow(1:16, "ALS", rank = "parallel_cor", unimodal = TRUE)
one$summary
joint$summary

installNMFtoolbox("MCR-ALS")  # once, with MATLAB installed
benchmarkNMFWindow(2, "MCR-ALS", rank = 8, unimodal = TRUE)$summary
```

To use the authors’ SVD or EFA workflow interactively, export the
observed matrices with
[`writeMCRProject()`](https://rdrr.io/pkg/NMFbenchmarks/man/writeMCRProject.html)
and open the generated script in MATLAB. The companion package also
includes the original flexible PARAFAC2 adapter, the nonnegative CP
control, supplied PSF starts and scripts for the full comparison.
GCMSbenchmark accepts all four methods for user-supplied ANDI-MS files.
[NMFbenchmarks](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks)
·
[GCMSbenchmark](https://github.com/tomwenseleers/GCMSprime/tree/master/GCMSbenchmark)

### Earlier attempts at automatic NMF or NTF best rank recovery

logconNMF estimates the rank from the ion data in two stages. First,
L0glm regresses each chromatogram on shifted copies of the time-varying
PSF. It selects peak positions jointly across ions with a grouped L₀
penalty, solving a sequence of convex, adaptively weighted ridge
subproblems. After alignment, logconNMF alternates updates of the shared
spectra and the sample-specific log-concave profiles. Its active-set
search can drop a weak component, add a residual-supported candidate or
fuse overlapping neighbours. A change is accepted only if it lowers the
generalised information criterion (GIC) on the original ion channels.
The penalty counts the free ion proportions in each shared spectrum and
the degrees of freedom of each detected log-concave profile.
[Rank-selection
objective](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#conditional-count-objective)

Among the published tests of conventional NMF on noisy simulated data
that we reviewed, the largest rank recovered exactly was **150**, which
Squires et al. selected by minimum description length on a 1,000 × 2,000
matrix. [Squires et al., Figs.
1–2](https://doi.org/10.1162/NECO_a_00980)

In chromatographic applications of MCR-ALS, PARAFAC and PARAFAC2,
analysts typically specify candidate ranks and inspect the fitted
spectra, elution profiles and residuals. A common practice is to divide
the chromatogram into windows containing roughly one to ten components.
[Bro & Kiers](https://doi.org/10.1002/cem.801) · [Johnsen et
al.](https://doi.org/10.1016/j.chroma.2017.04.052) · [van Stokkum et
al.](https://doi.org/10.1016/j.chemolab.2008.10.004)

We found no earlier published demonstration of a simultaneous
chromatographic factorisation that selected 1,000 distinct compounds and
verified their identities across all 8,000 occurrences. For example, the
PARAFAC2-based GC–MS workflow PARADISe fits one retention window at a
time. By default it evaluates models with one to eight components per
window, including any components used for the baseline. The user can
raise that upper limit. The rank of **1,000** recovered across the full
batch is **125 times** the default upper rank for a single PARADISe
window. [Johnsen et al.](https://doi.org/10.1016/j.chroma.2017.04.052) ·
[PARADISe protocol,
§12.1](https://doi.org/10.17504/protocols.io.261ge5r3wg47/v1)

### Commercial GC–MS software

The vendor guides reviewed here do not specify a preset objective for
deciding whether a better fit to the original ion counts justifies
another compound, a more complex profile or additional fragment ions.
Users can set peak width, height, area and signal-to-noise thresholds in
AnalyzerPro. In MassHunter, the correlation window affects how many
neighbouring peaks are resolved. These choices can change the peak list.
The nine commercial workflows reviewed have no published result on these
16 chromatograms against which to compare rank recovery, false calls or
area accuracy. [Agilent MassHunter,
p. 27](https://www.agilent.com/cs/library/usermanuals/public/G3335-90243_Unknowns_Analysis_Familiarization-en.pdf#page=27)
· [SpectralWorks
AnalyzerPro](https://spectralworks.com/2016/07/08/using-analyzerpro-in-the-metabolomics-workflow/)

In an independent GC–TOF-MS experiment, Lu et al. found that component
width was the most influential setting for the versions of AnalyzerPro,
ChromaTOF and AMDIS they tested. Some modern products use information
across injections. LECO ChromaTOF Sync, for example, co-processes sample
sets, although its public description leaves the criterion for selecting
the batch compound count unspecified. [LECO ChromaTOF
Sync](https://www.leco.com/instrument/chromatof-sync-data-alignment/) ·
[Lu et al.](https://doi.org/10.1016/j.trac.2007.11.004)

Vendor documentation for the nine workflows reviewed

- [ACD/Labs Spectrus (MS Structure ID
  Suite)](https://www.acdlabs.com/products/spectrus-platform/ms-structure-id-suite/)
- [Agilent MassHunter Unknowns
  Analysis](https://www.agilent.com/cs/library/usermanuals/public/G3335-90243_Unknowns_Analysis_Familiarization-en.pdf#page=27)
- [LECO ChromaTOF / ChromaTOF
  Sync](https://www.leco.com/instrument/chromatof-sync-data-alignment/)
- [Markes / SepSolve ChromSpace
  1D](https://markes.com/separationanalysisdata/data-analysis/chromspace-1d)
- [MsMetrix GC-Analyzer /
  GCxGC-Analyzer](https://www.msmetrix.com/our-products/gc-analyzer/)
- [Shimadzu LabSolutions Insight Explore
  GCMS](https://www.shimadzu.com/an/products/software-informatics/software-option/labsolutions-insight-explore-gcms/features.html)
- [SpectralWorks
  AnalyzerPro](https://spectralworks.com/2016/07/08/using-analyzerpro-in-the-metabolomics-workflow/)
- [Thermo Scientific
  TraceFinder](https://documents.thermofisher.com/TFS-Assets/CMD/Technical-Notes/tn-10624-gc-ms-deconvolution-plugin-tracefinder-tn10624-en.pdf#page=4)
- [Wiley KnowItAll GC Expert / MS
  Expert](https://sciencesolutions.wiley.com/wp-content/uploads/2025/09/07_Training-GC-MS_Process_And_Analysis.pdf)

## 100-sample scalability benchmark

The 100 full chromatograms contained 10,000 scans and 550 channels each.
Every one of the 5,000 distinct simulated compounds occurred in ten
randomly chosen samples. This held the mean density at 500 peaks per
sample (452–539) while reducing the proportion of samples containing
each compound from 50% to 10%. The fitter received the CDFs and an
independent PSF standard. The spectral library, retention-index scoring
key and true profiles were reserved for simulation and validation. It
used 32 initial mass-channel groups, original-ion refinement and
automatic local rank search.

| Quantity | Result |
|:---|---:|
| True / estimated shared rank | 5,000 / 5,003 |
| True compounds with at least one reciprocal detection | 5,000 / 5,000 |
| True positive / false positive / missed occurrences | 50,000 / 1 / 0 |
| Sensitivity / precision | 100% / 99.998% |
| Shark-fin acid occurrences recovered | 500 / 500 |
| Median absolute peak area error, matched peaks (% \[P25, P75\]) | 0.062 \[0.028, 0.119\] |
| Median absolute peak area error, matched acids (% \[P25, P75\]) | 0.066 \[0.027, 0.133\] |
| Original-ion quasi-GIC | 243,809,331.9 |
| Elapsed time per sample / whole batch | 80.15 s / 133.58 min |
| Sampled peak process-tree working set | 8.095 GiB |

The run used 16 logical processors and included PSF calibration, reading
the CDFs, building the dictionary, rank search and native exports. Truth
scoring ran afterwards. The GCMSbenchmark scorer compared every called
spectrum to all 5,000 references in each of the 100 samples and awarded
one credit per reciprocal match within ±30 retention-index units at
cosine ≥0.70. The shared rank counts fitted spectral factors across the
batch. For 4,997 compounds, a single fitted factor accounted for all ten
occurrences. The other three compounds each received two identities
across their ten positive samples (9 + 1, 9 + 1 and 8 + 2). The one
false-positive occurrence was a call for compound 4,886 in sample 29,
where it was absent. [Simulation, code and measured
results](https://github.com/tomwenseleers/GCMSprime/tree/master/benchmarks/rank5000)
