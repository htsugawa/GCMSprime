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

GNPS/MSHub estimated 1,414 shared components, 41.4% above the generating
rank. The other five workflows report per-sample peaks or aligned
feature groups. A dash indicates that the workflow reports no common
factorisation rank.

| Workflow | Seconds/sample | Estimated rank (true 1,000) | TP (sensitivity) | FP | FN | Acid TP / 80 |
|----|---:|---:|---:|---:|---:|---:|
| GCMSprime | 29.03 | **1,000 (exact)** | 8,000 (100%) | 0 | 0 | 80 / 80 |
| MS-DIAL | 16.02 | — | 7,728 (96.6%) | 11,685 | 272 | 73 / 80 |
| mzmine GC-EI | 6.92 | — | 4,202 (52.5%) | 185 | 3,798 | 29 / 80 |
| eRah | 25.94 | — | 7,172 (89.7%) | 5,615 | 828 | 70 / 80 |
| AMDIS | 28.99 | — | 7,878 (98.5%) | 9,122 | 122 | 80 / 80 |
| xcms + CAMERA | 4.22 | — | 7,261 (90.8%) | 890 | 739 | 31 / 80 |
| MSHub | 15.05 | 1,414 | 7,179 (89.7%) | 12,184 | 821 | 50 / 80 |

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
outside the timed comparison. One run per program gives a descriptive
timing for these files and this machine.

[![Time per sample, sensitivity and precision for all seven
workflows](../reference/figures/simulated-16-performance.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-performance.png)

### Timing boundaries

| Workflow | Native analysis (s/sample) | Input conversion or staging (s/sample) | Through result extraction (s/sample) |
|----|---:|---:|---:|
| GCMSprime | 29.03 | — | 29.51 |
| MS-DIAL | 12.26 | 3.76 | 17.40 |
| mzmine GC-EI | 3.51 | 3.41 | 6.93 |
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

| Workflow | Area adjusted R² | Median spectral cosine | Mean ion-support F1 | Median profile cosine |
|----|---:|---:|---:|---:|
| GCMSprime | 0.999982 | 0.9999995 | 0.995 | 0.999994 |
| MS-DIAL | 0.700129 | 0.9925397 | 0.901 | 0.996864 |
| mzmine GC-EI | 0.966560 | 0.9975148 | 0.874 | — |
| eRah | 0.853212 | 0.9957392 | 0.794 | 0.001678 |
| AMDIS | 0.499773 | 0.9972175 | 0.894 | 0.970942 |
| xcms + CAMERA | 0.951953 | 0.9807221 | 0.604 | 0.971638 |
| MSHub | 0.305059 | 0.9857457 | 0.913 | — |

Among GCMSprime’s 8,000 matched occurrences, the median absolute
relative area error was **0.095%** and ordinary adjusted R² on the log₁₀
scale was **0.999982**. The area panels use ordinary least-squares
regression with pointwise 95% prediction intervals. Square axes span 7.5
to 10.5 on both log₁₀ scales. The fits include every positive matched
pair, including observations outside the displayed limits. The dashed
diagonal marks exact area recovery.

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

Each entry counts correctly identified occurrences out of eight for one
acid. The downloadable per-compound table also gives the median
estimated-to-true area ratio and mean matched profile cosine where a
profile is available.

| Acid ID | GCMSprime | MS-DIAL | mzmine | eRah | AMDIS | xcms+CAMERA | MSHub |
|---------|----------:|--------:|-------:|-----:|------:|------------:|------:|
| 250     |         8 |       7 |      5 |    5 |     8 |           3 |     8 |
| 311     |         8 |       7 |      3 |    7 |     8 |           6 |     4 |
| 372     |         8 |       8 |      6 |    6 |     8 |           1 |     8 |
| 433     |         8 |       7 |      4 |    8 |     8 |           2 |     8 |
| 494     |         8 |       7 |      4 |    7 |     8 |           3 |     0 |
| 556     |         8 |       7 |      7 |    8 |     8 |           5 |     8 |
| 617     |         8 |       8 |      0 |    8 |     8 |           2 |     6 |
| 678     |         8 |       8 |      0 |    8 |     8 |           7 |     0 |
| 739     |         8 |       7 |      0 |    7 |     8 |           2 |     8 |
| 800     |         8 |       7 |      0 |    6 |     8 |           0 |     0 |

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
methods <- c("GCMSprime", "MS-DIAL", "mzmine", "MSHub", "AMDIS", "xcms+CAMERA", "eRah")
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
areas. Even the closest alternatives on individual measures behaved
differently. AMDIS detected 98.5% of peaks and called 9,122 extra peaks.
The next-highest area adjusted R², 0.966560 for mzmine GC-EI, was
calculated on its 4,202 matched peaks.

GNPS/MSHub was the only other tested workflow to return a batch
component count. It estimated **1,414 components**, a **41.4%
overestimate**. Of those, 342 had no correctly matched occurrence. At
the level of individual samples it made **12,184 false-positive calls**
and missed 821 true occurrences. The five per-sample workflows produced
peak lists or aligned features without estimating a common factorisation
rank. Their sensitivity ranged from **52.5% to 98.5%**, and each made
between **185 and 11,685 false-positive calls**. The published settings
and reciprocal-match rule apply to all counts below. [Benchmark design
and scoring](#simulation-and-scoring) · [Factor
assignments](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/factor-matches.csv)

| Workflow | Which choices affect peak recovery? | Result on the 16 chromatograms |
|:---|:---|:---|
| **MS-DIAL** | Model peaks are detected within each chromatogram before alignment. Smoothing, peak-detection thresholds and the deconvolution window affect which weak or overlapping components yield spectra. [MS-DIAL GC–MS tutorial](https://github.com/systemsomicslab/mtbinfo.github.io/blob/master/MS-DIAL/tutorial.md) | 96.6% sensitivity and 11,685 false-positive calls. |
| **mzmine GC-EI** | Groups previously detected ion peaks by retention time and shape. The grouping tolerances and minimum ion count affect which components reach the peak list. [GC-EI module](https://mzmine.github.io/mzmine_documentation/latest/module_docs/featdet_spectraldeconvolutiongc/spectraldeconvolutiongc.html) | The fewest false-positive calls among the alternatives (185) and the most missed peaks (3,798). |
| **eRah** | Filters and resolves each sample before aligning compounds. Minimum peak width and detection thresholds influence which local spectra survive deconvolution. [eRah manual](https://cran.r-project.org/web/packages/erah/vignettes/erah-manual.html) | Missed 828 true occurrences and made 5,615 false-positive calls. |
| **AMDIS** | Representative ion traces supply the model peak shapes. Component width, resolution, sensitivity and shape settings affect splitting in crowded intervals. [NIST user guide](https://chemdata.nist.gov/mass-spc/amdis/docs/amdis.pdf) | Closest to GCMSprime on sensitivity (98.5%), with 122 missed occurrences and 9,122 false-positive calls. |
| **xcms + CAMERA** | The matched filter detects individual ion peaks with a specified width and signal-to-noise cutoff. CAMERA then groups detected ions into pseudospectra. Peak detection errors can therefore propagate into spectral grouping. [CAMERA](https://doi.org/10.1021/ac202450g) | Missed 739 occurrences and made 890 false-positive calls. |
| **GNPS/MSHub** | NMF separates compounds using aligned peak integrals across samples. Integration discards the scan-by-scan shapes that can help distinguish co-eluting compounds. [Aksenov et al.](https://doi.org/10.1038/s41587-020-0700-3) · [GNPS workflow](https://ccms-ucsd.github.io/GNPSDocumentation/gc-ms-deconvolution/) | Estimated 414 more batch components than the true 1,000. Sample-level sensitivity was 89.7%. |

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
| Median absolute relative area error, matched peaks / matched acids | 0.062% / 0.066% |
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
