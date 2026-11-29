# GC/MS deconvolution for single samples

When two compounds elute together, their ion traces overlap and the
spectrum at any one scan contains contributions from both.
[`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
uses the changing ion patterns across scans to estimate a separate
elution profile, mass spectrum and integrated area for each component.
It takes an ANDI-MS `.cdf` file and writes a NIST-compatible `.msp`
library. Set `xlsx_file` to export the quantification table as well.

The fit separates compound profiles from a smooth background. A hard
log-concavity constraint allows the fitted profiles to be asymmetric or
broad. Final spectra retain every original mass channel.

The [single and multichannel deconvolution
tutorial](https://tomwenseleers.github.io/L0glm/articles/deconvolution.html)
introduces selection with a fixed peak shape. Here the peak shapes are
refined as part of the factorization, which is particularly useful for
overloaded or shark-fin-shaped peaks.

## Two experimental chromatograms

The package includes a cuticular-hydrocarbon window with six co-eluting
compounds (`gcmsData1`, 119 scans × 670 mass channels) and a
beer-headspace window with a prominent broad acid peak (`gcmsData2`,
1,764 scans × 518 mass channels). Their row names give retention times
in minutes; column names give nominal m/z. Both examples keep all mass
channels.

``` r

library(L0glm)
library(logconNMF)
library(GCMSprime)
data(gcmsData1)
data(gcmsData2)

out <- file.path(tempdir(), "GCMSprime-examples")
dir.create(out, showWarnings = FALSE)
writeGCMSCDF(gcmsData1, file.path(out, "GCMS_data1.cdf"))
writeGCMSCDF(gcmsData2, file.path(out, "GCMS_data2.cdf"))
```

[`writeGCMSCDF()`](https://tomwenseleers.github.io/GCMSprime/reference/writeGCMSCDF.md)
preserves the intensity matrix, including silent ions, and writes scan
times in seconds for ANDI-MS readers. The same
[`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
call then works with a matrix exported from R or a chromatogram exported
by instrument software:

``` r

fit1 <- gcmsDeco(file.path(out, "GCMS_data1.cdf"),
  file.path(out, "GCMS_data1.msp"), nwindows = 1L, precluster = 7L,
  baseline_df = 1L,
  correlation = "auto", ncores = 8L,
  control = list(initial_relaxed = FALSE, fusion_passes = 0L),
  psf_control = list(kernel_est = convKernel("gaussian", 65L,
    list(sigma = 9)), maxiter = 0L))

fit2 <- gcmsDeco(file.path(out, "GCMS_data2.cdf"),
  file.path(out, "GCMS_data2.msp"), nwindows = 1L, precluster = 32L,
  correlation = "auto", ncores = 8L,
  control = list(initial_relaxed = TRUE, fusion_passes = 0L),
  psf_control = list(kernel_est = convKernel("gaussian", 65L,
    list(sigma = 6)), maxiter = 0L))

fit1$compounds[c("retention_time", "area", "n_ions")]
GIC(fit2)
coef(fit2, normalize = "l1")       # relative intensities in all 518 channels
fit2$seconds                      # elapsed time by stage
```

These short windows use a supplied Gaussian PSF as the initial profile
dictionary. `maxiter=0L` keeps this PSF fixed;
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.html)
then refines the individual compound profiles. For a full chromatogram,
the default `nwindows=10L` with positive `maxiter` estimates a smoothly
varying PSF. An alkane standard can supply its initial calibration
through `alkanes_file="alkanes.cdf"`. The hydrocarbon window uses a
constant background. A sensitivity grid over Gaussian widths and
precluster counts was restricted to six-factor solutions with chemically
plausible apex times; the displayed width of 9 scans and seven
preclusters combines low GIC, accurate apex times, compact profiles and
strong diagnostic-ion enrichment. The longer beer window uses the
automatically chosen low-df cubic spline.

### Estimate the PSF automatically

[`estimatePSF()`](https://tomwenseleers.github.io/logconNMF/reference/estimatePSF.html)
provides one interface for standard calibration and blind sample
estimation. Both bundled matrices include a full alkane TIC in
`attr(Y, "alkanes_TIC")`; its numeric names give retention times in
minutes. The estimator uses this calibration automatically, resamples to
the sample scan interval and refines the PSF on the sample:

``` r

psf <- estimatePSF(gcmsData2, nwindows = 3L)
X <- psf$X                         # sparse scan-by-scan PSF design
psf$width_scans

# A constant PSF, calibration alone, or blind fitting without a standard:
constant <- estimatePSF(gcmsData2, nwindows = 1L)
standard <- estimatePSF(gcmsData2, method = "standard", nwindows = 3L)
blind <- estimatePSF(gcmsData2, standard = NULL, method = "blind",
  nwindows = 3L, precluster = 32L)
```

`precluster=FALSE` uses all ion channels, `1L` uses their total, and
`32L` uses at most 32 size-adjusted groups. The same identity-link noise
models are available as in
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.html),
including negative binomial and Gamma models. The [PSF help
page](https://tomwenseleers.github.io/logconNMF/reference/estimatePSF.html)
describes likelihood fitting, noise scaling and aggregation.

[`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
uses the same estimator. A CDF contains the sample chromatogram; its
accompanying R calibration attribute can be supplied explicitly:

``` r

calibrated <- gcmsDeco(file.path(out, "GCMS_data2.cdf"),
  file.path(out, "GCMS_data2_calibrated.msp"), nwindows = 3L, precluster = 32L,
  psf_control = list(standard = attr(gcmsData2, "alkanes_TIC")))
```

Calibration peaks should reflect the sample’s chromatographic
conditions. The bundled beer calibration has broader peaks than the PSF
used in the plotted comparison, so the table and figures below use the
explicit Gaussian PSFs in `fit1` and `fit2` above. Automatic calibration
is available through the calls in this section.

The table reports one elapsed time per complete CDF-to-MSP fit on the
[benchmark
workstation](https://tomwenseleers.github.io/L0glm/articles/performance.html#reproduce-and-extend),
using a clean optimized source build, grouped PSF initialization and
conditional original-channel updates, eight OpenMP threads and one BLAS
thread. Timings include CDF reading, PSF initialization, factorization,
original-channel completion and MSP export.

| Dataset | Scans | Mass channels | Components | Seconds | Quasi-GIC | Adjusted weighted R² |
|:---|---:|---:|---:|---:|---:|---:|
| `gcmsData1` | 119 | 670 | 6 | 2.37 | 215,547 | 0.98987 |
| `gcmsData2` | 1,764 | 518 | 36 | 31.25 | 1,010,182 | 0.99482 |

Weighted R² uses weights `1/pmax(fitted_mean, 0.1)` and a separate
weighted mean for each mass channel. Its adjustment is conditional on
the fitted profiles, using the positive spectral and background
coefficients as the parameter count.

The pooled quasi-Poisson dispersion estimates are **15.63** and
**783.18**, respectively. Default local restart checks retain the
component sets in both windows. Each profile and spectrum refinement is
checked against the complete original-channel criterion.

The default working-correlation adjustment is estimated from temporal
differences and held fixed during final rank comparisons. Both windows
have an estimated information factor of 1.98. The hydrocarbon fit uses
the criterion-selected sparse start identified by the diagnostic-ion
sensitivity grid. The beer fit uses a relaxed grouped-support refit so
that the broad acid candidate is retained for profile refinement; it
represents the extended acid contribution with one log-concave profile
while retaining all 518 mass channels. The fitted deviance, support
dimensions and penalty are available in
`fit2$model$conditional_objective`.

### Cuticular hydrocarbons

![Grey ion traces, six base-peak-scaled profiles and matching spectra in
consistent component
colours](../reference/figures/gcms-data1-decomposition.png)

Grey ion traces, six base-peak-scaled profiles and matching spectra in
consistent component colours

![Background-corrected ion traces and fitted compounds in
gcmsData1](../reference/figures/gcms-data1-traces.png)

Background-corrected ion traces and fitted compounds in gcmsData1

![Observed, corrected, fitted and Pearson-residual heatmaps for
gcmsData1](../reference/figures/gcms-data1-heatmaps.png)

Observed, corrected, fitted and Pearson-residual heatmaps for gcmsData1

![Elution profiles and mass spectra for
gcmsData1](../reference/figures/gcms-data1-profiles-spectra.png)

Elution profiles and mass spectra for gcmsData1

The profile/spectrum panels show every recovered compound.

Download
[traces](https://tomwenseleers.github.io/GCMSprime/gcms/gcms-data1-traces.pdf),
[heatmaps](https://tomwenseleers.github.io/GCMSprime/gcms/gcms-data1-heatmaps.pdf),
[all profiles and
spectra](https://tomwenseleers.github.io/GCMSprime/gcms/gcms-data1-profiles-spectra.pdf),
[MSP
library](https://tomwenseleers.github.io/GCMSprime/gcms/gcms-data1.msp),
or [Excel
table](https://tomwenseleers.github.io/GCMSprime/gcms/gcms-data1.xlsx).

### Beer volatiles and a broad acid peak

![Background-corrected ion traces and fitted compounds in
gcmsData2](../reference/figures/gcms-data2-traces.png)

Background-corrected ion traces and fitted compounds in gcmsData2

![Observed, corrected, fitted and Pearson-residual heatmaps for
gcmsData2](../reference/figures/gcms-data2-heatmaps.png)

Observed, corrected, fitted and Pearson-residual heatmaps for gcmsData2

![Elution profiles and mass spectra for
gcmsData2](../reference/figures/gcms-data2-profiles-spectra.png)

Elution profiles and mass spectra for gcmsData2

The profile/spectrum preview includes the broadest component and five
other large components, in temporal order. The PDF contains every
recovered component. The broad acid contribution and neighbouring
components are shown on the original ion channels. The final residual
pass can retain additional small components when their likelihood gain
exceeds the compound penalty.

Download
[traces](https://tomwenseleers.github.io/GCMSprime/gcms/gcms-data2-traces.pdf),
[heatmaps](https://tomwenseleers.github.io/GCMSprime/gcms/gcms-data2-heatmaps.pdf),
[all profiles and
spectra](https://tomwenseleers.github.io/GCMSprime/gcms/gcms-data2-profiles-spectra.pdf),
[MSP
library](https://tomwenseleers.github.io/GCMSprime/gcms/gcms-data2.msp),
or [Excel
table](https://tomwenseleers.github.io/GCMSprime/gcms/gcms-data2.xlsx).

## Plot and export the results

``` r

plot(fit1, type = "lines", nrows = 1L,
  minutes_per_panel = diff(range(fit1$time)) + 0.01, labels = TRUE)
plot(fit1, type = "heatmap")
plot(fit1, type = "profiles", nrows = 3L)

plot(fit2, type = "lines", file = file.path(out, "GCMS_data2_traces.pdf"),
  nrows = 1L, minutes_per_panel = diff(range(fit2$time)) + 0.01)
plot(fit2, type = "heatmap", file = file.path(out, "GCMS_data2_heatmaps.pdf"))
plot(fit2, type = "profiles", file = file.path(out, "GCMS_data2_profiles_and_spectra.pdf"),
  nrows = 3L)
```

Grey traces show individual observed ion signals after subtracting the
fitted background. Coloured curves show the fitted compounds, scaled by
their strongest ion; the square-root display makes weak peaks easier to
inspect. The four raster heatmaps show the observations,
background-corrected observations, fitted chromatogram and Pearson
residuals. Red vertical lines mark compound apices. Profile-and-spectrum
panels follow increasing apex retention time; `order="area"` displays
the largest compounds first.

Supply `xlsx_file=file.path(out, "GCMS_data2.xlsx")` when fitting to
also export the compound table and integrated areas. Each spectrum
occupies one unwrapped cell, with fragments ordered by intensity. The
returned object stores the source CDF path rather than a second copy of
the observed chromatogram; plotting reloads the required scans from that
file.

## Fit a supplied PSF design directly

Use
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.html)
when a suitable PSF design and background basis are already available.
This also gives direct control over the background for a short
chromatographic window:

``` r

Y <- gcmsData1
X <- convMatrix(convKernel("gaussian", 65L, list(sigma = 9)), nrow(Y))
B <- matrix(1, nrow(Y), 1L)          # constant background in this short window
nmf <- logconNMF(Y, X = X, background = B,
  family = quasipoisson("identity"), precluster = 7L,
  correlation = "auto", ncores = 8L,
  control = list(initial_relaxed = FALSE, fusion_passes = 0L))
nmf$rank
nmf$H                              # unit-sum, log-concave profiles
coef(nmf)                          # full-channel integrated intensities
GIC(nmf)
```

For `gcmsData2`, a low-dimensional nonnegative spline background can be
constructed with
`splines::bs(as.numeric(rownames(Y)), df=4L, intercept=TRUE)`.
Quasipoisson is useful for instrumental intensities with extra
variation; Poisson, Gaussian, negative binomial and Gamma signal models
are also available. See [the likelihood and shape-constraint
details](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html).

## Understand the method

[GC/MS deconvolution: mathematical
basis](https://tomwenseleers.github.io/GCMSprime/articles/algorithm.md)
explains known and estimated PSFs, compound-dependent profiles, noise,
background and best rank tuning. [logconNMF’s mathematical
article](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html)
gives the objective functions, constraints and pseudocode.

The experimental data are described in [Van Oystaeyen et
al. (2014)](https://doi.org/10.1126/science.1244899) and [Schreurs et
al. (2024)](https://doi.org/10.1038/s41467-024-46346-0).

## Identify the recovered compounds

[Alkane calibration and library
search](https://tomwenseleers.github.io/GCMSprime/articles/library-search.md)
add retention indices, ranked spectral matches and annotations to the
Excel and MSP reports without refitting the chromatogram.
