# XRayPolarimetry.jl implementation and review guide

XRayPolarimetry adds IXPE input handling and polarization models to
SpectralFitting.jl. A fit starts with prepared Stokes PHA files and their
responses. The loader returns native `SpectralData` objects. SpectralFitting
composes and evaluates the models, folds the responses, manages shared
parameters, and returns the fit results.

## Where to start a review

| File | Responsibilities and entry points |
| --- | --- |
| [src/XRayPolarimetry.jl](../src/XRayPolarimetry.jl) | Public exports and package includes |
| [src/data.jl](../src/data.jl) | `load_ixpe`, FITS metadata, response validation, channel alignment, rate preparation, and statistic dispatch |
| [src/models.jl](../src/models.jl) | Native multiplicative models and their `invoke!` methods |
| [src/stokes-tables.jl](../src/stokes-tables.jl) | Shared STOKES FITS loading, interpolation, and rebinning |
| [src/stdisc.jl](../src/stdisc.jl) | Additive disc reflection |
| [src/stokes-geometries.jl](../src/stokes-geometries.jl) | Additive cone, bowl, and torus reflection, torus visibility, and the direct primary |
| [src/fit-problem.jl](../src/fit-problem.jl) | Native IXPE model assignments and parameter bindings |
| [src/plotting.jl](../src/plotting.jl) | IXPE detector selection and native data, error, and prediction extraction |
| [ext/XRayPolarimetryMakieExt.jl](../ext/XRayPolarimetryMakieExt.jl) | Optional rendering of Stokes spectra and residuals |
| [examples/fit_ixpe.jl](../examples/fit_ixpe.jl) | Native model–dataset assignment, parameter ties, and detector cross-normalizations |
| [test/runtests.jl](../test/runtests.jl) | Reference polarization factors, response and variance checks, and synthetic joint parameter recovery |
| [Project.toml](../Project.toml) | Julia and SpectralFitting compatibility and the test target |

## From IXPE files to a fitting dataset

### Load and identify one spectrum

Each call to `load_ixpe` loads one PHA file. `DETNAM` identifies DU1, DU2, or DU3.
`XFLT0001` values `Stokes:0`, `Stokes:1`, and `Stokes:2` map to `:I`, `:Q`, and
`:U`. The resulting `SpectralData` carries the IXPE type tag and the named
tuple `data.user_data` with fields `detector` and `stokes`. Model constructors
that take a dataset read its Stokes tag from this tuple.

Supply unnormalized Stokes spectra from the same extraction and weighting
scheme. In ixpeobssim these are `PHA1`, `PHA1Q`, and `PHA1U`. Supply either
background-free or already background-subtracted spectra with their propagated
errors. The loader accepts an empty `BACKFILE` or `NONE`. [IXPE data analysis guide](https://heasarc.gsfc.nasa.gov/docs/ixpe/analysis/ixpe_quickstart.pdf) · [ixpeobssim spectral products](https://ixpeobssim.readthedocs.io/en/stable/binning.html)

### Resolve and validate responses

| Input | Function in the fit | Loader behavior |
| --- | --- | --- |
| RMF | Redistributes photons from true-energy bins into detector channels | Read through SpectralFitting's OGIP RMF reader |
| ARF | Effective area for Stokes I | Read through the OGIP ancillary reader |
| MRF | Effective area times modulation efficiency for Stokes Q or U | Read through the same OGIP ancillary reader |

Explicit `response` and `ancillary` arguments take precedence. Otherwise the
loader uses the PHA's `RESPFILE` and `ANCRFILE`. It reconstructs long paths
from FITS `CONTINUE` cards before resolving them. It checks the reference relative
to the PHA directory and checks the referenced basename in that directory.
Use explicit paths for CALDB references or simulated files that contain paths
from another machine.

`validate_response_suffixes` rejects an RMF filename ending in `.rsp` and
recognizable ancillary suffixes incompatible with the Stokes component. This
is a filename check. The data producer supplies the matching detector,
observation calibration, and weighting scheme. A renamed response can pass
the suffix check, so keep its provenance when sharing a fit.

`validate_true_energy` checks that the RMF has contiguous, positive-width
true-energy bins and a matrix column for each bin. It compares both arrays
of RMF bin edges to the ancillary edges with `atol=1e-8` and `rtol=1e-6` in
keV and requires finite, nonnegative ancillary values. The MRF already
contains the modulation efficiency, so the response fold applies it once.
[IXPE response conventions](https://ixpeobssim.readthedocs.io/en/stable/xspec.html#modulation-response-files)

### Match detector channels and select bins

The RMF has separate axes for photon energy and detector channels. The
true-energy edges define where the source model is evaluated. The detector
channel IDs and their energy bounds come from `EBOUNDS` and identify the
rows compared with the PHA.

`align_response` preserves PHA row order. When the channel lists differ,
it maps PHA channel IDs to RMF row positions and reindexes the matrix and
channel bounds together. An IXPE channel ID of zero is a file label, so it
must be mapped to a Julia row position before indexing. Duplicate IDs and
missing response channels raise errors. `prepare_spectrum` copies both
detector bounds into the native dataset so each channel keeps its own
interval when the PHA contains gaps.

The default band is 2–8 keV with inclusive cuts on detector channel centers.
The mask also excludes nonzero `QUALITY` and rows whose signal and error
are both zero. A selected row with nonfinite signal, nonpositive error,
or invalid variance raises an error with the channel ID. The loader
retains the native PHA rows and leaves `GROUPING` unapplied. SpectralFitting
uses the mask for the data objective and the corresponding response rows.
The model still evaluates across the true-energy grid, including energies
that can redistribute into the selected detector channels.

### Prepare the objective and its errors

`prepare_spectrum` requires `STAT_ERR` and a finite, positive `AREASCAL`.
For a PHA with `COUNTS`, SpectralFitting's `set_units!` divides both the
signal and its standard error by `EXPOSURE`. The loader checks that exposure
is finite and positive for this conversion. For a `RATE` PHA, the signal
and error already have per-second units. Native `rescale!` then divides
both quantities by `AREASCAL`.

For example, a Q channel with signed value `-8` counts, standard error
`2` counts, exposure `2` s, and `AREASCAL = 2` becomes `-2` counts/s
with standard error `0.5` counts/s and variance `0.25 (counts/s)^2`. A
negative Stokes value can enter the objective with its supplied error.

The IXPE `preferred_units` method for `ChiSquared()` uses the dataset's
stored units. The native fitting configuration can square the prepared
standard errors in those units and fold the model into the same units.
The IXPE tag rejects `Cash()`, since Q and U are signed Stokes measurements.
[Native SpectralFitting folding and unit handling](https://github.com/JuliaAstro/SpectralFitting.jl/blob/9f69d279c0d92bef773e6d90f7d965271192804d/src/datasets/spectraldata.jl)

## From a source model to predicted channel rates

Let `Fᵢ` be the bin-integrated photon flux of the intensity model in
true-energy bin `i`. Let `Pᵢ` and `ψᵢ` be the polarization fraction and
position angle for that bin. Each model assignment provides one Stokes
prediction on that grid.

| Spectrum | Source model value in bin `i` | Ancillary response value `Aᵢ` |
| --- | --- | --- |
| I | `Fᵢ` | ARF |
| Q | `Fᵢ Pᵢ cos(2ψᵢ)` | MRF |
| U | `Fᵢ Pᵢ sin(2ψᵢ)` | MRF |

The cosine and sine use radians internally. Models accept position angle in
degrees and multiply it by `π / 90` to form the double angle. Position angle
repeats every 180 degrees. The model's Q and U projections assume the
Stokes frame established when preparing the spectra.

For any row in the table, write its source value as `Sᵢ`. The native
response calculation predicts the following channel rate for row `j`,
where `Rⱼᵢ` is the RMF matrix.

$$
\widehat{d}_j = \sum_i R_{ji}\,A_i\,S_i.
$$

The ancillary values scale the columns of the redistribution matrix.
The configured objective transformer then uses the selected rows of the
folded matrix. The polarization factors belong on the true-energy side
of the fold. In particular, multiplying a folded I spectrum by a fraction
evaluated at detector channel centers would omit the distinct Q and U
response and the true-energy redistribution.

### Read the built-in model implementations

All three types in `src/models.jl` are subtypes of
`SpectralFitting.AbstractSpectralModel{T, Multiplicative}`. Their
constructors accept a Stokes symbol or read it from an IXPE dataset. For I,
use the underlying intensity model directly.

| Type | Fitted polarization parameters | Evaluation |
| --- | --- | --- |
| `ConstantPolarization` | `fraction`, `angle` | Fill the output with a single Stokes factor |
| `LinearPolarization` | `fraction`, `fraction_slope`, `angle`, `angle_slope` | Evaluate fraction and angle as linear functions pivoted at 1 keV |
| `PowerLawPolarization` | `fraction`, `fraction_index`, `angle`, `angle_index` | Evaluate both laws at `E/E0` with a negative index and a fixed pivot `E0` in keV |

The energy-dependent types read `energy[i]`, the lower edge of model bin
`i`, following the published XSPEC implementations. They return one
factor per bin. Multiplication scales the already integrated photon flux
by that factor, so the result represents the polarization law within
each bin by a single sample. The constructors validate the initial
fraction at the pivot and finite position angle. The forward calculations
preserve the value of the energy-dependent law, including extrapolations
outside the physical fraction range. Review the modeled fraction across
the analysis and response grids when interpreting fits with strong energy
dependence. [HEASARC polarization model source](https://github.com/heasarc/xspec_localmodels/tree/e607495ab08bc8b7b60d41d78e4be1648a028bf8/now_in_release/polmodels)

### Review the additive reflection models

`STDisc`, `STCone`, `STBowl`, and `STTorus` are experimental. Their APIs and
numerical behavior are subject to change as they are validated against XSPEC.

`load_stdisc_tables` reads the three `stdisc` basis tables once. It matches the
Stokes rows using `XFXP0001` through `XFXP0003`, places each triplet at the
`PARAMVAL` coordinates, and checks that the three files share energy and
parameter grids. The `METHOD` column selects linear or logarithmic coordinates
for interpolation. The loaded tables are shared when model instances are
copied or rebuilt with new parameters. [OGIP table format](https://heasarc.gsfc.nasa.gov/docs/heasarc/ofwg/docs/general/ogip_92_009/node3.html)

For each selected component, the evaluator interpolates the spectra for the
unpolarized, vertically polarized, and 45-degree inputs. If their spectra
are $S_0,S_v,S_{45}$, it combines them as
$S_0+q_{\rm inc}(S_v-S_0)+u_{\rm inc}(S_{45}-S_0)$. Here the incident
fractions are $q_{\rm inc}=p\cos(2\chi)$ and $u_{\rm inc}=p\sin(2\chi)$.
The sky position angle rotates the resulting Q and U. Rebinning uses overlap
of the redshifted energy intervals and applies the additive table's time
dilation factor. SpectralFitting applies the additive normalization `K` and
folds the integrated model through the dataset's response.

The cone, bowl, and torus evaluate through the same FITS and interpolation
path. The loader selects the table family from geometry, ionization regime,
illumination, and fixed `beta`. For partially ionized material, `xi0` is an
interpolation coordinate. In neutral and fully ionized tables the evaluator
uses the fixed table reference ionization and applies the regime's flux
conversion to the model output. Slab illumination uses a single precomputed
polarized reflection table. [Author's cone, bowl, and torus sources](https://github.com/jpodgorny?tab=repositories&q=stokes)

The direct primary uses a bin-integrated power law truncated at the source
limits used to normalize its illuminating energy flux. When enabled, it
contributes only if the observer's inclination is below the physical
half-opening angle. The torus uses its visibility table to invert the
inclination curve at the current `rho`. The resulting limiting angle maps
`opening` from the table coordinate to an angle in degrees. The circular
case uses the corresponding one-dimensional inclination curve.
[Reflection fitting and table installation](reflection.md#get-the-model-tables)

The `build_ixpe_problem(spectra, stokes_model)` overload builds one additive
model per IXPE spectrum. It shares free source parameters across Stokes
components and detectors with native `bind!`. The synthetic FITS regression
exercises the table row ordering, the basis mix and sky rotation, partial-bin
integration, redshift, the signed folded objectives, and both torus visibility
branches. Comparing unfolded bin fluxes against an XSPEC run with the same
published tables is the next validation step.

### Review a user-defined model

The [custom polarization example](polarization-models.md#user-defined-polarization-model) defines
`GaussianPolarization` in the user's Julia session. It illustrates the
same SpectralFitting model interface used by the built-in models.

1. The Stokes selector and the fixed center and width precede the fitted
   fields in the struct. SpectralFitting identifies the fit parameters
   from the `FitParam` fields and carries the preceding settings into the
   numerical model.
2. The fit-facing instance stores `FitParam` values with initial values
   and bounds. During evaluation, SpectralFitting rebuilds the same model
   type with numeric parameter values. The `{T}` parameter and
   `invoke!(..., model::GaussianPolarization{<:Number})` allow the evaluator
   to work with numeric values, including autodiff values supplied by the
   optimizer.
3. `Base.copy` preserves the Stokes selector and fixed settings and
   copies the mutable fit parameters when models are composed. Shared
   parameters are then expressed explicitly as bindings in the
   `FittingProblem`.
4. `invoke!` writes a dimensionless factor per true-energy bin. At the
   Gaussian center the interpolated fraction equals `peak`. Far from the
   center it tends toward `baseline`. The interpolation is a convex
   combination of the two fractions, which constrains the entire curve
   when their bounds are enforced by the fitting algorithm.

To fit center and width, declare them as `T` fields after the Stokes
selector and pass `FitParam` values. In the keyword constructor, validate
their initial values through `SF.get_value` and pass the parameter objects
through to the positional constructor. Copy them in `Base.copy`, give
the width a positive lower bound, and tie both fields across Q and U when
they describe the same feature. [SpectralFitting model interface](https://github.com/JuliaAstro/SpectralFitting.jl/blob/9f69d279c0d92bef773e6d90f7d965271192804d/src/abstract-models.jl)

## Joint fitting and result inspection

The [three-detector workflow](ixpe-fitting.md#fit-simulated-data-with-all-three-ixpe-detectors)
assigns nine model–dataset pairs in DU1, DU2, DU3 order, with I, Q, U
within each triplet. I uses `Constant * PowerLaw` and Q and U use
`Constant * (polarization * PowerLaw)`. Each dataset folds its own
model through its assigned response.

| Component | Spectra that contain it | Parameter sharing |
| --- | --- | --- |
| `:a1` intensity | All nine | `K` and `a` tied across all detectors and Stokes components |
| `:m2` polarization | Six Q and U spectra | Shared parameters referenced to DU1 Q |
| `:m1` normalization | All nine | DU1 fixed at unity. DU2 and DU3 each share a free value across their own I, Q, U triplet |

The two power-law parameters, the fraction and angle, and the separate
scales for DU2 and DU3 give the constant-polarization example six free
parameters.

The [command-line script](../examples/fit_ixpe.jl) sorts input files by
detector and Stokes tag and passes them to `build_ixpe_problem`. The
helper preserves the supplied order, checks for a complete triplet per
detector, and anchors the lowest-numbered detector present. It uses native
`bind!` calls for the shared parameters. Use
`SpectralFitting.details(problem)` to inspect the resulting parameter
assignments.
[SpectralFitting parameter bindings](https://juliaastro.org/SpectralFitting/stable/parameters/)

Use `ixpe_model(problem, 2, :Q)` to get the native DU2 Q model by its
dataset metadata. The accessor uses SpectralFitting's parameter binding map
to reconstruct that model with the live `FitParam` objects. Bound parameters
refer to their common source, so edits through any tied model affect the
next evaluation or fit. For example, setting `ixpe_model(problem, 2, :Q).m2.fraction.value`
also changes the effective fraction in the other Q and U spectra if it was
included in the shared polarization parameters.

`ixpe_model(result, 2, :Q)` copies the model and fills it with the fitted
values. `update_ixpe_models!(result)` applies those values in place to the
original problem across all datasets in the joint fit, including the sources
and targets of bindings. Both operations use the result's full free-parameter
vector and a copy of its parameter cache to recover fixed and tied values.
The original fit result can still be evaluated at its fitted vector.

The examples use the native `ChiSquared()` statistic with the prepared
standard errors. For a set of spectra, the objective sums the contributions
over datasets and selected channels. The supplied `STAT_ERR` values
determine the diagonal variances.

$$
\chi^2 = \sum_s\sum_{j\ \mathrm{selected}}\frac{(d_{s,j}-\widehat{d}_{s,j})^2}{\sigma_{s,j}^2}.
$$

I, Q, and U from the same events can have covariance. The examples use
only the marginal errors available in the PHA files. A covariance-aware
fit would need cross-Stokes covariance information and an objective that
evaluates the matched Stokes measurements together.

To inspect the prediction after fitting, the native result exposes the
observed objective, variance, and fit statistic. Use `import SpectralFitting as SF`
and the `result` from the three-detector example in this example.

```julia
predicted = copy.(SF.calculate_objective!(result, result.u))
i = 5  # DU2 Q in the three-detector example
observed = SF.get_objective(result[i])
variance = SF.get_objective_variance(result[i])
chi2_q = sum(abs2.(observed .- predicted[i]) ./ variance)
@assert isapprox(chi2_q, result.stats[i]; rtol=1e-9, atol=1e-12)
```

The copy retains predictions for comparison across calls that reuse
SpectralFitting's output buffers. If the model was evaluated before
fitting, record the free-parameter vector used for the reference so the
comparison can be reproduced.

## Plotting

[The plotting guide](plotting.md#plot-the-stokes-spectra) uses
`plot_stokes` with loaded spectra, a native fitting problem, or a fit
result. The plot data extraction in `src/plotting.jl` uses the IXPE tag and
detector metadata. For a problem, it builds a native `FittingConfig` with
`ChiSquared()` and reads the current free parameters. For a result, it uses
the configuration and fitted vector stored by the fit. Both paths read
the observed objectives and variances from the configuration, and compute
folded predictions for the selected datasets with SpectralFitting. Predictions
are copied so later evaluations can reuse the fitter's buffers.

The Makie extension arranges the detector curves in Stokes order and
links their x axes. It draws signed values on linear axes and uses one
horizontal model segment per active channel, which preserves masked gaps.
The wavelength view converts both bin edges using $\lambda=hc/E$, reverses
their order within each bin, and computes the midpoint in Å. The data,
errors, and predictions keep their original units in either view.
The optional residual column uses the same observed values, model
predictions, and marginal errors as the fit. Construct a new fit result
after changing the masks or units of the fitted datasets.

Makie is a weak dependency. Loading a backend such as CairoMakie activates
the rendering methods. The loaded objects also work with SpectralGrouping's
plotting API when that package is installed. For a combined fit, keep the
original dataset index when selecting one spectrum in SpectralGrouping.

## Tests and collaboration workflow

Install the dependencies as described in the [README](../README.md#installation)
and run the package tests from the checkout.

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
```

| Testset | What to look for in a review |
| --- | --- |
| XSPEC energy-dependent polarization | Reference Q and U factors on a nonuniform grid, including linear extrapolation and composition with an intensity model |
| Native channels and modulation response | Zero-based channel matching with reversed PHA rows, signed rate and squared-error conversion, MRF scaling, and rejection of incompatible inputs |
| SpectralFitting joint fit | Recovery of injected constant polarization from three synthetic spectra through the native fitting and binding interfaces |
| IXPE problem helper | Detector/Stokes lookup in a shuffled joint problem, editing tied parameters, and consistent folded predictions after applying fitted values |

The response and joint-fit tests construct spectral objects in memory.
For a file-format or end-to-end XSPEC comparison, use independently
prepared PHA and calibration files. To make the comparison reproducible,
record the PHA and response files per detector and Stokes
component, the weighting and background treatment, the active channel
IDs, model assignments, parameter values and ties, and package versions.
First compare the folded predictions and per-spectrum statistic at the
same fixed parameter vector. Then compare fitted parameters and residuals
using the same data selections. This order helps locate discrepancies in
channel alignment or response folding before changes in the optimizer can
affect the comparison.
