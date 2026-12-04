# XRayPolarimetry.jl

Load IXPE Stokes spectra as SpectralFitting `SpectralData`. Compose the
multiplicative polarization models with a compatible intensity model, or fit
additive Stokes spectra from disc, cone, bowl, or torus reflection.
Use SpectralFitting to assign models, bind parameters, fit, and inspect results.

See the [implementation and review guide](docs/developer-guide.md) for the data
flow, response and statistic conventions, extension points, and regression tests.

## Installation

Clone this repository. From the checkout, instantiate the project in Julia.

```julia
using Pkg
Pkg.activate(".")
Pkg.Registry.add(Pkg.RegistrySpec(url="https://github.com/astro-group-bristol/AstroRegistry"))
Pkg.instantiate()
```

The registry setup is only needed once per Julia depot.

## Fit simulated data with all three IXPE detectors

Use one prepared PHA triplet for each of DU1, DU2, and DU3. Set `DETNAM` to its
IXPE detector unit and `XFLT0001` to `Stokes:0`, `Stokes:1`, or `Stokes:2`.
For ixpeobssim, these are the `PHA1`, `PHA1Q`, and `PHA1U` products. Supply the RMF and ARF for I
and the RMF and MRF for each of Q and U, using responses calibrated for the same
weighting scheme as the spectra. This version fits prepared spectra with
`STAT_ERR` and accepts background-free or already background-subtracted data.

If `RESPFILE` and `ANCRFILE` point to local response files, run the example from
the checkout with all nine PHA files.

```sh
julia --project=. examples/fit_ixpe.jl \
    path/to/du1_I.pha path/to/du1_Q.pha path/to/du1_U.pha \
    path/to/du2_I.pha path/to/du2_Q.pha path/to/du2_U.pha \
    path/to/du3_I.pha path/to/du3_Q.pha path/to/du3_U.pha
```

In a notebook, you can supply explicit response paths. Here each detector
uses its own RMF, with an ARF for I and an MRF shared by Q and U. If your Q
and U files use different responses, pass the matching paths to each
`load_ixpe` call.

```julia
using SpectralFitting
using XRayPolarimetry

detector_files = (
    (I="path/to/du1_I.pha", Q="path/to/du1_Q.pha", U="path/to/du1_U.pha",
     rmf="path/to/du1.rmf", arf="path/to/du1.arf", mrf="path/to/du1.mrf"),
    (I="path/to/du2_I.pha", Q="path/to/du2_Q.pha", U="path/to/du2_U.pha",
     rmf="path/to/du2.rmf", arf="path/to/du2.arf", mrf="path/to/du2.mrf"),
    (I="path/to/du3_I.pha", Q="path/to/du3_Q.pha", U="path/to/du3_U.pha",
     rmf="path/to/du3.rmf", arf="path/to/du3.arf", mrf="path/to/du3.mrf"),
)

spectra = [
    load_ixpe(getproperty(files, stokes);
        response=files.rmf, ancillary=stokes === :I ? files.arf : files.mrf)
    for files in detector_files for stokes in (:I, :Q, :U)
]
expected = [(du, stokes) for du in 1:3 for stokes in (:I, :Q, :U)]
@assert [(d.user_data.detector, d.user_data.stokes) for d in spectra] == expected
```

Pass the spectra to `build_ixpe_problem` to create a native
`FittingProblem`. The helper shares the free source parameters across all
nine spectra and the named free polarization parameters across the six
Q and U spectra. Each detector has one normalization for its triplet.
DU1 is fixed at unity to anchor the source normalization, while DU2 and
DU3 each get a free scale.

| Detector | I / Q / U dataset indices | Cross-normalization |
| --- | --- | --- |
| DU1 | 1 / 2 / 3 | Fixed at 1 |
| DU2 | 4 / 5 / 6 | One free scale shared by its triplet |
| DU3 | 7 / 8 / 9 | One free scale shared by its triplet |

```julia
# Set the intensity model to the one used in the simulation.
intensity = PowerLaw(K=FitParam(0.1), a=FitParam(2.0))
constant_pol(data) = ConstantPolarization(data; angle=FitParam(20.0; lower_limit=-Inf))
problem = build_ixpe_problem(spectra, intensity, constant_pol, (:fraction, :angle))
```

### Inspect, edit, and fit the models

Use `ixpe_model` with a detector number and `:I`, `:Q`, or `:U`, regardless of
the order of `spectra`. In the power-law intensity example, `m1` is the
detector normalization, `m2` is the Q or U polarization component, and `a1`
is the intensity power law. Edits to a tied parameter through any detector
or Stokes component are shared throughout the problem.

```julia
q2 = ixpe_model(problem, 2, :Q)
display(q2)
q2.m2.fraction.value = 0.18
q2.m2.angle.value = 25.0  # degrees
q2.a1.a.value = 2.1

result = fit(problem, LevenbergMarquadt(); stat=ChiSquared())
display(result)
display(ixpe_model(result, 2, :Q))  # independent model with fitted values
```

Apply the fit to the original problem to use the best fit as the starting
point for subsequent edits or a refit. The `q2` object above sees the updated
values because it shares the problem's parameters.

```julia
update_ixpe_models!(result)
display(q2)
```

Compare the fitted fraction with the injected value and the position angles
modulo 180 degrees. For channel-by-channel checks, `calculate_objective!(result,
result.u)` gives folded rates and `get_objective(result[5])` gives the observed
DU2 Q rates. To get predictions at the problem's current values, use the native
SpectralFitting configuration.

```julia
config = FittingConfig(problem; stat=ChiSquared())
predicted = calculate_objective!(config, SpectralFitting.get_value.(config.u0))
predicted_du2_Q = predicted[5]
```

The band selection uses channel centers. Loading uses the native PHA rows,
skips channels flagged by `QUALITY` and empty rows with zero error, and keeps
signed Q and U values. The fit uses diagonal Gaussian errors from `STAT_ERR`.

Since the loader returns `SpectralData`, the same `FittingProblem` can also accept
intensity spectra from other instruments. Assign each dataset its own native
model and bind the parameters you want to share through the SpectralFitting
interface.

## Plot the Stokes spectra

Install CairoMakie 0.15 in your Julia environment to activate the built-in
plotting extension. Use the `spectra`, `problem`, and `result` from above.

```julia
using XRayPolarimetry, CairoMakie

data_figure = plot_stokes(spectra)
current_figure = plot_stokes(problem)  # current values, before or after fitting
fit_figure = plot_stokes(result; residuals=true)
du2_qu = plot_stokes(result; detectors=2, stokes=(:Q, :U), residuals=true)
q_all_detectors = plot_stokes(result; stokes=:Q, xaxis=:wavelength)

display(fit_figure)
save("ixpe-stokes-fit.pdf", fit_figure)
```

By default, the figure stacks I, Q, and U with all available detectors on a
shared energy axis. The DU colors stay fixed across figures and panels. Data
points use the active detector-channel centers and their supplied errors. Use
`errorbars=false` to hide the error bars. Q and U use linear axes with zero
reference lines. `xaxis=:wavelength` converts the horizontal channel coordinates
to Å and keeps the ordinate units of the data.

For a problem or fit result, horizontal bin segments show each detector's
folded prediction. The segments stop at the active bin edges and preserve
gaps between channels. Set `residuals=true` to add a second column with
`(data - model) / σ`. After editing a parameter via `ixpe_model(problem, ...)`,
call `plot_stokes(problem)` again to draw the edited model. Use
`plot_stokes(result)` to revisit the fitted prediction.

### Additional plots with SpectralGrouping

If [SpectralGrouping.jl](https://github.com/sjgunderson/SpectralGrouping.jl)
is installed, pass the same IXPE `SpectralData` and native fit result to
its plotting tools. This gives you frequency axes, configurable layouts,
and additional residual views. In the nine-spectrum
workflow, indices `2`, `5`, and `8` are Q from DU1, DU2, and DU3.

```julia
using SpectralGrouping, CairoMakie

q_overlay = SpectralGrouping.plot_data(
    spectra[[2, 5, 8]];
    xaxis=:wavelength, normalization=:rate, combine=:none, legend=true,
)
du2_q = SpectralGrouping.plot_fit(
    result;
    index=5, xaxis=:wavelength, normalization=:rate, res=1, residual_stat=:chi2,
)
du1_i_unfolded = SpectralGrouping.plot_unfold(result; index=1, xaxis=:energy)

display(q_overlay.figure)
display(du2_q.figure)
```

`res=1` shows standardized residuals for the selected fit slice. Use
`SpectralGrouping.plot_curves` with the same analysis options to access
the numerical curves without a graphics backend. Keep each overlay or
combination within one Stokes component. Use `plot_unfold` on I for the
intensity flux view and the Gaussian `residual_stat=:chi2` for the signed
Q and U fit residuals. [SpectralGrouping plotting guide](https://github.com/sjgunderson/SpectralGrouping.jl/blob/main/docs/plotting.md)

## Energy-dependent polarization

| XSPEC model | Julia model | Polarization fraction and angle |
| --- | --- | --- |
| `pollin` | `LinearPolarization` | `fraction + (E - 1) * fraction_slope`, `angle + (E - 1) * angle_slope` |
| `polpow` | `PowerLawPolarization` | `fraction * (E/E0)^(-fraction_index)`, `angle * (E/E0)^(-angle_index)` |

`E` and the fixed power-law pivot `E0` are in keV. The fraction and angle are
defined at `E0` for `PowerLawPolarization` and at 1 keV for `LinearPolarization`.
The power-law pivot defaults to 1 keV to match XSPEC. Angles are in degrees
and `angle_slope` is in degrees per keV. The models evaluate at the
lower edge of each true-energy bin, following the XSPEC reference code.
The energy-dependent fraction is evaluated as written, including values outside
`[0, 1]`. Use a positive model-energy grid for the power law.
[XSPEC pollin](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/node309.html) · [XSPEC polpow](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/node310.html)

Use either model in the same three-detector fit. This example changes the
polarization law and shares its four parameters across all six Q and U spectra.

```julia
params = (
    E0=4.0,
    fraction=FitParam(0.2; upper_limit=1.0),
    fraction_index=FitParam(0.4; lower_limit=-Inf),
    angle=FitParam(30.0; lower_limit=-Inf),
    angle_index=FitParam(0.1; lower_limit=-Inf),
)
power_pol(data) = PowerLawPolarization(data; params...)
problem = build_ixpe_problem(
    spectra, intensity, power_pol, (:fraction, :fraction_index, :angle, :angle_index),
)
result = fit(problem, LevenbergMarquadt(); stat=ChiSquared())
```

For `LinearPolarization`, use `fraction_slope` and `angle_slope` in the model
keywords and the bindings. Either constructor also accepts `:Q` or `:U` in
place of an IXPE dataset.

For power-law polarization with one fitted angle at all energies, set
`angle_index=FitParam(0.0; frozen=true)` and pass
`(:fraction, :fraction_index, :angle)` to `build_ixpe_problem`.
Using a pivot within the fitted band makes the fraction easier to interpret.
To move an existing fit from `E0` to `new_E0`, multiply `fraction` by
`(new_E0/E0)^(-fraction_index)` and apply the corresponding conversion to `angle`.

## Fit polarized disc reflection with `stdisc`

**The disc, cone, bowl, and torus reflection models are experimental. Their
APIs and numerical behavior are subject to change as they are validated against XSPEC.**

`STDisc` is an additive model for distant, nearly neutral disc reflection. It
uses three external FITS tables. Install them with HEASARC's `ftgetmodeldata`
or use the author's archive and extract it into a directory of your choice.
[HEASARC spectral model file installation instructions](https://heasarc.gsfc.nasa.gov/docs/software/xspec/modeldata.html) ·
[Author's `stdisc` table archive](https://doi.org/10.6084/m9.figshare.23576508)

The directory must contain the three polarization basis tables.

- `stokes-neutral-iso-UNPOL-disc.fits`
- `stokes-neutral-iso-VRPOL-disc.fits`
- `stokes-neutral-iso-45DEG-disc.fits`

Pass the directory explicitly. `load_stdisc_tables()` also checks the
`MDATADIR` environment variable and the standard model-data directory of an
initialized HEASoft installation. Load the tables once and use the same object
for all nine spectra from the [three-detector example](#fit-simulated-data-with-all-three-ixpe-detectors).

```julia
tables = load_stdisc_tables("/path/to/modelData")
disc(data) = STDisc(tables, data;
    K=FitParam(1.0),
    polarization_fraction=FitParam(0.1; upper_limit=1.0),
)
problem = build_ixpe_problem(spectra, disc)
result = fit(problem, LevenbergMarquadt(); stat=ChiSquared())
display(result)
```

The model selects I, Q, or U from each spectrum's metadata. The fit shares the
disc parameters across all detectors and keeps one cross-normalization per
detector triplet, with DU1 fixed at unity. The polarization fraction and angle
in `STDisc` refer to the illuminating source. Record the table versions or file
checksums when comparing the fit across installations. [XSPEC `stdisc` reference](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/node271.html)

## Fit cone, bowl, or torus reflection

Each geometry has its own published STOKES tables. Use HEASARC's model-data
installation instructions or extract the appropriate author's archive. Pass
the HEASoft model-data directory or the root of the extracted archive. Files
can sit directly in that directory or in its `tables/` subdirectory. Calling a
loader without a path checks `MDATADIR` and the standard HEASoft model-data
directory. [HEASARC spectral model file installation instructions](https://heasarc.gsfc.nasa.gov/docs/software/xspec/modeldata.html)

| XSPEC model | Julia loader and model | Author's archive |
| --- | --- | --- |
| `stcone` | `load_stcone_tables` and `STCone` | [Cone](https://doi.org/10.6084/m9.figshare.32287641) |
| `stbowl` | `load_stbowl_tables` and `STBowl` | [Bowl](https://doi.org/10.6084/m9.figshare.32287653) |
| `sttorus` | `load_sttorus_tables` and `STTorus` | [Torus](https://doi.org/10.6084/m9.figshare.32287626) and [visibility files](https://github.com/jpodgorny/stokes_torus#required-files) |

The loaders default to neutral, isotropically illuminated tables. The default
cone files are `stokes-n-iso-UNPOL-cone.fits`, `stokes-n-iso-VRPOL-cone.fits`,
and `stokes-n-iso-45DEG-cone.fits`. Replace `cone` in these filenames with
`bowl`, `torus`, or `ctorus` for the other geometries. The torus additionally
requires `visibility_line.txt` for `shape=:elliptical` (the default) or
`visibility_line_c.txt` for `shape=:circular`.

Select different tables using the loader keywords. `ionization=:partial`
uses the files with `stokes-xi-` and `-beta2.fits` by default. Set `beta` to
`-2`, `2`, or `6` to select a fixed ionization profile. `ionization=:fully_ionized`
uses `stokes-i-` files. `illumination=:slab` uses the corresponding `slab` table
in place of the three isotropic basis tables. A missing-file error lists the
exact files for the selected options.

For a cone fit, use the nine prepared spectra from the same three-detector
example. The factory reads each dataset's Stokes component and the fitter
ties the common parameters and detector scales.

```julia
tables = load_stcone_tables("/path/to/modelData"; ionization=:partial, beta=2)
cone(data) = STCone(tables, data;
    opening=FitParam(60.0; lower_limit=5.0, upper_limit=89.0),
    polarization_fraction=FitParam(0.1; upper_limit=1.0),
    include_primary=true,
)
problem = build_ixpe_problem(spectra, cone)
result = fit(problem, LevenbergMarquadt(); stat=ChiSquared())
```

`opening` is the half-opening angle in degrees for cone and bowl models. For
`STTorus`, it is the XSPEC `trTheta` coordinate in `[0, 1]`. `rho` corresponds
to XSPEC `rhorhoin` and is fixed at `-1` for a circular torus. `xi0` must
belong to the loaded table regime. Use `xi0 ≥ 5`
for partial ionization, `0 < xi0 < 5` for neutral, and `xi0 < 0` for fully ionized.
For the last two regimes it is fixed by default because it scales the same flux
as `K`. `include_primary` adds the direct continuum when the line of sight is
unobscured. [XSPEC cone](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/node270.html) ·
[XSPEC bowl](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/node269.html) ·
[XSPEC torus](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/node272.html)

## User-defined polarization model

This example fits a Gaussian feature in the polarization fraction. `baseline`
is the fraction far from the feature and `peak` is the fraction at its center.
If `peak < baseline`, the feature is a dip. Both fractions have bounds of
`[0, 1]`, which also bounds the interpolated fraction. The center and Gaussian
standard deviation are fixed settings in keV. The position angle is constant
and fitted in degrees.

```julia
import SpectralFitting as SF

struct GaussianPolarization{T} <: SF.AbstractSpectralModel{T, SF.Multiplicative}
    stokes::Symbol
    center::Float64
    sigma::Float64
    baseline::T
    peak::T
    angle::T
end

function GaussianPolarization(
    stokes::Symbol;
    center=4.0,
    sigma=0.35,
    baseline=SF.FitParam(0.08; lower_limit=0.0, upper_limit=1.0),
    peak=SF.FitParam(0.24; lower_limit=0.0, upper_limit=1.0),
    angle=SF.FitParam(25.0; lower_limit=-Inf),
)
    stokes in (:Q, :U) || throw(ArgumentError("Choose :Q or :U."))
    isfinite(center) && center > 0 || throw(ArgumentError("center must be positive and finite."))
    isfinite(sigma) && sigma > 0 || throw(ArgumentError("sigma must be positive and finite."))
    return GaussianPolarization(stokes, Float64(center), Float64(sigma), baseline, peak, angle)
end

Base.copy(m::GaussianPolarization) = GaussianPolarization(
    m.stokes, m.center, m.sigma, copy(m.baseline), copy(m.peak), copy(m.angle),
)

function SF.invoke!(out, edges, m::GaussianPolarization{<:Number})
    phase = m.angle * (π / 90)
    projection = m.stokes === :Q ? cos(phase) : sin(phase)
    for i in eachindex(out)
        offset = (edges[i] - m.center) / m.sigma
        weight = exp(-0.5 * offset^2)
        fraction = (1 - weight) * m.baseline + weight * m.peak
        out[i] = fraction * projection
    end
    return out
end
```

`invoke!` writes one dimensionless factor per true-energy bin, evaluated at the
lower edge as in the built-in energy-dependent models. Check the projection at
the feature center before supplying PHA files. At zero degrees the factor is
`0.24` for Q and zero for U.

```julia
edges = [3.5, 4.0, 4.5]
q = SF.invokemodel(edges, GaussianPolarization(:Q; angle=SF.FitParam(0.0)))
u = SF.invokemodel(edges, GaussianPolarization(:U; angle=SF.FitParam(0.0)))
@assert q[2] ≈ 0.24
@assert all(iszero, u)
```

Reuse `spectra` and `intensity` from the
[three-detector workflow](#fit-simulated-data-with-all-three-ixpe-detectors).
The Q and U projections share the Gaussian model's three fitted parameters
across all detectors.

```julia
gaussian_pol(data) = GaussianPolarization(data.user_data.stokes)
problem = build_ixpe_problem(spectra, intensity, gaussian_pol, (:baseline, :peak, :angle))
result = SF.fit(problem, SF.LevenbergMarquadt(); stat=SF.ChiSquared())
display(result)
```

The Q and U fits use their attached MRFs through SpectralFitting's usual
response folding. I uses the intensity model and its ARF.
