# XRayPolarimetry.jl

Load IXPE Stokes spectra as SpectralFitting `SpectralData` and compose the
polarization models with any compatible SpectralFitting intensity model.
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

Build one native `FittingProblem` for the nine spectra. The helper below lives
in your notebook and is reused in the energy-dependent and custom examples.
It shares the source parameters across all nine spectra and the polarization
parameters across the six Q and U spectra. Each detector has one common
normalization for its triplet. DU1 is fixed at unity to anchor the source
normalization, while DU2 and DU3 each get a free scale.

| Detector | I / Q / U dataset indices | Cross-normalization |
| --- | --- | --- |
| DU1 | 1 / 2 / 3 | Fixed at 1 |
| DU2 | 4 / 5 / 6 | One free scale shared by its triplet |
| DU3 | 7 / 8 / 9 | One free scale shared by its triplet |

```julia
function build_ixpe_problem(spectra, intensity, polarization, polarization_parameters)
    models = map(spectra) do data
        scale = Constant(value=FitParam(1.0; frozen=data.user_data.detector == 1))
        if data.user_data.stokes === :I
            return scale * intensity
        end
        return scale * (polarization(data) * intensity)
    end
    problem = FittingProblem(map(=>, models, spectra)...)

    # :a1 is the PowerLaw component in each of the nine models.
    bindall!(problem, (:a1, :K), (:a1, :a))

    # :m2 is the polarization component. Use DU1 Q as the reference.
    for i in (3, 5, 6, 8, 9), name in polarization_parameters
        bind!(problem, (2, :m2, name) => (i, :m2, name))
    end

    # :m1 is the cross-normalization. Tie Q and U to I within each free detector.
    for i in (4, 7)
        bind!(problem, (i, :m1, :value) => (i + 1, :m1, :value) => (i + 2, :m1, :value))
    end
    return problem
end

# Set the intensity model to the one used in the simulation.
intensity = PowerLaw(K=FitParam(0.1), a=FitParam(2.0))
constant_pol(data) = ConstantPolarization(data; angle=FitParam(20.0; lower_limit=-Inf))
problem = build_ixpe_problem(spectra, intensity, constant_pol, (:fraction, :angle))
result = fit(problem, LevenbergMarquadt(); stat=ChiSquared())
display(result)
```

The Q and U entries report `m2.fraction` and `m2.angle`. Compare the fitted fraction
with the injected value and compare the position angles modulo 180 degrees.
For channel-by-channel checks, `calculate_objective!(result, result.u)` gives the
folded rates and `get_objective(result[5])` gives the observed DU2 Q rates. To evaluate
at the injected values before fitting, construct the models at those values and
use SpectralFitting's configuration and prediction functions.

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
model and bind the parameters you want to share. If you change the intensity
model in the example, update the `bindall!` selectors to match its parameters.

## Plot the Stokes spectra

Install CairoMakie 0.15 in your Julia environment to activate the built-in
plotting extension. Use the `spectra` and `result` from the fit above.

```julia
using XRayPolarimetry, CairoMakie

data_figure = plot_stokes(spectra)
fit_figure = plot_stokes(result; residuals=true)
du2_figure = plot_stokes(result; detectors=(2,))

display(fit_figure)
save("ixpe-stokes-fit.pdf", fit_figure)
```

The figure stacks I, Q, and U in that order with a shared energy axis.
The DU colors stay fixed across panels and detector selections. Data
points use the active detector-channel centers and their supplied errors.
Use `errorbars=false` to hide the error bars. Q and U use linear axes with
zero reference lines.

For a fit, horizontal bin segments show each detector's folded prediction
in its stored units. The segments stop at the original bin edges. Set
`residuals=true` to add a second column with `(data - model) / σ` for each
Stokes component.

### Additional plots with SpectralGrouping

If [SpectralGrouping.jl](https://github.com/sjgunderson/SpectralGrouping.jl)
is installed, pass the same IXPE `SpectralData` and native fit result to
its plotting tools. This gives you wavelength or frequency axes,
configurable layouts, and additional residual views. In the nine-spectrum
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
| `polpow` | `PowerLawPolarization` | `fraction * E^(-fraction_index)`, `angle * E^(-angle_index)` |

`E` is in keV, so `fraction` and `angle` are the values at 1 keV. Angles are in
degrees and `angle_slope` is in degrees per keV. The models evaluate at the
lower edge of each true-energy bin, following the XSPEC reference code.
The energy-dependent fraction is evaluated as written, including values outside
`[0, 1]`. Use a positive model-energy grid for the power law.
[XSPEC pollin](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/node309.html) · [XSPEC polpow](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/node310.html)

Use either model in the same three-detector fit. This example changes the
polarization law and shares its four parameters across all six Q and U spectra.

```julia
params = (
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

Reuse `spectra`, `intensity`, and the notebook helper from the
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
