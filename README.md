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

## Fit simulated data

Use one prepared PHA triplet per detector, with `DETNAM` set to its IXPE detector
unit and `XFLT0001` set to `Stokes:0`, `Stokes:1`, or `Stokes:2`. For ixpeobssim,
these are the `PHA1`, `PHA1Q`, and `PHA1U` products. Supply the RMF and ARF for I
and the RMF and MRF for each of Q and U, using responses calibrated for the same
weighting scheme as the spectra. This version fits prepared spectra with
`STAT_ERR` and accepts background-free or already background-subtracted data.

If `RESPFILE` and `ANCRFILE` point to local response files, run the example from
the checkout. Append more triplets to fit multiple detector units jointly.

```sh
julia --project=. examples/fit_ixpe.jl path/to/du1_I.pha path/to/du1_Q.pha path/to/du1_U.pha
```

This one-detector notebook example supplies explicit response paths and shows
the model assignments and parameter bindings. The script also ties parameters
across detectors and fits one normalization per detector, anchored to unity
for the lowest-numbered detector.

```julia
using SpectralFitting
using XRayPolarimetry

rmf = "path/to/du1.rmf"
arf = "path/to/du1.arf"
mrf = "path/to/du1.mrf"

dI = load_ixpe("path/to/du1_I.pha"; response=rmf, ancillary=arf)
dQ = load_ixpe("path/to/du1_Q.pha"; response=rmf, ancillary=mrf)
dU = load_ixpe("path/to/du1_U.pha"; response=rmf, ancillary=mrf)

# Set the intensity model to the one used in the simulation.
intensity = PowerLaw(K=FitParam(0.1), a=FitParam(2.0))
mI = intensity
mQ = ConstantPolarization(dQ; angle=FitParam(20.0; lower_limit=-Inf)) * intensity
mU = ConstantPolarization(dU; angle=FitParam(20.0; lower_limit=-Inf)) * intensity

problem = FittingProblem(mI => dI, mQ => dQ, mU => dU)
bind!(problem, (1, :K) => (2, :a1, :K) => (3, :a1, :K))
bind!(problem, (1, :a) => (2, :a1, :a) => (3, :a1, :a))
bind!(problem, (2, :m1, :fraction) => (3, :m1, :fraction))
bind!(problem, (2, :m1, :angle) => (3, :m1, :angle))

result = fit(problem, LevenbergMarquadt(); stat=ChiSquared())
display(result)
```

The Q and U entries report `m1.fraction` and `m1.angle`. Compare the fitted fraction
with the injected value and compare the position angles modulo 180 degrees.
For channel-by-channel checks, `calculate_objective!(result, result.u)` gives the
folded rates and `get_objective(result[2])` gives the observed Q rates. To evaluate
at the injected values before fitting, construct the models at those values and
use SpectralFitting's configuration and prediction functions.

```julia
config = FittingConfig(problem; stat=ChiSquared())
predicted_I, predicted_Q, predicted_U =
    calculate_objective!(config, SpectralFitting.get_value.(config.u0))
```

The band selection uses channel centers. Loading uses the native PHA rows,
skips channels flagged by `QUALITY` and empty rows with zero error, and keeps
signed Q and U values. The fit uses diagonal Gaussian errors from `STAT_ERR`.

Since the loader returns `SpectralData`, the same `FittingProblem` can also accept
intensity spectra from other instruments. Assign each dataset its own native
model and bind the parameters you want to share.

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

Use either model in the same joint fit. This example replaces the constant
projections in the one-detector example above.

```julia
params = (
    fraction=FitParam(0.2; upper_limit=1.0),
    fraction_index=FitParam(0.4; lower_limit=-Inf),
    angle=FitParam(30.0; lower_limit=-Inf),
    angle_index=FitParam(0.1; lower_limit=-Inf),
)
mQ = PowerLawPolarization(dQ; params...) * intensity
mU = PowerLawPolarization(dU; params...) * intensity
problem = FittingProblem(intensity => dI, mQ => dQ, mU => dU)
bind!(problem, (1, :K) => (2, :a1, :K) => (3, :a1, :K))
bind!(problem, (1, :a) => (2, :a1, :a) => (3, :a1, :a))
for name in (:fraction, :fraction_index, :angle, :angle_index)
    bind!(problem, (2, :m1, name) => (3, :m1, name))
end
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

Reuse `dI`, `dQ`, `dU`, and the `PowerLaw` intensity model from the
[one-detector workflow](#fit-simulated-data). The Q and U projections share
three fitted parameters through the native bindings.

```julia
mQ = GaussianPolarization(dQ.user_data.stokes) * intensity
mU = GaussianPolarization(dU.user_data.stokes) * intensity
problem = SF.FittingProblem(intensity => dI, mQ => dQ, mU => dU)
for name in (:K, :a)
    SF.bind!(problem, (1, name) => (2, :a1, name) => (3, :a1, name))
end
for name in (:baseline, :peak, :angle)
    SF.bind!(problem, (2, :m1, name) => (3, :m1, name))
end
result = SF.fit(problem, SF.LevenbergMarquadt(); stat=SF.ChiSquared())
display(result)
```

The Q and U fits use their attached MRFs through SpectralFitting's usual
response folding. I uses the intensity model and its ARF.
