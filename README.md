# XRayPolarimetry.jl

Load IXPE Stokes spectra as SpectralFitting `SpectralData` and compose the
polarization models with any compatible SpectralFitting intensity model.
Use SpectralFitting to assign models, bind parameters, fit, and inspect results.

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
