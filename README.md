# XRayPolarimetry.jl

Fit prepared IXPE Stokes I, Q, and U spectra with SpectralFitting.jl. The add-on
uses the native detector channels, a source intensity model, and a shared
constant linear polarization model.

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

Use explicit paths if the simulated headers point at a different CALDB directory.
The same workflow can be run from a notebook.

```julia
using SpectralFitting
using XRayPolarimetry

rmf = "path/to/du1.rmf"
arf = "path/to/du1.arf"
mrf = "path/to/du1.mrf"

observation = load_ixpe([
    IXPEFiles("path/to/du1_I.pha"; rmf, ancillary=arf),
    IXPEFiles("path/to/du1_Q.pha"; rmf, ancillary=mrf),
    IXPEFiles("path/to/du1_U.pha"; rmf, ancillary=mrf),
]; energy=(2.0, 8.0))

# Set the intensity model to the one used in the simulation.
intensity = PowerLaw(K=FitParam(0.1), a=FitParam(2.0))
polarization = ConstantPolarization(fraction=0.1, angle=20.0)

problem = ixpe_problem(observation, intensity, polarization)
result = fit(problem, LevenbergMarquadt(); stat=ChiSquared())

fitted = fitted_polarization(result)
spectra = stokes_predictions(result)
@show fitted sum(result.stats)
```

`fitted.fraction` is a fraction from 0 to 1. `fitted.angle` is in degrees,
wrapped to `[-90, 90)`. Compare the angle with the injected angle modulo
180 degrees. `spectra` contains the native channel IDs, channel-center energies,
observed and fitted rates, errors, and standardized residuals for each detector
and Stokes component. To compare with an injected model at fixed parameters,
initialize the intensity and polarization with the injected values and call
`stokes_predictions(problem)` before fitting.

The band selection uses channel centers. Loading uses the native PHA rows,
skips channels flagged by `QUALITY` and empty rows with zero error, and keeps
signed Q and U values. The fit uses diagonal Gaussian errors from `STAT_ERR`.
Each detector gets a common normalization across its I, Q, and U spectra, with
the lowest-numbered detector fixed at unity.
