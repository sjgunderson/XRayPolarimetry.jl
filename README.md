# XRayPolarimetry.jl

Fit IXPE Stokes I, Q, and U spectra together in SpectralFitting.jl.
Combine an intensity model with constant, linear, power-law, or
user-defined polarization. The package also provides experimental
additive models for polarized reflection from a disc, cone, bowl, or torus.

## Installation

Use Julia 1.10 or later and SpectralFitting 0.7.4 or a compatible later
0.7 release. In Julia's package prompt (press `]`), add General and
AstroRegistry if they are absent.
[SpectralFitting 0.7 documentation](https://juliaastro.org/SpectralFitting.jl/v0.7/)

```text
registry add General
registry add https://github.com/astro-group-bristol/AstroRegistry
```

Install the package from GitHub in your analysis environment. Add
CairoMakie 0.15 to render Stokes plots.

```julia
using Pkg

Pkg.add(url="https://github.com/sjgunderson/XRayPolarimetry.jl")
Pkg.add(name="SpectralFitting", version="0.7.4")
Pkg.add(Pkg.PackageSpec(name="CairoMakie", version="0.15"))  # optional plotting
```

To run the bundled example from a checkout, use `julia --project=.` from the
repository root and instantiate the project with `Pkg.instantiate()`.

## Fit one IXPE detector

Start with a prepared I, Q, U PHA triplet with `STAT_ERR`. Use
background-free or already background-subtracted spectra, with one
redistribution-only RMF per response and the matching ARF for I or MRF
for Q and U. The example uses DU1 and shares the same RMF across its
triplet. Supply separate response paths if your products use them.
[IXPE inputs and responses](docs/ixpe-fitting.md#prepare-the-pha-files-and-responses)

```julia
using SpectralFitting, XRayPolarimetry

spectra = [
    load_ixpe("du1_I.pha"; response="du1.rmf", ancillary="du1.arf"),
    load_ixpe("du1_Q.pha"; response="du1.rmf", ancillary="du1.mrf"),
    load_ixpe("du1_U.pha"; response="du1.rmf", ancillary="du1.mrf"),
]

intensity = PowerLaw(K=FitParam(0.1), a=FitParam(2.0))
polarization(data) = ConstantPolarization(data; angle=FitParam(20.0; lower_limit=-Inf))
problem = build_ixpe_problem(spectra, intensity, polarization, (:fraction, :angle))
result = fit(problem, LevenbergMarquadt(); stat=ChiSquared())
```

The builder shares the intensity parameters across all three spectra and
the polarization fraction and angle across Q and U. It keeps the signed
Stokes values and fits them with the supplied Gaussian errors.
To view the fitted parameters for DU1 Q, use `ixpe_model(result, 1, :Q)`.

```julia
using CairoMakie

fig = plot_stokes(result; residuals=true)
display(fig)
```

## Documentation

| What you want to do | Guide |
| --- | --- |
| Prepare spectra, fit all three detectors, or inspect and update the fit | [Fit IXPE spectra](docs/ixpe-fitting.md) |
| Fit an energy-dependent or custom polarization shape | [Polarization models](docs/polarization-models.md) |
| Load external STOKES tables and fit reflection | [Experimental reflection models](docs/reflection.md) |
| Plot Stokes spectra or use SpectralGrouping with a fit | [Plotting](docs/plotting.md) |
| Review response folding, implementation details, or tests | [Developer guide](docs/developer-guide.md) |
