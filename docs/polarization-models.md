# Polarization models

The multiplicative polarization models turn an intensity spectrum into
its Q or U component before response folding. If `p(E)` is the polarization
fraction and `ψ(E)` the angle, the factors are `p(E) cos(2ψ(E))` for Q and
`p(E) sin(2ψ(E))` for U. The I model is the intensity spectrum. Supply
`:Q`, `:U`, or an IXPE dataset to a polarization constructor. The dataset's
Stokes tag selects the projection.

## Choose a polarization law

| Model | Fraction | Angle | Reference energy |
| --- | --- | --- | --- |
| `ConstantPolarization` | `fraction` | `angle` | Independent of energy |
| `LinearPolarization` (XSPEC `pollin`) | `fraction + (E - 1) * fraction_slope` | `angle + (E - 1) * angle_slope` | 1 keV |
| `PowerLawPolarization` (XSPEC `polpow`) | `fraction * (E/E0)^(-fraction_index)` | `angle * (E/E0)^(-angle_index)` | `E0` in keV, default 1 keV |

Use fractions from zero to one and angles in degrees, modulo 180°.
For the linear law, the slopes are in fraction per keV and degrees per
keV. The energy-dependent models evaluate at the lower edge of each
incident model bin. They use the fraction as calculated at that energy,
so choose parameters that keep it physical over the relevant band.
The power law requires positive evaluation energies.
[XSPEC pollin](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/node309.html) · [XSPEC polpow](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/node310.html)

## Fit a power law with a 4 keV pivot

The pivot `E0` is fixed when you construct the model. A pivot inside the
fitted band defines the fraction and angle at an energy covered by the
data. This example reuses `spectra` and `intensity` from either IXPE fit
and ties the four free polarization parameters across Q and U.
[Fitting IXPE spectra](ixpe-fitting.md)

```julia
using SpectralFitting, XRayPolarimetry

power_pol(data) = PowerLawPolarization(data;
    E0=4.0,
    fraction=FitParam(0.2; upper_limit=1.0),
    fraction_index=FitParam(0.4; lower_limit=-Inf),
    angle=FitParam(30.0; lower_limit=-Inf),
    angle_index=FitParam(0.1; lower_limit=-Inf),
)
problem = build_ixpe_problem(
    spectra, intensity, power_pol, (:fraction, :fraction_index, :angle, :angle_index),
)
result = fit(problem, LevenbergMarquadt(); stat=ChiSquared())
```

To fit an energy-dependent fraction with a constant angle, set
`angle_index=FitParam(0.0; frozen=true)` and pass only
`(:fraction, :fraction_index, :angle)` to `build_ixpe_problem`.
The binding tuple contains the free polarization parameters to share.
For the linear model, use `fraction_slope` and `angle_slope` in the
constructor and binding tuple.

When changing the pivot of an existing fit from `E0` to `new_E0`, multiply
`fraction` by `(new_E0/E0)^(-fraction_index)` and `angle` by
`(new_E0/E0)^(-angle_index)` to preserve the same law.

## User-defined polarization model

This example adds a Gaussian feature to the polarization fraction.
`baseline` is the fraction far from the feature and `peak` is the fraction
at its center. If `peak < baseline`, the feature is a dip. The center and
width are fixed settings in keV. The fitted angle is constant across energy.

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

The model writes a dimensionless factor for each incident bin. At a
position angle of zero, the factors at the center of the feature are the
peak fraction for Q and zero for U. You can check these factors before
fitting a PHA.

```julia
edges = [3.5, 4.0, 4.5]
q = SF.invokemodel(edges, GaussianPolarization(:Q; angle=SF.FitParam(0.0)))
u = SF.invokemodel(edges, GaussianPolarization(:U; angle=SF.FitParam(0.0)))
@assert q[2] ≈ 0.24
@assert all(iszero, u)
```

Supply a function that builds one multiplicative component from each Q or U
dataset. The fit shares the Gaussian model's three free parameters.

```julia
gaussian_pol(data) = GaussianPolarization(data.user_data.stokes)
problem = build_ixpe_problem(spectra, intensity, gaussian_pol, (:baseline, :peak, :angle))
result = SF.fit(problem, SF.LevenbergMarquadt(); stat=SF.ChiSquared())
```
