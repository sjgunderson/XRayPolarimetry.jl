# Fit IXPE spectra

Pass one prepared I, Q, and U triplet for each detector you want to fit.
`load_ixpe` loads each PHA into a SpectralFitting `SpectralData` and
`build_ixpe_problem` assigns the models and shares parameters across the
triplets. Use the README for a first fit with one detector.
[Single-detector quick start](../README.md#fit-one-ixpe-detector)

## Prepare the PHA files and responses

Use the unnormalized Stokes products for the same extraction, detector,
and weighting scheme. In ixpeobssim these are `PHA1`, `PHA1Q`, and
`PHA1U`. Each file needs `DETNAM` identifying DU1, DU2, or DU3 and the
matching `XFLT0001` tag. [IXPE data analysis guide](https://heasarc.gsfc.nasa.gov/docs/ixpe/analysis/ixpe_quickstart.pdf) · [ixpeobssim products](https://ixpeobssim.readthedocs.io/en/stable/binning.html)

| Stokes component | `XFLT0001` | Responses |
| --- | --- | --- |
| I | `Stokes:0` | RMF and ARF |
| Q | `Stokes:1` | RMF and MRF |
| U | `Stokes:2` | RMF and MRF |

Use redistribution-only RMFs with contiguous true-energy bins that match
the ancillary response. The ARF gives effective area for I. The MRF
includes both effective area and modulation efficiency for Q or U.
Use the calibrated response for each file's detector and weighting.
[IXPE response conventions](https://ixpeobssim.readthedocs.io/en/stable/xspec.html#modulation-response-files)

Use background-free or already background-subtracted spectra with
propagated `STAT_ERR` values. The loader accepts a blank `BACKFILE` or
`NONE`. It uses `RESPFILE` and `ANCRFILE` from the PHA when it can resolve
the paths alongside the file. For CALDB references or files copied from
another machine, pass local `response` and `ancillary` paths explicitly.

The default band is 2–8 keV, inclusive on detector-channel centers.
Set `energy=(lo, hi)` in `load_ixpe` to change it. The loader retains the
native PHA channels and uses the RMF channel labels to preserve their
actual bin bounds. The fit mask excludes bad-quality channels and rows
whose value and error are both zero. Each selected row needs a finite,
positive standard error. Q and U retain their signs.

## Fit simulated data with all three IXPE detectors

When the PHA files already resolve their responses, you can run the
bundled example from the checkout with these nine inputs.
[Example script](../examples/fit_ixpe.jl)

```sh
julia --project=. examples/fit_ixpe.jl \
    path/to/du1_I.pha path/to/du1_Q.pha path/to/du1_U.pha \
    path/to/du2_I.pha path/to/du2_Q.pha path/to/du2_U.pha \
    path/to/du3_I.pha path/to/du3_Q.pha path/to/du3_U.pha
```

In a notebook, use explicit paths when needed. Here each detector uses
one RMF, one ARF for I, and one MRF for Q and U. If a Q or U file has
its own redistribution or ancillary response, use the matching paths
for that file.

```julia
using SpectralFitting, XRayPolarimetry

detectors = (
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
    for files in detectors for stokes in (:I, :Q, :U)
]

intensity = PowerLaw(K=FitParam(0.1), a=FitParam(2.0))
constant_pol(data) = ConstantPolarization(data; angle=FitParam(20.0; lower_limit=-Inf))
problem = build_ixpe_problem(spectra, intensity, constant_pol, (:fraction, :angle))
result = fit(problem, LevenbergMarquadt(); stat=ChiSquared())
```

`build_ixpe_problem` keeps the input order. It ties the free intensity
parameters across all datasets and the named free polarization parameters
across Q and U. Each detector shares one cross-normalization across its
triplet. The lowest-numbered detector present is fixed at one to anchor
the source normalization.

| Detector in this example | I / Q / U fit indices | Detector scale |
| --- | --- | --- |
| DU1 | 1 / 2 / 3 | Fixed at one |
| DU2 | 4 / 5 / 6 | Free, shared across its triplet |
| DU3 | 7 / 8 / 9 | Free, shared across its triplet |

The joint fit uses `ChiSquared()` with diagonal variances from the PHA
`STAT_ERR` values. Measurements of I, Q, and U from the same events can
be correlated. This objective uses their individual errors.
The loader produces native `SpectralData`; for a fit with spectra from
other instruments, assign each dataset a native model and share the
desired parameters through SpectralFitting.
[SpectralFitting parameter bindings](https://juliaastro.org/SpectralFitting.jl/v0.7/parameters/)

## Inspect and edit parameters

Use `ixpe_model` to select a detector number and Stokes component
regardless of the input order. For the example's DU2 Q model, `m1` is
the detector scale, `m2` is the polarization component, and `a1`
is the intensity model. The problem model holds live parameter objects.
Edits to tied parameters apply throughout the problem.

```julia
q2 = ixpe_model(problem, 2, :Q)
display(q2)
q2.m2.fraction.value = 0.18
q2.m2.angle.value = 25.0  # degrees
q2.a1.a.value = 2.1

result = fit(problem, LevenbergMarquadt(); stat=ChiSquared())
display(ixpe_model(result, 2, :Q))
```

`ixpe_model(result, 2, :Q)` returns an independent model with the fitted
values. Use `update_ixpe_models!(result)` to apply those values to the
original problem for further edits or another fit. Compare polarization
angles modulo 180° when checking simulated parameter recovery.

## Inspect predictions and observed rates

The prediction for each fit slice is folded through its assigned response
and uses the same rate units and selected channels as the corresponding
data. Here index 5 is DU2 Q because of the order in the example.

```julia
predicted = copy.(SpectralFitting.calculate_objective!(result, result.u))
du2_q_model = predicted[5]
du2_q_data = SpectralFitting.get_objective(result[5])
```

For predictions at the problem's current parameter values, create a native
`FittingConfig` and evaluate it with its initial parameter vector.

```julia
config = FittingConfig(problem; stat=ChiSquared())
current = SpectralFitting.calculate_objective!(config, SpectralFitting.get_value.(config.u0))
```

Rebuild the fit after changing a dataset's mask. To see the signed Stokes
curves, folded predictions, and residuals together, use the plotting guide.
[Plot the Stokes spectra](plotting.md#plot-the-stokes-spectra)
