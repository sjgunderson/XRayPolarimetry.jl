# Plot IXPE Stokes spectra

Install and load CairoMakie in the analysis environment to render figures.
Use the `spectra`, `problem`, and `result` from a single-detector or
three-detector fit. [Fitting IXPE spectra](ixpe-fitting.md)

## Plot the Stokes spectra

```julia
using XRayPolarimetry, CairoMakie

data_figure = plot_stokes(spectra)
current_figure = plot_stokes(problem)
fit_figure = plot_stokes(result; residuals=true)
q_all_detectors = plot_stokes(result; stokes=:Q, xaxis=:wavelength)

display(fit_figure)
save("ixpe-stokes-fit.pdf", fit_figure)
```

| Input to `plot_stokes` | Display |
| --- | --- |
| Loaded spectra | Data and their supplied errors |
| Fitting problem | Data and folded predictions at the problem's current parameter values |
| Fit result | Data and folded predictions at the fitted parameter values |

I, Q, and U are stacked on a shared energy axis by default. The detector
colors stay fixed across panels and figures. Q and U use linear axes and
zero reference lines. Use `detectors=2, stokes=(:Q, :U)` for DU2 Q and U
with a fit that includes DU2. Use `errorbars=false` to hide the bars.
`xaxis=:wavelength` converts the channel edges to Å and keeps the data and
predictions in their original ordinate units.

A folded prediction is drawn as a horizontal segment in each active bin,
preserving gaps between channels. For a problem or result, set
`residuals=true` for a second column with `(data - model) / σ`. If you edit
a parameter via `ixpe_model(problem, ...)`, call `plot_stokes(problem)` to
draw the new prediction.

## Use SpectralGrouping for additional plots

With SpectralGrouping.jl installed, you can use its frequency axes, custom
layouts, and residual views with these same datasets and fit results. Overlay
spectra of the same Stokes component. In the three-detector example,
indices 2, 5, and 8 are the Q spectra from DU1, DU2, and DU3.
[Three-detector fitting example](ixpe-fitting.md#fit-simulated-data-with-all-three-ixpe-detectors)

```julia
import SpectralGrouping as sg

q_overlay = sg.plot_data(spectra[[2, 5, 8]];
    xaxis=:wavelength, normalization=:rate, combine=:none, legend=true)
du2_q = sg.plot_fit(result;
    index=5, xaxis=:wavelength, normalization=:rate, res=1, residual_stat=:chi2)
du1_i_unfolded = sg.plot_unfold(result; index=1, xaxis=:energy)

display(q_overlay.figure)
display(du2_q.figure)
```

Use `res=1, residual_stat=:chi2` for standardized residuals for the signed Q
or U data. Use `plot_unfold` on I for the intensity flux view.
`sg.plot_curves` gives you the corresponding numerical arrays for custom
plots. [SpectralGrouping plotting guide](https://github.com/sjgunderson/SpectralGrouping.jl/blob/main/docs/plotting.md)
