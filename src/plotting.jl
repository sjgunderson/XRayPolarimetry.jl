"""
    plot_stokes(spectra; detectors=(1, 2, 3), errorbars=true)
    plot_stokes(result; detectors=(1, 2, 3), errorbars=true, residuals=false)

Plot IXPE Stokes spectra in detector energy with a consistent color per
detector. Pass a loaded spectrum, a collection of spectra, or a native
SpectralFitting fit result. Fit results include the folded predictions and
can display standardized residuals. Select a subset with `detectors=(2, 3)`.
The plotted channel selection and units come from the supplied datasets.
Load CairoMakie or another Makie backend to return a Makie figure.
"""
function plot_stokes(input; detectors=(1, 2, 3), errorbars::Bool=true, residuals::Bool=false)
    residuals && !(input isa SF.FitResult) &&
        throw(ArgumentError("Residuals require a SpectralFitting fit result."))
    series = _stokes_plot_series(input, detectors)
    return _render_stokes(series; errorbars, residuals)
end

function _render_stokes(series; kwargs...)
    throw(ArgumentError("Load CairoMakie or another Makie backend to use plot_stokes."))
end

function _stokes_plot_indices(datasets, detectors)
    selected = detectors isa Integer ? (detectors,) : detectors
    isempty(selected) && throw(ArgumentError("Select at least one IXPE detector."))
    all(d -> d isa Integer && d in 1:3, selected) ||
        throw(ArgumentError("IXPE detector IDs must be 1, 2, or 3."))
    indices = findall(d -> d isa IXPEData && d.user_data.detector in selected, datasets)
    isempty(indices) && throw(ArgumentError("No IXPE spectra match the selected detectors."))
    return indices
end

function _stokes_curve(data::IXPEData, observed, variance, model=nothing)
    low = data.energy_low[data.data_mask]
    high = data.energy_high[data.data_mask]
    length(low) == length(observed) == length(variance) &&
        (isnothing(model) || length(model) == length(low)) ||
        throw(ArgumentError("Plot channel selection differs from the fit. Refit after changing the mask."))
    return (
        detector=data.user_data.detector,
        stokes=data.user_data.stokes,
        low,
        high,
        energy=(low .+ high) ./ 2,
        observed=copy(observed),
        error=sqrt.(variance),
        model=isnothing(model) ? nothing : copy(model),
        units=SF.objective_units(data),
    )
end

_stokes_plot_series(data::IXPEData, detectors) = _stokes_plot_series((data,), detectors)

function _stokes_plot_series(datasets::Union{AbstractVector, Tuple}, detectors)
    layout = SF.ContiguouslyBinned()
    return map(_stokes_plot_indices(datasets, detectors)) do i
        data = datasets[i]
        _stokes_curve(data, SF.make_objective(layout, data), SF.make_objective_variance(layout, data))
    end
end

function _stokes_plot_series(result::SF.FitResult, detectors)
    config = result.config
    datasets = config.prob.data.d
    indices = _stokes_plot_indices(datasets, detectors)
    observed = SF.get_objective(config)
    variance = SF.get_objective_variance(config)
    folded = SF.calculate_objective!(result, result.u)
    return [_stokes_curve(datasets[i], observed[i], variance[i], folded[i]) for i in indices]
end

function _stokes_plot_series(input, detectors)
    throw(ArgumentError("Pass IXPE spectra or a SpectralFitting fit result to plot_stokes."))
end
