const HC_KEV_ANGSTROM = 12.39841984332

"""
    plot_stokes(input; detectors=(1, 2, 3), stokes=(:I, :Q, :U), xaxis=:energy,
               errorbars=true, residuals=false)

Plot IXPE spectra with a consistent color per detector. Pass loaded spectra for
data only, a SpectralFitting problem for the current model, or a fit result for
the fitted model. A problem or result adds folded model predictions and supports
`residuals=true` for `(data - model) / σ`.

Select detectors and Stokes components with integers and symbols or collections,
for example `detectors=2, stokes=(:Q, :U)`. Use `xaxis=:wavelength` to display
channel coordinates in Å. The plotted channels and ordinate units come from the
supplied datasets. Load CairoMakie or another Makie backend to render the figure.
"""
function plot_stokes(
    input; detectors=(1, 2, 3), stokes=STOKES, xaxis=:energy,
    errorbars::Bool=true, residuals::Bool=false,
)
    residuals && !(input isa Union{SF.FittingProblem, SF.FitResult}) &&
        throw(ArgumentError("Residuals require a SpectralFitting problem or fit result."))
    xaxis in (:energy, :wavelength) || throw(ArgumentError("Choose :energy or :wavelength for xaxis."))
    series = _stokes_plot_series(input, detectors; stokes, xaxis)
    return _render_stokes(series; errorbars, residuals, xaxis)
end

function _render_stokes(series; kwargs...)
    throw(ArgumentError("Load CairoMakie or another Makie backend to use plot_stokes."))
end

function _stokes_plot_indices(datasets, detectors, stokes)
    selected_detectors = detectors isa Integer ? (detectors,) : detectors
    selected_stokes = stokes isa Symbol ? (stokes,) : stokes
    isempty(selected_detectors) && throw(ArgumentError("Select at least one IXPE detector."))
    all(d -> d isa Integer && d in 1:3, selected_detectors) ||
        throw(ArgumentError("IXPE detector IDs must be 1, 2, or 3."))
    isempty(selected_stokes) && throw(ArgumentError("Select at least one Stokes component."))
    all(s -> s in STOKES, selected_stokes) ||
        throw(ArgumentError("Stokes components must be :I, :Q, or :U."))
    indices = findall(datasets) do data
        data isa IXPEData && data.user_data.detector in selected_detectors &&
            data.user_data.stokes in selected_stokes
    end
    isempty(indices) && throw(ArgumentError("No IXPE spectra match the detector and Stokes selection."))
    return indices
end

function _stokes_curve(data::IXPEData, observed, variance, model=nothing; xaxis=:energy)
    low = data.energy_low[data.data_mask]
    high = data.energy_high[data.data_mask]
    length(low) == length(observed) == length(variance) &&
        (isnothing(model) || length(model) == length(low)) ||
        throw(ArgumentError("Plot channel selection differs from the fit. Refit after changing the mask."))
    if xaxis === :wavelength
        all(>(0), low) || throw(ArgumentError("Wavelength plots require positive channel energies."))
        low, high = HC_KEV_ANGSTROM ./ high, HC_KEV_ANGSTROM ./ low
    end
    return (
        detector=data.user_data.detector,
        stokes=data.user_data.stokes,
        low,
        high,
        x=(low .+ high) ./ 2,
        observed=copy(observed),
        error=sqrt.(variance),
        model=isnothing(model) ? nothing : copy(model),
        units=SF.objective_units(data),
    )
end

_stokes_plot_series(data::IXPEData, detectors; kwargs...) =
    _stokes_plot_series((data,), detectors; kwargs...)

function _stokes_plot_series(datasets::Union{AbstractVector, Tuple}, detectors; stokes=STOKES, xaxis=:energy)
    layout = SF.ContiguouslyBinned()
    return map(_stokes_plot_indices(datasets, detectors, stokes)) do i
        data = datasets[i]
        observed = SF.make_objective(layout, data)
        variance = SF.make_objective_variance(layout, data)
        _stokes_curve(data, observed, variance; xaxis)
    end
end

function _stokes_plot_series(problem::SF.FittingProblem, detectors; kwargs...)
    config = SF.FittingConfig(problem; stat=SF.ChiSquared())
    return _stokes_plot_series(config, SF.get_value.(config.u0), detectors; kwargs...)
end

function _stokes_plot_series(result::SF.FitResult, detectors; kwargs...)
    return _stokes_plot_series(result.config, result.u, detectors; kwargs...)
end

function _stokes_plot_series(config::SF.FittingConfig, values, detectors; stokes=STOKES, xaxis=:energy)
    datasets = config.prob.data.d
    indices = _stokes_plot_indices(datasets, detectors, stokes)
    observed = SF.get_objective(config)
    variance = SF.get_objective_variance(config)
    parameters = SF.update_free_parameters!(config.parameter_cache, values)
    return map(indices) do i
        folded = SF.calculate_objective!(config, parameters, i)
        _stokes_curve(datasets[i], observed[i], variance[i], folded; xaxis)
    end
end

function _stokes_plot_series(input, detectors; kwargs...)
    throw(ArgumentError("Pass IXPE spectra, a SpectralFitting problem, or a fit result to plot_stokes."))
end
