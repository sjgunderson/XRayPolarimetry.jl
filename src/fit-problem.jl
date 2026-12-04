"""
    build_ixpe_problem(spectra, intensity, polarization, polarization_parameters)

Build a native SpectralFitting `FittingProblem` from one I, Q, U triplet
per detector. The problem follows the input order. Pass a fittable additive
intensity model and a callable `polarization(data)` that returns a single
multiplicative model for each Q and U dataset.

The helper ties the free intensity parameters across all spectra and the
named free polarization parameters across Q and U. Each detector shares
a normalization across its triplet. The lowest-numbered detector is
fixed at unity.
"""
function build_ixpe_problem(
    spectra, intensity::SF.AbstractSpectralModel{SF.FitParam{T}, SF.Additive},
    polarization, polarization_parameters,
) where {T}
    datasets, tags, indices = _ixpe_triplets(spectra)
    anchor = minimum(first.(tags))
    models = map(datasets) do data
        fixed = data.user_data.detector == anchor
        data.user_data.stokes === :I && return _ixpe_scaled_model(intensity, fixed)
        pol = polarization(data)
        if !(pol isa SF.AbstractSpectralModel{SF.FitParam{T}, SF.Multiplicative}) ||
                pol isa SF.CompositeModel
            throw(ArgumentError("polarization(data) must return one fittable multiplicative component."))
        end
        return _ixpe_scaled_model(pol * intensity, fixed)
    end
    problem = SF.FittingProblem(map(=>, models, datasets)...)
    _bind_ixpe_source!(problem, models, intensity)

    reference = indices[(anchor, :Q)]
    polarized = findall(tag -> last(tag) !== :I, tags)
    for name in polarization_parameters
        for i in polarized
            component = models[i].m2
            name in SF.parameter_names(component) && SF.isfree(getproperty(component, name)) ||
                throw(ArgumentError("Polarization parameter $name must be free in all Q and U models."))
            i == reference && continue
            SF.bind!(problem, (reference, :m2, name) => (i, :m2, name))
        end
    end

    _bind_ixpe_scales!(problem, indices, anchor)
    return problem
end

"""
    build_ixpe_problem(spectra, stokes_model)

Build a native joint fit using a callable `stokes_model(data)` that returns
the same fittable additive model family, evaluated for that dataset's Stokes
component. Free source parameters are tied across the spectra. The detector
normalizations follow the same rules as the multiplicative-polarization builder.
"""
function build_ixpe_problem(spectra, stokes_model)
    datasets, tags, indices = _ixpe_triplets(spectra)
    anchor = minimum(first.(tags))
    sources = map(stokes_model, datasets)
    source = first(sources)
    source isa SF.AbstractSpectralModel{<:SF.FitParam, SF.Additive} ||
        throw(ArgumentError("stokes_model(data) must return a fittable additive model."))
    free = SF.isfree.(SF.parameter_vector(source))
    all(model -> typeof(model) === typeof(source) && SF.isfree.(SF.parameter_vector(model)) == free,
        sources) || throw(ArgumentError("Use matching Stokes model families and frozen parameters."))

    models = map(sources, datasets) do model, data
        _ixpe_scaled_model(model, data.user_data.detector == anchor)
    end
    problem = SF.FittingProblem(map(=>, models, datasets)...)
    _bind_ixpe_source!(problem, models, source)
    _bind_ixpe_scales!(problem, indices, anchor)
    return problem
end

function _ixpe_triplets(spectra)
    datasets = collect(spectra)
    isempty(datasets) && throw(ArgumentError("Provide at least one IXPE Stokes triplet."))
    all(data -> data isa IXPEData, datasets) ||
        throw(ArgumentError("Use spectra created by load_ixpe."))

    tags = [(data.user_data.detector, data.user_data.stokes) for data in datasets]
    detectors = unique(first.(tags))
    indices = Dict(tag => i for (i, tag) in enumerate(tags))
    if length(indices) != length(tags) ||
            !all(haskey(indices, (du, stokes)) for du in detectors for stokes in STOKES)
        throw(ArgumentError("Provide one I, Q, and U spectrum per detector."))
    end
    return datasets, tags, indices
end

function _ixpe_scaled_model(model::SF.AbstractSpectralModel{SF.FitParam{T}, SF.Additive}, fixed) where {T}
    scale = SF.Constant(value=SF.FitParam(one(T); frozen=fixed))
    return scale * model
end

function _bind_ixpe_scales!(problem, indices, anchor)
    for ((du, stokes), i) in indices
        stokes === :I || continue
        du == anchor && continue
        q, u = indices[(du, :Q)], indices[(du, :U)]
        SF.bind!(problem, (i, :m1, :value) => (q, :m1, :value) => (u, :m1, :value))
    end
end

function _bind_ixpe_source!(problem, models, source)
    ncomponents = source isa SF.CompositeModel ? length(propertynames(source)) : 1
    # SpectralFitting enumerates the source components after the prepended
    # detector scale and, in Q and U, the polarization component.
    labels = map(models) do model
        components = propertynames(model)
        components[(end - ncomponents + 1):end]
    end
    for (j, label) in enumerate(first(labels))
        component = getproperty(first(models), label)
        for (name, parameter) in zip(SF.parameter_names(component), SF.parameter_vector(component))
            SF.isfree(parameter) || continue
            for i in 2:length(models)
                SF.bind!(problem, (1, label, name) => (i, labels[i][j], name))
            end
        end
    end
end

"""
    ixpe_model(problem, detector, stokes)
    ixpe_model(result, detector, stokes)

Get the native SpectralFitting model for one detector and Stokes component,
for example `ixpe_model(problem, 2, :Q)`. A problem's model shares its
`FitParam` objects, including the source of each binding. Changes to a
parameter's value, bounds, or frozen status affect the next evaluation or fit.

A fit result returns an independent model with the fitted values. Use
[`update_ixpe_models!`](@ref) to apply those values to the problem.
"""
function ixpe_model(problem::SF.FittingProblem, detector::Integer, stokes::Symbol)
    index = _ixpe_model_index(problem, detector, stokes)
    parameters, _, bindings = SF.parameter_vector_symbols_and_bindings(problem)
    return SF.remake_with_parameters(problem.model[index], parameters[bindings[index]])
end

function ixpe_model(result::SF.FitResult, detector::Integer, stokes::Symbol)
    config = result.config
    index = _ixpe_model_index(config.prob, detector, stokes)
    model = copy(config.prob.model[index])
    values = _ixpe_fitted_values(result)
    return _set_ixpe_model_values!(model, values, config.parameter_bindings[index])
end

function _ixpe_model_index(problem, detector, stokes)
    detector in 1:3 || throw(ArgumentError("IXPE detector IDs must be 1, 2, or 3."))
    stokes in STOKES || throw(ArgumentError("Select :I, :Q, or :U."))
    indices = findall(problem.data.d) do data
        data isa IXPEData && data.user_data.detector == detector && data.user_data.stokes === stokes
    end
    isempty(indices) && throw(ArgumentError("No model for IXPE DU$detector Stokes $stokes."))
    length(indices) == 1 ||
        throw(ArgumentError("More than one model matches IXPE DU$detector Stokes $stokes."))
    return only(indices)
end

"""
    update_ixpe_models!(result)

Apply the fitted values from a joint fit containing IXPE spectra to its
native `FittingProblem`, and return that problem. The original parameter
objects and bindings are retained. Use the updated problem to edit the
models, plot the current predictions, or start another fit.
"""
function update_ixpe_models!(result::SF.FitResult)
    config = result.config
    problem = config.prob
    any(data -> data isa IXPEData, problem.data.d) ||
        throw(ArgumentError("The fit result must contain IXPE spectra."))
    values = _ixpe_fitted_values(result)
    for (model, indices) in zip(problem.model.m, config.parameter_bindings)
        _set_ixpe_model_values!(model, values, indices)
    end
    return problem
end

function _ixpe_fitted_values(result)
    cache = deepcopy(result.config.parameter_cache)
    return SF.update_free_parameters!(cache, result.u)
end

function _set_ixpe_model_values!(model, values, indices)
    for (parameter, index) in zip(SF.parameter_vector(model), indices)
        SF.set_value!(parameter, values[index])
    end
    return model
end
