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

    anchor = minimum(detectors)
    models = map(datasets) do data
        scale = SF.Constant(value=SF.FitParam(one(T); frozen=data.user_data.detector == anchor))
        data.user_data.stokes === :I && return scale * intensity
        pol = polarization(data)
        if !(pol isa SF.AbstractSpectralModel{SF.FitParam{T}, SF.Multiplicative}) ||
                pol isa SF.CompositeModel
            throw(ArgumentError("polarization(data) must return one fittable multiplicative component."))
        end
        return scale * (pol * intensity)
    end
    problem = SF.FittingProblem(map(=>, models, datasets)...)
    _bind_ixpe_intensity!(problem, models, intensity)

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

    for du in detectors
        du == anchor && continue
        i, q, u = (indices[(du, stokes)] for stokes in STOKES)
        SF.bind!(problem, (i, :m1, :value) => (q, :m1, :value) => (u, :m1, :value))
    end
    return problem
end

function _bind_ixpe_intensity!(problem, models, intensity)
    ncomponents = intensity isa SF.CompositeModel ? length(propertynames(intensity)) : 1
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
