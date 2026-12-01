"""
    ConstantPolarization(; fraction=0.1, angle=0.0, fit_fraction=true, fit_angle=true)

Constant linear polarization with a fraction in [0, 1] and position angle in
degrees. During fitting, the angle is periodic with period 180 degrees.
"""
struct ConstantPolarization
    fraction::Float64
    angle::Float64
    fit_fraction::Bool
    fit_angle::Bool

    function ConstantPolarization(; fraction=0.1, angle=0.0, fit_fraction=true, fit_angle=true)
        0 <= fraction <= 1 || throw(ArgumentError("Polarization fraction must be in [0, 1]."))
        isfinite(angle) || throw(ArgumentError("Polarization angle must be finite."))
        return new(fraction, angle, fit_fraction, fit_angle)
    end
end

struct StokesProjection{T} <: SF.AbstractSpectralModel{T, SF.Multiplicative}
    stokes::Symbol
    fraction::T
    angle::T
end

Base.copy(model::StokesProjection) =
    StokesProjection(model.stokes, copy(model.fraction), copy(model.angle))

function SF.invoke!(flux, _, model::StokesProjection{<:Number})
    angle = model.angle * (π / 90)
    factor = model.stokes === :Q ? cos(angle) : sin(angle)
    return fill!(flux, model.fraction * factor)
end

"""
    ixpe_problem(observation, intensity, polarization=ConstantPolarization())

Build a SpectralFitting `FittingProblem` for all loaded Stokes spectra. Share the
intensity model across all spectra and polarization across all Q and U spectra.
Fit one normalization per detector, anchored to unity for the lowest-numbered
detector. Use a bounded optimizer such as `SpectralFitting.LevenbergMarquadt()`.
"""
function ixpe_problem(
    observation::IXPEObservation,
    intensity::SF.AbstractSpectralModel{SF.FitParam{T}, SF.Additive},
    polarization::ConstantPolarization=ConstantPolarization(),
) where {T}
    spectra = observation.spectra
    anchor = first(spectra).detector
    fraction = SF.FitParam(
        T(polarization.fraction); upper_limit=one(T), frozen=!polarization.fit_fraction,
    )
    angle = SF.FitParam(
        T(polarization.angle); lower_limit=T(-Inf), frozen=!polarization.fit_angle,
    )
    models = map(spectra) do spectrum
        scale = SF.Constant(value=SF.FitParam(one(T); frozen=spectrum.detector == anchor))
        if spectrum.stokes === :I
            return scale * intensity
        end
        projection = StokesProjection(spectrum.stokes, fraction, angle)
        return scale * (projection * intensity)
    end
    problem = SF.FittingProblem(Tuple(models), Tuple(spectra))
    selectors = [SF._build_triples(model, i) for (i, model) in enumerate(models)]

    # The multiplier parameters precede the source parameters in each model.
    source_parameters = SF.parameter_vector(intensity)
    source_selectors = [last(keys, length(source_parameters)) for keys in selectors]
    for (i, parameter) in enumerate(source_parameters)
        SF.isfree(parameter) && tie!(problem, [keys[i] for keys in source_selectors])
    end

    polarized = findall(s -> s.stokes !== :I, spectra)
    polarization.fit_fraction && tie!(problem, [selectors[i][2] for i in polarized])
    polarization.fit_angle && tie!(problem, [selectors[i][3] for i in polarized])

    for detector in unique(s.detector for s in spectra)
        detector == anchor && continue
        indices = findall(s -> s.detector == detector, spectra)
        tie!(problem, [selectors[i][1] for i in indices])
    end
    return problem
end

tie!(problem, selectors) = SF.bind!(problem, first(selectors), selectors[2:end])

"""
    fitted_polarization(result)

Return the shared polarization fraction and position angle in degrees
(`-90 ≤ angle < 90`) from a fitted IXPE problem.
"""
function fitted_polarization(result::SF.FitResult)
    config = result.config
    index = findfirst(s -> s isa StokesSpectrum && s.stokes === :Q, config.prob.data.d)
    isnothing(index) && throw(ArgumentError("Expected a fit result from ixpe_problem."))

    model = config.prob.model.m[index]
    projection = getproperty(model, :m2)
    projection isa StokesProjection ||
        throw(ArgumentError("Expected a fit result from ixpe_problem."))
    parameters = SF.update_free_parameters!(config.parameter_cache, result.u)
    bindings = config.parameter_bindings[index]
    return (
        fraction=parameters[bindings[2]],
        angle=mod(parameters[bindings[3]] + 90, 180) - 90,
    )
end

"""
    stokes_predictions(problem::FittingProblem)
    stokes_predictions(result::FitResult)

Return a table of observed and fitted channel rates for each detector and Stokes
component, with rate errors and standardized residuals. Pass the problem to
evaluate its current parameter values before fitting.
"""
function stokes_predictions(problem::SF.FittingProblem)
    config = SF.FittingConfig(problem; stat=SF.ChiSquared())
    return stokes_predictions(config, SF.get_value.(config.u0))
end

stokes_predictions(result::SF.FitResult) = stokes_predictions(result.config, result.u)

function stokes_predictions(config::SF.FittingConfig, parameters)
    spectra = config.prob.data.d
    all(s -> s isa StokesSpectrum, spectra) ||
        throw(ArgumentError("Expected a fitting problem from ixpe_problem."))
    predictions = SF.calculate_objective!(config, parameters)
    return map(spectra, predictions) do spectrum, prediction
        error = sqrt.(spectrum.variance)
        return (
            detector=spectrum.detector,
            stokes=spectrum.stokes,
            channel=copy(spectrum.channels),
            energy=copy(spectrum.channel_energy),
            observed=copy(spectrum.rate),
            error,
            predicted=copy(prediction),
            residual=(spectrum.rate .- prediction) ./ error,
        )
    end
end
