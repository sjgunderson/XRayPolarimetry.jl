"""
    ConstantPolarization(stokes; fraction=FitParam(0.1; upper_limit=1),
                         angle=FitParam(0.0; lower_limit=-Inf))

A native SpectralFitting multiplicative model for the Q or U Stokes spectrum.
Fraction is in [0, 1] and the position angle is in degrees, modulo 180 degrees.
Use the intensity model directly for I.
"""
struct ConstantPolarization{T} <: SF.AbstractSpectralModel{T, SF.Multiplicative}
    stokes::Symbol
    fraction::T
    angle::T
end

function validate_polarization(stokes, fraction, angle)
    stokes in (:Q, :U) || throw(ArgumentError("Choose :Q or :U for the Stokes projection."))
    0 <= SF.get_value(fraction) <= 1 ||
        throw(ArgumentError("Polarization fraction must be in [0, 1]."))
    isfinite(SF.get_value(angle)) || throw(ArgumentError("Polarization angle must be finite."))
    return nothing
end

function ConstantPolarization(
    stokes::Symbol;
    fraction=SF.FitParam(0.1; upper_limit=1.0),
    angle=SF.FitParam(0.0; lower_limit=-Inf),
)
    validate_polarization(stokes, fraction, angle)
    return ConstantPolarization(stokes, fraction, angle)
end

ConstantPolarization(data::IXPEData; kwargs...) =
    ConstantPolarization(data.user_data.stokes; kwargs...)

Base.copy(model::ConstantPolarization) =
    ConstantPolarization(model.stokes, copy(model.fraction), copy(model.angle))

function polarization_factor(stokes, fraction, angle)
    double_angle = angle * (π / 90)
    return fraction * (stokes === :Q ? cos(double_angle) : sin(double_angle))
end

function SF.invoke!(flux, _, model::ConstantPolarization{<:Number})
    return fill!(flux, polarization_factor(model.stokes, model.fraction, model.angle))
end

"""
    LinearPolarization(stokes; fraction, fraction_slope, angle, angle_slope)

XSPEC `pollin` as a SpectralFitting multiplicative model. Fraction and angle are
specified at 1 keV. The slopes are in fraction per keV and degrees per keV.
Supply `:Q`, `:U`, or an IXPE dataset with the corresponding Stokes tag.
"""
struct LinearPolarization{T} <: SF.AbstractSpectralModel{T, SF.Multiplicative}
    stokes::Symbol
    fraction::T
    fraction_slope::T
    angle::T
    angle_slope::T
end

function LinearPolarization(
    stokes::Symbol;
    fraction=SF.FitParam(0.1; upper_limit=1.0),
    fraction_slope=SF.FitParam(0.0; lower_limit=-Inf),
    angle=SF.FitParam(0.0; lower_limit=-Inf),
    angle_slope=SF.FitParam(0.0; lower_limit=-Inf),
)
    validate_polarization(stokes, fraction, angle)
    return LinearPolarization(stokes, fraction, fraction_slope, angle, angle_slope)
end

LinearPolarization(data::IXPEData; kwargs...) =
    LinearPolarization(data.user_data.stokes; kwargs...)

Base.copy(model::LinearPolarization) = LinearPolarization(
    model.stokes, copy(model.fraction), copy(model.fraction_slope),
    copy(model.angle), copy(model.angle_slope),
)

function SF.invoke!(flux, energy, model::LinearPolarization{<:Number})
    # The XSPEC reference evaluates the polarization at the bin's lower edge.
    for i in eachindex(flux)
        offset = energy[i] - 1
        fraction = model.fraction + offset * model.fraction_slope
        angle = model.angle + offset * model.angle_slope
        flux[i] = polarization_factor(model.stokes, fraction, angle)
    end
    return flux
end

"""
    PowerLawPolarization(stokes; E0=1.0, fraction, fraction_index, angle, angle_index)

XSPEC `polpow` as a SpectralFitting multiplicative model. Fraction and angle
are specified at the fixed pivot `E0` in keV. Each scales as `(E/E0)^(-index)`.
Use a positive model energy grid. The default pivot matches XSPEC.
Supply `:Q`, `:U`, or an IXPE dataset with the corresponding Stokes tag.
"""
struct PowerLawPolarization{T} <: SF.AbstractSpectralModel{T, SF.Multiplicative}
    stokes::Symbol
    E0::Float64
    fraction::T
    fraction_index::T
    angle::T
    angle_index::T
end

function PowerLawPolarization(
    stokes::Symbol;
    E0::Real=1.0,
    fraction=SF.FitParam(0.1; upper_limit=1.0),
    fraction_index=SF.FitParam(0.0; lower_limit=-Inf),
    angle=SF.FitParam(45.0; lower_limit=-Inf),
    angle_index=SF.FitParam(0.0; lower_limit=-Inf),
)
    validate_polarization(stokes, fraction, angle)
    pivot = Float64(E0)
    isfinite(pivot) && pivot > 0 || throw(ArgumentError("E0 must be a finite, positive energy in keV."))
    return PowerLawPolarization(stokes, pivot, fraction, fraction_index, angle, angle_index)
end

PowerLawPolarization(stokes::Symbol, fraction::T, fraction_index::T, angle::T, angle_index::T) where {T} =
    PowerLawPolarization(stokes, 1.0, fraction, fraction_index, angle, angle_index)

PowerLawPolarization{T}(stokes, fraction, fraction_index, angle, angle_index) where {T} =
    PowerLawPolarization{T}(stokes, 1.0, fraction, fraction_index, angle, angle_index)

PowerLawPolarization(data::IXPEData; kwargs...) =
    PowerLawPolarization(data.user_data.stokes; kwargs...)

Base.copy(model::PowerLawPolarization) = PowerLawPolarization(
    model.stokes, model.E0, copy(model.fraction), copy(model.fraction_index),
    copy(model.angle), copy(model.angle_index),
)

function SF.invoke!(flux, energy, model::PowerLawPolarization{<:Number})
    for i in eachindex(flux)
        ratio = energy[i] / model.E0
        fraction = model.fraction * ratio^(-model.fraction_index)
        angle = model.angle * ratio^(-model.angle_index)
        flux[i] = polarization_factor(model.stokes, fraction, angle)
    end
    return flux
end
