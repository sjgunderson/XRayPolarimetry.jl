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

function ConstantPolarization(
    stokes::Symbol;
    fraction=SF.FitParam(0.1; upper_limit=1.0),
    angle=SF.FitParam(0.0; lower_limit=-Inf),
)
    stokes in (:Q, :U) || throw(ArgumentError("Choose :Q or :U for the Stokes projection."))
    0 <= SF.get_value(fraction) <= 1 ||
        throw(ArgumentError("Polarization fraction must be in [0, 1]."))
    isfinite(SF.get_value(angle)) || throw(ArgumentError("Polarization angle must be finite."))
    return ConstantPolarization(stokes, fraction, angle)
end

ConstantPolarization(data::IXPEData; kwargs...) =
    ConstantPolarization(data.user_data.stokes; kwargs...)

Base.copy(model::ConstantPolarization) =
    ConstantPolarization(model.stokes, copy(model.fraction), copy(model.angle))

function SF.invoke!(flux, _, model::ConstantPolarization{<:Number})
    angle = model.angle * (π / 90)
    factor = model.stokes === :Q ? cos(angle) : sin(angle)
    return fill!(flux, model.fraction * factor)
end
