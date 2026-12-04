const STDISC_FILENAMES = (
    "stokes-neutral-iso-UNPOL-disc.fits",
    "stokes-neutral-iso-VRPOL-disc.fits",
    "stokes-neutral-iso-45DEG-disc.fits",
)

"""
    load_stdisc_tables([directory])

Load the three XSPEC `stdisc` reflection basis tables once for use by [`STDisc`](@ref).
Pass the directory containing the FITS files, or use `MDATADIR` or `HEADAS` from
your HEASoft environment. See the [HEASARC installation guide]($XSPEC_MODELDATA_URL).
"""
function load_stdisc_tables(directory::Union{Nothing, AbstractString}=nothing)
    return _load_stokes_tables(_find_stokes_files(directory, STDISC_FILENAMES), Val(3))
end

"""
    STDisc(tables, stokes; K, size, photon_index, cos_incl, polarization_fraction,
           polarization_angle, position_angle, redshift)

Experimental additive model for distant, nearly neutral disc reflection. Load `tables`
with [`load_stdisc_tables`](@ref). Select `:I`, `:Q`, `:U`, or pass an IXPE dataset
as the second argument. Angles are in degrees. `K` is the common additive
normalization, and the polarization parameters describe the incident source.
The model and its API are subject to change.
"""
struct STDisc{T, D<:StokesTables{3}} <: SF.AbstractSpectralModel{T, SF.Additive}
    tables::D
    stokes::Symbol
    K::T
    size::T
    photon_index::T
    cos_incl::T
    polarization_fraction::T
    polarization_angle::T
    position_angle::T
    redshift::T
end

function STDisc(
    tables::StokesTables{3}, stokes::Symbol;
    K=SF.FitParam(1.0),
    size=_stokes_fitparam(tables.axes[1], 0.3),
    photon_index=_stokes_fitparam(tables.axes[2], 2.0),
    cos_incl=_stokes_fitparam(tables.axes[3], 0.775),
    polarization_fraction=SF.FitParam(0.0; upper_limit=1.0),
    polarization_angle=SF.FitParam(0.0; lower_limit=-90.0, upper_limit=90.0),
    position_angle=SF.FitParam(0.0; lower_limit=-90.0, upper_limit=90.0, frozen=true),
    redshift=SF.FitParam(0.0; lower_limit=-0.999, upper_limit=10.0, frozen=true),
)
    stokes in STOKES || throw(ArgumentError("Select :I, :Q, or :U for STDisc."))
    return STDisc(tables, stokes, K, size, photon_index, cos_incl, polarization_fraction,
                  polarization_angle, position_angle, redshift)
end

STDisc(tables::StokesTables{3}, data::IXPEData; kwargs...) =
    STDisc(tables, data.user_data.stokes; kwargs...)

function Base.copy(model::STDisc)
    parameters = (model.K, model.size, model.photon_index, model.cos_incl,
                  model.polarization_fraction, model.polarization_angle, model.position_angle, model.redshift)
    return STDisc(model.tables, model.stokes, map(copy, parameters)...)
end

function SF.invoke!(flux, energy, model::STDisc{<:Number})
    coordinates = (model.size, model.photon_index, model.cos_incl)
    q, u = _incident_stokes(model.polarization_fraction, model.polarization_angle)
    return _reflect_stokes!(flux, energy, model.tables, coordinates, (1 - q - u, q, u),
                            model.stokes, model.position_angle, model.redshift)
end
