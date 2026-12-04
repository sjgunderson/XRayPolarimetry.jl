struct CircularTorusVisibility
    theta::Vector{Float64}
    inclination::Vector{Float64}
end

struct EllipticalTorusVisibility
    theta::Vector{Float64}
    rho::Vector{Float64}
    inclination::Matrix{Float64}
end

struct STReprocessorTables{G, R, V}
    grid::R
    visibility::V
    ionization::Symbol
    beta::Int
    illumination::Symbol
end

function _torus_visibility(path, ::Val{:circular})
    rows = [parse.(Float64, split(line)) for line in eachline(path) if !isempty(strip(line))]
    length(rows) >= 2 && all(row -> length(row) == 2, rows) ||
        throw(ArgumentError("$path must contain two columns for opening angle and inclination."))
    theta, inclination = first.(rows), last.(rows)
    all(>(0), diff(theta)) && issorted(inclination) &&
        all(x -> 0 <= x <= 90, theta) && all(x -> 0 <= x <= 90, inclination) ||
        throw(ArgumentError("$path has an invalid circular torus visibility grid."))
    return CircularTorusVisibility(theta, inclination)
end

function _torus_visibility(path, ::Val{:elliptical})
    lines = filter(line -> !isempty(strip(line)), readlines(path))
    length(lines) >= 3 || throw(ArgumentError("$path has an incomplete visibility grid."))
    rho = parse.(Float64, split(first(lines))[2:end])
    rows = map(line -> parse.(Float64, split(line)), @view lines[2:end])
    length(rho) >= 2 && all(isfinite, rho) && all(>(0), diff(rho)) &&
        all(row -> length(row) == length(rho) + 1, rows) ||
        throw(ArgumentError("$path has an invalid elliptical torus visibility grid."))
    theta = first.(rows)
    inclination = Matrix{Float64}(undef, length(theta), length(rho))
    for (i, row) in enumerate(rows)
        inclination[i, :] .= @view row[2:end]
    end
    all(>(0), diff(theta)) && all(x -> 0 <= x <= 90, theta) && all(x -> 0 <= x <= 90, inclination) ||
        throw(ArgumentError("$path has invalid opening angles or inclinations."))
    return EllipticalTorusVisibility(theta, rho, inclination)
end

function _load_st_reprocessor(directory, geometry; ionization, beta, illumination, shape=:elliptical)
    ionization in (:neutral, :partial, :fully_ionized) ||
        throw(ArgumentError("Use ionization=:neutral, :partial, or :fully_ionized."))
    beta in (-2, 2, 6) || throw(ArgumentError("STOKES tables support beta=-2, 2, or 6."))
    illumination in (:isotropic, :slab) || throw(ArgumentError("Use illumination=:isotropic or :slab."))
    shape in (:elliptical, :circular) || throw(ArgumentError("Use shape=:elliptical or :circular."))

    circular = shape === :circular
    label = circular ? "ctorus" : String(geometry)
    partial = ionization === :partial
    regime = partial ? "xi" : ionization === :neutral ? "n" : "i"
    suffix = partial ? "-beta$(Int(beta)).fits" : ".fits"
    bases = illumination === :slab ? ("slab",) : ("iso-UNPOL", "iso-VRPOL", "iso-45DEG")
    filenames = map(basis -> "stokes-$regime-$basis-$label$suffix", bases)
    files = if geometry === :torus
        visibility_name = circular ? "visibility_line_c.txt" : "visibility_line.txt"
        (filenames..., visibility_name)
    else
        filenames
    end
    paths = _find_stokes_files(directory, files)
    visibility = geometry === :torus ? _torus_visibility(last(paths), Val(shape)) : nothing

    # The neutral and fully ionized grids tabulate beta and the reference xi=1.
    n_axes = partial ? (circular ? 4 : 5) : 6
    grid = _load_stokes_tables(paths[1:length(filenames)], Val(n_axes))
    return STReprocessorTables{geometry, typeof(grid), typeof(visibility)}(
        grid, visibility, ionization, Int(beta), illumination,
    )
end

"""
    load_stcone_tables([directory]; ionization=:neutral, beta=2, illumination=:isotropic)

Load the experimental double-cone model data for [`STCone`](@ref). Select one of
`:neutral`, `:partial`, or `:fully_ionized` for `ionization` and `:isotropic` or
`:slab` for `illumination`. `beta` is fixed at -2, 2, or 6 for this table set.
Files can be in `directory` or its `tables` subdirectory. See the
[HEASARC model file installation guide]($XSPEC_MODELDATA_URL).
"""
function load_stcone_tables(directory::Union{Nothing, AbstractString}=nothing;
                            ionization=:neutral, beta=2, illumination=:isotropic)
    return _load_st_reprocessor(directory, :cone; ionization, beta, illumination)
end

"""
    load_stbowl_tables([directory]; ionization=:neutral, beta=2, illumination=:isotropic)

Load the experimental double-bowl model data for [`STBowl`](@ref). Options and
directory selection match [`load_stcone_tables`](@ref).
"""
function load_stbowl_tables(directory::Union{Nothing, AbstractString}=nothing;
                            ionization=:neutral, beta=2, illumination=:isotropic)
    return _load_st_reprocessor(directory, :bowl; ionization, beta, illumination)
end

"""
    load_sttorus_tables([directory]; shape=:elliptical, ionization=:neutral,
                       beta=2, illumination=:isotropic)

Load the experimental torus model data for [`STTorus`](@ref), including
`visibility_line.txt` for `shape=:elliptical` or `visibility_line_c.txt` for
`shape=:circular`. The other options match [`load_stcone_tables`](@ref).
"""
function load_sttorus_tables(directory::Union{Nothing, AbstractString}=nothing;
                             shape=:elliptical, ionization=:neutral, beta=2, illumination=:isotropic)
    return _load_st_reprocessor(directory, :torus; ionization, beta, illumination, shape)
end

struct STReprocessor{G, T, R, V} <: SF.AbstractSpectralModel{T, SF.Additive}
    tables::STReprocessorTables{G, R, V}
    stokes::Symbol
    include_primary::Bool
    K::T
    photon_index::T
    cos_incl::T
    opening::T
    rho::T
    xi0::T
    polarization_fraction::T
    polarization_angle::T
    position_angle::T
    redshift::T
end

"""
    STCone(tables, stokes; include_primary=false, K, photon_index, cos_incl, opening,
           rho, xi0, polarization_fraction, polarization_angle, position_angle, redshift)

Experimental additive model for double-cone reflection. Load `tables` with
[`load_stcone_tables`](@ref). `opening` is the half-opening angle in degrees.
Select `:I`, `:Q`, `:U`, or pass an IXPE dataset. Set `include_primary=true`
to add the illuminating continuum when visible. The model and API are subject to change.
"""
const STCone = STReprocessor{:cone}

"""
    STBowl(tables, stokes; kwargs...)

Experimental additive model for double-bowl reflection. Load `tables` with
[`load_stbowl_tables`](@ref). Keywords match [`STCone`](@ref). The model and API
are subject to change.
"""
const STBowl = STReprocessor{:bowl}

"""
    STTorus(tables, stokes; kwargs...)

Experimental additive model for elliptical or circular torus reflection. Load
`tables` with [`load_sttorus_tables`](@ref). Keywords match [`STCone`](@ref).
Here `opening` is the transformed torus opening parameter in [0, 1]. The
circular geometry fixes `rho` at -1. The model and API are subject to change.
"""
const STTorus = STReprocessor{:torus}

function _reprocessor_rho(tables)
    tables.visibility isa CircularTorusVisibility &&
        return SF.FitParam(-1.0; lower_limit=-1.0, upper_limit=-1.0, frozen=true)
    return _stokes_fitparam(tables.grid.axes[5], 1.5)
end

function _reprocessor_xi0(tables)
    ionization = tables.ionization
    ionization === :partial && return _stokes_fitparam(tables.grid.axes[4], 100.0)
    ionization === :neutral &&
        return SF.FitParam(1.0; lower_limit=eps(), upper_limit=prevfloat(5.0), frozen=true)
    return SF.FitParam(-1.0; lower_limit=-1e6, upper_limit=-eps(), frozen=true)
end

function STReprocessor{G}(
    tables::STReprocessorTables{G}, stokes::Symbol;
    include_primary::Bool=false,
    K=SF.FitParam(1.0),
    photon_index=_stokes_fitparam(tables.grid.axes[1], 2.0),
    cos_incl=_stokes_fitparam(tables.grid.axes[2], 0.775),
    opening=_stokes_fitparam(tables.grid.axes[3], G === :torus ? 0.5 : 60.0),
    rho=_reprocessor_rho(tables),
    xi0=_reprocessor_xi0(tables),
    polarization_fraction=tables.illumination === :slab ?
        SF.FitParam(-1.0; lower_limit=-1.0, upper_limit=-1.0, frozen=true) :
        SF.FitParam(0.0; upper_limit=1.0),
    polarization_angle=SF.FitParam(0.0; lower_limit=-90.0, upper_limit=90.0,
                                    frozen=tables.illumination === :slab),
    position_angle=SF.FitParam(0.0; lower_limit=-90.0, upper_limit=90.0, frozen=true),
    redshift=SF.FitParam(0.0; lower_limit=-0.999, upper_limit=10.0, frozen=true),
) where {G}
    stokes in STOKES || throw(ArgumentError("Select :I, :Q, or :U for the STOKES model."))
    if tables.visibility isa CircularTorusVisibility
        SF.isfrozen(rho) && SF.get_value(rho) == -1 ||
            throw(ArgumentError("Circular torus tables require rho frozen at -1."))
    end
    if tables.illumination === :slab
        SF.isfrozen(polarization_fraction) && SF.get_value(polarization_fraction) == -1 &&
            SF.isfrozen(polarization_angle) ||
            throw(ArgumentError("Slab tables require polarization_fraction frozen at -1 and a frozen polarization_angle."))
    end
    _reprocessor_normalization(tables.ionization, SF.get_value(xi0))
    return STReprocessor(tables, stokes, include_primary, K, photon_index, cos_incl,
                         opening, rho, xi0, polarization_fraction, polarization_angle,
                         position_angle, redshift)
end

STReprocessor{G}(tables::STReprocessorTables{G}, data::IXPEData; kwargs...) where {G} =
    STReprocessor{G}(tables, data.user_data.stokes; kwargs...)

function Base.copy(model::STReprocessor)
    parameters = (model.K, model.photon_index, model.cos_incl, model.opening,
                  model.rho, model.xi0, model.polarization_fraction, model.polarization_angle,
                  model.position_angle, model.redshift)
    return STReprocessor(model.tables, model.stokes, model.include_primary, map(copy, parameters)...)
end

function _reprocessor_coordinates(model)
    geometry = (model.photon_index, model.cos_incl, model.opening)
    if model.tables.ionization !== :partial
        return (geometry..., model.tables.beta, model.rho, 1.0)
    elseif model.tables.visibility isa CircularTorusVisibility
        return (geometry..., model.xi0)
    end
    return (geometry..., model.xi0, model.rho)
end

function _reprocessor_normalization(ionization, xi0)
    # The archived fluxes use different storage factors for each surface regime.
    if ionization === :partial && isfinite(xi0) && xi0 >= 5
        return 1e13
    elseif ionization === :neutral && 0 < xi0 < 5
        return 1e13 * xi0 * 76.394372684
    elseif ionization === :fully_ionized && isfinite(xi0) && xi0 < 0
        return -1e13 * xi0 / 5e4
    end
    throw(ArgumentError("xi0=$xi0 is outside the $ionization table regime."))
end

function _visibility_limit(theta, inclination_at, observer)
    previous = inclination_at(1)
    for i in 2:length(theta)
        current = inclination_at(i)
        abs(observer - previous) <= 1e-12 && return theta[i - 1]
        if min(previous, current) <= observer <= max(previous, current) && current != previous
            weight = (observer - previous) / (current - previous)
            return theta[i - 1] + weight * (theta[i] - theta[i - 1])
        end
        previous = current
    end
    throw(ArgumentError("Inclination $observer is outside the torus visibility table."))
end

_physical_opening(::Nothing, opening, rho, observer) = opening

function _physical_opening(visibility::CircularTorusVisibility, opening, rho, observer)
    edge = _visibility_limit(visibility.theta, i -> visibility.inclination[i], observer)
    return edge + opening * (90 - edge)
end

function _physical_opening(visibility::EllipticalTorusVisibility, opening, rho, observer)
    (left, right), (a, b) = _stokes_bracket(visibility.rho, rho, false)
    inclination_at(i) = a * visibility.inclination[i, left] + b * visibility.inclination[i, right]
    edge = _visibility_limit(visibility.theta, inclination_at, observer)
    return edge + opening * (90 - edge)
end

function _slab_polarization(mu)
    return 0.064 * (1 - mu) * (1 + 16.3 * mu + 6.2 * mu^2) / (1 + 8.2 * mu - 2.1 * mu^2)
end

# Integral of E^(exponent-1), including its limit and derivative at exponent=0.
function _stokes_power_integral(low, high, exponent)
    log_ratio = log(high / low)
    x = exponent * log_ratio
    ratio = abs(x) < 1e-5 ? 1 + x / 2 + x^2 / 6 : expm1(x) / x
    return low^exponent * log_ratio * ratio
end

function _add_stokes_primary!(flux, energy, model, q, u)
    mu = model.cos_incl
    intensity = if model.tables.illumination === :slab
        1.73 * mu * (1 + 5.3 * mu - 0.2 * mu^2) / (1 + 1.3 * mu + 4.4 * mu^2)
    else
        one(mu)
    end
    components, projection = _stokes_projection(model.stokes, model.position_angle)
    incident = (one(q), q, u)
    projected = sum(incident[i] * weight for (i, weight) in zip(components, projection))
    shift = 1 + model.redshift
    low, high = 0.079432823, 251.18864
    energy_integral = _stokes_power_integral(low, high, 2 - model.photon_index)
    # Convert the illuminating energy flux to a bin-integrated photon spectrum.
    factor = 0.1 * abs(model.xi0) * 6.241509e8 * intensity * projected / (4π * energy_integral * shift)
    for i in eachindex(flux)
        lo, hi = max(low, energy[i] * shift), min(high, energy[i + 1] * shift)
        hi > lo && (flux[i] += factor * _stokes_power_integral(lo, hi, 1 - model.photon_index))
    end
    return flux
end

function SF.invoke!(flux, energy, model::STReprocessor{G, <:Number}) where {G}
    tables = model.tables
    normalization = _reprocessor_normalization(tables.ionization, model.xi0)
    if tables.illumination === :slab
        q = _slab_polarization(model.cos_incl)
        u = zero(q)
        basis = (one(q),)
    else
        q, u = _incident_stokes(model.polarization_fraction, model.polarization_angle)
        basis = (1 - q - u, q, u)
    end
    _reflect_stokes!(flux, energy, tables.grid, _reprocessor_coordinates(model), basis,
                     model.stokes, model.position_angle, model.redshift)
    flux .*= normalization

    if model.include_primary
        observer = acos(clamp(model.cos_incl, 0, 1)) * (180 / π)
        theta = _physical_opening(tables.visibility, model.opening, model.rho, observer)
        observer < theta && _add_stokes_primary!(flux, energy, model, q, u)
    end
    return flux
end
