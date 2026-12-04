const STDISC_FILENAMES = (
    "stokes-neutral-iso-UNPOL-disc.fits",
    "stokes-neutral-iso-VRPOL-disc.fits",
    "stokes-neutral-iso-45DEG-disc.fits",
)
const XSPEC_MODELDATA_URL = "https://heasarc.gsfc.nasa.gov/docs/software/xspec/modeldata.html"

struct STDiscTables
    axes::NTuple{3, Vector{Float64}}
    logarithmic::NTuple{3, Bool}
    low::Vector{Float64}
    high::Vector{Float64}
    spectra::NTuple{3, Array{Float64, 5}}
end

"""
    load_stdisc_tables([directory])

Load the three XSPEC `stdisc` reflection basis tables once for use by [`STDisc`](@ref).
Pass the directory containing the FITS files, or use `MDATADIR` or `HEADAS` from
your HEASoft environment. See the [HEASARC installation guide]($XSPEC_MODELDATA_URL).
"""
function load_stdisc_tables(directory::AbstractString)
    paths = map(name -> joinpath(abspath(directory), name), STDISC_FILENAMES)
    missing_paths = filter(path -> !isfile(path), paths)
    isempty(missing_paths) || throw(ArgumentError(
        "Missing stdisc model files: $(join(missing_paths, ", ")). See $XSPEC_MODELDATA_URL",
    ))

    grids = map(_read_stdisc_grid, paths)
    reference = first(grids)
    for (path, grid) in zip(paths, grids)
        (grid.axes, grid.logarithmic, grid.low, grid.high) ==
            (reference.axes, reference.logarithmic, reference.low, reference.high) ||
            throw(ArgumentError("$path has a grid different from $(first(paths))."))
    end
    return STDiscTables(reference.axes, reference.logarithmic, reference.low, reference.high,
                        map(grid -> grid.spectra, grids))
end

function load_stdisc_tables()
    modeldata = get(ENV, "MDATADIR", "")
    headas = get(ENV, "HEADAS", "")
    standard = isempty(headas) ? "" : normpath(joinpath(headas, "..", "spectral", "modelData"))
    for directory in (modeldata, standard)
        if !isempty(directory) && all(name -> isfile(joinpath(directory, name)), STDISC_FILENAMES)
            return load_stdisc_tables(directory)
        end
    end
    throw(ArgumentError(
        "Pass the directory containing $(join(STDISC_FILENAMES, ", ")) to load_stdisc_tables. " *
        "See $XSPEC_MODELDATA_URL",
    ))
end

function _stdisc_column(data, name::Symbol, path)
    key = findfirst(key -> uppercase(String(key)) == String(name), keys(data))
    isnothing(key) && throw(ArgumentError("$path is missing the $name column."))
    return data[key]
end

function _stdisc_row(column, i)
    ndims(column) > 1 && return view(column, i, :)
    value = column[i]
    return value isa Number ? (value,) : value
end

function _read_stdisc_grid(path)
    hdus = open(path) do io
        FITSFiles.fits(io; units=false, access=:memory)
    end
    primary = first(hdus).cards
    get(primary, "NXFLTEXP", 1) == 3 ||
        throw(ArgumentError("$path requires three Stokes spectra per grid point."))
    order = ntuple(3) do i
        tag = get(primary, "XFXP000$i", "")
        match_tag = tag isa AbstractString ? match(r"^\s*Stokes\s*:\s*([012])\s*$"i, tag) : nothing
        isnothing(match_tag) && throw(ArgumentError("$path has an invalid XFXP000$i Stokes label."))
        parse(Int, only(match_tag.captures)) + 1
    end
    length(unique(order)) == 3 || throw(ArgumentError("$path repeats a Stokes label."))

    parameters = hdus["PARAMETERS"]
    get(parameters.cards, "NINTPARM", 0) == 3 && get(parameters.cards, "NADDPARM", 0) == 0 ||
        throw(ArgumentError("$path must contain three stdisc interpolation axes."))
    parameter_data = parameters.data
    methods = _stdisc_column(parameter_data, :METHOD, path)
    counts = _stdisc_column(parameter_data, :NUMBVALS, path)
    values = _stdisc_column(parameter_data, :VALUE, path)
    length(methods) == length(counts) == size(values, 1) == 3 ||
        throw(ArgumentError("$path has inconsistent parameter axis lengths."))
    logarithmic = ntuple(i -> methods[i] == 1, 3)
    axes = ntuple(3) do i
        row = _stdisc_row(values, i)
        1 <= counts[i] <= length(row) && methods[i] in (0, 1) ||
            throw(ArgumentError("$path has an unsupported interpolation axis $i."))
        axis = Float64.(collect(row)[1:counts[i]])
        all(isfinite, axis) && all(>(0), diff(axis)) && (!logarithmic[i] || first(axis) > 0) ||
            throw(ArgumentError("$path has an invalid grid for interpolation axis $i."))
        axis
    end

    energies = hdus["ENERGIES"].data
    low = Float64.(_stdisc_column(energies, :ENERG_LO, path))
    high = Float64.(_stdisc_column(energies, :ENERG_HI, path))
    !isempty(low) && length(low) == length(high) && all(isfinite, low) && all(isfinite, high) &&
        first(low) >= 0 && all(low .< high) && all(high[1:end-1] .<= low[2:end]) ||
        throw(ArgumentError("$path has an invalid energy grid."))

    data = hdus["SPECTRA"].data
    locations = _stdisc_column(data, :PARAMVAL, path)
    fluxes = _stdisc_column(data, :INTPSPEC, path)
    shape = map(length, axes)
    rows = 3 * prod(shape)
    size(locations, 1) == size(fluxes, 1) == rows ||
        throw(ArgumentError("$path does not contain a complete I, Q, U grid."))
    spectra = Array{Float64}(undef, length(low), 3, shape...)
    seen = falses(shape)
    for row in 1:3:rows
        values = _stdisc_row(locations, row)
        length(values) == 3 || throw(ArgumentError("$path has an invalid PARAMVAL row $row."))
        indices = ntuple(3) do i
            index = searchsortedfirst(axes[i], values[i])
            index <= length(axes[i]) && axes[i][index] == values[i] ||
                throw(ArgumentError("$path has an off-grid PARAMVAL at row $row."))
            index
        end
        seen[indices...] && throw(ArgumentError("$path repeats a grid point at row $row."))
        seen[indices...] = true
        for (offset, stokes) in enumerate(order)
            i = row + offset - 1
            _stdisc_row(locations, i) == values ||
                throw(ArgumentError("$path has mismatched Stokes grid coordinates at row $i."))
            spectrum = _stdisc_row(fluxes, i)
            length(spectrum) == length(low) && all(isfinite, spectrum) ||
                throw(ArgumentError("$path has an invalid spectrum at row $i."))
            spectra[:, stokes, indices...] .= spectrum
        end
    end
    return (; axes, logarithmic, low, high, spectra)
end

"""
    STDisc(tables, stokes; K, size, photon_index, cos_incl, polarization_fraction,
           polarization_angle, position_angle, redshift)

Native additive model for distant, nearly neutral disc reflection. Load `tables`
with [`load_stdisc_tables`](@ref). Select `:I`, `:Q`, `:U`, or pass an IXPE dataset
as the second argument. Angles are in degrees. `K` is the common additive
normalization, and the polarization parameters describe the incident source.
"""
struct STDisc{T} <: SF.AbstractSpectralModel{T, SF.Additive}
    tables::STDiscTables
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

function _stdisc_fitparam(axis, initial)
    lo, hi = first(axis), last(axis)
    return SF.FitParam(clamp(initial, lo, hi); lower_limit=lo, upper_limit=hi, frozen=lo == hi)
end

function STDisc(
    tables::STDiscTables, stokes::Symbol;
    K=SF.FitParam(1.0),
    size=_stdisc_fitparam(tables.axes[1], 0.3),
    photon_index=_stdisc_fitparam(tables.axes[2], 2.0),
    cos_incl=_stdisc_fitparam(tables.axes[3], 0.775),
    polarization_fraction=SF.FitParam(0.0; upper_limit=1.0),
    polarization_angle=SF.FitParam(0.0; lower_limit=-90.0, upper_limit=90.0),
    position_angle=SF.FitParam(0.0; lower_limit=-90.0, upper_limit=90.0, frozen=true),
    redshift=SF.FitParam(0.0; lower_limit=-0.999, upper_limit=10.0, frozen=true),
)
    stokes in STOKES || throw(ArgumentError("Select :I, :Q, or :U for STDisc."))
    return STDisc(tables, stokes, K, size, photon_index, cos_incl, polarization_fraction,
                  polarization_angle, position_angle, redshift)
end

STDisc(tables::STDiscTables, data::IXPEData; kwargs...) =
    STDisc(tables, data.user_data.stokes; kwargs...)

function Base.copy(model::STDisc)
    parameters = (model.K, model.size, model.photon_index, model.cos_incl,
                  model.polarization_fraction, model.polarization_angle, model.position_angle, model.redshift)
    return STDisc(model.tables, model.stokes, map(copy, parameters)...)
end

function _stdisc_bracket(axis, value, logarithmic)
    length(axis) == 1 && return ((1, 1), (one(value), zero(value)))
    value = clamp(value, first(axis), last(axis))
    i = clamp(searchsortedlast(axis, value), 1, length(axis) - 1)
    lo, hi = axis[i], axis[i + 1]
    t = logarithmic ? log(value / lo) / log(hi / lo) : (value - lo) / (hi - lo)
    return ((i, i + 1), (one(t) - t, t))
end

function SF.invoke!(flux, energy, model::STDisc{<:Number})
    tables = model.tables
    coordinates = (model.size, model.photon_index, model.cos_incl)
    brackets = map(_stdisc_bracket, tables.axes, coordinates, tables.logarithmic)
    incident_angle = model.polarization_angle * (π / 90)
    q = model.polarization_fraction * cos(incident_angle)
    u = model.polarization_fraction * sin(incident_angle)
    basis_weights = (1 - q - u, q, u)
    sin_pa, cos_pa = sincos(model.position_angle * (π / 90))
    components, projection = if model.stokes === :I
        (1,), (one(cos_pa),)
    elseif model.stokes === :Q
        (2, 3), (cos_pa, -sin_pa)
    else
        (2, 3), (sin_pa, cos_pa)
    end

    # The basis tables already contain the integrated disc reflection.
    native = zeros(eltype(flux), length(tables.low))
    for corner in CartesianIndices((2, 2, 2))
        indices = ntuple(i -> brackets[i][1][corner[i]], 3)
        weight = prod(ntuple(i -> brackets[i][2][corner[i]], 3))
        for (component, rotation) in zip(components, projection)
            for (basis, coefficient) in zip(tables.spectra, basis_weights)
                values = @view basis[:, component, indices...]
                native .+= (weight * rotation * coefficient) .* values
            end
        end
    end

    # Integrate the shifted source-bin flux by fractional overlap. The additional
    # redshift factor accounts for time dilation in an XSPEC additive table.
    shift = 1 + model.redshift
    shift > 0 || throw(ArgumentError("STDisc redshift must be greater than -1."))
    for i in eachindex(flux)
        lo, hi = energy[i] * shift, energy[i + 1] * shift
        total = zero(eltype(flux))
        j = searchsortedlast(tables.high, lo) + 1
        while j <= length(native) && tables.low[j] < hi
            width = min(hi, tables.high[j]) - max(lo, tables.low[j])
            total += native[j] * width / (tables.high[j] - tables.low[j])
            j += 1
        end
        flux[i] = total / shift
    end
    return flux
end
