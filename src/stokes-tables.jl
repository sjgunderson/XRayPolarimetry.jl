const XSPEC_MODELDATA_URL = "https://heasarc.gsfc.nasa.gov/docs/software/xspec/modeldata.html"

struct StokesTables{N, S<:Tuple}
    axes::NTuple{N, Vector{Float64}}
    logarithmic::NTuple{N, Bool}
    low::Vector{Float64}
    high::Vector{Float64}
    spectra::S
end

function _stokes_paths(directory, filenames)
    paths = map(filenames) do filename
        root = joinpath(abspath(directory), filename)
        nested = joinpath(abspath(directory), "tables", filename)
        return isfile(root) || !isfile(nested) ? root : nested
    end
    return paths
end

function _find_stokes_files(directory, filenames)
    if isnothing(directory)
        headas = get(ENV, "HEADAS", "")
        standard = isempty(headas) ? "" : normpath(joinpath(headas, "..", "spectral", "modelData"))
        for candidate in (get(ENV, "MDATADIR", ""), standard)
            isempty(candidate) && continue
            paths = _stokes_paths(candidate, filenames)
            all(isfile, paths) && return paths
        end
        throw(ArgumentError(
            "Pass the model-data directory containing $(join(filenames, ", ")). See $XSPEC_MODELDATA_URL",
        ))
    end

    paths = _stokes_paths(directory, filenames)
    missing_paths = filter(path -> !isfile(path), paths)
    isempty(missing_paths) || throw(ArgumentError(
        "Missing STOKES model files: $(join(missing_paths, ", ")). See $XSPEC_MODELDATA_URL",
    ))
    return paths
end

function _load_stokes_tables(paths, dimensions::Val)
    grids = map(path -> _read_stokes_grid(path, dimensions), paths)
    reference = first(grids)
    for (path, grid) in zip(paths, grids)
        (grid.axes, grid.logarithmic, grid.low, grid.high) ==
            (reference.axes, reference.logarithmic, reference.low, reference.high) ||
            throw(ArgumentError("$path has a grid different from $(first(paths))."))
    end
    return StokesTables(reference.axes, reference.logarithmic, reference.low, reference.high,
                        map(grid -> grid.spectra, grids))
end

function _stokes_column(data, name::Symbol, path)
    key = findfirst(key -> uppercase(String(key)) == String(name), keys(data))
    isnothing(key) && throw(ArgumentError("$path is missing the $name column."))
    return data[key]
end

function _stokes_row(column, i)
    ndims(column) > 1 && return view(column, i, :)
    value = column[i]
    return value isa Number ? (value,) : value
end

function _read_stokes_grid(path, ::Val{N}) where {N}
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
    get(parameters.cards, "NINTPARM", 0) == N && get(parameters.cards, "NADDPARM", 0) == 0 ||
        throw(ArgumentError("$path must contain $N interpolation axes."))
    parameter_data = parameters.data
    methods = _stokes_column(parameter_data, :METHOD, path)
    counts = _stokes_column(parameter_data, :NUMBVALS, path)
    values = _stokes_column(parameter_data, :VALUE, path)
    length(methods) == length(counts) == size(values, 1) == N ||
        throw(ArgumentError("$path has inconsistent parameter axis lengths."))
    logarithmic = ntuple(i -> methods[i] == 1, N)
    axes = ntuple(N) do i
        row = _stokes_row(values, i)
        1 <= counts[i] <= length(row) && methods[i] in (0, 1) ||
            throw(ArgumentError("$path has an unsupported interpolation axis $i."))
        axis = Float64.(collect(row)[1:counts[i]])
        all(isfinite, axis) && all(>(0), diff(axis)) && (!logarithmic[i] || first(axis) > 0) ||
            throw(ArgumentError("$path has an invalid grid for interpolation axis $i."))
        axis
    end

    energies = hdus["ENERGIES"].data
    low = Float64.(_stokes_column(energies, :ENERG_LO, path))
    high = Float64.(_stokes_column(energies, :ENERG_HI, path))
    !isempty(low) && length(low) == length(high) && all(isfinite, low) && all(isfinite, high) &&
        first(low) >= 0 && all(low .< high) && all(high[1:end-1] .<= low[2:end]) ||
        throw(ArgumentError("$path has an invalid energy grid."))

    data = hdus["SPECTRA"].data
    locations = _stokes_column(data, :PARAMVAL, path)
    fluxes = _stokes_column(data, :INTPSPEC, path)
    shape = map(length, axes)
    rows = 3 * prod(shape)
    size(locations, 1) == size(fluxes, 1) == rows ||
        throw(ArgumentError("$path does not contain a complete I, Q, U grid."))
    value_type = eltype(_stokes_row(fluxes, 1))
    storage_type = value_type <: AbstractFloat ? value_type : Float64
    spectra = Array{storage_type}(undef, length(low), 3, shape...)
    seen = falses(shape)
    for row in 1:3:rows
        coordinates = _stokes_row(locations, row)
        length(coordinates) == N || throw(ArgumentError("$path has an invalid PARAMVAL row $row."))
        indices = ntuple(N) do i
            index = searchsortedfirst(axes[i], coordinates[i])
            index <= length(axes[i]) && axes[i][index] == coordinates[i] ||
                throw(ArgumentError("$path has an off-grid PARAMVAL at row $row."))
            index
        end
        seen[indices...] && throw(ArgumentError("$path repeats a grid point at row $row."))
        seen[indices...] = true
        for (offset, stokes) in enumerate(order)
            i = row + offset - 1
            _stokes_row(locations, i) == coordinates ||
                throw(ArgumentError("$path has mismatched Stokes grid coordinates at row $i."))
            spectrum = _stokes_row(fluxes, i)
            length(spectrum) == length(low) && all(isfinite, spectrum) ||
                throw(ArgumentError("$path has an invalid spectrum at row $i."))
            spectra[:, stokes, indices...] .= spectrum
        end
    end
    return (; axes, logarithmic, low, high, spectra)
end

function _stokes_fitparam(axis, initial)
    lo, hi = first(axis), last(axis)
    return SF.FitParam(clamp(initial, lo, hi); lower_limit=lo, upper_limit=hi, frozen=lo == hi)
end

function _stokes_bracket(axis, value, logarithmic)
    length(axis) == 1 && return ((1, 1), (one(value), zero(value)))
    value = clamp(value, first(axis), last(axis))
    i = clamp(searchsortedlast(axis, value), 1, length(axis) - 1)
    lo, hi = axis[i], axis[i + 1]
    t = logarithmic ? log(value / lo) / log(hi / lo) : (value - lo) / (hi - lo)
    return ((i, i + 1), (one(t) - t, t))
end

function _incident_stokes(fraction, angle)
    phase = angle * (π / 90)
    return fraction * cos(phase), fraction * sin(phase)
end

function _stokes_projection(stokes, angle)
    s, c = sincos(angle * (π / 90))
    stokes === :I && return (1,), (one(c),)
    stokes === :Q && return (2, 3), (c, -s)
    return (2, 3), (s, c)
end

function _reflect_stokes!(flux, energy, tables::StokesTables{N}, coordinates,
                          basis_weights, stokes, position_angle, redshift) where {N}
    shift = 1 + redshift
    shift > 0 || throw(ArgumentError("STOKES redshift must be greater than -1."))
    brackets = map(_stokes_bracket, tables.axes, coordinates, tables.logarithmic)
    components, projection = _stokes_projection(stokes, position_angle)
    shape = ntuple(i -> min(2, length(tables.axes[i])), N)

    native = zeros(eltype(flux), length(tables.low))
    for corner in CartesianIndices(shape)
        indices = ntuple(i -> brackets[i][1][corner[i]], N)
        weight = prod(ntuple(i -> brackets[i][2][corner[i]], N))
        for (component, rotation) in zip(components, projection)
            for (basis, coefficient) in zip(tables.spectra, basis_weights)
                values = @view basis[:, component, indices...]
                native .+= (weight * rotation * coefficient) .* values
            end
        end
    end

    # Rebin integrated rest-frame flux by fractional overlap, then apply time dilation.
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
