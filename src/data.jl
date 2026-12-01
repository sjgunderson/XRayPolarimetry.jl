const STOKES = (:I, :Q, :U)

"""
    IXPEFiles(pha; rmf=nothing, ancillary=nothing)

Paths for one IXPE Stokes spectrum. By default, use the PHA's `RESPFILE` and
`ANCRFILE`. Use `ancillary` to override the ARF for I or the MRF for Q and U.
"""
struct IXPEFiles
    pha::String
    rmf::Union{String, Nothing}
    ancillary::Union{String, Nothing}
end

IXPEFiles(pha::AbstractString; rmf=nothing, ancillary=nothing) =
    IXPEFiles(pha, rmf, ancillary)

struct StokesSpectrum <: SF.AbstractDataset
    detector::Int
    stokes::Symbol
    channels::Vector{Int}
    channel_energy::Vector{Float64}
    rate::Vector{Float64}
    variance::Vector{Float64}
    model_energy::Vector{Float64}
    response::SparseMatrixCSC{Float64, Int}
end

"""A collection of complete I, Q, U triplets from one IXPE observation."""
struct IXPEObservation
    spectra::Vector{StokesSpectrum}

    function IXPEObservation(spectra::Vector{StokesSpectrum})
        isempty(spectra) && throw(ArgumentError("Provide at least one IXPE Stokes triplet."))
        ordered = sort(spectra; by=s -> (s.detector, s.stokes))
        for detector in unique(s.detector for s in ordered)
            components = Tuple(s.stokes for s in ordered if s.detector == detector)
            components == STOKES ||
                throw(ArgumentError("DU$detector needs exactly one I, Q, and U spectrum."))
        end
        return new(ordered)
    end
end

"""
    load_ixpe(files; energy=(2.0, 8.0))

Load prepared, unnormalized Stokes PHA spectra for one or more IXPE detector
units. Each element of `files` is a PHA path or an [`IXPEFiles`](@ref)
with response overrides. Identify the detector and Stokes component from
`DETNAM` and `XFLT0001`. Select native channels by their centers in keV.
"""
function load_ixpe(files; energy=(2.0, 8.0))
    lower, upper = energy
    isfinite(lower) && isfinite(upper) && 0 <= lower < upper ||
        throw(ArgumentError("energy must contain increasing, nonnegative bounds in keV."))
    spectra = StokesSpectrum[
        load_spectrum(file isa IXPEFiles ? file : IXPEFiles(file), lower, upper)
        for file in files
    ]
    return IXPEObservation(spectra)
end

function load_spectrum(files::IXPEFiles, lower, upper)
    pha = abspath(files.pha)
    header = SF.read_fits_header(pha)
    detector_tag = strip(get(header, "DETNAM", ""))
    stokes_tag = strip(get(header, "XFLT0001", ""))
    detector_match = match(r"^DU\s*([1-3])$"i, detector_tag)
    stokes_match = match(r"^Stokes\s*:\s*([012])$"i, stokes_tag)
    isnothing(detector_match) && throw(ArgumentError("$pha needs a DU1, DU2, or DU3 DETNAM."))
    isnothing(stokes_match) && throw(ArgumentError("$pha needs XFLT0001 = Stokes:0, 1, or 2."))
    detector = parse(Int, only(detector_match.captures))
    stokes = STOKES[parse(Int, only(stokes_match.captures)) + 1]

    background = uppercase(strip(get(header, "BACKFILE", "")))
    background in ("", "NONE") ||
        throw(ArgumentError("$pha links a background spectrum. Supply a prepared background-subtracted or background-free PHA."))

    rmf_path = response_path(pha, files.rmf, get(header, "RESPFILE", ""), "RESPFILE", "rmf")
    ancillary_path = response_path(
        pha, files.ancillary, get(header, "ANCRFILE", ""), "ANCRFILE", "ancillary",
    )
    validate_response_suffixes(rmf_path, ancillary_path, stokes)

    spectrum = SF.OGIP.read_spectrum(pha)
    response = SF.OGIP.read_rmf(rmf_path)
    ancillary = SF.OGIP.read_ancillary_response(ancillary_path)
    return prepare_spectrum(pha, detector, stokes, spectrum, response, ancillary, lower, upper)
end

function response_path(pha, override, reference, keyword, argument)
    if !isnothing(override)
        isfile(override) ||
            throw(ArgumentError("$pha: $argument override $override does not exist."))
        return override
    end
    reference = strip(reference)
    if !(uppercase(reference) in ("", "NONE", "CALDB"))
        for path in (joinpath(dirname(pha), reference), joinpath(dirname(pha), basename(reference)))
            isfile(path) && return path
        end
    end
    throw(ArgumentError("$pha: cannot resolve $keyword ($reference). Set $argument in IXPEFiles."))
end

function response_suffix(path)
    path = lowercase(path)
    return splitext(endswith(path, ".gz") ? first(splitext(path)) : path)[2]
end

function validate_response_suffixes(rmf_path, ancillary_path, stokes)
    response_suffix(rmf_path) == ".rsp" &&
        throw(ArgumentError("Supply a redistribution-only RMF for $stokes."))
    suffix = response_suffix(ancillary_path)
    incompatible = stokes === :I ? (".mrf", ".modf") : (".arf", ".modf")
    if suffix in incompatible
        expected = stokes === :I ? "ARF" : "MRF"
        throw(ArgumentError("Stokes $stokes needs an $expected. Received $ancillary_path."))
    end
    return nothing
end

function true_energy_grid(pha, response, ancillary)
    low = response.bins_low
    high = response.bins_high
    bins = length(low)
    bins > 0 && bins == length(high) == size(response.matrix, 2) ||
        throw(ArgumentError("$pha has an invalid RMF true-energy grid."))
    same_edges(a, b) = length(a) == length(b) &&
        all(isapprox.(a, b; atol=1e-8, rtol=1e-6))
    if !(all(isfinite, low) && all(isfinite, high) && issorted(low) &&
            all(high .> low) && same_edges(view(low, 2:bins), view(high, 1:(bins - 1))))
        throw(ArgumentError("$pha needs contiguous, increasing RMF true-energy bins."))
    end
    if !(same_edges(low, ancillary.bins_low) && same_edges(high, ancillary.bins_high) &&
            length(ancillary.effective_area) == bins)
        throw(ArgumentError("$pha has mismatched RMF and ancillary true-energy grids."))
    end
    all(x -> isfinite(x) && x >= 0, ancillary.effective_area) ||
        throw(ArgumentError("$pha has invalid ancillary response values."))
    return vcat(low, last(high))
end

function prepare_spectrum(pha, detector, stokes, spectrum, response, ancillary, lower, upper)
    spectrum.error_statistics === SF.ErrorStatistics.Numeric ||
        throw(ArgumentError("$pha needs a STAT_ERR column for the Stokes fit."))
    isfinite(spectrum.area_scale) && spectrum.area_scale > 0 ||
        throw(ArgumentError("$pha has an invalid AREASCAL."))
    exposure = if spectrum.units == SF.SpectralUnits._counts()
        isfinite(spectrum.exposure_time) && spectrum.exposure_time > 0 ||
            throw(ArgumentError("$pha needs a positive EXPOSURE for COUNTS."))
        spectrum.exposure_time
    else
        1.0
    end
    scale = inv(exposure) / spectrum.area_scale
    energy = true_energy_grid(pha, response, ancillary)

    response_rows = Dict(channel => row for (row, channel) in enumerate(response.channels))
    length(response_rows) == length(response.channels) ||
        throw(ArgumentError("$pha has duplicate channel IDs in the RMF."))
    allunique(spectrum.channels) ||
        throw(ArgumentError("$pha has duplicate PHA channel IDs."))

    channels = Int[]
    centers = Float64[]
    rates = Float64[]
    variances = Float64[]
    rows = Int[]
    for i in sortperm(spectrum.channels)
        channel = spectrum.channels[i]
        row = get(response_rows, channel, 0)
        row > 0 || throw(ArgumentError("$pha channel $channel is missing from RMF EBOUNDS."))
        center = (response.channel_bins_low[row] + response.channel_bins_high[row]) / 2
        lower <= center <= upper && spectrum.quality[i] == 0 || continue

        rate = spectrum.data[i] * scale
        error = spectrum.errors[i] * scale
        if iszero(rate) && iszero(error)
            continue
        end
        variance = error^2
        if !(isfinite(rate) && isfinite(variance) && error > 0 && variance > 0)
            throw(ArgumentError("$pha channel $channel has invalid signal or STAT_ERR."))
        end
        push!(channels, channel)
        push!(centers, center)
        push!(rates, rate)
        push!(variances, variance)
        push!(rows, row)
    end
    isempty(rows) && throw(ArgumentError("$pha has no usable channels in $lower–$upper keV."))
    folded = sparse(SF.fold_ancillary(response, ancillary))[rows, :]
    return StokesSpectrum(detector, stokes, channels, centers, rates, variances, energy, folded)
end

SF.supports(::Type{StokesSpectrum}) = (SF.ContiguouslyBinned(),)
SF.error_statistic(::StokesSpectrum) = SF.ErrorStatistics.Numeric
SF.make_label(s::StokesSpectrum) = "IXPE DU$(s.detector) Stokes $(s.stokes)"
SF.make_objective(::SF.ContiguouslyBinned, s::StokesSpectrum) = s.rate
SF.make_objective_variance(::SF.ContiguouslyBinned, s::StokesSpectrum) = s.variance
SF.make_model_domain(::SF.ContiguouslyBinned, s::StokesSpectrum) = s.model_energy
SF.make_output_domain(::SF.ContiguouslyBinned, s::StokesSpectrum) = s.channel_energy

function SF.preferred_units(::Type{StokesSpectrum}, stat::SF.AbstractStatistic)
    stat isa SF.ChiSquared ||
        throw(ArgumentError("IXPE Stokes spectra use ChiSquared() with their supplied STAT_ERR."))
    return SF.SpectralUnits._rate()
end

function SF.objective_transformer(::SF.ContiguouslyBinned, s::StokesSpectrum)
    fold(_, flux) = s.response * vec(flux)
    fold(output, _, flux) = mul!(vec(output), s.response, vec(flux))
    return fold
end
