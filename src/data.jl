const STOKES = (:I, :Q, :U)
struct IXPEStokes end
const IXPEData = SF.SpectralData{T, IXPEStokes, D} where {T, D}

"""
    load_ixpe(pha; response=nothing, ancillary=nothing, energy=(2.0, 8.0))

Load an IXPE I, Q, or U PHA as a SpectralFitting `SpectralData`. Read the detector
and Stokes tags into `data.user_data`. By default, use the PHA's `RESPFILE` and
`ANCRFILE`; supply paths to override them. Select native channels by centers
in keV. The ancillary file must be an ARF for I or an MRF for Q and U.
"""
function load_ixpe(pha::AbstractString; response=nothing, ancillary=nothing, energy=(2.0, 8.0))
    lower, upper = energy
    isfinite(lower) && isfinite(upper) && 0 <= lower < upper ||
        throw(ArgumentError("energy must contain increasing, nonnegative bounds in keV."))
    pha = abspath(pha)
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

    rmf_ref, ancillary_ref = response_references(pha, header, (response, ancillary))
    rmf_path = response_path(pha, response, rmf_ref, "RESPFILE", "response")
    ancillary_path = response_path(
        pha, ancillary, ancillary_ref, "ANCRFILE", "ancillary",
    )
    validate_response_suffixes(rmf_path, ancillary_path, stokes)

    spectrum = SF.OGIP.read_spectrum(pha)
    rmf = SF.OGIP.read_rmf(rmf_path)
    area = SF.OGIP.read_ancillary_response(ancillary_path)
    return prepare_spectrum(pha, (; detector, stokes), spectrum, rmf, area, energy)
end

function response_references(pha, header, overrides)
    keywords = ("RESPFILE", "ANCRFILE")
    if header isa AbstractVector{<:FITSFiles.Card}
        cards = header
    else
        values = map(keywords, overrides) do keyword, override
            isnothing(override) ? get(header, keyword, "") : ""
        end
        # FITSIO can return just the first card of a continued string.
        any(value -> value isa AbstractString && endswith(rstrip(value), '&'), values) ||
            return values
        cards = open(pha) do io
            read(io, FITSFiles.HDU)
            read(io, FITSFiles.HDU).cards
        end
    end
    return map(keywords, overrides) do keyword, override
        isnothing(override) ? continued_path(cards, keyword) : ""
    end
end

function continued_path(cards, keyword)
    first_card = findfirst(card -> card.key == keyword, cards)
    isnothing(first_card) && return ""

    # FITSFiles parses each fragment and records its continuation marker
    # separately. In its 0.3 releases get(cards, keyword) returns one fragment.
    last_card = first_card
    while last_card < lastindex(cards) && cards[last_card].format.ampr > 0 &&
            cards[last_card + 1] isa FITSFiles.Card{FITSFiles.Continue}
        last_card += 1
    end
    value = join(card.value for card in view(cards, first_card:last_card))
    return cards[last_card].format.ampr > 0 ? value * "&" : value
end

function response_path(pha, override, reference, keyword, argument)
    if !isnothing(override)
        isfile(override) ||
            throw(ArgumentError("$pha: $argument override $override does not exist."))
        return String(override)
    end
    reference = strip(reference)
    if !(uppercase(reference) in ("", "NONE", "CALDB"))
        for path in (joinpath(dirname(pha), reference), joinpath(dirname(pha), basename(reference)))
            isfile(path) && return path
        end
    end
    throw(ArgumentError("$pha: cannot resolve $keyword ($reference). Pass $argument to load_ixpe."))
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

function validate_true_energy(pha, response, ancillary)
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
    return nothing
end

function align_response(pha, channels, response)
    allunique(channels) || throw(ArgumentError("$pha has duplicate PHA channel IDs."))
    allunique(response.channels) || throw(ArgumentError("$pha has duplicate RMF channel IDs."))
    channels == response.channels && return response

    # IXPE channel IDs start at zero. Index the matrix by row position.
    rows = Dict(channel => i for (i, channel) in enumerate(response.channels))
    indices = map(channels) do channel
        haskey(rows, channel) ||
            throw(ArgumentError("$pha channel $channel is missing from RMF EBOUNDS."))
        return rows[channel]
    end
    return SF.ResponseMatrix(
        response.matrix[indices, :], response.channels[indices],
        response.channel_bins_low[indices], response.channel_bins_high[indices],
        response.bins_low, response.bins_high,
    )
end

function prepare_spectrum(pha, metadata, spectrum, response, ancillary, energy)
    spectrum.error_statistics === SF.ErrorStatistics.Numeric ||
        throw(ArgumentError("$pha needs a STAT_ERR column for the Stokes fit."))
    isfinite(spectrum.area_scale) && spectrum.area_scale > 0 ||
        throw(ArgumentError("$pha has an invalid AREASCAL."))
    if spectrum.units == SF.SpectralUnits._counts()
        isfinite(spectrum.exposure_time) && spectrum.exposure_time > 0 ||
            throw(ArgumentError("$pha needs a positive EXPOSURE for COUNTS."))
    end
    validate_true_energy(pha, response, ancillary)
    response = align_response(pha, spectrum.channels, response)
    data = SF.SpectralData(spectrum, response; ancillary, tag=IXPEStokes(), user_data=metadata)
    # Preserve both bounds for PHA files with gaps in detector channel IDs.
    data.energy_low .= response.channel_bins_low
    data.energy_high .= response.channel_bins_high
    SF.set_units!(data, SF.SpectralUnits._rate())
    SF.rescale!(data)

    lower, upper = energy
    for (i, center) in enumerate(SF.spectrum_energy(data))
        rate, error = spectrum.data[i], spectrum.errors[i]
        if !(lower <= center <= upper) || spectrum.quality[i] != 0 || (iszero(rate) && iszero(error))
            data.data_mask[i] = false
        elseif !(isfinite(rate) && error > 0 && isfinite(error^2) && error^2 > 0)
            channel = spectrum.channels[i]
            throw(ArgumentError("$pha channel $channel has invalid signal or STAT_ERR."))
        end
    end
    any(data.data_mask) || throw(ArgumentError("$pha has no usable channels in $(lower)–$(upper) keV."))
    return data
end

SF.make_label(data::IXPEData) = "IXPE DU$(data.user_data.detector) Stokes $(data.user_data.stokes)"

# Use the stored units so the native chi-squared path squares the supplied errors
# without a separate change of units for the variance.
SF.preferred_units(data::IXPEData, ::SF.ChiSquared) = SF.objective_units(data)
function SF.preferred_units(::Type{<:IXPEData}, ::SF.Cash)
    throw(ArgumentError("IXPE Stokes spectra use ChiSquared() with their supplied STAT_ERR."))
end
