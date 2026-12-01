using SpectralFitting
using XRayPolarimetry

# Pass three PHA files per detector. Any file order is accepted.
isempty(ARGS) && error("Usage: julia --project=. examples/fit_ixpe.jl I.pha Q.pha U.pha [more triplets]")

spectra = sort(load_ixpe.(ARGS); by=data -> (data.user_data.detector, data.user_data.stokes))
detectors = unique([data.user_data.detector for data in spectra])
indices = Dict((data.user_data.detector, data.user_data.stokes) => i for (i, data) in enumerate(spectra))
if length(indices) != length(spectra) ||
        !all(haskey(indices, (du, stokes)) for du in detectors for stokes in (:I, :Q, :U))
    error("Provide one I, Q, and U PHA per detector.")
end

source = PowerLaw(K=FitParam(0.1), a=FitParam(2.0))
models = map(spectra) do data
    scale = Constant(value=FitParam(1.0; frozen=data.user_data.detector == first(detectors)))
    data.user_data.stokes === :I && return scale * source
    polarization = ConstantPolarization(data; angle=FitParam(20.0; lower_limit=-Inf))
    return scale * (polarization * source)
end
problem = FittingProblem(map(=>, models, spectra)...)
bindall!(problem, (:a1, :K), (:a1, :a))

polarized = findall(data -> data.user_data.stokes !== :I, spectra)
for parameter in (:fraction, :angle), i in polarized[2:end]
    bind!(problem, (first(polarized), :m2, parameter) => (i, :m2, parameter))
end
for du in detectors[2:end]
    i, q, u = (indices[(du, stokes)] for stokes in (:I, :Q, :U))
    bind!(problem, (i, :m1, :value) => (q, :m1, :value) => (u, :m1, :value))
end

result = fit(problem, LevenbergMarquadt(); stat=ChiSquared())
display(result)

for (i, data) in enumerate(spectra)
    println(
        SpectralFitting.make_label(data), "  ", count(data.data_mask),
        " channels  chi-square = ", result.stats[i],
    )
end
