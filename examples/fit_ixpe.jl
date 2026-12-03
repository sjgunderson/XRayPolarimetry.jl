using SpectralFitting
using XRayPolarimetry

# Pass three PHA files per detector. Any file order is accepted.
isempty(ARGS) && error("Usage: julia --project=. examples/fit_ixpe.jl I.pha Q.pha U.pha [more triplets]")

spectra = sort(load_ixpe.(ARGS); by=data -> (data.user_data.detector, data.user_data.stokes))
source = PowerLaw(K=FitParam(0.1), a=FitParam(2.0))
constant_pol(data) = ConstantPolarization(data; angle=FitParam(20.0; lower_limit=-Inf))
problem = build_ixpe_problem(spectra, source, constant_pol, (:fraction, :angle))

result = fit(problem, LevenbergMarquadt(); stat=ChiSquared())
display(result)

for (i, data) in enumerate(spectra)
    println(
        SpectralFitting.make_label(data), "  ", count(data.data_mask),
        " channels  chi-square = ", result.stats[i],
    )
end
