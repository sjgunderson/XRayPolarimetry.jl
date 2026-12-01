using SpectralFitting
using XRayPolarimetry

# Pass three PHA files per detector. Any file order is accepted.
isempty(ARGS) && error("Usage: julia --project=. examples/fit_ixpe.jl I.pha Q.pha U.pha [more triplets]")

observation = load_ixpe(ARGS; energy=(2.0, 8.0))
intensity = PowerLaw(K=FitParam(0.1), a=FitParam(2.0))
polarization = ConstantPolarization(fraction=0.1, angle=20.0)
problem = ixpe_problem(observation, intensity, polarization)
result = fit(problem, LevenbergMarquadt(); stat=ChiSquared())

fitted = fitted_polarization(result)
println("Polarization fraction = ", fitted.fraction)
println("Position angle (deg)  = ", fitted.angle)
println("Total chi-square      = ", sum(result.stats))

for spectrum in stokes_predictions(result)
    println(
        "DU", spectrum.detector, " ", spectrum.stokes, "  ",
        length(spectrum.channel), " channels  chi-square = ",
        sum(abs2, spectrum.residual),
    )
end
