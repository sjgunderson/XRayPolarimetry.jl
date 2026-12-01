using Test
using SparseArrays
using SpectralFitting
using XRayPolarimetry

const SF = SpectralFitting
const XP = XRayPolarimetry

@testset "Native channels and modulation response" begin
    redistribution = sparse([0.8 0.1; 0.2 0.9])
    response = SF.ResponseMatrix(
        redistribution, [0, 1], [2.0, 3.0], [3.0, 4.0], [2.0, 3.0], [3.0, 4.0],
    )
    ancillary = SF.AncillaryResponse([2.0, 3.0], [3.0, 4.0], [2.0, 3.0])
    # Use reversed channel IDs so alignment must follow CHANNEL instead of row order.
    raw = SF.Spectrum{Float64}(
        [1, 0], [0, 0], [-1, 1], [-8.0, 6.0], SF.SpectralUnits._counts(),
        2.0, 1.0, 2.0, SF.ErrorStatistics.Numeric, [2.0, 4.0], 0.0, "IXPE", "GPD",
    )
    spectrum = XP.prepare_spectrum("fixture", 1, :Q, raw, response, ancillary, 2.0, 4.0)
    @test spectrum.channels == [0, 1]
    @test spectrum.rate == [1.5, -2.0]
    @test spectrum.variance == [1.0, 0.25]
    @test spectrum.response ≈ redistribution * sparse([2.0 0.0; 0.0 3.0])
    @test_throws ArgumentError XP.validate_response_suffixes("du1.rmf", "du1.arf", :Q)
    shifted = SF.AncillaryResponse([2.1, 3.0], [3.0, 4.0], [2.0, 3.0])
    @test_throws ArgumentError XP.prepare_spectrum("fixture", 1, :Q, raw, response, shifted, 2.0, 4.0)
end

@testset "Joint fit and shared Stokes parameters" begin
    energy = collect(2.0:1.0:8.0)
    centers = (energy[1:(end - 1)] .+ energy[2:end]) ./ 2
    channels = collect(0:5)
    truth = PowerLaw(K=FitParam(0.4), a=FitParam(1.8))
    intensity = invokemodel(energy, truth)
    fraction, angle = 0.24, -32.0
    factors = (1.0, fraction * cosd(2angle), fraction * sind(2angle))
    arf = sparse(1:6, 1:6, [90.0, 96.0, 98.0, 100.0, 104.0, 84.0])
    mrf = sparse(1:6, 1:6, [18.0, 25.0, 30.0, 40.0, 45.0, 42.0])
    spectra = XP.StokesSpectrum[]
    for (detector, scale) in ((2, 0.87), (1, 1.0))
        for (stokes, factor) in reverse(collect(zip(XP.STOKES, factors)))
            response = stokes === :I ? arf : mrf
            rate = scale * factor .* (response * intensity)
            push!(spectra, XP.StokesSpectrum(
                detector, stokes, channels, centers, rate, fill(0.04, 6), energy, response,
            ))
        end
    end
    @test_throws ArgumentError IXPEObservation(spectra[1:2])
    observation = IXPEObservation(spectra)
    at_truth = ixpe_problem(observation, truth, ConstantPolarization(; fraction, angle))
    fixed = stokes_predictions(at_truth)
    @test [s.stokes for s in fixed] == [:I, :Q, :U, :I, :Q, :U]
    @test all(s -> s.predicted ≈ s.observed, fixed[1:3])
    @test all(<(0), fixed[3].predicted)

    initial = PowerLaw(K=FitParam(0.3), a=FitParam(1.7))
    problem = ixpe_problem(observation, initial, ConstantPolarization(fraction=0.2, angle=-25))
    @test length(SF.FittingConfig(problem).u0) == 5
    result = fit(problem, LevenbergMarquadt(); stat=ChiSquared())
    recovered = fitted_polarization(result)
    @test recovered.fraction ≈ fraction atol=1e-6
    @test recovered.angle ≈ angle atol=1e-4
    @test sum(result.stats) < 1e-8
    fitted = stokes_predictions(result)
    @test all(s -> isapprox(s.predicted, s.observed; atol=1e-5), fitted)
end
