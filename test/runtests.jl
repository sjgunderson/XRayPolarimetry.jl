using Test
using SparseArrays
using SpectralFitting
using XRayPolarimetry
import FITSFiles

const SF = SpectralFitting
const XP = XRayPolarimetry

function write_stokes_fixture(spectrum_at, path, axes; methods=zeros(Int32, length(axes)))
    dimensions = length(axes)
    points = reverse(vec(collect(Iterators.product(axes...))))
    order = (3, 1, 2)
    locations = Matrix{Float32}(undef, 3 * length(points), dimensions)
    fluxes = Matrix{Float32}(undef, 3 * length(points), 2)
    for (j, point) in enumerate(points)
        spectrum = spectrum_at(point)
        for (k, stokes) in enumerate(order)
            row = 3 * (j - 1) + k
            locations[row, :] .= point
            fluxes[row, :] .= (spectrum[stokes], 2 * spectrum[stokes])
        end
    end
    counts = Int32[length(axis) for axis in axes]
    values = zeros(Float32, dimensions, maximum(counts))
    for (i, axis) in enumerate(axes)
        values[i, 1:length(axis)] .= axis
    end
    open(path, "w") do io
        primary = FITSFiles.Card[
            FITSFiles.Card("NXFLTEXP", 3), FITSFiles.Card("REDSHIFT", true),
        ]
        for (k, stokes) in enumerate(order)
            push!(primary, FITSFiles.Card("XFXP000$k", "Stokes:$(stokes-1)"))
        end
        write(io, FITSFiles.HDU(FITSFiles.Primary, missing, primary))
        write(io, FITSFiles.HDU(FITSFiles.Bintable,
            (METHOD=methods, NUMBVALS=counts, VALUE=values),
            FITSFiles.Card[FITSFiles.Card("EXTNAME", "PARAMETERS"),
                FITSFiles.Card("NINTPARM", dimensions), FITSFiles.Card("NADDPARM", 0)]))
        write(io, FITSFiles.HDU(FITSFiles.Bintable,
            (ENERG_LO=Float32[2, 4], ENERG_HI=Float32[4, 8]),
            FITSFiles.Card[FITSFiles.Card("EXTNAME", "ENERGIES")]))
        write(io, FITSFiles.HDU(FITSFiles.Bintable,
            (PARAMVAL=locations, INTPSPEC=fluxes),
            FITSFiles.Card[FITSFiles.Card("EXTNAME", "SPECTRA")]))
    end
end

@testset "Long FITS response paths" begin
    mktempdir() do directory
        pha = joinpath(directory, "test_pol_du1_pha1.fits")
        origin = "/opt/anaconda3/envs/ixpe/lib/python3.13/site-packages/ixpeobssim/ca"
        rmf_name = "du1_v012.rmf"
        arf_name = "du1_v012.arf"
        cards = FITSFiles.Card[
            FITSFiles.Card("EXTNAME", "SPECTRUM"),
            FITSFiles.Card("LONGSTRN", "OGIP 1.0"),
            parse(FITSFiles.Card, rpad("RESPFILE= '$origin&'", 80)),
            parse(FITSFiles.Card, rpad("CONTINUE  'ldb/ixpe/gpd/cpf/rmf/&'", 80)),
            parse(FITSFiles.Card, rpad("CONTINUE  '$rmf_name' / Redistribution", 80)),
            parse(FITSFiles.Card, rpad("ANCRFILE= '$origin&'", 80)),
            parse(FITSFiles.Card, rpad("CONTINUE  'ldb/ixpe/gpd/cpf/arf/$arf_name'", 80)),
        ]
        open(pha, "w") do io
            write(io, FITSFiles.HDU(FITSFiles.Primary))
            write(io, FITSFiles.HDU(FITSFiles.Bintable, (CHANNEL=Int16[0],), cards))
        end

        header = SF.read_fits_header(pha)
        rmf_ref, arf_ref = XP.response_references(pha, header, (nothing, nothing))
        @test rmf_ref == origin * "ldb/ixpe/gpd/cpf/rmf/" * rmf_name
        @test arf_ref == origin * "ldb/ixpe/gpd/cpf/arf/" * arf_name
        @test XP.response_references(pha, cards, (nothing, nothing)) == (rmf_ref, arf_ref)
        fragments = Dict("RESPFILE" => origin * "&", "ANCRFILE" => origin * "&")
        @test XP.response_references(pha, fragments, (nothing, nothing)) == (rmf_ref, arf_ref)
        @test XP.response_references(pha, header, ("override.rmf", nothing)) == ("", arf_ref)

        rmf = touch(joinpath(directory, rmf_name))
        arf = touch(joinpath(directory, arf_name))
        @test XP.response_path(pha, nothing, rmf_ref, "RESPFILE", "response") == rmf
        @test XP.response_path(pha, nothing, arf_ref, "ANCRFILE", "ancillary") == arf
        @test XP.response_references(pha, Dict("RESPFILE" => rmf_name), (nothing, nothing)) ==
              (rmf_name, "")

        literal = FITSFiles.Card[parse(FITSFiles.Card, rpad("RESPFILE= 'a&'", 80))]
        @test XP.continued_path(literal, "RESPFILE") == "a&"
    end
end

@testset "XSPEC energy-dependent polarization" begin
    energy = [0.5, 1.0, 2.0, 4.0, 8.0]
    linear = (
        fraction=FitParam(0.1), fraction_slope=FitParam(0.5; lower_limit=-Inf),
        angle=FitParam(30.0; lower_limit=-Inf), angle_slope=FitParam(-11.0; lower_limit=-Inf),
    )
    power = (
        fraction=FitParam(0.28), fraction_index=FitParam(-0.6; lower_limit=-Inf),
        angle=FitParam(27.0; lower_limit=-Inf), angle_index=FitParam(0.4; lower_limit=-Inf),
    )

    # Reference factors from HEASARC's pollin, polpow, and calcpol at the lower
    # bin edges. The linear fixture also exercises fractions below 0 and above 1.
    @test invokemodel(energy, LinearPolarization(:Q; linear...)) ≈ [
        -0.04883522316857351, 0.05000000000000002, 0.4728064521640331, 1.5912350325892373,
    ]
    @test invokemodel(energy, LinearPolarization(:U; linear...)) ≈ [
        -0.1418277863398975, 0.08660254037844387, 0.3693968851953950, -0.16724554122824556,
    ]
    @test invokemodel(energy, PowerLawPolarization(:Q; power...)) ≈ [
        0.05936940492466756, 0.1645798706418925, 0.3206665868228777, 0.5513050142522058,
    ]
    @test invokemodel(energy, PowerLawPolarization(:U; power...)) ≈ [
        0.1749310030843559, 0.2265247584249853, 0.2780087087824786, 0.3314520509496882,
    ]

    pivot = 2.0
    repivoted = (;
        E0=pivot,
        fraction=FitParam(power.fraction.value * pivot^(-power.fraction_index.value)),
        fraction_index=power.fraction_index,
        angle=FitParam(power.angle.value * pivot^(-power.angle_index.value)),
        angle_index=power.angle_index,
    )
    for stokes in (:Q, :U)
        model = PowerLawPolarization(stokes; repivoted...)
        @test copy(model).E0 == pivot
        @test !(:E0 in SF.parameter_names(model))
        @test invokemodel(energy, model) ≈ invokemodel(energy, PowerLawPolarization(stokes; power...))
    end
    @test_throws ArgumentError PowerLawPolarization(:Q; E0=0.0)
    @test_throws ArgumentError PowerLawPolarization(:Q; E0=Inf)

    source = PowerLaw()
    expected_flux = invokemodel(energy, source)
    for model in (LinearPolarization(:Q; linear...), PowerLawPolarization(:U; power...))
        expected = invokemodel(energy, model) .* expected_flux
        @test invokemodel(energy, model * source) ≈ expected
    end
end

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
    metadata = (detector=1, stokes=:Q)
    data = XP.prepare_spectrum("fixture", metadata, raw, response, ancillary, (2.0, 4.0))
    @test data isa SF.SpectralData
    @test LinearPolarization(data).stokes === :Q
    @test PowerLawPolarization(data).stokes === :Q
    @test data.spectrum.channels == [1, 0]
    @test SF.spectrum_energy(data) == [3.5, 2.5]
    @test data.data_mask == trues(2)
    layout = SF.with_units(SF.ContiguouslyBinned(), SF.preferred_units(data, ChiSquared()))
    @test SF.make_objective(layout, data) == [-2.0, 1.5]
    @test SF.make_objective_variance(layout, data) == [0.25, 1.0]
    @test SF.response_matrix(data) ≈ redistribution[[2, 1], :] * sparse([2.0 0.0; 0.0 3.0])
    data.data_mask[2] = false
    curve = only(XP._stokes_plot_series(data, (1,)))
    @test (curve.detector, curve.stokes) == (1, :Q)
    @test curve.x == [3.5] && curve.low == [3.0] && curve.high == [4.0]
    @test curve.observed == [-2.0] && curve.error == [0.5] && isnothing(curve.model)
    wavelength = only(XP._stokes_plot_series(data, 1; stokes=:Q, xaxis=:wavelength))
    @test only(wavelength.low) ≈ 12.39841984332 / 4
    @test only(wavelength.high) ≈ 12.39841984332 / 3
    @test wavelength.x ≈ (wavelength.low .+ wavelength.high) ./ 2
    @test wavelength.observed == curve.observed
    @test_throws ArgumentError XP._stokes_plot_series((data,), (2,))
    @test_throws ArgumentError XP._stokes_plot_series(data, 1; stokes=:U)
    @test_throws ArgumentError plot_stokes(data; residuals=true)
    data.data_mask[2] = true
    SF.set_units!(data, SF.SpectralUnits._counts())
    layout = SF.with_units(SF.ContiguouslyBinned(), SF.preferred_units(data, ChiSquared()))
    @test SF.make_objective(layout, data) == [-4.0, 3.0]
    @test SF.make_objective_variance(layout, data) == [1.0, 4.0]
    @test_throws ArgumentError SF.preferred_units(data, SF.Cash())
    @test_throws ArgumentError XP.validate_response_suffixes("du1.rmf", "du1.arf", :Q)
    shifted = SF.AncillaryResponse([2.1, 3.0], [3.0, 4.0], [2.0, 3.0])
    @test_throws ArgumentError XP.prepare_spectrum("fixture", metadata, raw, response, shifted, (2.0, 4.0))
end

@testset "SpectralFitting joint fit" begin
    energy = collect(2.0:1.0:8.0)
    low, high = energy[1:6], energy[2:7]
    channels = collect(0:5)
    response = SF.ResponseMatrix(sparse(1:6, 1:6, ones(6)), channels, low, high, low, high)
    truth = PowerLaw(K=FitParam(0.4), a=FitParam(1.8))
    flux = invokemodel(energy, truth)
    fraction, angle = 0.24, -32.0
    factors = (1.0, fraction * cosd(2angle), fraction * sind(2angle))
    arf = [90.0, 96.0, 98.0, 100.0, 104.0, 84.0]
    mrf = [18.0, 25.0, 30.0, 40.0, 45.0, 42.0]
    spectra = map((:I, :Q, :U), factors) do stokes, factor
        area = stokes === :I ? arf : mrf
        raw = SF.Spectrum{Float64}(
            channels, zeros(Int, 6), ones(Int, 6), factor .* area .* flux, SF.SpectralUnits._rate(),
            100.0, 1.0, 1.0, SF.ErrorStatistics.Numeric, fill(0.2, 6), 0.0, "IXPE", "GPD",
        )
        metadata = (detector=1, stokes=stokes)
        ancillary = SF.AncillaryResponse(low, high, area)
        XP.prepare_spectrum("fixture", metadata, raw, response, ancillary, (2.0, 8.0))
    end
    i, q, u = spectra
    source = PowerLaw(K=FitParam(0.3), a=FitParam(1.7))

    @testset "IXPE problem helper" begin
        du2 = map(spectra) do data
            du2_data = deepcopy(data)
            du2_data.user_data = (detector=2, stokes=data.user_data.stokes)
            du2_data
        end
        ordered = (du2[3], i, q, du2[1], u, du2[2])
        power_pol(data) = PowerLawPolarization(data; angle_index=FitParam(0.0; frozen=true))
        shared = (:fraction, :fraction_index, :angle)

        joint = XP.build_ixpe_problem(ordered, source, power_pol, shared)
        @test joint isa FittingProblem
        @test joint.data.d === ordered
        @test length(FittingConfig(joint).u0) == 6
        @test SF.isfree(joint.model.m[4].m1.value)
        @test SF.isfrozen(joint.model.m[2].m1.value)
        @test SF.get_value(joint.model.m[2].m1.value) == 1.0
        @test SF.isfrozen(joint.model.m[3].m2.angle_index)
        @test_throws ArgumentError XP.build_ixpe_problem((i, q), source, power_pol, shared)

        du2_u = ixpe_model(joint, 2, :U)
        du1_q = ixpe_model(joint, 1, :Q)
        @test du2_u.m2.stokes === :U
        @test du2_u.m2.fraction === du1_q.m2.fraction
        @test du2_u.a1.a === ixpe_model(joint, 2, :I).a1.a
        @test du2_u.m1.value === ixpe_model(joint, 2, :I).m1.value
        @test_throws ArgumentError ixpe_model(joint, 3, :U)

        curve = only(XP._stokes_plot_series(joint, 2; stokes=:U))
        du2_u.m2.fraction.value = 0.2
        edited = only(XP._stokes_plot_series(joint, 2; stokes=:U))
        @test edited.model ≈ 2 .* curve.model

        config = FittingConfig(joint)
        values = SF.get_value.(config.u0)
        angle_index = findfirst(p -> p === du1_q.m2.angle, config.u0)
        values[angle_index] = 30.0
        trial = SF.FitResult(config, values, nothing, zeros(length(ordered)), nothing)
        fitted = ixpe_model(trial, 2, :U)
        @test fitted.m2.angle.value == 30.0
        @test du2_u.m2.angle.value == 45.0
        fitted.m2.angle.value = 20.0
        @test ixpe_model(trial, 2, :U).m2.angle.value == 30.0

        @test update_ixpe_models!(trial) === joint
        @test du2_u.m2.angle.value == du1_q.m2.angle.value == 30.0
        @test joint.model[1].m2.angle.value == 30.0
        current_curve = only(XP._stokes_plot_series(joint, 2; stokes=:U))
        fitted_curve = only(XP._stokes_plot_series(trial, 2; stokes=:U))
        @test current_curve.model ≈ fitted_curve.model

        # Multiplicative source components have different labels in I and Q/U.
        composite = Constant(value=FitParam(1.0)) * source
        joint = XP.build_ixpe_problem(ordered, composite, power_pol, shared)
        @test length(FittingConfig(joint).u0) == 7
    end

    @testset "STDisc FITS tables and joint model" begin
        mktempdir() do directory
            @test_throws ArgumentError load_stdisc_tables(directory)
            axes = ([0.25, 1.0], [1.5, 2.5], [0.5, 1.0])
            for (basis, filename) in enumerate(XP.STDISC_FILENAMES)
                write_stokes_fixture(joinpath(directory, filename), axes; methods=Int32[1, 0, 0]) do point
                    size, gamma, mu = point
                    continuum = 10 + log2(4 * size) + gamma + mu
                    values = ((continuum, -2, 3), (continuum + 2, 0, 1), (continuum + 4, -3, 7))
                    return values[basis]
                end
            end

            tables = load_stdisc_tables(directory)
            params = (K=FitParam(2.0), size=FitParam(0.5), photon_index=FitParam(2.0),
                      cos_incl=FitParam(0.75), polarization_fraction=FitParam(0.5),
                      polarization_angle=FitParam(45.0), position_angle=FitParam(45.0; frozen=true))
            stokes_model(data) = STDisc(tables, data; params...)
            for (dataset, scale) in zip(spectra, (31.5, -10.0, -5.0))
                model = stokes_model(dataset)
                @test copy(model).tables === tables
                @test invokemodel([2.0, 3.0, 6.0, 8.0], model) ≈ scale .* [0.5, 1.5, 1.0]
            end
            redshifted = STDisc(tables, :I; params..., redshift=FitParam(1.0; frozen=true))
            @test invokemodel([0.5, 1.0, 2.0, 4.0, 5.0], redshifted) ≈ [0.0, 15.75, 31.5, 0.0]

            nine_spectra = [deepcopy(data) for detector in 1:3 for data in (u, i, q)]
            for (j, data) in enumerate(nine_spectra)
                data.user_data = (detector=cld(j, 3), stokes=data.user_data.stokes)
            end
            joint = build_ixpe_problem(nine_spectra, stokes_model)
            du2_q = ixpe_model(joint, 2, :Q)
            @test du2_q.a1.photon_index === ixpe_model(joint, 3, :U).a1.photon_index
            @test du2_q.a1.stokes === :Q
            @test du2_q.m1.value === ixpe_model(joint, 2, :I).m1.value
            @test SF.isfrozen(ixpe_model(joint, 1, :I).m1.value)
            config = FittingConfig(joint)
            @test length(config.u0) == 8
            folded = calculate_objective!(config, SF.get_value.(config.u0))
            @test all(<(0), folded[1])
            @test all(>(0), folded[2])
            @test all(<(0), folded[3])
        end
    end

    @testset "STOKES cone, bowl, and torus reflection" begin
        mktempdir() do directory
            nested = mkdir(joinpath(directory, "tables"))
            geometry = ([1.5, 2.5], [0.5, 0.875], [45.0, 75.0])
            bases = ("iso-UNPOL", "iso-VRPOL", "iso-45DEG")
            values = ((2.0, -1.0, 0.5), (4.0, -2.0, 0.25), (8.0, -3.0, 0.0))
            edges = [2.0, 4.0, 8.0]
            K = FitParam(1e-13)

            @test_throws ArgumentError load_stcone_tables(directory; beta=1)
            @test_throws ArgumentError load_stcone_tables(directory)
            for (basis, spectrum) in zip(bases, values)
                path = joinpath(nested, "stokes-n-$basis-cone.fits")
                write_stokes_fixture(_ -> spectrum, path, (geometry..., [2.0], [1.0, 2.0], [1.0]))
            end
            cone = load_stcone_tables(directory)
            @test_throws ArgumentError STCone(cone, :I; xi0=FitParam(5.0))
            neutral_factor = 76.394372684
            rotated = STCone(cone, :Q; K, polarization_fraction=FitParam(0.5),
                             polarization_angle=FitParam(45.0), position_angle=FitParam(45.0))
            @test invokemodel(edges, rotated) ≈ -0.25 * neutral_factor .* [1, 2]
            joint = build_ixpe_problem(spectra, data -> STCone(cone, data; K))
            q_cone = ixpe_model(joint, 1, :Q).a1
            @test q_cone isa STCone && q_cone.stokes === :Q
            @test q_cone.photon_index === ixpe_model(joint, 1, :I).a1.photon_index
            @test copy(q_cone).tables === cone
            config = FittingConfig(joint)
            folded = calculate_objective!(config, SF.get_value.(config.u0))
            @test all(<(0), folded[2])

            write_stokes_fixture(joinpath(directory, "stokes-xi-slab-bowl-beta-2.fits"),
                                 (geometry..., [5.0, 100.0], [1.0, 2.0])) do point
                xi0, rho = point[4:5]
                return xi0 / 10 + rho, -rho, 0.0
            end
            bowl = load_stbowl_tables(directory; ionization=:partial, beta=-2, illumination=:slab)
            bowl_model = STBowl(bowl, :I; K, xi0=FitParam(52.5))
            @test SF.isfrozen(bowl_model.polarization_fraction)
            @test invokemodel(edges, bowl_model) ≈ 6.75 .* [1, 2]

            torus_axes = (geometry[1:2]..., [0.0, 1.0])
            for (basis, spectrum) in zip(bases, values)
                write_stokes_fixture(_ -> spectrum, joinpath(directory, "stokes-i-$basis-torus.fits"),
                                     (torus_axes..., [2.0], [1.0, 2.0], [1.0]))
                write_stokes_fixture(_ -> spectrum, joinpath(directory, "stokes-xi-$basis-ctorus-beta6.fits"),
                                     (torus_axes..., [5.0, 100.0]))
            end
            write(joinpath(directory, "visibility_line.txt"), "Theta\\rho 1 2\n0 0 0\n30 40 30\n60 70 60\n90 90 90\n")
            write(joinpath(directory, "visibility_line_c.txt"), "0 0\n30 60\n60 90\n90 90\n")

            elliptical = load_sttorus_tables(directory; ionization=:fully_ionized)
            @test XP._physical_opening(elliptical.visibility, 0.0, 1.5, 60.0) ≈ 55.0
            common = (K=FitParam(1e-13), cos_incl=FitParam(0.5), rho=FitParam(1.5),
                      xi0=FitParam(-100.0; frozen=true))
            blocked = STTorus(elliptical, :I; common..., opening=FitParam(0.0), include_primary=true)
            visible = STTorus(elliptical, :I; common..., opening=FitParam(0.5), include_primary=true)
            reflection = 2 * (100 / 5e4) .* [1, 2]
            @test invokemodel(edges, blocked) ≈ reflection
            primary = 1e-13 * 0.1 * 100 * 6.241509e8 / (4π * log(251.18864 / 0.079432823))
            @test invokemodel(edges, visible) ≈ reflection + primary .* [1/2 - 1/4, 1/4 - 1/8] rtol=1e-10

            circular = load_sttorus_tables(directory; shape=:circular, ionization=:partial, beta=6)
            @test XP._physical_opening(circular.visibility, 0.5, -1.0, 90.0) ≈ 75.0
            circular_model = STTorus(circular, :U; K)
            @test SF.isfrozen(circular_model.rho) && circular_model.rho.value == -1.0
            @test invokemodel(edges, circular_model) ≈ 0.5 .* [1, 2]
        end
    end

    qmodel = ConstantPolarization(q; angle=FitParam(-25.0; lower_limit=-Inf)) * source
    umodel = ConstantPolarization(u; angle=FitParam(-25.0; lower_limit=-Inf)) * source
    problem = FittingProblem(source => i, qmodel => q, umodel => u)
    bind!(problem, (1, :K) => (2, :a1, :K) => (3, :a1, :K))
    bind!(problem, (1, :a) => (2, :a1, :a) => (3, :a1, :a))
    bind!(problem, (2, :m1, :fraction) => (3, :m1, :fraction))
    bind!(problem, (2, :m1, :angle) => (3, :m1, :angle))
    @test length(FittingConfig(problem).u0) == 4

    result = fit(problem, LevenbergMarquadt(); stat=ChiSquared())
    @test result[2].u[1] ≈ fraction atol=1e-6
    @test result[2].u[2] ≈ angle atol=1e-4
    @test sum(result.stats) < 1e-8
    prediction = calculate_objective!(result, result.u)
    matches = map((pred, data) -> isapprox(pred, data.spectrum.data; atol=1e-5), prediction, spectra)
    @test all(matches)

    curves = XP._stokes_plot_series(result, (1,))
    @test [c.stokes for c in curves] == [:I, :Q, :U]
    @test all(<(0), curves[3].observed)
    @test all(i -> curves[i].model ≈ prediction[i], 1:3)
    @test sum(abs2, (curves[3].observed .- curves[3].model) ./ curves[3].error) ≈ result.stats[3]
    saved_model = copy(curves[3].model)
    changed = copy(result.u)
    changed[1] *= 2
    new_prediction = calculate_objective!(result, changed)
    @test new_prediction[3] ≈ 2 .* saved_model
    @test curves[3].model == saved_model
end
