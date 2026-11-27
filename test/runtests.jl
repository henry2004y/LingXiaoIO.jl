using Test
using LingXiaoIO
using LingXiaoBase
using LingXiaoTest
using AMReX
using JLD2
using WriteVTK
using ReadVTK

struct DummySimIO <: LingXiaoBase.AbstractPlasmaSimulation
    step::Int
    time::Float64
    grid::Nothing
    units::Nothing
end

@testset "LingXiaoIO.jl" begin
    LingXiaoTest.run_hygiene_checks(
        LingXiaoIO;
        ambiguities = false,
        check_explicit_imports = true,
        skip_implicit = (Base, Core),
    )

    @testset "EventSchedule & Callbacks" begin
        sched = EventSchedule(; dn = 5, dt = 0.5)
        @test should_trigger!(sched, 0, 0.0)
        @test !should_trigger!(sched, 1, 0.1)
        @test should_trigger!(sched, 2, 0.5)
        @test should_trigger!(sched, 5, 0.6)
        @test should_trigger!(sched, 6, 0.6; force = true)

        hits = Symbol[]
        cs = CallbackSet(
            SummaryCallback(s -> push!(hits, :summary); schedule = EventSchedule(; dn = 2)),
            VTKCallback((s, p) -> push!(hits, Symbol(p)); prefix = "vtk", schedule = EventSchedule(; dn = 3)),
            CheckpointCallback((s, d) -> push!(hits, Symbol(d)); dir = "ckpt", schedule = EventSchedule(; dn = 4)),
            PlotfileCallback((s, p) -> push!(hits, Symbol(p)); prefix = "plt", schedule = EventSchedule(; dn = 6)),
        )
        initialize_callbacks!(cs, nothing)
        run_callbacks!(cs, DummySimIO(0, 0.0, nothing, nothing))
        @test hits == [:summary, :vtk, :ckpt, :plt]
        empty!(hits)
        run_callbacks!(cs, DummySimIO(3, 1.0, nothing, nothing))
        @test hits == [:vtk]
        finalize_callbacks!(cs, nothing)
    end

    @testset "SWMF .out Round-Trip via Batsrus (1D/2D/3D ASCII & real4)" begin
        mktempdir() do dir
            xs = collect(0.5:1.0:3.5)
            ys = collect(0.5:1.0:2.5)
            zs = collect(0.5:1.0:1.5)

            f1 = [Float64(i) for i in 1:4]
            f2 = [Float64(i + 10 * j) for i in 1:4, j in 1:3]
            f3 = [Float64(i + 10 * j + 100 * k) for i in 1:4, j in 1:3, k in 1:2]

            for fmt in (:ascii, :real4)
                p1 = joinpath(dir, "test1d_$(fmt).out")
                write_swmf_out(p1, (xs,), ["rho" => f1]; step = 7, time = 1.25, format = fmt)
                bd1 = verify_batsrus_out(
                    p1;
                    expected_ndim = 1,
                    expected_it = 7,
                    expected_time = 1.25,
                    expected_wnames = ["rho"],
                    expected_dims = (4,),
                )
                @test Array(bd1.w[:, 1]) ≈ f1 atol = 1.0e-5

                p2 = joinpath(dir, "test2d_$(fmt).out")
                write_swmf_out(
                    p2, (xs, ys), ["rho" => f2, "p" => 2 .* f2];
                    step = 8, time = 2.5, params = ["gamma" => 5 / 3], format = fmt,
                )
                bd2 = verify_batsrus_out(
                    p2;
                    expected_ndim = 2,
                    expected_it = 8,
                    expected_time = 2.5,
                    expected_wnames = ["rho", "p"],
                    expected_dims = (4, 3),
                )
                @test Array(bd2.w[:, :, 1]) ≈ f2 atol = 1.0e-4

                p3 = joinpath(dir, "test3d_$(fmt).out")
                write_swmf_out(
                    p3, (xs, ys, zs), ["rho" => f3];
                    step = 9, time = 3.75, format = fmt,
                )
                bd3 = verify_batsrus_out(
                    p3;
                    expected_ndim = 3,
                    expected_it = 9,
                    expected_time = 3.75,
                    expected_wnames = ["rho"],
                    expected_dims = (4, 3, 2),
                )
                @test Array(bd3.w[:, :, :, 1]) ≈ f3 atol = 1.0e-4
            end

            p_r8 = joinpath(dir, "test2d_real8.out")
            write_swmf_out(p_r8, (xs, ys), ["rho" => f2]; step = 1, time = 0.5, format = :real8)
            @test isfile(p_r8) && filesize(p_r8) > 0
        end
    end

    @testset "JLD2 Checkpoint & WriteVTK/ReadVTK Extensions" begin
        mktempdir() do dir
            ckpt = joinpath(dir, "chk.jld2")
            save_checkpoint(ckpt, "step" => 12, "arr" => [1.0, 2.0, 3.0])
            d = load_checkpoint(ckpt)
            @test d["step"] == 12
            @test d["arr"] == [1.0, 2.0, 3.0]

            xs = collect(0.0:1.0:3.0)
            ys = collect(0.0:1.0:2.0)
            field = [Float64(i + j) for i in 1:4, j in 1:3]
            outfiles = write_vtk_rectilinear(joinpath(dir, "grid2d"), (xs, ys), ["rho" => field]; time = 1.5)
            vtr_path = only(filter(f -> endswith(f, ".vtr"), outfiles))
            vtk = read_vtk_rectilinear(vtr_path)
            @test vtk isa ReadVTK.VTKFile
        end
    end

    @testset "AMReX Plotfile & SWMF .out Extension" begin
        was_init = AMReX.amrex_initialized()
        was_init || AMReX.amrex_init(false)
        try
            dom = AMReX.Box(0, 0, 0, 3, 3, 1)
            rb = AMReX.RealBox(0.0, 0.0, 0.0, 4.0, 4.0, 2.0)
            geom = AMReX.Geometry(dom, rb; coord = 0, is_periodic = (false, false, false))
            ba = AMReX.BoxArray(dom)
            dm = AMReX.DistributionMapping(ba)
            mf = AMReX.MultiFab(ba, dm, 2, 0)
            AMReX.set_val!(mf, 1.5)
            AMReX.set_val_comp!(mf, 2.5, Int32(1), Int32(1), Int32(0))

            mktempdir() do dir
                plt = joinpath(dir, "plt00000")
                write_amrex_plotfile(plt, mf, geom; varnames = ["rho", "p"], time = 0.25, step = 3)
                @test isfile(joinpath(plt, "Header"))

                swmf = joinpath(dir, "amrex3d.out")
                write_amrex_swmf_out(swmf, mf, geom, ["rho", "p"]; step = 3, time = 0.25, active_dims = 3)
                bd = verify_batsrus_out(
                    swmf;
                    expected_ndim = 3,
                    expected_it = 3,
                    expected_time = 0.25,
                    expected_wnames = ["rho", "p"],
                    expected_dims = (4, 4, 2),
                )
                @test all(x -> isapprox(x, 1.5; atol = 1.0e-5), bd.w[:, :, :, 1])
                @test all(x -> isapprox(x, 2.5; atol = 1.0e-5), bd.w[:, :, :, 2])
            end
        finally
            was_init || AMReX.amrex_finalize()
        end
    end

    @testset "Crustal Spherical-Harmonic Coefficient Reader" begin
        mktempdir() do dir
            p = joinpath(dir, "crustal.txt")
            write(p, "header 1\nheader 2\nheader 3\n1 0 12.5\n1 1 -3.2\n1 -1 4.4\n2 0 1.1\n2 1 0.5\n2 -1 -0.6\n2 2 2.2\n2 -2 3.3\n")
            C, D = read_crustal_coefficients(p, 3)
            @test size(C) == (3, 3) && size(D) == (3, 3)
            @test C[2, 1] ≈ 12.5
            @test C[2, 2] ≈ -3.2 && D[2, 2] ≈ 4.4
            @test C[3, 1] ≈ 1.1 && C[3, 3] ≈ 2.2 && D[3, 3] ≈ 3.3
        end
    end
end
