using Test
using LingXiaoIO
using LingXiaoBase
using LingXiaoTest
using AMReX
using JLD2
using MPI
using WriteVTK
using ReadVTK

struct DummySimIO <: LingXiaoBase.AbstractPlasmaSimulation
    step::Int
    time::Float64
    grid::Nothing
    units::Nothing
end

struct LifecycleRecorderCallback <: LingXiaoBase.AbstractCallback
    events::Vector{Symbol}
end

function LingXiaoBase.initialize_callback!(cb::LifecycleRecorderCallback, _sim)
    push!(cb.events, :init)
    return nothing
end

function LingXiaoBase.finalize_callback!(cb::LifecycleRecorderCallback, _sim)
    push!(cb.events, :finalize)
    return nothing
end

(cb::LifecycleRecorderCallback)(_sim; force::Bool = false) = (push!(cb.events, :run); nothing)

function _alloc_should_trigger(sched, step, t)
    return @allocated should_trigger!(sched, step, t)
end

function _alloc_run_callbacks(cs, sim)
    return @allocated run_callbacks!(cs, sim)
end

function _read_fortran_marker(io::IO, expected::Int32)
    m = read(io, Int32)
    @test m == expected
    return m
end

function _verify_swmf_real8(
        filepath::AbstractString;
        expected_ndim::Int,
        expected_it::Int,
        expected_time::Float64,
        expected_dims::Tuple{Vararg{Int}},
        expected_coords::Tuple{Vararg{AbstractVector}},
        expected_vars::AbstractVector,
        expected_params::Vector{Float64} = Float64[],
    )
    @test isfile(filepath)
    open(filepath, "r") do io
        m1 = read(io, Int32)
        @test m1 == Int32(79)
        _headline = read(io, 79)
        _read_fortran_marker(io, m1)

        m2 = read(io, Int32)
        @test m2 == Int32(4 * sizeof(Int32) + sizeof(Float64))
        @test read(io, Int32) == Int32(expected_it)
        @test read(io, Float64) ≈ expected_time
        @test read(io, Int32) == Int32(expected_ndim)
        @test read(io, Int32) == Int32(length(expected_params))
        @test read(io, Int32) == Int32(length(expected_vars))
        _read_fortran_marker(io, m2)

        m3 = read(io, Int32)
        @test m3 == Int32(expected_ndim * sizeof(Int32))
        dims_read = [Int(read(io, Int32)) for _ in 1:expected_ndim]
        @test Tuple(dims_read) == expected_dims
        _read_fortran_marker(io, m3)

        if !isempty(expected_params)
            mp = read(io, Int32)
            @test mp == Int32(length(expected_params) * sizeof(Float64))
            params_read = [read(io, Float64) for _ in 1:length(expected_params)]
            @test params_read ≈ expected_params
            _read_fortran_marker(io, mp)
        end

        m4 = read(io, Int32)
        @test m4 == Int32(79)
        _varheader = read(io, 79)
        _read_fortran_marker(io, m4)

        ncells = prod(expected_dims)
        mc = read(io, Int32)
        @test mc == Int32(expected_ndim * ncells * sizeof(Float64))
        xarr = Array{Float64, expected_ndim + 1}(undef, expected_dims..., expected_ndim)
        read!(io, xarr)
        _read_fortran_marker(io, mc)
        for d in 1:expected_ndim
            for idx in CartesianIndices(expected_dims)
                @test xarr[idx, d] ≈ Float64(expected_coords[d][idx[d]])
            end
        end

        for vexp in expected_vars
            mv = read(io, Int32)
            @test mv == Int32(ncells * sizeof(Float64))
            varr = Array{Float64, expected_ndim}(undef, expected_dims...)
            read!(io, varr)
            _read_fortran_marker(io, mv)
            @test varr ≈ Float64.(vexp)
        end
        @test eof(io)
    end
    return nothing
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
        @test @inferred(should_trigger!(sched, 0, 0.0)) == true
        @test !should_trigger!(sched, 1, 0.1)
        @test should_trigger!(sched, 2, 0.5)
        @test should_trigger!(sched, 5, 0.6)
        @test should_trigger!(sched, 6, 0.6; force = true)

        # Large time jump & Inf handling (O(1) cadence update)
        sched_jump = EventSchedule(; dt = 0.5)
        @test should_trigger!(sched_jump, 1, 100.0)
        @test sched_jump.t_next ≈ 100.5
        @test !should_trigger!(sched_jump, 2, 100.25)
        @test should_trigger!(sched_jump, 3, Inf)

        # Zero-allocation regression for should_trigger!
        sched_alloc = EventSchedule(; dn = 10, dt = 1.0)
        _alloc_should_trigger(sched_alloc, 1, 0.1)
        @test _alloc_should_trigger(sched_alloc, 3, 0.2) == 0

        hits = Symbol[]
        cs = CallbackSet(
            SummaryCallback(s -> push!(hits, :summary); schedule = EventSchedule(; dn = 2)),
            VTKCallback((s, p) -> push!(hits, Symbol(p)); prefix = "vtk", schedule = EventSchedule(; dn = 3)),
            CheckpointCallback((s, d) -> push!(hits, Symbol(d)); dir = "ckpt", schedule = EventSchedule(; dn = 4)),
            PlotfileCallback((s, p) -> push!(hits, Symbol(p)); prefix = "plt", schedule = EventSchedule(; dn = 6)),
        )
        @test @inferred(initialize_callbacks!(cs, nothing)) === nothing
        sim0 = DummySimIO(0, 0.0, nothing, nothing)
        @test @inferred(run_callbacks!(cs, sim0)) === nothing
        @test hits == [:summary, :vtk, :ckpt, :plt]
        empty!(hits)
        sim3 = DummySimIO(3, 1.0, nothing, nothing)
        run_callbacks!(cs, sim3)
        @test hits == [:vtk]
        @test @inferred(finalize_callbacks!(cs, nothing)) === nothing

        # Zero-allocation regression for CallbackSet on non-triggering step
        sim1 = DummySimIO(1, 0.1, nothing, nothing)
        _alloc_run_callbacks(cs, sim1)
        @test _alloc_run_callbacks(cs, sim1) == 0
        @test (@inferred cs(sim1)) === nothing

        # Nested CallbackSet lifecycle propagation
        events = Symbol[]
        inner_cs = CallbackSet(LifecycleRecorderCallback(events))
        outer_cs = CallbackSet(inner_cs)
        @test @inferred(initialize_callbacks!(outer_cs, sim0)) === nothing
        @test @inferred(run_callbacks!(outer_cs, sim0)) === nothing
        @test @inferred(finalize_callbacks!(outer_cs, sim0)) === nothing
        @test events == [:init, :run, :finalize]
        empty!(events)
        @test @inferred(LingXiaoBase.initialize_callback!(outer_cs, sim0)) === nothing
        @test @inferred(LingXiaoBase.finalize_callback!(outer_cs, sim0)) === nothing
        @test events == [:init, :finalize]
    end

    @testset "SWMF .out Round-Trip via Batsrus (1D/2D/3D ASCII, real4, real8)" begin
        mktempdir() do dir
            xs = collect(0.5:1.0:3.5)
            ys = collect(0.5:1.0:2.5)
            zs = collect(0.5:1.0:1.5)

            f1 = [Float64(i) for i in 1:4]
            f2 = [Float64(i + 10 * j) for i in 1:4, j in 1:3]
            f3 = [Float64(i + 10 * j + 100 * k) for i in 1:4, j in 1:3, k in 1:2]

            for fmt in (:ascii, :real4)
                p1 = joinpath(dir, "test1d_$(fmt).out")
                @inferred write_swmf_out(p1, (xs,), ["rho" => f1]; step = 7, time = 1.25, format = fmt)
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
                @inferred write_swmf_out(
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
                @inferred write_swmf_out(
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

            # :real8 binary round-trip verified directly against Fortran unformatted records
            p1_r8 = joinpath(dir, "test1d_real8.out")
            @inferred write_swmf_out(p1_r8, (xs,), ["rho" => f1]; step = 7, time = 1.25, format = :real8)
            _verify_swmf_real8(
                p1_r8;
                expected_ndim = 1,
                expected_it = 7,
                expected_time = 1.25,
                expected_dims = (4,),
                expected_coords = (xs,),
                expected_vars = [f1],
            )

            p2_r8 = joinpath(dir, "test2d_real8.out")
            @inferred write_swmf_out(
                p2_r8, (xs, ys), ["rho" => f2, "p" => 2 .* f2];
                step = 8, time = 2.5, params = ["gamma" => 5 / 3], format = :real8,
            )
            _verify_swmf_real8(
                p2_r8;
                expected_ndim = 2,
                expected_it = 8,
                expected_time = 2.5,
                expected_dims = (4, 3),
                expected_coords = (xs, ys),
                expected_vars = [f2, 2 .* f2],
                expected_params = [Float64(5 / 3)],
            )

            p3_r8 = joinpath(dir, "test3d_real8.out")
            @inferred write_swmf_out(
                p3_r8, (xs, ys, zs), ["rho" => f3];
                step = 9, time = 3.75, format = :real8,
            )
            _verify_swmf_real8(
                p3_r8;
                expected_ndim = 3,
                expected_it = 9,
                expected_time = 3.75,
                expected_dims = (4, 3, 2),
                expected_coords = (xs, ys, zs),
                expected_vars = [f3],
            )

            # Mixed coordinate types, Float32 arrays, and non-contiguous SubArray slices
            xs_rng = 0.5:1.0:3.5
            ys_vec = collect(0.5:1.0:2.5)
            buf4d = [Float64(i + 10 * j + 100 * k) for i in 1:4, j in 1:3, k in 1:2, c in 1:2]
            sub_contig = @view buf4d[:, :, 1, 2]
            sub_noncontig = @view buf4d[:, 1, :, 2]
            f2_f32 = Float32.(f2)

            p_mixed = joinpath(dir, "test2d_mixed_real4.out")
            @inferred write_swmf_out(
                p_mixed, (xs_rng, ys_vec), ["rho" => f2_f32, "sub" => sub_contig];
                step = 3, time = 0.5, format = :real4,
            )
            bd_mixed = verify_batsrus_out(
                p_mixed;
                expected_ndim = 2,
                expected_it = 3,
                expected_time = 0.5,
                expected_wnames = ["rho", "sub"],
                expected_dims = (4, 3),
            )
            @test Array(bd_mixed.w[:, :, 1]) ≈ f2 atol = 1.0e-4
            @test Array(bd_mixed.w[:, :, 2]) ≈ sub_contig atol = 1.0e-4

            p_noncontig = joinpath(dir, "test2d_noncontig_real8.out")
            zs_rng = 0.5:1.0:1.5
            @inferred write_swmf_out(
                p_noncontig, (xs_rng, zs_rng), ["nc" => sub_noncontig];
                step = 4, time = 1.0, format = :real8,
            )
            _verify_swmf_real8(
                p_noncontig;
                expected_ndim = 2,
                expected_it = 4,
                expected_time = 1.0,
                expected_dims = (4, 2),
                expected_coords = (xs_rng, zs_rng),
                expected_vars = [sub_noncontig],
            )
        end
    end

    @testset "JLD2 Checkpoint & WriteVTK/ReadVTK Extensions" begin
        mktempdir() do dir
            ckpt = joinpath(dir, "chk.jld2")
            @inferred save_checkpoint(ckpt, "step" => 12, "arr" => [1.0, 2.0, 3.0])
            d = @inferred load_checkpoint(ckpt)
            @test d["step"] == 12
            @test d["arr"] == [1.0, 2.0, 3.0]

            ckpt_dict = joinpath(dir, "chk_dict.jld2")
            @inferred save_checkpoint(ckpt_dict, Dict("k" => 42))
            @test load_checkpoint(ckpt_dict)["k"] == 42

            xs = collect(0.0:1.0:3.0)
            ys = collect(0.0:1.0:2.0)
            field = [Float64(i + j) for i in 1:4, j in 1:3]
            outfiles = @inferred write_vtk_rectilinear(joinpath(dir, "grid2d"), (xs, ys), ["rho" => field]; time = 1.5)
            vtr_path = only(filter(f -> endswith(f, ".vtr"), outfiles))
            vtk = @inferred read_vtk_rectilinear(vtr_path)
            @test vtk isa ReadVTK.VTKFile
        end
    end

    @testset "AMReX Plotfile, SWMF .out & MPI Extensions" begin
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
                @inferred write_amrex_plotfile(plt, mf, geom; varnames = ["rho", "p"], time = 0.25, step = 3)
                @test isfile(joinpath(plt, "Header"))

                swmf3 = joinpath(dir, "amrex3d.out")
                @inferred write_amrex_swmf_out(swmf3, mf, geom, ["rho", "p"]; step = 3, time = 0.25, active_dims = 3)
                bd3 = verify_batsrus_out(
                    swmf3;
                    expected_ndim = 3,
                    expected_it = 3,
                    expected_time = 0.25,
                    expected_wnames = ["rho", "p"],
                    expected_dims = (4, 4, 2),
                )
                @test all(x -> isapprox(x, 1.5; atol = 1.0e-5), bd3.w[:, :, :, 1])
                @test all(x -> isapprox(x, 2.5; atol = 1.0e-5), bd3.w[:, :, :, 2])

                swmf2 = joinpath(dir, "amrex2d.out")
                @inferred write_amrex_swmf_out(swmf2, mf, geom, ["rho", "p"]; step = 3, time = 0.25, active_dims = 2, format = :real8)
                _verify_swmf_real8(
                    swmf2;
                    expected_ndim = 2,
                    expected_it = 3,
                    expected_time = 0.25,
                    expected_dims = (4, 4),
                    expected_coords = (0.5:1.0:3.5, 0.5:1.0:3.5),
                    expected_vars = [fill(1.5, 4, 4), fill(2.5, 4, 4)],
                )

                swmf1 = joinpath(dir, "amrex1d.out")
                @inferred write_amrex_swmf_out(swmf1, mf, geom, ["rho", "p"]; step = 3, time = 0.25, active_dims = 1, format = :real4)
                bd1 = verify_batsrus_out(
                    swmf1;
                    expected_ndim = 1,
                    expected_it = 3,
                    expected_time = 0.25,
                    expected_wnames = ["rho", "p"],
                    expected_dims = (4,),
                )
                @test all(x -> isapprox(x, 1.5; atol = 1.0e-5), bd1.w[:, 1])

                # Validation checks & long multi-variable SWMF header
                @test_throws ArgumentError write_amrex_swmf_out(swmf1, mf, geom, ["a", "b", "c"])
                long_vars = ["v$i" => fill(Float64(i), 4) for i in 1:25]
                p_long = joinpath(dir, "long_hdr.out")
                write_swmf_out(p_long, (0.5:1.0:3.5,), long_vars; format = :real8)
                @test isfile(p_long)
                @test_throws ArgumentError write_amrex_plotfile(plt, [mf], [geom, geom]; ref_ratios = [2, 2])
            end

            bufs = [ones(Float64, 4), fill(2.0, 4)]
            @test @inferred(mpi_reduce_swmf_arrays!(bufs)) === bufs
            @test bufs[1] == ones(Float64, 4)
            @test bufs[2] == fill(2.0, 4)
        finally
            was_init || AMReX.amrex_finalize()
        end
    end

    @testset "Crustal Spherical-Harmonic Coefficient Reader" begin
        mktempdir() do dir
            p = joinpath(dir, "crustal.txt")
            write(p, "header 1\nheader 2\nheader 3\n1 0 12.5\n1 1 -3.2\n1 -1 4.4\n2 0 1.1\n2 1 0.5\n2 -1 -0.6\n2 2 2.2\n2 -2 3.3\n")
            C, D = @inferred read_crustal_coefficients(p, 3)
            @test size(C) == (3, 3) && size(D) == (3, 3)
            @test C[2, 1] ≈ 12.5
            @test C[2, 2] ≈ -3.2 && D[2, 2] ≈ 4.4
            @test C[3, 1] ≈ 1.1 && C[3, 3] ≈ 2.2 && D[3, 3] ≈ 3.3

            # CRLF line endings & extra whitespace
            p_crlf = joinpath(dir, "crustal_crlf.txt")
            write(p_crlf, "h1\r\nh2\r\nh3\r\n  1\t0  12.5 \r\n\r\n1 1 -3.2\r\n1 -1 4.4\r\n")
            C2, D2 = read_crustal_coefficients(p_crlf, 2)
            @test C2[2, 1] ≈ 12.5 && C2[2, 2] ≈ -3.2 && D2[2, 2] ≈ 4.4

            # Error cases
            p_empty = joinpath(dir, "crustal_empty.txt")
            write(p_empty, "h1\nh2\nh3\n")
            @test_throws ArgumentError read_crustal_coefficients(p_empty, 3)
            p_short = joinpath(dir, "crustal_short.txt")
            write(p_short, "h1\nh2\n")
            @test_throws ArgumentError read_crustal_coefficients(p_short, 3)
        end
    end
end
