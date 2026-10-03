using Test
import Dates
import NCDatasets
import ClimaComms
import ClimaCore
import ClimaCore: Fields, Spaces
import ClimaTimeSteppers

import ClimaDiagnostics
import ClimaDiagnostics.Writers

include("TestTools.jl")

function compute_my_var!(out, u, p, t)
    if isnothing(out)
        return u.my_var
    else
        out .= u.my_var
        return nothing
    end
end

function solve_with_netcdf_writer(space, output_dir; asynchronous)
    args, kwargs = create_problem(space; t0 = 0.0, tf = 10.0, dt = 1.0)
    writer = Writers.NetCDFWriter(
        space,
        output_dir;
        start_date = Dates.DateTime(2015, 2, 2),
        asynchronous,
    )
    variable = ClimaDiagnostics.DiagnosticVariable(;
        compute! = compute_my_var!,
        short_name = "YO",
        long_name = "YO YO",
    )
    scheduled_diagnostics = [
        ClimaDiagnostics.ScheduledDiagnostic(;
            variable,
            output_writer = writer,
        ),
        ClimaDiagnostics.ScheduledDiagnostic(;
            variable,
            output_writer = writer,
            reduction_time_func = (+),
            output_schedule_func = ClimaDiagnostics.Schedules.DivisorSchedule(
                2,
            ),
            pre_output_hook! = ClimaDiagnostics.average_pre_output_hook!,
        ),
        ClimaDiagnostics.ScheduledDiagnostic(;
            variable,
            output_writer = writer,
            output_schedule_func = ClimaDiagnostics.Schedules.EveryDtSchedule(
                3.0,
                t_last = 0.0,
            ),
        ),
    ]
    integrator = ClimaDiagnostics.IntegratorWithDiagnostics(
        ClimaTimeSteppers.init(args...; kwargs...),
        scheduled_diagnostics,
    )
    ClimaTimeSteppers.solve!(integrator)
    return writer
end

function test_equal_datasets(path1, path2)
    NCDatasets.NCDataset(path1) do nc1
        NCDatasets.NCDataset(path2) do nc2
            @test keys(nc1) == keys(nc2)
            @test Dict(nc1.dim) == Dict(nc2.dim)
            @test Dict(nc1.attrib) == Dict(nc2.attrib)
            for name in keys(nc1)
                @test Dict(nc1[name].attrib) == Dict(nc2[name].attrib)
                @test isequal(Array(nc1[name].var), Array(nc2[name].var))
            end
        end
    end
end

function write_value(writer, diagnostic, field, value)
    space = axes(field)
    field .= value .* Fields.coordinate_field(space).z
    p = (; start_date = Dates.DateTime(2015, 2, 2))
    Writers.interpolate_field!(writer, field, diagnostic, nothing, p, value)
    output = Array(writer.preallocated_output_arrays[diagnostic])
    Writers.write_field!(writer, field, diagnostic, nothing, p, value, value)
    return output
end

function scheduled_diagnostic(writer, output_short_name)
    return ClimaDiagnostics.ScheduledDiagnostic(;
        variable = ClimaDiagnostics.DiagnosticVariable(;
            compute! = compute_my_var!,
            short_name = "ABC",
        ),
        output_short_name,
        output_writer = writer,
    )
end

function solve_column(output_dir; release = nothing)
    space = ColumnCenterFiniteDifferenceSpace()
    args, kwargs = create_problem(space; t0 = 0.0, tf = 1.0, dt = 1.0)
    writer = Writers.NetCDFWriter(space, output_dir; asynchronous = true)
    integrator = ClimaDiagnostics.IntegratorWithDiagnostics(
        ClimaTimeSteppers.init(args...; kwargs...),
        [scheduled_diagnostic(writer, "column")],
    )
    if !isnothing(release)
        Writers.submit!(writer.asynchronous_writes, () -> wait(release))
    end
    ClimaTimeSteppers.solve!(integrator)
    return writer
end

function run_julia(script; threads)
    cmd = `$(Base.julia_cmd()) --threads=$threads --startup-file=no --project=$(Base.active_project()) -e $script`
    errors = Pipe()
    process = run(
        pipeline(addenv(cmd, "CLIMACOMMS_DEVICE" => "CPU"); stderr = errors);
        wait = false,
    )
    close(errors.in)
    output = @async read(errors, String)
    timedwait(() -> process_exited(process), 300.0) == :timed_out &&
        kill(process, Base.SIGKILL)
    wait(process)
    success(process) || print(stderr, fetch(output))
    return success(process), fetch(output)
end

@testset "Asynchronous writes give the files of synchronous writes" begin
    sphere_space = SphericalShellSpace()
    multi_column_space = MultiColumnCenterFiniteDifferenceSpace()
    spaces = (
        sphere_space,
        Spaces.level(sphere_space, 1),
        ColumnCenterFiniteDifferenceSpace(),
        Spaces.PointSpace(
            ClimaComms.context(sphere_space),
            ClimaCore.Geometry.ZPoint(1.0),
        ),
        multi_column_space,
        Spaces.level(multi_column_space, 1),
    )
    for space in spaces
        mktempdir() do output_dir
            sync_dir = mkdir(joinpath(output_dir, "synchronous"))
            async_dir = mkdir(joinpath(output_dir, "asynchronous"))
            sync_writer =
                solve_with_netcdf_writer(space, sync_dir; asynchronous = false)
            async_writer =
                solve_with_netcdf_writer(space, async_dir; asynchronous = true)
            @test isnothing(sync_writer.asynchronous_writes)
            @test isnothing(async_writer.asynchronous_writes) ==
                  !Writers.asynchronous_writes_supported()
            @test readdir(sync_dir) ==
                  readdir(async_dir) ==
                  ["YO_1it_inst.nc", "YO_2it_average.nc", "YO_3s_inst.nc"]
            for file in readdir(sync_dir)
                test_equal_datasets(
                    joinpath(sync_dir, file),
                    joinpath(async_dir, file),
                )
            end
            close(sync_writer)
            close(async_writer)
        end
    end
end

if !Writers.asynchronous_writes_supported()
    @testset "Writes without the support of the libraries are synchronous" begin
        mktempdir() do output_dir
            writer = Writers.NetCDFWriter(
                SphericalShellSpace(),
                output_dir;
                asynchronous = true,
            )
            @test isnothing(writer.asynchronous_writes)
        end
    end
else
    @testset "Asynchronous writes keep their order and their host arrays" begin
        mktempdir() do output_dir
            space = SphericalShellSpace()
            field = Fields.zeros(space)
            writer = Writers.NetCDFWriter(
                space,
                output_dir;
                num_points = (10, 5, 10),
                asynchronous = true,
            )
            diagnostic = scheduled_diagnostic(writer, "z_inst")
            writes = writer.asynchronous_writes

            release = Base.Event()
            Writers.submit!(writes, () -> wait(release))
            expected = [write_value(writer, diagnostic, field, 1.0)]
            push!(expected, write_value(writer, diagnostic, field, 2.0))
            third = @async write_value(writer, diagnostic, field, 3.0)
            @test timedwait(() -> istaskdone(third), 1.0) == :timed_out
            @test writes.host_arrays[diagnostic].arrays[1] == expected[1]
            @test writes.host_arrays[diagnostic].arrays[2] == expected[2]
            notify(release)
            push!(expected, fetch(third))
            flush(writer)

            @test expected[1] != expected[3]
            NCDatasets.NCDataset(joinpath(output_dir, "z_inst.nc")) do nc
                @test nc["time"].var[:] == [1.0, 2.0, 3.0]
                for k in 1:3
                    @test nc["ABC"][k, :, :, :] == expected[k]
                end
            end
            close(writer)
        end
    end

    @testset "Errors of asynchronous writes" begin
        mktempdir() do output_dir
            space = SphericalShellSpace()
            field = Fields.zeros(space)
            missing_dir = joinpath(output_dir, "missing")

            reported_writer = Writers.NetCDFWriter(
                space,
                missing_dir;
                num_points = (10, 5, 10),
                asynchronous = true,
            )
            diagnostic = scheduled_diagnostic(reported_writer, "z_inst")
            write_value(reported_writer, diagnostic, field, 1.0)
            @test_throws CapturedException flush(reported_writer)
            @test_throws CapturedException write_value(
                reported_writer,
                diagnostic,
                field,
                2.0,
            )
            @test_throws CapturedException Writers.sync(reported_writer)
            @test isnothing(close(reported_writer))

            unreported_writer = Writers.NetCDFWriter(
                space,
                missing_dir;
                num_points = (10, 5, 10),
                asynchronous = true,
            )
            diagnostic = scheduled_diagnostic(unreported_writer, "z_inst")
            write_value(unreported_writer, diagnostic, field, 1.0)
            @test_throws CapturedException close(unreported_writer)

            writer = Writers.NetCDFWriter(
                space,
                output_dir;
                num_points = (10, 5, 10),
                asynchronous = true,
            )
            diagnostic = scheduled_diagnostic(writer, "z_inst")
            write_value(writer, diagnostic, field, 1.0)
            flush(writer)
            NCDatasets.NCDataset(joinpath(output_dir, "z_inst.nc")) do nc
                @test nc["time"].var[:] == [1.0]
            end
            close(writer)
        end
    end

    @testset "solve! returns once the queued writes have finished" begin
        mktempdir() do output_dir
            close(solve_column(mkdir(joinpath(output_dir, "first"))))
            release = Base.Event()
            held_dir = mkdir(joinpath(output_dir, "held"))
            solving = @async solve_column(held_dir; release)
            @test timedwait(() -> istaskdone(solving), 1.0) == :timed_out
            notify(release)
            writer = fetch(solving)
            @test Writers.WRITE_QUEUE[].completed >=
                  writer.asynchronous_writes.last_job
            NCDatasets.NCDataset(joinpath(held_dir, "column.nc")) do nc
                @test nc["time"].var[:] == [0.0, 1.0]
            end
            close(writer)
        end
    end

    @testset "Queued writes finish before the process exits" begin
        for threads in (1, 2)
            mktempdir() do output_dir
                script = """
                import ClimaCore: Fields
                import ClimaDiagnostics
                import ClimaDiagnostics.Writers
                include($(repr(joinpath(@__DIR__, "TestTools.jl"))))
                space = ColumnCenterFiniteDifferenceSpace()
                field = Fields.coordinate_field(space).z
                writer = Writers.NetCDFWriter(space, $(repr(output_dir)); asynchronous = true)
                diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
                    variable = ClimaDiagnostics.DiagnosticVariable(;
                        compute = (u, p, t) -> u,
                        short_name = "ABC",
                    ),
                    output_short_name = "column",
                    output_writer = writer,
                )
                Writers.submit!(writer.asynchronous_writes, () -> sleep(1))
                for t in 1.0:3.0
                    Writers.interpolate_field!(writer, field, diagnostic, nothing, nothing, t)
                    Writers.write_field!(writer, field, diagnostic, nothing, nothing, t, t)
                end
                """
                succeeded, _ = run_julia(script; threads)
                @test succeeded
                NCDatasets.NCDataset(joinpath(output_dir, "column.nc")) do nc
                    @test nc["time"][:] == [1.0, 2.0, 3.0]
                end
            end
        end
    end

    @testset "A stopped writer task is replaced" begin
        script = """
        import ClimaDiagnostics.Writers
        writes = Writers.asynchronous_writes(true)
        queue = Writers.WRITE_QUEUE[]
        lock(queue.condition) do
            Writers.start_task!(queue)
            queue.submitted += 1
            put!(queue.jobs, () -> error("the writer task stops"))
        end
        Writers.wait_for_job(Writers.submit!(writes, () -> nothing))
        print(stderr, "the next job finished")
        """
        for threads in (1, 2)
            succeeded, output = run_julia(script; threads)
            @test succeeded
            @test occursin("the writer task stops", output)
            @test occursin("the next job finished", output)
        end
    end

    @testset "One task runs the jobs of every asynchronous writer" begin
        mktempdir() do output_dir
            space = SphericalShellSpace()
            writers = [
                Writers.NetCDFWriter(space, output_dir; asynchronous = true) for _ in 1:2
            ]
            tasks = Task[]
            for writer in writers, _ in 1:2
                Writers.submit!(
                    writer.asynchronous_writes,
                    () -> push!(tasks, current_task()),
                )
            end
            foreach(flush, writers)
            @test length(tasks) == 4
            @test allequal(tasks)
            @test tasks[1] !== current_task()
            foreach(close, writers)
        end
    end
end
