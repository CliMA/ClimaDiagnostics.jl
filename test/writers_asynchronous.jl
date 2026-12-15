using Test
import Dates
import NCDatasets
import ClimaComms
import ClimaCore
import ClimaCore: Fields, Geometry, InputOutput, Spaces
import ClimaCore.InputOutput: HDF5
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
    writer = Writers.NetCDFWriter(
        space,
        output_dir;
        start_date = Dates.DateTime(2015, 2, 2),
        asynchronous,
    )
    solve_with_writer(space, writer)
    return writer
end

function solve_with_hdf5_writer(space, output_dir; asynchronous)
    writer = Writers.HDF5Writer(output_dir; asynchronous)
    solve_with_writer(space, writer)
    return writer
end

# Outputs of one variable at every step, averaged over 2 steps, and every 3 s, over 10 steps
function solve_with_writer(space, writer)
    args, kwargs = create_problem(space; t0 = 0.0, tf = 10.0, dt = 1.0)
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
    return nothing
end

# The attributes of every object and the datatype and values of every dataset of an HDF5
# file, by path
function hdf5_contents(path)
    contents = Dict{String, Any}()
    function visit(obj, name)
        attributes = HDF5.attributes(obj)
        contents["$name attributes"] =
            Dict(k => read(attributes[k]) for k in keys(attributes))
        if obj isa HDF5.Dataset
            contents[name] = (string(HDF5.datatype(obj)), read(obj))
        else
            foreach(key -> visit(obj[key], "$name/$key"), keys(obj))
        end
    end
    HDF5.h5open(file -> visit(file, ""), path, "r")
    return contents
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
                  !Writers.asynchronous_writes_supported(Writers.NetCDFWriter)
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

@testset "Asynchronous HDF5 writes give the files of synchronous writes" begin
    sphere_space = SphericalShellSpace()
    spaces = (
        sphere_space,
        SphericalShellSpace(use_hypsography = true),
        Spaces.level(sphere_space, 1),
        ColumnCenterFiniteDifferenceSpace(),
        BoxSpace(),
        Spaces.PointSpace(
            ClimaComms.context(sphere_space),
            ClimaCore.Geometry.ZPoint(1.0),
        ),
    )
    for space in spaces
        mktempdir() do output_dir
            dirs = map(("synchronous", "asynchronous")) do name
                return mkdir(joinpath(output_dir, name))
            end
            writers = map(dirs, (false, true)) do dir, asynchronous
                return solve_with_hdf5_writer(space, dir; asynchronous)
            end
            @test isnothing(writers[1].asynchronous_writes)
            @test isnothing(writers[2].asynchronous_writes) ==
                  !Writers.asynchronous_writes_supported(Writers.HDF5Writer)
            files = readdir(dirs[1])
            @test readdir(dirs[2]) == files
            @test length(files) == 20
            for file in files
                @test isequal(
                    hdf5_contents(joinpath(dirs[1], file)),
                    hdf5_contents(joinpath(dirs[2], file)),
                )
            end
            foreach(close, writers)
        end
    end
end

@testset "Grids whose fields the HDF5Writer can queue on a GPU" begin
    sphere_space = SphericalShellSpace()
    @test Writers.grid_on_host(sphere_space)
    @test Writers.grid_on_host(Spaces.horizontal_space(sphere_space))
    @test Writers.grid_on_host(Spaces.level(sphere_space, 1))
    @test Writers.grid_on_host(ColumnCenterFiniteDifferenceSpace())
    @test Writers.grid_on_host(BoxSpace())
    @test !Writers.grid_on_host(SphericalShellSpace(use_hypsography = true))
    @test !Writers.grid_on_host(MultiColumnCenterFiniteDifferenceSpace())
    @test !Writers.grid_on_host(
        Spaces.PointSpace(
            ClimaComms.context(sphere_space),
            ClimaCore.Geometry.ZPoint(1.0),
        ),
    )
end

if !Writers.asynchronous_writes_supported(Writers.NetCDFWriter)
    @testset "NetCDF writes without the support of the libraries are synchronous" begin
        mktempdir() do output_dir
            writer = Writers.NetCDFWriter(
                SphericalShellSpace(),
                output_dir;
                asynchronous = true,
            )
            @test isnothing(writer.asynchronous_writes)
        end
    end
end

if !Writers.asynchronous_writes_supported(Writers.HDF5Writer)
    @testset "HDF5 writes without the support of the libraries are synchronous" begin
        mktempdir() do output_dir
            writer = Writers.HDF5Writer(output_dir; asynchronous = true)
            @test isnothing(writer.asynchronous_writes)
        end
    end
end

if Writers.asynchronous_writes_supported(Writers.NetCDFWriter)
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
        writes = Writers.asynchronous_writes(true, Writers.NetCDFWriter)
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
end

if Writers.asynchronous_writes_supported(Writers.HDF5Writer)
    @testset "Asynchronous HDF5 writes keep their order and their host arrays" begin
        mktempdir() do output_dir
            space = SphericalShellSpace()
            field = Fields.zeros(space)
            writer = Writers.HDF5Writer(output_dir; asynchronous = true)
            diagnostic = scheduled_diagnostic(writer, "z_inst")
            writes = writer.asynchronous_writes
            function write_native(value)
                field .= value .* Fields.coordinate_field(space).z
                Writers.write_field!(
                    writer,
                    field,
                    diagnostic,
                    nothing,
                    nothing,
                    value,
                    value,
                )
                return Array(parent(field))
            end

            release = Base.Event()
            Writers.submit!(writes, () -> wait(release))
            expected = [write_native(1.0)]
            push!(expected, write_native(2.0))
            third = @async write_native(3.0)
            @test timedwait(() -> istaskdone(third), 1.0) == :timed_out
            @test isempty(readdir(output_dir))
            @test writes.host_arrays[diagnostic].arrays[1] == expected[1]
            @test writes.host_arrays[diagnostic].arrays[2] == expected[2]
            notify(release)
            push!(expected, fetch(third))
            flush(writer)

            @test expected[1] != expected[3]
            context = ClimaComms.context(space)
            for k in 1:3
                InputOutput.HDF5Reader(
                    joinpath(output_dir, "z_inst_$(float(k)).h5"),
                    context,
                ) do reader
                    @test parent(InputOutput.read_field(reader, "z_inst")) ==
                          expected[k]
                end
            end
            close(writer)
        end
    end

    @testset "Errors of asynchronous HDF5 writes leave no partial files" begin
        mktempdir() do output_dir
            space = SphericalShellSpace()
            field = Fields.coordinate_field(space).z
            # `float(:start)` throws in `time_attributes`, after the field is in the file
            write_failing(writer, diagnostic) = Writers.write_field!(
                writer,
                field,
                diagnostic,
                nothing,
                nothing,
                1.0,
                :start,
            )

            reported_writer =
                Writers.HDF5Writer(output_dir; asynchronous = true)
            diagnostic = scheduled_diagnostic(reported_writer, "z_inst")
            write_failing(reported_writer, diagnostic)
            @test_throws CapturedException flush(reported_writer)
            @test isempty(readdir(output_dir))
            @test_throws CapturedException Writers.write_field!(
                reported_writer,
                field,
                diagnostic,
                nothing,
                nothing,
                2.0,
                1.0,
            )
            @test isnothing(close(reported_writer))
            @test isempty(readdir(output_dir))

            unreported_writer =
                Writers.HDF5Writer(output_dir; asynchronous = true)
            diagnostic = scheduled_diagnostic(unreported_writer, "z_inst")
            write_failing(unreported_writer, diagnostic)
            @test_throws CapturedException close(unreported_writer)
            @test isempty(readdir(output_dir))

            writer = Writers.HDF5Writer(output_dir; asynchronous = true)
            diagnostic = scheduled_diagnostic(writer, "z_inst")
            Writers.write_field!(
                writer,
                field,
                diagnostic,
                nothing,
                nothing,
                1.0,
                0.0,
            )
            flush(writer)
            @test readdir(output_dir) == ["z_inst_1.0.h5"]
            close(writer)
        end
    end

    @testset "Queued HDF5 writes finish before the process exits" begin
        for threads in (1, 2)
            mktempdir() do output_dir
                script = """
                import ClimaCore: Fields
                import ClimaDiagnostics
                import ClimaDiagnostics.Writers
                include($(repr(joinpath(@__DIR__, "TestTools.jl"))))
                space = ColumnCenterFiniteDifferenceSpace()
                field = Fields.coordinate_field(space).z
                dir = $(repr(output_dir))
                writer = Writers.HDF5Writer(dir; asynchronous = true)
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
                    Writers.write_field!(writer, t .* field, diagnostic, nothing, nothing, t, t)
                end
                """
                succeeded, _ = run_julia(script; threads)
                @test succeeded
                context = ClimaComms.context()
                z = parent(
                    Fields.coordinate_field(
                        ColumnCenterFiniteDifferenceSpace(),
                    ).z,
                )
                time_dir = output_dir
                @test readdir(time_dir) == ["column_$(t).h5" for t in 1.0:3.0]
                for t in 1.0:3.0
                    InputOutput.HDF5Reader(
                        joinpath(time_dir, "column_$(t).h5"),
                        context,
                    ) do reader
                        @test parent(
                            InputOutput.read_field(reader, "column"),
                        ) == t .* z
                    end
                end
            end
        end
    end

    @testset "Queued writes hold the lock of HDF5.jl" begin
        writer = Writers.HDF5Writer(mktempdir(); asynchronous = true)
        release = Base.Event()
        held = Threads.Atomic{Bool}(false)
        Writers.submit_write!(
            writer.asynchronous_writes,
            () -> (held[] = islocked(HDF5.API.liblock); wait(release)),
        )
        opening = @async HDF5.h5open(identity, tempname() * ".h5", "w")
        @test timedwait(() -> istaskdone(opening), 1.0) == :timed_out
        notify(release)
        fetch(opening)
        flush(writer)
        @test held[]
        close(writer)
    end

    @testset "A garbage collection inside an HDF5 callback finishes while writes are queued" begin
        script = """
        import ClimaCore.InputOutput: HDF5
        import ClimaDiagnostics.Writers
        writer = Writers.HDF5Writer(mktempdir(); asynchronous = true)
        path = joinpath(mktempdir(), "groups.h5")
        HDF5.h5open(path, "w") do file
            HDF5.create_group(file, "a")
            HDF5.create_group(file, "b")
        end
        HDF5.h5open(path, "r") do file
            first = Ref(true)
            HDF5.API.h5l_iterate(file, HDF5.API.H5_INDEX_NAME, HDF5.API.H5_ITER_INC) do _, _, _
                if first[]
                    first[] = false
                    Writers.submit_write!(writer.asynchronous_writes, () -> nothing)
                    t0 = time()
                    while time() - t0 < 0.2
                    end
                    GC.gc()
                end
                return HDF5.API.herr_t(0)
            end
        end
        flush(writer)
        print(stderr, "the collection finished")
        """
        succeeded, output = run_julia(script; threads = 2)
        @test succeeded
        @test occursin("the collection finished", output)
    end

    @testset "close of an asynchronous HDF5Writer waits for its queued writes" begin
        mktempdir() do output_dir
            space = SphericalShellSpace()
            field = Fields.coordinate_field(space).z
            writer = Writers.HDF5Writer(output_dir; asynchronous = true)
            diagnostic = scheduled_diagnostic(writer, "z_inst")
            release = Base.Event()
            Writers.submit!(writer.asynchronous_writes, () -> wait(release))
            for t in 1.0:2.0
                Writers.write_field!(
                    writer,
                    t .* field,
                    diagnostic,
                    nothing,
                    nothing,
                    t,
                    t,
                )
            end
            closing = @async close(writer)
            @test timedwait(() -> istaskdone(closing), 1.0) == :timed_out
            notify(release)
            fetch(closing)
            context = ClimaComms.context(space)
            for (n, t) in enumerate(1.0:2.0)
                InputOutput.HDF5Reader(
                    joinpath(output_dir, "z_inst_$(t).h5"),
                    context,
                ) do reader
                    @test parent(InputOutput.read_field(reader, "z_inst")) ==
                          t .* parent(field)
                end
            end
        end
    end
end

if Writers.asynchronous_writes_supported(Writers.NetCDFWriter) &&
   Writers.asynchronous_writes_supported(Writers.HDF5Writer)
    @testset "Writes queued faster than the writer task runs them" begin
        space = SphericalShellSpace()
        n_diagnostics, n_steps = 4, 30
        writer_of(layout, dir, asynchronous) =
            layout == :netcdf ?
            Writers.NetCDFWriter(
                space,
                dir;
                num_points = (10, 5, 10),
                asynchronous,
            ) : Writers.HDF5Writer(dir; asynchronous)
        for layout in (:netcdf, :hdf5_time)
            mktempdir() do output_dir
                dirs = map(("synchronous", "asynchronous")) do name
                    return mkdir(joinpath(output_dir, name))
                end
                for (dir, asynchronous) in zip(dirs, (false, true))
                    writer = writer_of(layout, dir, asynchronous)
                    args, kwargs = create_problem(
                        space;
                        t0 = 0.0,
                        tf = float(n_steps),
                        dt = 1.0,
                    )
                    integrator = ClimaDiagnostics.IntegratorWithDiagnostics(
                        ClimaTimeSteppers.init(args...; kwargs...),
                        [
                            scheduled_diagnostic(writer, "v$k") for
                            k in 1:n_diagnostics
                        ],
                    )
                    queue = Writers.WRITE_QUEUE[]
                    backlog = 0
                    for _ in 1:n_steps
                        ClimaTimeSteppers.step!(integrator)
                        asynchronous || continue
                        # A job of 20 ms per step keeps the writer task behind the steps
                        Writers.submit!(
                            writer.asynchronous_writes,
                            () -> sleep(0.02),
                        )
                        queued = lock(queue.condition) do
                            return queue.submitted - queue.completed
                        end
                        backlog = max(backlog, queued)
                    end
                    close(writer)
                    if asynchronous
                        @test backlog >= 2 * n_diagnostics
                        @test backlog <= 3 * (n_diagnostics + 1)
                    end
                end
                files = readdir(dirs[1])
                @test readdir(dirs[2]) == files
                @test length(files) == (
                    layout == :hdf5_time ? n_diagnostics * (n_steps + 1) :
                    n_diagnostics
                )
                for file in files
                    path1, path2 = joinpath.(dirs, file)
                    if layout == :netcdf
                        test_equal_datasets(path1, path2)
                    else
                        @test isequal(
                            hdf5_contents(path1),
                            hdf5_contents(path2),
                        )
                    end
                end
            end
        end
    end

    @testset "Queued writes go to the output folder resolved when write_field! is called" begin
        space = SphericalShellSpace()
        field = Fields.zeros(space)
        write_hdf5(writer, diagnostic, value) = Writers.write_field!(
            writer,
            field,
            diagnostic,
            nothing,
            nothing,
            value,
            value,
        )
        contents = map((false, true)) do asynchronous
            mktempdir() do root
                first_dir = mkdir(joinpath(root, "first"))
                second_dir = mkdir(joinpath(root, "second"))
                mkdir(joinpath(first_dir, "out"))
                mkdir(joinpath(second_dir, "out"))
                release = Base.Event()
                netcdf_writer, hdf5_writer = cd(first_dir) do
                    return (
                        Writers.NetCDFWriter(
                            space,
                            "out";
                            num_points = (10, 5, 10),
                            asynchronous,
                        ),
                        Writers.HDF5Writer("out"; asynchronous),
                    )
                end
                netcdf_diagnostic =
                    scheduled_diagnostic(netcdf_writer, "z_inst")
                hdf5_diagnostic =
                    scheduled_diagnostic(hdf5_writer, "z_inst")
                asynchronous && Writers.submit!(
                    netcdf_writer.asynchronous_writes,
                    () -> wait(release),
                )
                cd(first_dir) do
                    write_value(netcdf_writer, netcdf_diagnostic, field, 1.0)
                    write_hdf5(hdf5_writer, hdf5_diagnostic, 1.0)
                end
                cd(second_dir) do
                    write_value(netcdf_writer, netcdf_diagnostic, field, 2.0)
                    write_hdf5(hdf5_writer, hdf5_diagnostic, 2.0)
                    notify(release)
                    flush(netcdf_writer)
                    flush(hdf5_writer)
                    close(netcdf_writer)
                    close(hdf5_writer)
                end
                times = NCDatasets.NCDataset(
                    nc -> nc["time"].var[:],
                    joinpath(first_dir, "out", "z_inst.nc"),
                )
                return (
                    readdir(joinpath(first_dir, "out")),
                    readdir(joinpath(second_dir, "out")),
                    times,
                )
            end
        end
        @test contents[1] == contents[2]
        @test contents[2] ==
              (["z_inst.nc", "z_inst_1.0.h5"], ["z_inst_2.0.h5"], [1.0, 2.0])
    end

    @testset "One task runs the jobs of every asynchronous writer" begin
        mktempdir() do output_dir
            space = SphericalShellSpace()
            writers = [
                Writers.NetCDFWriter(space, output_dir; asynchronous = true),
                Writers.HDF5Writer(output_dir; asynchronous = true),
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
