using Test
using Profile
using ProfileCanvas

import ClimaTimeSteppers
import NCDatasets

import ClimaDiagnostics

import Dates

import ClimaComms
ClimaComms.@import_required_backends

import LazyBroadcast: lazy

const context = ClimaComms.context()
ClimaComms.init(context)

include("TestTools.jl")

"""
Set up a full test problem

Increasing `more_compute_diagnostics` adds more copies of a compute diagnostic with no output.
Useful to stress allocations.
"""
function setup_integrator(
    output_dir;
    space = SphericalShellSpace(; context),
    context,
    more_compute_diagnostics = 0,
    dict_writer = nothing,
)
    t0 = 0.0
    tf = 10.0
    dt = 1.0
    args, kwargs = create_problem(space; t0, tf, dt)

    @info "Writing output to $output_dir"

    dummy_writer = ClimaDiagnostics.Writers.DummyWriter()
    h5_writer = ClimaDiagnostics.Writers.HDF5Writer(output_dir)
    h5_single_file_writer =
        ClimaDiagnostics.Writers.HDF5Writer(output_dir; single_file = true)
    if space isa ClimaCore.Spaces.PointSpace
        nc_writer = ClimaDiagnostics.Writers.NetCDFWriter(
            space,
            output_dir;
            start_date = Dates.DateTime(2015, 2, 2),
        )
    else
        nc_writer = ClimaDiagnostics.Writers.NetCDFWriter(
            space,
            output_dir;
            num_points = (10, 5, 3),
            start_date = Dates.DateTime(2015, 2, 2),
        )
    end

    function compute_my_var!(out, u, p, t)
        if isnothing(out)
            return u.my_var
        else
            out .= u.my_var
            return nothing
        end
    end

    function compute_my_var_lazy(u, p, t)
        return lazy.(u.my_var .+ 10.0)
    end

    function compute_my_var_field(u, p, t)
        return u.my_var
    end

    simple_var = ClimaDiagnostics.DiagnosticVariable(;
        compute! = compute_my_var!,
        short_name = "YO",
        long_name = "YO YO",
    )

    simple_var_lazy = ClimaDiagnostics.DiagnosticVariable(;
        compute = compute_my_var_lazy,
        short_name = "YO LAZY",
        long_name = "YO YO LAZY",
    )

    simple_var_field = ClimaDiagnostics.DiagnosticVariable(;
        compute = compute_my_var_field,
        short_name = "YO LAZY FIELD",
        long_name = "YO YO LAZY FIELD",
    )

    average_diagnostic = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var,
        output_writer = nc_writer,
        reduction_time_func = (+),
        output_schedule_func = ClimaDiagnostics.Schedules.DivisorSchedule(2),
        pre_output_hook! = ClimaDiagnostics.average_pre_output_hook!,
    )
    inst_diagnostic = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var,
        output_writer = nc_writer,
    )
    inst_diagnostic_lazy = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var_lazy,
        output_writer = nc_writer,
    )
    inst_diagnostic_field = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var_field,
        output_writer = nc_writer,
    )
    average_diagnostic_lazy = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var_lazy,
        output_writer = nc_writer,
        reduction_time_func = (+),
        output_schedule_func = ClimaDiagnostics.Schedules.DivisorSchedule(2),
        pre_output_hook! = ClimaDiagnostics.average_pre_output_hook!,
    )
    average_diagnostic_field = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var_field,
        output_writer = nc_writer,
        reduction_time_func = (+),
        output_schedule_func = ClimaDiagnostics.Schedules.DivisorSchedule(2),
        pre_output_hook! = ClimaDiagnostics.average_pre_output_hook!,
    )
    inst_every3s_diagnostic = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var,
        output_writer = nc_writer,
        output_schedule_func = ClimaDiagnostics.Schedules.EveryDtSchedule(
            3.0,
            t_last = t0,
        ),
    )
    inst_diagnostic_h5 = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var,
        output_writer = h5_writer,
    )
    inst_diagnostic_h5_single_file = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var,
        output_writer = h5_single_file_writer,
    )

    inst_every3s_diagnostic_another = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var,
        output_writer = nc_writer,
        output_schedule_func = ClimaDiagnostics.Schedules.EveryDtSchedule(
            3.0,
            t_last = t0,
        ),
    )
    scheduled_diagnostics = [
        average_diagnostic,
        inst_diagnostic,
        inst_diagnostic_lazy,
        inst_diagnostic_field,
        average_diagnostic_lazy,
        average_diagnostic_field,
        inst_diagnostic_h5,
        inst_diagnostic_h5_single_file,
        inst_every3s_diagnostic,
        inst_every3s_diagnostic_another,
    ]
    if !isnothing(dict_writer)
        inst_diagnostic_dict = ClimaDiagnostics.ScheduledDiagnostic(
            variable = simple_var,
            output_writer = dict_writer,
        )
        scheduled_diagnostics = [scheduled_diagnostics..., inst_diagnostic_dict]
    end

    @test inst_every3s_diagnostic_another == inst_every3s_diagnostic
    @test !(inst_every3s_diagnostic_another === inst_every3s_diagnostic)

    # Add more weight, useful for stressing allocations
    compute_diagnostic = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var,
        output_writer = dummy_writer,
    )
    scheduled_diagnostics = [
        scheduled_diagnostics...,
        [compute_diagnostic for _ in 1:more_compute_diagnostics]...,
    ]

    return ClimaDiagnostics.IntegratorWithDiagnostics(
        ClimaTimeSteppers.init(args...; kwargs...),
        scheduled_diagnostics,
    )
end

sphere_space = SphericalShellSpace(; context)
purely_horizontal_space = ClimaCore.Spaces.level(sphere_space, 1)
# list of tuples of (space, space_name, dimensions of written diagnostics without time)
spaces_test_list = [
    (sphere_space, "SphericalShellSpace", (10, 5, 10)),
    (purely_horizontal_space, "purely horizontal space", (10, 5)),
    (
        ClimaCore.Spaces.PointSpace(context, ClimaCore.Geometry.ZPoint(1.0)),
        "PointSpace",
        (),
    ),
]
if context isa ClimaComms.SingletonCommsContext
    spaces_test_list = [
        spaces_test_list...,
        (
            ColumnCenterFiniteDifferenceSpace(10, context),
            "purely vertical space",
            (10,),
        ),
        (
            MultiColumnCenterFiniteDifferenceSpace(;
                zelem = 10,
                points = [
                    ClimaCore.Geometry.LatLongPoint(0.0, 0.0),
                    ClimaCore.Geometry.LatLongPoint(10.0, 20.0),
                ],
            ),
            "multiple column vertical space",
            (2, 10),
        ),
        (
            MultiColumnCenterFiniteDifferenceSpace(;
                zelem = 10,
                points = [
                    ClimaCore.Geometry.LatLongPoint(0.0, 0.0),
                    ClimaCore.Geometry.LatLongPoint(10.0, 20.0),
                ],
            ) |> ClimaCore.Spaces.horizontal_space,
            "multiple point space",
            (2,),
        ),
        (
            ClimaCore.Spaces.level(MultiColumnCenterFiniteDifferenceSpace(), 1),
            "level of a multiple column space",
            (2,),
        ),
    ]
end
for (space, space_name, written_space_dims) in spaces_test_list
    @testset "A full problem using a $space_name" begin
        mktempdir() do output_dir
            output_dir = ClimaComms.bcast(context, output_dir)
            dict_writer = ClimaDiagnostics.Writers.DictWriter()
            integrator =
                setup_integrator(output_dir; context, space, dict_writer)

            ClimaTimeSteppers.solve!(integrator)

            if ClimaComms.iamroot(context)
                NCDatasets.NCDataset(
                    joinpath(output_dir, "YO_1it_inst.nc"),
                ) do nc
                    @test nc["YO"].attrib["short_name"] == "YO"
                    @test nc["YO"].attrib["long_name"] == "YO YO, Instantaneous"
                    @test size(nc["YO"]) == (11, written_space_dims...)
                    @test nc["YO"].attrib["start_date"] ==
                          string(Dates.DateTime(2015, 2, 2))
                end

                NCDatasets.NCDataset(
                    joinpath(output_dir, "YO_2it_average.nc"),
                ) do nc
                    @test nc["YO"].attrib["short_name"] == "YO"
                    @test nc["YO"].attrib["long_name"] ==
                          "YO YO, average within every 2 iterations"
                    @test size(nc["YO"]) == (5, written_space_dims...)
                end

                NCDatasets.NCDataset(
                    joinpath(output_dir, "YO_3s_inst.nc"),
                ) do nc
                    @test nc["YO"].attrib["short_name"] == "YO"
                    @test nc["YO"].attrib["long_name"] == "YO YO, Instantaneous"
                    @test size(nc["YO"]) == (4, written_space_dims...)
                end
            end
            @test count(
                occursin.(Ref(r"YO_1it_inst_\d*\.\d\.h5"), readdir(output_dir)),
            ) == 11
            reader = ClimaCore.InputOutput.HDF5Reader(
                joinpath(output_dir, "YO_1it_inst_10.0.h5"),
                context,
            )
            @test parent(
                ClimaCore.InputOutput.read_field(reader, "YO_1it_inst"),
            ) == parent(integrator.u.my_var)
            @test ClimaCore.InputOutput.HDF5.read_attribute(
                reader.file,
                "time_bnds",
            ) == [9.0, 10.0]
            close(reader)
            reader = ClimaCore.InputOutput.HDF5Reader(
                joinpath(output_dir, "YO_1it_inst.h5"),
                context,
            )
            @test ClimaCore.InputOutput.nindices(reader, "YO_1it_inst") == 11
            @test reader.file["time"][:] == 0:10
            @test parent(
                ClimaCore.InputOutput.read_field(
                    reader,
                    "YO_1it_inst";
                    index = 11,
                ),
            ) == parent(integrator.u.my_var)
            close(reader)
            @test length(keys(dict_writer.dict["YO_1it_inst"])) == 11
            @test dict_writer.dict["YO_1it_inst"][integrator.t] ==
                  integrator.u.my_var
        end
    end
end

@testset "Performance" begin
    mktempdir() do output_dir
        output_dir = ClimaComms.bcast(context, output_dir)

        # Flame
        integrator = setup_integrator(output_dir; context)
        prof = Profile.@profile ClimaTimeSteppers.solve!(integrator)
        ClimaComms.iamroot(context) && (results = Profile.fetch())
        ClimaComms.iamroot(context) &&
            ProfileCanvas.html_file("flame.html", results)

        # Allocations
        integrator = setup_integrator(output_dir; context)
        prof = Profile.Allocs.@profile ClimaTimeSteppers.solve!(integrator)
        ClimaComms.iamroot(context) && (results = Profile.Allocs.fetch())
        ClimaComms.iamroot(context) &&
            (allocs = ProfileCanvas.view_allocs(results))
        ClimaComms.iamroot(context) &&
            ProfileCanvas.html_file("allocs.html", allocs)
    end
end

"""
Set up a full test problem that use pressure diagnostics.
"""
function setup_integrator_with_pressure_diags(output_dir, space)
    t0 = 0.0
    tf = 10.0
    dt = 1.0
    args, kwargs = create_problem(space; t0, tf, dt)
    u = args[1].u0
    p = args[1].p

    @info "Writing output to $output_dir"

    z_sampling_method = ClimaDiagnostics.Writers.RealPressureLevelsMethod(
        u.my_var,
        t0,
        pressure_attribs = (; YO = "HI"),
    )

    NUM = 10
    writer = ClimaDiagnostics.Writers.NetCDFWriter(
        ClimaDiagnostics.Writers.pressure_space(z_sampling_method),
        output_dir;
        num_points = (NUM, 2NUM, 3NUM),
        sync_schedule = ClimaDiagnostics.Schedules.DivisorSchedule(2),
        z_sampling_method,
    )

    function compute_field!(out, u, p, t)
        if isnothing(out)
            return u.my_var
        else
            out .= u.my_var
            return nothing
        end
    end

    simple_var = ClimaDiagnostics.DiagnosticVariable(;
        compute! = compute_field!,
        short_name = "YO",
        long_name = "YO YO",
    )
    inst_diag = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var,
        output_writer = writer,
        output_short_name = "yo_inst",
    )
    max_diag = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var,
        output_writer = writer,
        reduction_time_func = max,
        output_short_name = "yo_max",
    )

    scheduled_diagnostics = [inst_diag, max_diag]
    close(writer)

    return ClimaDiagnostics.IntegratorWithDiagnostics(
        ClimaTimeSteppers.init(args...; kwargs...),
        scheduled_diagnostics,
    )
end

spherical_shell_space = SphericalShellSpace()
col_space = ColumnCenterFiniteDifferenceSpace()
spaces_test_list = [(spherical_shell_space, "shell")]
if context isa ClimaComms.SingletonCommsContext
    spaces_test_list = [
        spaces_test_list...,
        (col_space, "col"),
        (MultiColumnCenterFiniteDifferenceSpace(), "multicol"),
    ]
end
for (space, space_name) in spaces_test_list
    mktempdir() do output_dir
        @testset "A full problem with pressure diagnostics using a $space_name" begin
            output_dir = ClimaComms.bcast(context, output_dir)

            integrator = setup_integrator_with_pressure_diags(output_dir, space)
            ClimaTimeSteppers.solve!(integrator)

            filenames = ["yo_inst_pressure.nc", "yo_max_pressure.nc"]
            for filename in filenames
                if ClimaComms.iamroot(context)
                    NCDatasets.NCDataset(joinpath(output_dir, filename)) do ds
                        num_time = length(ds["time"])
                        num_pfull_levels = length(ds["pressure_level"])
                        if space_name == "shell"
                            num_lon = length(ds["lon"])
                            num_lat = length(ds["lat"])
                            @test size(ds["YO"]) ==
                                  (num_time, num_lon, num_lat, num_pfull_levels)
                        elseif space_name == "multicol"
                            num_col = length(ds["column"])
                            @test size(ds["YO"]) ==
                                  (num_time, num_col, num_pfull_levels)
                        else
                            @test size(ds["YO"]) == (num_time, num_pfull_levels)
                        end
                        @test ds["pressure_level"][:] ==
                              ClimaDiagnostics.Interpolators.era5_pressure_levels()
                    end
                end
            end
        end
    end
end

function read_output(path, short_name)
    return NCDatasets.NCDataset(path) do nc
        (nc["time"].var[:], Array(nc[short_name].var))
    end
end

@testset "reinitialize!" begin
    mktempdir() do reference_dir
        mktempdir() do output_dir
            reference_dir = ClimaComms.bcast(context, reference_dir)
            output_dir = ClimaComms.bcast(context, output_dir)

            reference = setup_integrator(reference_dir; context)
            ClimaTimeSteppers.solve!(reference)

            integrator = setup_integrator(output_dir; context)
            # The problem is linear, so doubling the state doubles the
            # diagnostics of the state at every time
            integrator.u.my_var .*= 2
            ClimaDiagnostics.reinitialize!(integrator)
            ClimaTimeSteppers.solve!(integrator)

            if ClimaComms.iamroot(context)
                for name in ("YO_1it_inst", "YO_2it_average", "YO_3s_inst")
                    times, values =
                        read_output(joinpath(output_dir, "$name.nc"), "YO")
                    reference_times, reference_values =
                        read_output(joinpath(reference_dir, "$name.nc"), "YO")
                    @test times == reference_times
                    @test values == 2 .* reference_values
                end
            end
            reader = ClimaCore.InputOutput.HDF5Reader(
                joinpath(output_dir, "YO_1it_inst_0.0.h5"),
                context,
            )
            @test all(
                ==(2),
                parent(ClimaCore.InputOutput.read_field(reader, "YO_1it_inst")),
            )
            close(reader)
        end
    end
end

@testset "reinitialize! with pressure diagnostics" begin
    t0 = 0.0
    z = copy(ClimaCore.Fields.coordinate_field(spherical_shell_space).z)

    pressure(scale_height) = @. 1e5 * exp(-z / scale_height)
    initial_pressure = pressure(2.5)
    restored_pressure = pressure(2.0)

    # Return a `DiagnosticsHandler` with an instantaneous diagnostic of `z` on
    # the pressure levels of `pfull`, and its `NetCDFWriter`. Constructing the
    # handler writes the output at `t0` to `zc_inst_pressure.nc` in `output_dir`
    function setup_pressure_handler(output_dir, pfull)
        z_sampling_method = ClimaDiagnostics.Writers.RealPressureLevelsMethod(
            pfull,
            t0;
            pressure_levels = [6e4, 3e4, 1e4],
        )
        writer = ClimaDiagnostics.Writers.NetCDFWriter(
            ClimaDiagnostics.Writers.pressure_space(z_sampling_method),
            output_dir;
            num_points = (10, 20, 30),
            z_sampling_method,
        )

        function compute_z!(out, u, p, t)
            if isnothing(out)
                return u.z
            else
                out .= u.z
                return nothing
            end
        end

        diagnostic = ClimaDiagnostics.ScheduledDiagnostic(
            variable = ClimaDiagnostics.DiagnosticVariable(;
                compute! = compute_z!,
                short_name = "zc",
            ),
            output_writer = writer,
            output_short_name = "zc_inst",
        )
        handler = ClimaDiagnostics.DiagnosticsHandler(
            [diagnostic],
            (; z),
            nothing,
            t0;
            dt = 1.0,
        )
        return handler, writer
    end

    mktempdir() do expected_dir
        mktempdir() do output_dir
            expected_dir = ClimaComms.bcast(context, expected_dir)
            output_dir = ClimaComms.bcast(context, output_dir)

            # The output that `reinitialize!` should produce, from a handler
            # constructed with the restored pressure
            _, expected_writer =
                setup_pressure_handler(expected_dir, restored_pressure)
            close(expected_writer)

            # A handler constructed with the initial pressure, which is then
            # restored in place without changing `t`
            pfull = copy(initial_pressure)
            handler, writer = setup_pressure_handler(output_dir, pfull)
            path = joinpath(output_dir, "zc_inst_pressure.nc")
            ClimaDiagnostics.Writers.sync(writer)
            if ClimaComms.iamroot(context)
                _, stale_values = read_output(path, "zc")
            end
            pfull .= restored_pressure
            ClimaDiagnostics.reinitialize!(handler, (; z), nothing, t0)
            close(writer)

            if ClimaComms.iamroot(context)
                times, values = read_output(path, "zc")
                expected_times, expected_values = read_output(
                    joinpath(expected_dir, "zc_inst_pressure.nc"),
                    "zc",
                )
                @test times == expected_times == [t0]
                @test values == expected_values
                @test values != stale_values
            end
        end
    end
end
