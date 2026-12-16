using Test
import Base
import Dates
using Profile

using BenchmarkTools
import ProfileCanvas
import NCDatasets
import ClimaCore
import ClimaCore.Fields
import ClimaCore.Spaces
import ClimaCore.Geometry
import ClimaCore.CommonSpaces
import ClimaCore.Meshes
import ClimaCore.Operators
import ClimaCore.InputOutput
import ClimaComms

import ClimaDiagnostics
import ClimaDiagnostics.Writers

import ClimaInterpolations

import ClimaUtilities.TimeManager: ITime

include("TestTools.jl")

# The temporary directory where we write the file cannot be in /tmp, it has
# to be on disk
output_dir = mktempdir(pwd())

@testset "DictWriter" begin
    writer = Writers.DictWriter()

    # Test with some strings and floats instead of actual Fields and ScheduledDiagnostics
    Writers.write_field!(writer, 10.0, "mytest", nothing, nothing, 0.0, 0.0)
    @test writer.dict["mytest"][0.0] == 10.0
    Writers.write_field!(writer, 20.0, "mytest", nothing, nothing, 2.0, 2.0)
    @test writer.dict["mytest"][2.0] == 20.0
    Writers.write_field!(writer, 50.0, "mytest2", nothing, nothing, 8.0, 8.0)
    @test writer.dict["mytest2"][8.0] == 50.0

    @test issorted(writer.dict["mytest"])
end

@testset "HDF5Writer" begin
    writer = Writers.HDF5Writer(output_dir)
    field = Fields.coordinate_field(SphericalShellSpace()).z
    variable = ClimaDiagnostics.DiagnosticVariable(;
        compute = (u, p, t) -> u.field,
        short_name = "ABC",
        standard_name = "abc",
        units = "m",
    )
    inst = ClimaDiagnostics.ScheduledDiagnostic(;
        variable,
        output_short_name = "hdf5_inst",
        output_long_name = "Inst ABC",
        output_writer = writer,
    )
    average = ClimaDiagnostics.ScheduledDiagnostic(;
        variable,
        reduction_time_func = (+),
        pre_output_hook! = ClimaDiagnostics.average_pre_output_hook!,
        output_short_name = "hdf5_average",
        output_long_name = "Average ABC",
        output_writer = writer,
    )

    # Instantaneous diagnostics are saved at t and time-reduced ones at the
    # window start, in seconds for both Float64 and ITime
    itime(s) =
        ITime(s, period = Dates.Second(1), epoch = Dates.DateTime(2010, 1))
    for (t, window_start) in ((600.0, 0.0), (itime(600), itime(0)))
        for (diagnostic, time) in ((inst, 600.0), (average, 0.0))
            name = diagnostic.output_short_name
            filename = joinpath(output_dir, "$(name)_$(time).h5")
            Writers.write_field!(
                writer,
                field,
                diagnostic,
                nothing,
                nothing,
                t,
                window_start,
            )
            @test isfile(filename)

            reader = InputOutput.HDF5Reader(filename, ClimaComms.context())
            attr(key) = InputOutput.HDF5.read_attribute(reader.file, key)
            @test parent(InputOutput.read_field(reader, name)) == parent(field)
            @test attr("time") === time
            @test attr("time_bnds") == [0.0, 600.0]
            @test attr("short_name") == name
            @test attr("long_name") == diagnostic.output_long_name
            @test attr("variable_units") == "m"
            @test attr("standard_variable_name") == "abc"
            close(reader)
            rm(filename)
        end
    end
end

@testset "Target coordinates" begin
    NUM = 50

    # The order returned from target_coordinates should always be ((lon, lat), vertical) or ((x, y), vertical).
    # As a result, hcoords_from_horizontal_space should return a matrix of LatLongPoint or XYPoint where each axis of the matrix corresponds to lon and lat or x and y respectively.
    # Test spherical shell space
    space = SphericalShellSpace()
    hpts, vpts = Writers.target_coordinates(
        space,
        (NUM, 2NUM, 3NUM),
        ClimaDiagnostics.Writers.FakePressureLevelsMethod(),
    )
    lons, lats = hpts
    @test lons == range(-180.0, 180.0, NUM)
    @test lats == range(-90.0, 90.0, 2NUM)
    # It is a bit difficult to test the results of FakePressureLevelsMethod, so
    # we just check the length of vpts
    @test length(vpts) == 3NUM

    horizontal_space = Spaces.horizontal_space(space)
    hcoords = Writers.hcoords_from_horizontal_space(
        horizontal_space,
        Meshes.domain(Spaces.topology(horizontal_space)),
        hpts,
    )
    @test size(hcoords) == (NUM, 2NUM)
    @test hcoords ==
          [Geometry.LatLongPoint(lat, lon) for lon in lons, lat in lats]

    hpts, vpts = Writers.target_coordinates(
        space,
        (NUM, 2NUM, 3NUM),
        ClimaDiagnostics.Writers.LevelsMethod(),
    )
    lons, lats = hpts
    @test lons == range(-180.0, 180.0, NUM)
    @test lats == range(-90.0, 90.0, 2NUM)
    # LevelsMethod override 3NUM to choose points that correspond to the center of the cells
    @test length(vpts) == 10

    # Test BoxSpace with lonlat = false
    xyboxspace = BoxSpace(; ylim = (-Float64(1), Float64(2)))
    hpts, vpts = Writers.target_coordinates(
        xyboxspace,
        (NUM, 2NUM, 3NUM),
        ClimaDiagnostics.Writers.LevelsMethod(),
    )
    xpts, ypts = hpts
    @test xpts == range(-1, 1, NUM)
    @test ypts == range(-1, 2, 2NUM)
    @test length(vpts) == 10

    horizontal_space = Spaces.horizontal_space(xyboxspace)
    hcoords = Writers.hcoords_from_horizontal_space(
        horizontal_space,
        Meshes.domain(Spaces.topology(horizontal_space)),
        hpts,
    )
    @test size(hcoords) == (NUM, 2NUM)
    @test hcoords == [Geometry.XYPoint(x, y) for x in xpts, y in ypts]

    # Test BoxSpace with lonlat = true
    longlatboxspace =
        BoxSpace(; lonlat = true, ylim = (-Float64(1), Float64(2)))
    hpts, vpts = Writers.target_coordinates(
        longlatboxspace,
        (NUM, 2NUM, 3NUM),
        ClimaDiagnostics.Writers.LevelsMethod(),
    )
    lons, lats = hpts
    @test lons == range(-1, 2, NUM)
    @test lats == range(-1, 1, 2NUM)
    @test length(vpts) == 10

    horizontal_space = Spaces.horizontal_space(longlatboxspace)
    hcoords = Writers.hcoords_from_horizontal_space(
        horizontal_space,
        Meshes.domain(Spaces.topology(horizontal_space)),
        hpts,
    )
    @test size(hcoords) == (NUM, 2NUM)
    @test hcoords ==
          [Geometry.LatLongPoint(lat, lon) for lon in lons, lat in lats]

    # Test column spaces
    colcenterspace = ColumnCenterFiniteDifferenceSpace()
    vpts = Writers.target_coordinates(
        colcenterspace,
        (NUM,),
        ClimaDiagnostics.Writers.LevelsMethod(),
    )
    @test length(vpts) == 10

    colfacespace = ColumnFaceFiniteDifferenceSpace()
    vpts = Writers.target_coordinates(
        colfacespace,
        (NUM,),
        ClimaDiagnostics.Writers.LevelsMethod(),
    )
    @test length(vpts) == 10

    # Test horizontal space
    horizontal_space = ClimaCore.Spaces.level(space, 1)
    hpts = Writers.target_coordinates(horizontal_space, (NUM, 2NUM))
    lons, lats = hpts
    @test lons == range(-180, 180, NUM)
    @test lats == range(-90, 90, 2NUM)

    hcoords = Writers.hcoords_from_horizontal_space(
        horizontal_space,
        Meshes.domain(Spaces.topology(horizontal_space)),
        hpts,
    )
    @test size(hcoords) == (NUM, 2NUM)
    @test hcoords ==
          [Geometry.LatLongPoint(lat, lon) for lon in lons, lat in lats]

    # Test multiple column space
    multi_col_space = MultiColumnCenterFiniteDifferenceSpace()
    hpts, vpts = Writers.target_coordinates(
        multi_col_space,
        (2, NUM),
        ClimaDiagnostics.Writers.LevelsMethod(),
    )
    @test hpts ==
          [Geometry.LatLongPoint(0.0, 0.0), Geometry.LatLongPoint(10.0, 20.0)]
    @test length(vpts) == 10

    # Test multiple point space
    multi_point_space = Spaces.horizontal_space(multi_col_space)
    @test Writers.num_horizontal_points(multi_point_space, (2, NUM)) == (2,)
    @test (@test_logs (:warn, r"ignored") Writers.num_horizontal_points(
        multi_point_space,
        (NUM, 2NUM),
    )) == (2,)
    @test isnothing(
        Writers.hcoords_from_horizontal_space(
            multi_point_space,
            Meshes.domain(Spaces.grid(multi_point_space)),
            hpts,
        ),
    )
end

@testset "NetCDFWriter" begin
    @testset "default_num_points" begin
        @test Writers.default_num_points(
            CommonSpaces.ExtrudedCubedSphereSpace(;
                z_elem = 10,
                z_min = 0,
                z_max = 1,
                radius = 10,
                h_elem = 10,
                n_quad_points = 4,
                staggering = CommonSpaces.CellCenter(),
            ),
        ) == (120, 60, 10)

        @test Writers.default_num_points(
            CommonSpaces.SliceXZSpace(;
                z_elem = 10,
                x_min = 0,
                x_max = 1,
                z_min = 0,
                z_max = 1,
                periodic_x = false,
                n_quad_points = 4,
                x_elem = 4,
                staggering = CommonSpaces.CellCenter(),
            ),
        ) == (12, 10)
        @test Writers.default_num_points(
            CommonSpaces.Box3DSpace(;
                z_elem = 10,
                x_min = 0,
                x_max = 1,
                y_min = 0,
                y_max = 1,
                z_min = 0,
                z_max = 10,
                periodic_x = false,
                periodic_y = false,
                n_quad_points = 4,
                x_elem = 3,
                y_elem = 4,
                staggering = CommonSpaces.CellCenter(),
            ),
        ) == (9, 12, 10)
        @test Writers.default_num_points(
            MultiColumnCenterFiniteDifferenceSpace(),
        ) == (2, 10)
        @test Writers.default_num_points(
            MultiColumnFaceFiniteDifferenceSpace(),
        ) == (2, 10)
    end

    space = SphericalShellSpace()
    field = Fields.coordinate_field(space).z

    # Number of interpolation points
    NUM = 50

    writer = Writers.NetCDFWriter(
        space,
        output_dir;
        num_points = (NUM, 2NUM, 3NUM),
        sync_schedule = ClimaDiagnostics.Schedules.DivisorSchedule(2),
        z_sampling_method = ClimaDiagnostics.Writers.FakePressureLevelsMethod(),
    )

    writer_no_vert_interpolation = Writers.NetCDFWriter(
        space,
        output_dir;
        num_points = (NUM, 2NUM, 3NUM),
        z_sampling_method = ClimaDiagnostics.Writers.LevelsMethod(),
    )

    # Check Base.show
    @test occursin("0 files open", "$writer")

    u = (; field)
    # FIXME: We are hardcoding the start date
    p = (; start_date = Dates.DateTime(1453, 5, 29))
    t = 10.0

    function compute!(out, u, p, t)
        if isnothing(out)
            return u.field
        else
            out .= u.field
        end
    end

    diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
        variable = ClimaDiagnostics.DiagnosticVariable(;
            compute!,
            short_name = "ABC",
        ),
        output_short_name = "my_short_name",
        output_long_name = "My Long Name",
        output_writer = writer,
    )
    Writers.interpolate_field!(writer, field, diagnostic, u, p, t)
    Writers.write_field!(writer, field, diagnostic, u, p, t, 0.0)
    Writers.write_field!(writer, field, diagnostic, u, p, 2t, t)

    @test writer.unsynced_datasets ==
          Set((writer.open_files[joinpath(output_dir, "my_short_name.nc")],))

    Writers.sync(writer)
    @test writer.unsynced_datasets == Set{NCDatasets.NCDataset}()

    NCDatasets.NCDataset(joinpath(output_dir, "my_short_name.nc")) do nc
        @test nc["ABC"].attrib["short_name"] == "ABC"
        @test nc["ABC"].attrib["long_name"] == "My Long Name"
        @test nc["ABC"].attrib["units"] == ""
        @test nc["ABC"].attrib["start_date"] ==
              string(Dates.DateTime(1453, 5, 29))
        @test size(nc["ABC"]) == (2, NUM, 2NUM, 3NUM)
        @test !haskey(nc["ABC"].attrib, "coordinates")
        @test !haskey(nc, "date")
        @test nc["time"][1] == Dates.DateTime(1453, 5, 29) + Dates.Second(10.0)
        @test nc["time"].attrib["units"] == "seconds since 1453-05-29 00:00:00"
        @test nc["time"].attrib["calendar"] == "proleptic_gregorian"
        @test nc["time"].attrib["standard_name"] == "time"
        @test nc["time"].attrib["long_name"] == "Time"
        @test nc["time"].attrib["axis"] == "T"
        @test nc["lon"].attrib["standard_name"] == "longitude"
        @test nc["lon"].attrib["long_name"] == "Longitude"
        @test nc["lon"].attrib["axis"] == "X"
        @test nc["lat"].attrib["standard_name"] == "latitude"
        @test nc["lat"].attrib["long_name"] == "Latitude"
        @test nc["lat"].attrib["axis"] == "Y"

        # Test dimensions
        hpts, vpts = Writers.target_coordinates(
            space,
            (NUM, 2NUM, 3NUM),
            ClimaDiagnostics.Writers.FakePressureLevelsMethod(),
        )
        lon, lat = hpts
        @test nc["lon"][:] == lon
        @test nc["lat"][:] == lat
        @test nc["z"][:] == vpts

        # Test bounds
        @test nc["time_bnds"][:, 1] == [
            Dates.DateTime(1453, 5, 29)
            Dates.DateTime(1453, 5, 29) + Dates.Second(10.0)
        ]
    end

    # Disable vertical interpolation
    diagnostic_novert = ClimaDiagnostics.ScheduledDiagnostic(;
        variable = ClimaDiagnostics.DiagnosticVariable(;
            compute!,
            short_name = "ABC_novert",
        ),
        output_short_name = "my_short_name_novert",
        output_long_name = "My Long Name",
        output_writer = writer_no_vert_interpolation,
    )
    Writers.interpolate_field!(
        writer_no_vert_interpolation,
        field,
        diagnostic_novert,
        u,
        p,
        t,
    )
    Writers.write_field!(
        writer_no_vert_interpolation,
        field,
        diagnostic_novert,
        u,
        p,
        t,
        t,
    )
    # Write a second time
    Writers.write_field!(
        writer_no_vert_interpolation,
        field,
        diagnostic_novert,
        u,
        p,
        2t,
        t,
    )

    NCDatasets.NCDataset(joinpath(output_dir, "my_short_name_novert.nc")) do nc
        # Test dimensions
        hpts, vpts = Writers.target_coordinates(
            space,
            (NUM, 2NUM, 3NUM),
            ClimaDiagnostics.Writers.LevelsMethod(),
        )
        lon, lat = hpts
        @test nc["lon"][:] == lon
        @test nc["lat"][:] == lat
        @test nc["z"][:] == vpts
    end

    # Test with hypsography
    space_with_hypsography = SphericalShellSpace(; use_hypsography = true)
    field_hypsography = Fields.coordinate_field(space_with_hypsography).z

    hypsography_writer = Writers.NetCDFWriter(
        space_with_hypsography,
        output_dir;
        num_points = (NUM, 2NUM, 3NUM),
    )

    hypsography_diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
        variable = ClimaDiagnostics.DiagnosticVariable(;
            compute!,
            short_name = "ABC",
        ),
        output_short_name = "my_short_name_hypsography",
        output_long_name = "My Long Name",
        output_writer = hypsography_writer,
    )

    space_with_hypsography_u = (; field_hypsography)
    Writers.interpolate_field!(
        hypsography_writer,
        field_hypsography,
        hypsography_diagnostic,
        space_with_hypsography_u,
        p,
        t,
    )
    Writers.write_field!(
        hypsography_writer,
        field_hypsography,
        hypsography_diagnostic,
        space_with_hypsography_u,
        p,
        t,
        t,
    )
    Writers.write_field!(
        hypsography_writer,
        field_hypsography,
        hypsography_diagnostic,
        space_with_hypsography_u,
        p,
        2t,
        t,
    )

    NCDatasets.NCDataset(
        joinpath(output_dir, "my_short_name_hypsography.nc"),
    ) do nc
        hpts, vpts = Writers.target_coordinates(
            space_with_hypsography,
            (NUM, 2NUM, 3NUM),
            ClimaDiagnostics.Writers.LevelsMethod(),
        )
        lon, lat = hpts
        @test nc["lon"][:] == lon
        @test nc["lat"][:] == lat
        @test nc["z_reference"][:] == vpts
        @test size(nc["z_physical"]) == (NUM, 2NUM, length(vpts))
        @test nc["ABC"].attrib["coordinates"] == "z_physical"
    end

    # Check boxes
    xyboxspace = BoxSpace(; ylim = (-Float64(1), Float64(2)))
    xyboxfield = Fields.coordinate_field(xyboxspace).z

    xyboxwriter = Writers.NetCDFWriter(
        xyboxspace,
        output_dir;
        num_points = (NUM, 2NUM, 3NUM),
    )
    xyboxdiagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
        variable = ClimaDiagnostics.DiagnosticVariable(;
            compute!,
            short_name = "ABC",
        ),
        output_short_name = "my_short_name_xybox",
        output_long_name = "My Long Name",
        output_writer = xyboxwriter,
    )
    xyboxu = (; xyboxfield)
    Writers.interpolate_field!(
        xyboxwriter,
        xyboxfield,
        xyboxdiagnostic,
        xyboxu,
        p,
        t,
    )
    Writers.write_field!(
        xyboxwriter,
        xyboxfield,
        xyboxdiagnostic,
        xyboxu,
        p,
        t,
        t,
    )
    Writers.write_field!(
        xyboxwriter,
        xyboxfield,
        xyboxdiagnostic,
        xyboxu,
        p,
        2t,
        t,
    )

    NCDatasets.NCDataset(joinpath(output_dir, "my_short_name_xybox.nc")) do nc
        # Test dimensions
        hpts, vpts = Writers.target_coordinates(
            xyboxspace,
            (NUM, 2NUM, 3NUM),
            ClimaDiagnostics.Writers.LevelsMethod(),
        )
        lon, lat = hpts
        @test nc["x"][:] == lon
        @test nc["y"][:] == lat
        @test nc["z"][:] == vpts
    end

    longlatboxspace =
        BoxSpace(; lonlat = true, ylim = (-Float64(1), Float64(2)))
    longlatboxfield = Fields.coordinate_field(longlatboxspace).z

    longlatboxwriter = Writers.NetCDFWriter(
        longlatboxspace,
        output_dir;
        num_points = (NUM, 2NUM, 3NUM),
    )
    longlatboxdiagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
        variable = ClimaDiagnostics.DiagnosticVariable(;
            compute!,
            short_name = "ABC",
        ),
        output_short_name = "my_short_name_longlatbox",
        output_long_name = "My Long Name",
        output_writer = longlatboxwriter,
    )
    longlatboxu = (; longlatboxfield)
    Writers.interpolate_field!(
        longlatboxwriter,
        longlatboxfield,
        longlatboxdiagnostic,
        longlatboxu,
        p,
        t,
    )
    Writers.write_field!(
        longlatboxwriter,
        longlatboxfield,
        longlatboxdiagnostic,
        longlatboxu,
        p,
        t,
        t,
    )
    # Write a second time, to check consistency
    Writers.write_field!(
        longlatboxwriter,
        longlatboxfield,
        longlatboxdiagnostic,
        longlatboxu,
        p,
        2t,
        t,
    )

    NCDatasets.NCDataset(
        joinpath(output_dir, "my_short_name_longlatbox.nc"),
    ) do nc
        # Test dimensions
        hpts, vpts = Writers.target_coordinates(
            longlatboxspace,
            (NUM, 2NUM, 3NUM),
            longlatboxwriter.z_sampling_method,
        )

        lon, lat = hpts
        @test nc["lon"][:] == lon
        @test nc["lat"][:] == lat
        @test nc["z"][:] == vpts
    end

    # Check columns
    # Center space
    for (i, colspace) in enumerate((
        ColumnCenterFiniteDifferenceSpace(),
        ColumnFaceFiniteDifferenceSpace(),
    ))
        colfield = Fields.coordinate_field(colspace).z

        colwriter =
            Writers.NetCDFWriter(colspace, output_dir; num_points = (NUM,))
        coldiagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
            variable = ClimaDiagnostics.DiagnosticVariable(;
                compute!,
                short_name = "ABC",
            ),
            output_short_name = "my_short_name_c$(i)",
            output_long_name = "My Long Name",
            output_writer = colwriter,
        )
        colu = (; colfield)
        Writers.interpolate_field!(
            colwriter,
            colfield,
            coldiagnostic,
            colu,
            p,
            t,
        )
        Writers.write_field!(colwriter, colfield, coldiagnostic, colu, p, t, t)
        # Write a second time, to check consistency
        Writers.write_field!(colwriter, colfield, coldiagnostic, colu, p, 2t, t)
        NCDatasets.NCDataset(
            joinpath(output_dir, "my_short_name_c$(i).nc"),
        ) do nc
            # Test dimensions
            vpts = Writers.target_coordinates(
                colspace,
                (NUM,),
                colwriter.z_sampling_method,
            )

            @test nc["z"][:] == vpts
        end
    end

    # Test 1D column field with 3D-initialized writer
    # This tests the fix for "Incompatible z dimension already exists" error
    colspace_for_3d_writer = ColumnCenterFiniteDifferenceSpace()
    colfield_for_3d_writer = Fields.coordinate_field(colspace_for_3d_writer).z
    colu_for_3d_writer = (; colfield_for_3d_writer)

    # Reuse the existing 3D writer
    col_from_3d_diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
        variable = ClimaDiagnostics.DiagnosticVariable(;
            compute! = (out, u, p, t) -> begin
                if isnothing(out)
                    return u.colfield_for_3d_writer
                else
                    out .= u.colfield_for_3d_writer
                end
            end,
            short_name = "ABC_col_from_3d",
        ),
        output_short_name = "my_short_name_col_from_3d",
        output_long_name = "Column from 3D writer",
        output_writer = writer,
    )
    Writers.interpolate_field!(
        writer,
        colfield_for_3d_writer,
        col_from_3d_diagnostic,
        colu_for_3d_writer,
        p,
        t,
    )
    Writers.write_field!(
        writer,
        colfield_for_3d_writer,
        col_from_3d_diagnostic,
        colu_for_3d_writer,
        p,
        t,
        t,
    )
    # Write a second time to check consistency
    Writers.write_field!(
        writer,
        colfield_for_3d_writer,
        col_from_3d_diagnostic,
        colu_for_3d_writer,
        p,
        2t,
        t,
    )
    NCDatasets.NCDataset(
        joinpath(output_dir, "my_short_name_col_from_3d.nc"),
    ) do nc
        # The z dimension should match the writer's vertical interpolation grid (3*NUM = 150)
        @test size(nc["ABC_col_from_3d"]) == (2, 3NUM)
    end

    ###############
    # Point Space #
    ###############
    point_val = 3.14
    point_space =
        Spaces.PointSpace(ClimaComms.context(), Geometry.ZPoint(point_val))
    point_field = Fields.coordinate_field(point_space)
    point_writer = Writers.NetCDFWriter(point_space, output_dir)
    @test_logs (
        :warn,
        "Ignoring keyword arguments for point spaces: num_points",
    ) Writers.NetCDFWriter(point_space, output_dir; num_points = (NUM,))

    point_u = (; field = point_field)

    point_diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
        variable = ClimaDiagnostics.DiagnosticVariable(;
            compute!,
            short_name = "ABC",
        ),
        output_short_name = "my_short_name_point",
        output_long_name = "My Long Name Point",
        output_writer = point_writer,
    )
    point_writer.preallocated_output_arrays[point_diagnostic] = [point_val]
    # No interpolation needed for point space
    Writers.write_field!(
        point_writer,
        point_field,
        point_diagnostic,
        point_u,
        p,
        t,
        t,
    )
    # Write a second time
    Writers.write_field!(
        point_writer,
        point_field,
        point_diagnostic,
        point_u,
        p,
        2t,
        t,
    )
    close(point_writer)

    NCDatasets.NCDataset(joinpath(output_dir, "my_short_name_point.nc")) do nc
        @test nc["ABC"][:] == [point_val, point_val]
    end

    ###################
    # Horizontal Space#
    ###################

    horizontal_space = ClimaCore.Spaces.level(space, 1)
    horizontal_field = Fields.coordinate_field(horizontal_space).z
    horizontal_writer = Writers.NetCDFWriter(
        horizontal_space,
        output_dir;
        num_points = (NUM, 2NUM),
    )
    horizontal_u = (; field = horizontal_field)

    horizontal_diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
        variable = ClimaDiagnostics.DiagnosticVariable(;
            compute!,
            short_name = "ABC",
        ),
        output_short_name = "my_short_name_horizontal",
        output_long_name = "My Long Name Point Horizontal",
        output_writer = horizontal_writer,
    )

    Writers.interpolate_field!(
        horizontal_writer,
        horizontal_field,
        horizontal_diagnostic,
        horizontal_u,
        p,
        t,
    )
    Writers.write_field!(
        horizontal_writer,
        horizontal_field,
        horizontal_diagnostic,
        horizontal_u,
        p,
        t,
        t,
    )
    # Write a second time
    Writers.write_field!(
        horizontal_writer,
        horizontal_field,
        horizontal_diagnostic,
        horizontal_u,
        p,
        2t,
        t,
    )
    close(horizontal_writer)
    NCDatasets.NCDataset(
        joinpath(output_dir, "my_short_name_horizontal.nc"),
    ) do nc
        @test size(nc["ABC"]) == (2, NUM, 2NUM)

        lon, lat = Writers.target_coordinates(horizontal_space, (NUM, 2NUM))
        @test nc["lon"][:] == lon
        @test nc["lat"][:] == lat
    end

    #########################
    # Multiple Column Space #
    #########################

    multi_col_space = MultiColumnCenterFiniteDifferenceSpace(;
        points = [
            Geometry.LatLongPoint(0.0, 0.0),
            Geometry.LatLongPoint(10.0, 20.0),
            Geometry.LatLongPoint(-30.0, 45.0),
        ],
    )
    multi_col_coords = Fields.coordinate_field(multi_col_space)
    # Vary across columns by adding the column latitude to z
    multi_col_field = multi_col_coords.z .+ multi_col_coords.lat
    multi_col_writer = Writers.NetCDFWriter(multi_col_space, output_dir)
    multi_col_u = (; field = multi_col_field)

    multi_col_diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
        variable = ClimaDiagnostics.DiagnosticVariable(;
            compute!,
            short_name = "ABC",
        ),
        output_short_name = "my_short_name_multicol",
        output_long_name = "My Long Name Multicol",
        output_writer = multi_col_writer,
    )
    Writers.interpolate_field!(
        multi_col_writer,
        multi_col_field,
        multi_col_diagnostic,
        multi_col_u,
        p,
        t,
    )
    Writers.write_field!(
        multi_col_writer,
        multi_col_field,
        multi_col_diagnostic,
        multi_col_u,
        p,
        t,
        t,
    )
    # Write a second time
    Writers.write_field!(
        multi_col_writer,
        multi_col_field,
        multi_col_diagnostic,
        multi_col_u,
        p,
        2t,
        t,
    )
    close(multi_col_writer)

    NCDatasets.NCDataset(
        joinpath(output_dir, "my_short_name_multicol.nc"),
    ) do nc
        @test nc.attrib["featureType"] == "timeSeriesProfile"
        @test nc["ABC"].attrib["coordinates"] == "lat lon"
        @test size(nc["ABC"]) == (2, 3, 10)
        @test nc["column"][:] == [1, 2, 3]
        @test nc["column"].attrib["cf_role"] == "timeseries_id"
        @test nc["lat"][:] == [0.0, 10.0, -30.0]
        @test nc["lon"][:] == [0.0, 20.0, 45.0]

        _, vpts = Writers.target_coordinates(
            multi_col_space,
            (3, 10),
            multi_col_writer.z_sampling_method,
        )
        @test nc["z"][:] == vpts
        for (col, lat) in enumerate((0.0, 10.0, -30.0))
            @test nc["ABC"][1, col, :] == vpts .+ lat
        end
        @test nc["ABC"][1, :, :] == nc["ABC"][2, :, :]
    end

    # Face-staggered multiple column space
    multi_col_face_space = MultiColumnFaceFiniteDifferenceSpace(;
        points = [
            Geometry.LatLongPoint(0.0, 0.0),
            Geometry.LatLongPoint(10.0, 20.0),
            Geometry.LatLongPoint(-30.0, 45.0),
        ],
    )
    multi_col_face_field = Fields.coordinate_field(multi_col_face_space).z
    # Face fields are written on the center levels, without any warning about
    # the number of vertical points
    multi_col_face_writer =
        @test_logs Writers.NetCDFWriter(multi_col_face_space, output_dir)
    @test multi_col_face_writer.num_points == (3, 10)
    multi_col_face_u = (; field = multi_col_face_field)
    multi_col_face_diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
        variable = ClimaDiagnostics.DiagnosticVariable(;
            compute!,
            short_name = "ABC",
        ),
        output_short_name = "my_short_name_multicol_face",
        output_long_name = "My Long Name Multicol Face",
        output_writer = multi_col_face_writer,
    )
    Writers.interpolate_field!(
        multi_col_face_writer,
        multi_col_face_field,
        multi_col_face_diagnostic,
        multi_col_face_u,
        p,
        t,
    )
    # Write twice to check that the z dimension is consistent across writes
    for t_write in (t, 2t)
        Writers.write_field!(
            multi_col_face_writer,
            multi_col_face_field,
            multi_col_face_diagnostic,
            multi_col_face_u,
            p,
            t_write,
            t_write,
        )
    end
    close(multi_col_face_writer)

    NCDatasets.NCDataset(
        joinpath(output_dir, "my_short_name_multicol_face.nc"),
    ) do nc
        # Face fields are interpolated to the center levels
        @test size(nc["ABC"]) == (2, 3, 10)
        _, vpts = Writers.target_coordinates(
            multi_col_face_space,
            (3, 10),
            multi_col_face_writer.z_sampling_method,
        )
        @test nc["z"][:] == vpts
        for col in 1:3
            @test nc["ABC"][1, col, :] == vpts
        end
    end

    # FakePressureLevelsMethod: the horizontal entry of num_points is ignored,
    # the vertical one is used for interpolation
    multi_col_fake_writer = @test_logs (:warn, r"ignored") Writers.NetCDFWriter(
        multi_col_space,
        output_dir;
        num_points = (5, 7),
        z_sampling_method = Writers.FakePressureLevelsMethod(),
    )
    @test multi_col_fake_writer.num_points == (3, 7)
    multi_col_fake_diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
        variable = ClimaDiagnostics.DiagnosticVariable(;
            compute!,
            short_name = "ABC",
        ),
        output_short_name = "my_short_name_multicol_fake",
        output_long_name = "My Long Name Multicol Fake",
        output_writer = multi_col_fake_writer,
    )
    Writers.interpolate_field!(
        multi_col_fake_writer,
        multi_col_field,
        multi_col_fake_diagnostic,
        multi_col_u,
        p,
        t,
    )
    Writers.write_field!(
        multi_col_fake_writer,
        multi_col_field,
        multi_col_fake_diagnostic,
        multi_col_u,
        p,
        t,
        t,
    )
    close(multi_col_fake_writer)

    NCDatasets.NCDataset(
        joinpath(output_dir, "my_short_name_multicol_fake.nc"),
    ) do nc
        @test size(nc["ABC"]) == (1, 3, 7)
        @test nc["lat"][:] == [0.0, 10.0, -30.0]
        @test nc["z"][:] == multi_col_fake_writer.vpts
        # The first and last points lie outside the center levels, where the
        # vertical interpolation is constant
        for (col, lat) in enumerate((0.0, 10.0, -30.0))
            @test nc["ABC"][1, col, 2:(end - 1)] ≈ nc["z"][2:(end - 1)] .+ lat
        end
    end

    #####################
    # Multi Point Space #
    #####################

    multi_point_space = Spaces.horizontal_space(multi_col_space)
    multi_point_field = Fields.coordinate_field(multi_point_space).lat
    multi_point_writer = Writers.NetCDFWriter(multi_point_space, output_dir)
    multi_point_u = (; field = multi_point_field)

    multi_point_diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
        variable = ClimaDiagnostics.DiagnosticVariable(;
            compute!,
            short_name = "ABC",
        ),
        output_short_name = "my_short_name_multi_point",
        output_long_name = "My Long Name Multi Point",
        output_writer = multi_point_writer,
    )
    # No interpolation needed for multi point spaces
    multi_point_writer.preallocated_output_arrays[multi_point_diagnostic] =
        copy(parent(multi_point_field))
    Writers.write_field!(
        multi_point_writer,
        multi_point_field,
        multi_point_diagnostic,
        multi_point_u,
        p,
        t,
        t,
    )
    # Write a second time
    Writers.write_field!(
        multi_point_writer,
        multi_point_field,
        multi_point_diagnostic,
        multi_point_u,
        p,
        2t,
        t,
    )
    close(multi_point_writer)

    NCDatasets.NCDataset(
        joinpath(output_dir, "my_short_name_multi_point.nc"),
    ) do nc
        @test nc.attrib["featureType"] == "timeSeries"
        @test nc["ABC"].attrib["coordinates"] == "lat lon"
        @test size(nc["ABC"]) == (2, 3)
        @test nc["ABC"][1, :] == [0.0, 10.0, -30.0]
        @test nc["ABC"][2, :] == [0.0, 10.0, -30.0]
        @test nc["column"][:] == [1, 2, 3]
        @test nc["lat"][:] == [0.0, 10.0, -30.0]
        @test nc["lon"][:] == [0.0, 20.0, 45.0]
    end

    ###############
    # Performance #
    ###############

    # Profile interpolate
    Profile.@profile Writers.interpolate_field!(
        writer,
        field,
        diagnostic,
        u,
        p,
        t,
    )
    ProfileCanvas.html_file("flame_interpolate_netcdf.html", Profile.fetch())
    Profile.clear()

    # Profile write
    Profile.@profile Writers.write_field!(writer, field, diagnostic, u, p, t, t)
    ProfileCanvas.html_file("flame_write_netcdf.html", Profile.fetch())

    # Benchmark write, at a new time on every call so that each one is appended
    write_time = Ref(2t)
    timing_write_field = @benchmark begin
        $write_time[] += 1
        Writers.write_field!(
            $writer,
            $field,
            $diagnostic,
            $u,
            $p,
            $write_time[],
            $write_time[],
        )
    end

    # Compare against pure NCDatasets
    function add_nc(nc, outarray, p)
        v = nc["my_short_name"]
        temporal_size, spatial_size... = size(v)
        time_index = temporal_size + 1
        t = 10.0 * time_index
        nc["time"][time_index] = t
        nc["date"][time_index] = string(p.start_date + Dates.Second(round(t)))
        v[time_index, :, :, :] = outarray
    end

    output_path = joinpath(output_dir, "clean_netcdf.nc")
    nc = NCDatasets.NCDataset(output_path, "c")
    NCDatasets.defDim(nc, "time", Inf)
    NCDatasets.defVar(nc, "time", Float64, ("time",))
    NCDatasets.defVar(nc, "date", String, ("time",))
    NCDatasets.defDim(nc, "x", NUM)
    NCDatasets.defDim(nc, "y", 2NUM)
    NCDatasets.defDim(nc, "z", 3NUM)
    v = NCDatasets.defVar(
        nc,
        "my_short_name",
        Float64,
        ("time", "x", "y", "z"),
        deflatelevel = writer.compression_level,
    )
    outarray = Array(writer.remappers["ABC"]._interpolated_values)
    v[1, :, :, :] = outarray

    timing_ncdataset = @benchmark $add_nc($nc, $outarray, $p)

    println("Our writer")
    show(stdout, MIME"text/plain"(), timing_write_field)
    println()
    println("NCDatasets")
    show(stdout, MIME"text/plain"(), timing_ncdataset)
    println()
end

@testset "NetCDFWriter write field time test" begin
    space = SphericalShellSpace(FT = Float32)
    field = Fields.coordinate_field(space).z

    # Number of interpolation points
    NUM = 50

    writer = Writers.NetCDFWriter(
        space,
        output_dir;
        num_points = (NUM, 2NUM, 3NUM),
        sync_schedule = ClimaDiagnostics.Schedules.DivisorSchedule(2),
        z_sampling_method = ClimaDiagnostics.Writers.FakePressureLevelsMethod(),
    )

    u = (; field)
    # FIXME: We are hardcoding the start date
    p = (; start_date = Dates.DateTime(2010, 1))
    # `ITime` should save the times as `Float64`
    # Float32(1000 * 20995200.0) |> Dates.Millisecond is not equal to
    # 20_995_200_000 milliseconds, but it is true for Float64
    t = ITime(
        20_995_200,
        period = Dates.Second(1),
        epoch = Dates.DateTime(2010, 1),
    )

    function compute!(out, u, p, t)
        if isnothing(out)
            return u.field
        else
            out .= u.field
        end
    end

    diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
        variable = ClimaDiagnostics.DiagnosticVariable(;
            compute!,
            short_name = "ABC",
        ),
        output_short_name = "timetest",
        output_long_name = "My Long Name",
        output_writer = writer,
    )
    Writers.interpolate_field!(writer, field, diagnostic, u, p, t)
    Writers.write_field!(writer, field, diagnostic, u, p, t, t)

    # This is div(2^53, 1000), since 2^53 + 1 is the first integer that cannot be
    # represented exactly as a Float64 due to rounding error
    # Divide by 1000 because time conversion function will go through
    # milliseconds (e.g. see the conversion from seconds to dates in
    # write_field!)
    t = ITime(
        div(2^53, 1000),
        period = Dates.Second(1),
        epoch = Dates.DateTime(2010, 1),
    )
    Writers.interpolate_field!(writer, field, diagnostic, u, p, t)
    Writers.write_field!(writer, field, diagnostic, u, p, t, t)

    NCDatasets.NCDataset(joinpath(output_dir, "timetest.nc")) do nc
        times = nc["time"].var[:]
        @test eltype(times) == Float64
        @test Dates.Second(Dates.Millisecond(round(1000 * times[1]))) ==
              Dates.Second(20_995_200)

        @test Dates.Second(Dates.Millisecond(round(1000 * times[2]))) ==
              Dates.Second(div(2^53, 1000))
    end
end

@testset "NetCDFWriter time reductions behavior" begin
    space = SphericalShellSpace(FT = Float32)
    field = Fields.coordinate_field(space).z

    NUM = 10

    start_date = Dates.DateTime(2010, 1, 1)

    function compute!(out, u, p, t)
        if isnothing(out)
            return u.field
        else
            out .= u.field
        end
    end

    u = (; field)
    p = (; start_date = start_date)

    @testset "Instantaneous diagnostics" begin
        writer = Writers.NetCDFWriter(
            space,
            output_dir;
            num_points = (NUM, 2NUM, 3NUM),
            start_date = start_date,
        )

        diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
            variable = ClimaDiagnostics.DiagnosticVariable(;
                compute!,
                short_name = "INST",
            ),
            output_short_name = "instant_test",
            output_long_name = "Instantaneous Test",
            output_writer = writer,
        )

        t1 = 10.0
        t2 = 20.0
        t3 = 30.0
        for (window_start, t) in zip([0.0, t1, t2], [t1, t2, t3])
            Writers.interpolate_field!(writer, field, diagnostic, u, p, t)
            Writers.write_field!(
                writer,
                field,
                diagnostic,
                u,
                p,
                t,
                window_start,
            )
        end

        NCDatasets.NCDataset(joinpath(output_dir, "instant_test.nc")) do nc
            dates = [
                start_date + Dates.Millisecond(round(1000 * t1)),
                start_date + Dates.Millisecond(round(1000 * t2)),
                start_date + Dates.Millisecond(round(1000 * t3)),
            ]
            @test nc["time"] == dates

            @test nc["time_bnds"][:, 1] ==
                  [start_date, start_date + Dates.Second(t1)]
            @test nc["time_bnds"][:, 2] ==
                  [start_date + Dates.Second(t1), start_date + Dates.Second(t2)]
            @test nc["time_bnds"][:, 3] ==
                  [start_date + Dates.Second(t2), start_date + Dates.Second(t3)]
        end

        close(writer)
    end

    @testset "Reduced diagnostics (average)" begin
        writer = Writers.NetCDFWriter(
            space,
            output_dir;
            num_points = (NUM, 2NUM, 3NUM),
            start_date = start_date,
        )

        diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
            variable = ClimaDiagnostics.DiagnosticVariable(;
                compute!,
                short_name = "REDUCED",
            ),
            output_short_name = "reduced_test",
            output_long_name = "Reduced Test",
            output_writer = writer,
            reduction_time_func = (+),
        )

        t1 = 10.0
        t2 = 20.0
        t3 = 30.0
        for (window_start, t) in zip([0.0, t1, t2], [t1, t2, t3])
            Writers.interpolate_field!(writer, field, diagnostic, u, p, t)
            Writers.write_field!(
                writer,
                field,
                diagnostic,
                u,
                p,
                t,
                window_start,
            )
        end

        NCDatasets.NCDataset(joinpath(output_dir, "reduced_test.nc")) do nc
            @test nc["time"][1] == start_date
            @test nc["time"][2] == start_date + Dates.Second(t1)
            @test nc["time"][3] == start_date + Dates.Second(t2)

            @test nc["time_bnds"][:, 1] ==
                  [start_date, start_date + Dates.Second(t1)]
            @test nc["time_bnds"][:, 2] ==
                  [start_date + Dates.Second(t1), start_date + Dates.Second(t2)]
            @test nc["time_bnds"][:, 3] ==
                  [start_date + Dates.Second(t2), start_date + Dates.Second(t3)]
        end

        close(writer)
    end

    @testset "Calendar-based reductions (monthly)" begin
        writer = Writers.NetCDFWriter(
            space,
            output_dir;
            num_points = (NUM, 2NUM, 3NUM),
            start_date = start_date,
        )

        # Test monthly to verify variable-length periods work correctly
        # (Jan=31 days, Feb=28 days). This covers the general case since
        # the code doesn't distinguish between different calendar periods.
        diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
            variable = ClimaDiagnostics.DiagnosticVariable(;
                compute!,
                short_name = "monthly",
            ),
            output_writer = writer,
            reduction_time_func = (+),
            output_schedule_func = ClimaDiagnostics.Schedules.EveryCalendarDtSchedule(
                Dates.Month(1);
                start_date,
            ),
        )

        times = [31, 59] .* 86400.0  # End of Jan and Feb in seconds
        for (window_start, t) in zip([0.0, times[1]], times)
            Writers.interpolate_field!(writer, field, diagnostic, u, p, t)
            Writers.write_field!(
                writer,
                field,
                diagnostic,
                u,
                p,
                t,
                window_start,
            )
        end

        NCDatasets.NCDataset(joinpath(output_dir, "monthly_1M_+.nc")) do nc
            @test nc["time"][:] ==
                  [Dates.DateTime(2010, 1, 1), Dates.DateTime(2010, 2, 1)]
            @test nc["time_bnds"][1, :] ==
                  [Dates.DateTime(2010, 1, 1), Dates.DateTime(2010, 2, 1)]
            @test nc["time_bnds"][2, :] ==
                  [Dates.DateTime(2010, 2, 1), Dates.DateTime(2010, 3, 1)]
        end

        close(writer)
    end
end

@testset "NetCDFWriter one output per time" begin
    function compute!(out, u, p, t)
        if isnothing(out)
            return u.field
        else
            out .= u.field
        end
    end

    function writer_and_diagnostic(output_short_name; kwargs...)
        writer = Writers.NetCDFWriter(
            space,
            output_dir;
            num_points = (NUM, 2NUM, 3NUM),
            start_date,
        )
        diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
            variable = ClimaDiagnostics.DiagnosticVariable(;
                compute!,
                short_name = "ABC",
            ),
            output_short_name,
            output_writer = writer,
            kwargs...,
        )
        return writer, diagnostic
    end

    function write_value!(writer, diagnostic, value, t, window_start = t)
        field .= value
        Writers.interpolate_field!(writer, field, diagnostic, u, p, t)
        Writers.write_field!(writer, field, diagnostic, u, p, t, window_start)
    end

    # The times in the file and the value of each output, which is uniform
    function times_and_values(output_short_name)
        path = joinpath(output_dir, "$output_short_name.nc")
        NCDatasets.NCDataset(path) do nc
            (nc["time"].var[:], round.(Int, nc["ABC"][:, 1, 1, 1]))
        end
    end

    space = SphericalShellSpace(FT = Float32)
    field = copy(Fields.coordinate_field(space).z)

    NUM = 10

    start_date = Dates.DateTime(2010, 1, 1)

    u = (; field)
    p = (; start_date = start_date)

    all_times = (
        ("float", (10.0, 20.0, 30.0)),
        ("itime", ITime.((10.0, 20.0, 30.0); epoch = start_date)),
    )
    for (name, (t1, t2, t3)) in all_times
        inst_name = "one_output_inst_$name"
        writer, diagnostic = writer_and_diagnostic(inst_name)
        write_value!(writer, diagnostic, 1, t1)
        # Replaces the output at the same time
        write_value!(writer, diagnostic, 2, t1)
        # Appends at a later time
        write_value!(writer, diagnostic, 3, t2)
        close(writer)
        @test times_and_values(inst_name) == ([10.0, 20.0], [2, 3])

        # The same holds for a writer that reopens the file
        writer, diagnostic = writer_and_diagnostic(inst_name)
        write_value!(writer, diagnostic, 4, t2)
        write_value!(writer, diagnostic, 5, t3)
        close(writer)
        @test times_and_values(inst_name) == ([10.0, 20.0, 30.0], [2, 4, 5])

        # A time reduction is saved at the start of its window, so two outputs
        # of one window are at the same time
        reduced_name = "one_output_reduced_$name"
        writer, diagnostic =
            writer_and_diagnostic(reduced_name; reduction_time_func = (+))
        write_value!(writer, diagnostic, 1, t2, t1)
        write_value!(writer, diagnostic, 2, t3, t1)
        write_value!(writer, diagnostic, 3, t3, t2)
        close(writer)
        @test times_and_values(reduced_name) == ([10.0, 20.0], [2, 3])
    end
end

@testset "NetCDFWriter different horizontal points" begin
    NUM = 10

    start_date = Dates.DateTime(2010, 1, 1)

    function compute!(out, u, p, t)
        if isnothing(out)
            return u.field
        else
            out .= u.field
        end
    end

    p = (; start_date = start_date)

    sphericalspace = SphericalShellSpace(FT = Float32)
    longlatboxspace =
        BoxSpace(; lonlat = true, ylim = (-Float64(1), Float64(2)))
    for (i, space) in enumerate((sphericalspace, longlatboxspace))
        field = copy(Fields.coordinate_field(space).z)
        vec(parent(field)) .+= 1:length(parent(field))

        u = (; field)

        writer = Writers.NetCDFWriter(
            space,
            output_dir;
            num_points = (NUM, 2NUM, 3NUM),
            start_date = start_date,
        )
        hpts, vpts = Writers.target_coordinates(
            space,
            (NUM, 2NUM, 3NUM),
            ClimaDiagnostics.Writers.FakePressureLevelsMethod(),
        )
        lon, lat = hpts
        writer_diff_pts = Writers.NetCDFWriter(
            space,
            output_dir;
            num_points = (NUM, 2NUM, 3NUM),
            start_date = start_date,
            horizontal_pts = (vcat(lon, lon), vcat(lat, lat)),
        )

        diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
            variable = ClimaDiagnostics.DiagnosticVariable(;
                compute!,
                short_name = "ABC",
            ),
            output_short_name = "default_pts_$i",
            output_long_name = "Different horizontal points test",
            output_writer = writer,
        )
        diagnostic_diff_pts = ClimaDiagnostics.ScheduledDiagnostic(;
            variable = ClimaDiagnostics.DiagnosticVariable(;
                compute!,
                short_name = "ABC",
            ),
            output_short_name = "diff_pts_$i",
            output_long_name = "Different horizontal points test",
            output_writer = writer_diff_pts,
        )

        t = 42.0
        combinations =
            ((writer, diagnostic), (writer_diff_pts, diagnostic_diff_pts))
        for (writ, diag) in combinations
            Writers.interpolate_field!(writ, field, diag, u, p, t)
            Writers.write_field!(writ, field, diag, u, p, t, t)
            Writers.write_field!(writ, field, diag, u, p, 2t, t)
        end

        NCDatasets.NCDataset(
            joinpath(output_dir, "diff_pts_$i.nc"),
        ) do nc_diff_pts
            @test nc_diff_pts["lon"][:] == vcat(lon, lon)
            @test nc_diff_pts["lat"][:] == vcat(lat, lat)
            @test size(nc_diff_pts["ABC"]) == (2, 2 .* length.(hpts)..., 10)
            @test nc_diff_pts["ABC"][:, 1:length(lon), 1:length(lat), :] ==
                  nc_diff_pts["ABC"][
                :,
                (length(lon) + 1):end,
                (length(lat) + 1):end,
                :,
            ]
            NCDatasets.NCDataset(
                joinpath(output_dir, "default_pts_$i.nc"),
            ) do nc_default_pts
                @test nc_diff_pts["ABC"][:, 1:length(lon), 1:length(lat), :] ==
                      nc_default_pts["ABC"][:, :, :, :]
                @test nc_diff_pts["lon"][1:length(lon)] ==
                      nc_default_pts["lon"][:]
                @test nc_diff_pts["lat"][1:length(lat)] ==
                      nc_default_pts["lat"][:]
            end
        end

        close(writer)
        close(writer_diff_pts)
    end

    # Test with only a horizontal space
    horizontal_space = ClimaCore.Spaces.level(sphericalspace, 1)
    horizontal_field = Fields.coordinate_field(horizontal_space).z

    lon, lat = Writers.target_coordinates(horizontal_space, (NUM, 2NUM))

    # Pick every other point
    horizontal_writer = Writers.NetCDFWriter(
        horizontal_space,
        output_dir;
        num_points = (NUM, 2NUM),
    )
    horizontal_writer_diff_pts = Writers.NetCDFWriter(
        horizontal_space,
        output_dir;
        num_points = (NUM, 2NUM),
        horizontal_pts = (lon[1:2:end], lat[1:2:end]),
    )
    horizontal_u = (; field = horizontal_field)

    horizontal_diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
        variable = ClimaDiagnostics.DiagnosticVariable(;
            compute!,
            short_name = "ABC",
        ),
        output_short_name = "default_pts_horizontal",
        output_long_name = "Horizontal points with horizontal space test",
        output_writer = horizontal_writer,
    )
    horizontal_diagnostic_diff_pts = ClimaDiagnostics.ScheduledDiagnostic(;
        variable = ClimaDiagnostics.DiagnosticVariable(;
            compute!,
            short_name = "ABC",
        ),
        output_short_name = "diff_pts_horizontal",
        output_long_name = "Different horizontal points with horizontal space test",
        output_writer = horizontal_writer_diff_pts,
    )

    t = 42.0
    combinations = (
        (horizontal_writer_diff_pts, horizontal_diagnostic_diff_pts),
        (horizontal_writer, horizontal_diagnostic),
    )

    for (writer, diagnostics) in combinations
        Writers.interpolate_field!(
            writer,
            horizontal_field,
            diagnostics,
            horizontal_u,
            p,
            t,
        )
        Writers.write_field!(
            writer,
            horizontal_field,
            diagnostics,
            horizontal_u,
            p,
            t,
            t,
        )
        # Write a second time
        Writers.write_field!(
            writer,
            horizontal_field,
            diagnostics,
            horizontal_u,
            p,
            2t,
            t,
        )
    end

    close(horizontal_writer)
    close(horizontal_writer_diff_pts)

    NCDatasets.NCDataset(
        joinpath(output_dir, "diff_pts_horizontal.nc"),
    ) do nc_diff_pts
        @test nc_diff_pts["lon"][:] == lon[1:2:end]
        @test nc_diff_pts["lat"][:] == lat[1:2:end]
        @test size(nc_diff_pts["ABC"]) == (2, NUM / 2, NUM)
        NCDatasets.NCDataset(
            joinpath(output_dir, "default_pts_horizontal.nc"),
        ) do nc_default_pts
            @test Array(nc_diff_pts["ABC"]) ==
                  nc_default_pts["ABC"][:, 1:2:end, 1:2:end]
        end
    end
end


@testset "NetCDFWriter with global attributes" begin
    t = 0.0
    NUM = 10

    start_date = Dates.DateTime(2010, 1, 1)

    function compute!(out, u, p, t)
        if isnothing(out)
            return u.field
        else
            out .= u.field
        end
    end

    p = (; start_date = start_date)

    space = SphericalShellSpace(FT = Float32)

    field = Fields.coordinate_field(space).z
    u = (; field)

    writer = Writers.NetCDFWriter(
        space,
        output_dir;
        num_points = (NUM, 2NUM, 3NUM),
        start_date = start_date,
        global_attribs = Dict("global" => "attribs"),
    )

    diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
        variable = ClimaDiagnostics.DiagnosticVariable(;
            compute!,
            short_name = "ABC",
        ),
        output_short_name = "global_attrib_test",
        output_long_name = "Add global attributes test",
        output_writer = writer,
    )

    Writers.interpolate_field!(writer, field, diagnostic, u, p, t)
    Writers.write_field!(writer, field, diagnostic, u, p, t, t)
    Writers.write_field!(writer, field, diagnostic, u, p, t + 1, t)

    NCDatasets.NCDataset(joinpath(output_dir, "global_attrib_test.nc")) do nc
        @test nc.attrib["global"] == "attribs"
    end
end

@testset "NetCDFWriter: get start date" begin
    space = BoxSpace()
    writer1 = Writers.NetCDFWriter(
        space,
        output_dir,
        start_date = Dates.DateTime(2010, 11, 12),
    )
    start_date1 = Writers.get_start_date(writer1, nothing)
    @test start_date1 == Dates.DateTime(2010, 11, 12)
    start_date2 = Writers.get_start_date(
        writer1,
        (; start_date = Dates.DateTime(2012, 10, 11)),
    )
    @test start_date2 == Dates.DateTime(2010, 11, 12)

    writer2 = Writers.NetCDFWriter(space, output_dir)
    start_date3 = Writers.get_start_date(
        writer2,
        (; start_date = Dates.DateTime(2012, 10, 11)),
    )
    @test start_date3 == Dates.DateTime(2012, 10, 11)

    writer3 = Writers.NetCDFWriter(
        space,
        output_dir,
        start_date = Dates.Date(2010, 11, 12),
    )
    start_date4 = Writers.get_start_date(writer3, nothing)
    @test start_date4 isa Dates.DateTime
    @test start_date4 == Dates.DateTime(2010, 11, 12)
end

@testset "NetCDFWriter: start date and ITime epoch" begin
    start_date = Dates.DateTime(2010)
    @test isnothing(
        Writers.check_start_date(ITime(5, epoch = start_date), start_date),
    )
    @test isnothing(Writers.check_start_date(ITime(5), start_date))
    @test isnothing(
        Writers.check_start_date(ITime(5, epoch = start_date), nothing),
    )
    @test_throws ErrorException Writers.check_start_date(
        ITime(5, epoch = Dates.DateTime(2000)),
        start_date,
    )
end

@testset "NetCDFWriter: initialize variable" begin
    space = BoxSpace()
    writer = Writers.NetCDFWriter(space, output_dir)
    diagnostic = ClimaDiagnostics.ScheduledDiagnostic(;
        variable = ClimaDiagnostics.DiagnosticVariable(;
            compute! = identity,
            short_name = "ABC",
        ),
        output_short_name = "my_short_name",
        output_long_name = "My Long Name",
        output_writer = writer,
    )
    NCDatasets.Dataset(joinpath(output_dir, "init_test.nc"), "c") do nc
        NCDatasets.defDim(nc, "time", Inf)
        NCDatasets.defDim(nc, "latitude", 1)
        v, temporal_size = Writers.get_var_and_t_index!(
            nc,
            Float32,
            writer,
            [1],
            diagnostic,
            ("latitude",),
            Dates.DateTime(2010),
        )
        var = diagnostic.variable
        @test temporal_size == 0
        @test v.attrib["short_name"] == var.short_name
        @test v.attrib["long_name"] == "My Long Name"
        @test v.attrib["units"] == var.units
        @test v.attrib["comments"] == var.comments
        @test v.attrib["start_date"] == string(Dates.DateTime(2010))

        var, temporal_size = Writers.get_var_and_t_index!(
            nc,
            Float32,
            writer,
            [2],
            diagnostic,
            ("latitude",),
            Dates.DateTime(2010),
        )
        # No time values are added, since last call to get_var_and_t_index!
        @test temporal_size == 0

        @test_throws ErrorException Writers.get_var_and_t_index!(
            nc,
            Float32,
            writer,
            [1, 2],
            diagnostic,
            ("latitude",),
            Dates.DateTime(2010),
        )
    end
end

@testset "NetCDFWriter: append time values" begin
    function make_nc(start_date)
        nc = NCDatasets.NCDataset(joinpath(output_dir, "append_test.nc"), "c")
        Writers.add_time_maybe!(
            nc,
            Float64;
            Writers.time_units_and_calendar(start_date)...,
            bounds = "time_bnds",
        )
        Writers.add_time_bounds_maybe!(nc, Float64)
        return nc
    end

    start_date = Dates.DateTime(2010)
    # Float64 and ITime can be mixed (e.g., Float64 t0, ITime integrator.t)
    t_and_window_start_pairs = (
        (2.0, 1.0),
        (ITime(2.0, epoch = start_date), ITime(1.0, epoch = start_date)),
        (ITime(2.0, epoch = start_date), 1.0),
        (2.0, ITime(1.0, epoch = start_date)),
    )
    # Two consecutive windows, [1, 2] and [2, 3]
    window_starts = [1.0, 2.0]
    window_ends = [2.0, 3.0]
    time_bnds = [window_starts'; window_ends']
    for (t, window_start) in t_and_window_start_pairs
        for isa_time_reduction in (false, true)
            nc = make_nc(start_date)
            Writers.append_time_values!(
                nc,
                isa_time_reduction,
                1,
                t,
                window_start,
            )
            Writers.append_time_values!(
                nc,
                isa_time_reduction,
                2,
                t + oneunit(t),
                t,
            )

            saved_times = isa_time_reduction ? window_starts : window_ends
            @test nc["time"] == start_date .+ Dates.Second.(saved_times)
            @test nc["time_bnds"] == start_date .+ Dates.Second.(time_bnds)
            close(nc)
        end
    end
end

@testset "NetCDFWriter: time units" begin
    @test Writers.time_units_and_calendar(nothing) == (; units = "s")
    @test Writers.time_units_and_calendar(
        Dates.DateTime(2010, 1, 1, 0, 0, 0, 500),
    ).units == "seconds since 2010-01-01 00:00:00.500"
    @test Writers.time_units_and_calendar(Dates.DateTime(-500)).units ==
          "seconds since -0500-01-01 00:00:00"

    start_date = Dates.DateTime(2010)
    NCDatasets.NCDataset(joinpath(output_dir, "time_units_test.nc"), "c") do nc
        Writers.add_time_maybe!(
            nc,
            Float64;
            Writers.time_units_and_calendar(start_date)...,
        )
        # Appending is allowed only with the same time units
        @test isnothing(
            Writers.add_time_maybe!(
                nc,
                Float64;
                Writers.time_units_and_calendar(start_date)...,
            ),
        )
        @test_throws ErrorException Writers.add_time_maybe!(
            nc,
            Float64;
            Writers.time_units_and_calendar(Dates.DateTime(2011))...,
        )
        @test_throws ErrorException Writers.add_time_maybe!(
            nc,
            Float64;
            Writers.time_units_and_calendar(nothing)...,
        )
    end
end

@testset "Pressure coordinates" begin
    spherical_shell_space = SphericalShellSpace(FT = Float32)
    col_space = ColumnCenterFiniteDifferenceSpace(FT = Float32)
    multi_col_space = MultiColumnCenterFiniteDifferenceSpace(FT = Float32)
    spaces_test_list = [
        (spherical_shell_space, "shell"),
        (col_space, "col"),
        (multi_col_space, "multicol"),
    ]

    # Number of interpolation points
    for (space, space_name) in spaces_test_list
        NUM = 50

        start_date = Dates.DateTime(2010, 1, 1)

        function compute_field!(out, u, p, t)
            if isnothing(out)
                return u.field
            else
                out .= u.field
                return nothing
            end
        end

        # Test with face space
        function compute_field_face!(out, u, p, t)
            intp_c2f = Operators.InterpolateC2F(
                bottom = Operators.Extrapolate(),
                top = Operators.Extrapolate(),
            )
            if isnothing(out)
                return intp_c2f.(u.field)
            else
                @. out = intp_c2f(u.field)
                return nothing
            end
        end

        u = ClimaCore.Fields.FieldVector(; field = ones(space))
        p = (; start_date = start_date)
        t = 0
        z_sampling_method = ClimaDiagnostics.Writers.RealPressureLevelsMethod(
            u.field,
            t,
            pressure_attribs = (; YO = "HI"),
            pressure_intp_kwargs = (;
                extrapolate = ClimaInterpolations.Interpolation1D.LinearExtrapolation()
            ),
        )

        @test_throws ErrorException Writers.NetCDFWriter(
            space,
            output_dir;
            num_points = (NUM, 2NUM, 3NUM),
            sync_schedule = ClimaDiagnostics.Schedules.DivisorSchedule(2),
            z_sampling_method,
        )
        writer = Writers.NetCDFWriter(
            Writers.pressure_space(z_sampling_method),
            output_dir;
            num_points = (NUM, 2NUM, 3NUM),
            sync_schedule = ClimaDiagnostics.Schedules.DivisorSchedule(2),
            z_sampling_method,
        )

        center_var = ClimaDiagnostics.DiagnosticVariable(;
            compute! = compute_field!,
            short_name = "center",
            long_name = "CENTER",
        )
        center_diag = ClimaDiagnostics.ScheduledDiagnostic(
            variable = center_var,
            output_writer = writer,
            output_short_name = "center_$(space_name)_inst",
        )

        face_var = ClimaDiagnostics.DiagnosticVariable(;
            compute! = compute_field_face!,
            short_name = "face",
            long_name = "FACE",
        )
        face_diag = ClimaDiagnostics.ScheduledDiagnostic(
            variable = face_var,
            output_writer = writer,
            output_short_name = "face_$(space_name)_inst",
        )

        t1 = 10.0
        t2 = 20.0
        t3 = 30.0
        for t in [t1, t2, t3]
            for diag in (center_diag, face_diag)
                intp_field = ClimaDiagnostics.compute_field(
                    diag,
                    u,
                    p,
                    t,
                    z_sampling_method,
                )
                Writers.interpolate_field!(writer, intp_field, diag, u, p, t)
                Writers.write_field!(writer, intp_field, diag, u, p, t, t)
            end
        end

        for filename in (
            "center_$(space_name)_inst_pressure.nc",
            "face_$(space_name)_inst_pressure.nc",
        )
            varname = first(split(filename, "_"))
            NCDatasets.Dataset(joinpath(output_dir, filename)) do nc
                if space_name == "shell"
                    @test NCDatasets.dimnames(nc) ==
                          ["time", "lon", "lat", "pressure_level", "nv"]
                    # Order is time, lon, lat, and pressure_level
                    @test size(nc[varname]) == (3, 50, 100, 37)
                elseif space_name == "multicol"
                    @test NCDatasets.dimnames(nc) ==
                          ["time", "column", "pressure_level", "nv"]
                    # Order is time, column, and pressure_level
                    @test size(nc[varname]) == (3, 2, 37)
                    @test nc.attrib["featureType"] == "timeSeriesProfile"
                    @test nc[varname].attrib["coordinates"] == "lat lon"
                    @test nc["lat"][:] == [0.0, 10.0]
                    @test nc["lon"][:] == [0.0, 20.0]
                else
                    @test NCDatasets.dimnames(nc) ==
                          ["time", "pressure_level", "nv"]
                    # Order is time and pressure_level
                    @test size(nc[varname]) == (3, 37)
                end
                @test nc["time"] == start_date .+ Dates.Second.([10, 20, 30])
                @test issorted(nc["pressure_level"])
                @test nc["pressure_level"] ==
                      ClimaDiagnostics.Interpolators.era5_pressure_levels()
                @test nc["pressure_level"].attrib["units"] == "Pa"
                @test nc["pressure_level"].attrib["stored_direction"] ==
                      "increasing"
                @test nc["pressure_level"].attrib["long_name"] == "pressure"
                @test nc["pressure_level"].attrib["standard_name"] ==
                      "air_pressure"
                @test nc["pressure_level"].attrib["YO"] == "HI"
            end
        end
    end
end

@testset "RealPressureLevelsMethod show" begin
    space = ColumnCenterFiniteDifferenceSpace()
    u = Fields.FieldVector(; field = ones(space))
    z_sampling_method = Writers.RealPressureLevelsMethod(
        u.field,
        0.0;
        pressure_attribs = (; YO = "HI"),
    )

    out = sprint(show, MIME("text/plain"), z_sampling_method)
    @test occursin("RealPressureLevelsMethod", out)
    @test count(==('\n'), out) <= 10

    out2 = sprint(show, z_sampling_method)
    @test occursin("RealPressureLevelsMethod", out2)
    @test !occursin('\n', out2)

    out3 = sprint(
        show,
        MIME("text/plain"),
        z_sampling_method;
        context = :compact => true,
    )
    @test out2 == out3

    out_summary = sprint(summary, z_sampling_method)
    @test occursin("RealPressureLevelsMethod", out_summary)
    @test !occursin('\n', out_summary)
end

@testset "HDF5Writer single file" begin
    InputOutput = ClimaCore.InputOutput
    space = SphericalShellSpace()
    context = ClimaComms.context(space)
    fields = [Fields.coordinate_field(space).z .* i for i in 1:3]
    window_starts = [0.0, 10.0, 20.0]
    ts = [10.0, 20.0, 30.0]
    start_date = Dates.DateTime(2010)

    writer = Writers.HDF5Writer(output_dir; single_file = true)
    variable = ClimaDiagnostics.DiagnosticVariable(;
        compute = (u, p, t) -> u,
        short_name = "ta",
        units = "K",
        standard_name = "air_temperature",
    )
    diagnostic(name; reduction_time_func = nothing) =
        ClimaDiagnostics.ScheduledDiagnostic(;
            variable,
            output_writer = writer,
            reduction_time_func,
            output_short_name = name,
            output_long_name = "$name long name",
        )

    function write_outputs!(diag, indices; to_time = identity)
        for i in indices
            Writers.write_field!(
                diag.output_writer,
                fields[i],
                diag,
                nothing,
                nothing,
                to_time(ts[i]),
                to_time(window_starts[i]),
            )
        end
    end

    function test_outputs(diag)
        name = diag.output_short_name
        path = joinpath(output_dir, "$name.h5")
        reader = InputOutput.HDF5Reader(path, context)
        times = isnothing(diag.reduction_time_func) ? ts : window_starts
        @test InputOutput.nindices(reader, name) ==
              length(reader.file["time"]) ==
              length(fields)
        @test reader.file["time"][:] == times
        @test reader.file["time_bnds"][:, :] == [window_starts'; ts']
        for (i, field) in enumerate(fields)
            @test parent(InputOutput.read_field(reader, name; index = i)) ==
                  parent(field)
        end
        attributes = InputOutput.HDF5.attrs(reader.file)
        @test attributes["short_name"] == name
        @test attributes["long_name"] == diag.output_long_name
        @test attributes["variable_units"] == "K"
        @test attributes["standard_variable_name"] == "air_temperature"
        close(reader)
    end

    to_itime(t) = ITime(t; epoch = start_date)
    cases = [
        ("ta_inst_float", nothing, identity),
        ("ta_inst_float32", nothing, Float32),
        ("ta_average_float", +, identity),
        ("ta_inst_itime", nothing, to_itime),
        ("ta_average_itime", +, to_itime),
    ]
    for (name, reduction, to_time) in cases
        diag = diagnostic(name; reduction_time_func = reduction)
        write_outputs!(diag, 1:3; to_time)
        test_outputs(diag)
    end
end
