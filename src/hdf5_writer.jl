import ClimaComms
import ClimaCore: DataLayouts, Fields, Grids, InputOutput, Spaces
import ClimaUtilities.TimeManager: ITime

import NVTX

"""
    HDF5Writer(output_dir; asynchronous = false)

Save a `ScheduledDiagnostic` to HDF5 files inside the `output_dir`.

Each output time of each diagnostic is saved to a file of its own.

With `asynchronous = true`, `write_field!` copies the field to a host array,
queues the write, and returns, and one task writes the files of every
asynchronous writer while the caller continues. The section "Asynchronous writes
of the `HDF5Writer`" of the documentation describes `flush`, errors, and
requirements.

!!! note

    This writer is not very efficient, but it is currently the only writer that
    can save `ClimaCore.Fields`. Please, get in touch if you need this
    capability.
"""
struct HDF5Writer <: AbstractWriter
    """The base folder where to save the files."""
    output_dir::String
    """State of the asynchronous writes, or `nothing` if the writer writes
    synchronously."""
    asynchronous_writes::Union{Nothing, AsynchronousWrites}
end

HDF5Writer(output_dir; asynchronous = false) =
    HDF5Writer(output_dir, asynchronous_writes(asynchronous, HDF5Writer))

asynchronous_writes_supported(::Type{HDF5Writer}) = hdf5_is_threadsafe()

asynchronous_writes_requirement(
    ::Type{HDF5Writer},
) = "a thread-safe HDF5 library (loaded: thread-safe HDF5 $(hdf5_is_threadsafe()))"

"""
    close(writer::HDF5Writer)

Return once the queued writes of `writer` finish, and throw the first error of
these writes that was not thrown before.

The `HDF5Writer` keeps no file open between writes, so a synchronous `writer`
has nothing to close.
"""
function Base.close(writer::HDF5Writer)
    writes = writer.asynchronous_writes
    isnothing(writes) && return nothing
    wait_for_job(writes.last_job)
    throw_if_failed(writes; unreported_only = true)
    return nothing
end

"""
    flush(writer::HDF5Writer)

Return once the queued writes of `writer` finish, and throw their first error.

A synchronous `writer` has no queued writes, and `flush` returns at once.
"""
function Base.flush(writer::HDF5Writer)
    writes = writer.asynchronous_writes
    isnothing(writes) && return nothing
    wait_for_job(writes.last_job)
    throw_if_failed(writes)
    return nothing
end

"""
    write_field!(writer::HDF5Writer, field, diagnostic, u, p, t, window_start)

Write `field` of `diagnostic` to an HDF5 file in `writer.output_dir`.

For instantaneous diagnostics, the output is saved at time `t`. For time-reduced
diagnostics, it is saved at `window_start`, the start of the output window that
ends at `t`. The `time_bnds` attribute stores `[window_start, t]`.

The layout of the files is described in the documentation of the writers.
`Field`s can be read back using the `InputOutput` module in `ClimaCore`.

If `writer` writes asynchronously, copy the values of `field` to a host array,
queue the write, and return. An output that is not a `Fields.Field`, a field
distributed with MPI, and a field on a GPU whose grid has topography or a mask
or whose space has points, are written synchronously.
"""
NVTX.@annotate function write_field!(
    writer::HDF5Writer,
    field,
    diagnostic,
    u,
    p,
    t,
    window_start,
)
    time = isnothing(diagnostic.reduction_time_func) ? t : window_start
    writes = writer.asynchronous_writes
    if isnothing(writes)
        write_to_file!(writer, field, diagnostic, time, window_start, t)
        return nothing
    end
    throw_if_failed(writes)
    reason = synchronous_reason(field)
    if !isnothing(reason)
        @warn(
            "The HDF5Writer writes $(diagnostic.output_short_name) synchronously, because $(reason).",
            maxlog = 1,
            _id = Symbol(diagnostic.output_short_name, :_synchronous),
        )
        lock(HDF5.API.liblock) do
            write_to_file!(writer, field, diagnostic, time, window_start, t)
        end
        return nothing
    end
    space = axes(field)
    host_arrays, i = host_array!(writes, diagnostic, parent(field))
    host_field = Fields.Field(
        DataLayouts.rebuild(Fields.field_values(field), host_arrays.arrays[i]),
        space,
    )
    output_dir = abspath(writer.output_dir)
    host_arrays.jobs[i] = submit_write!(
        writes,
        () -> write_to_file!(
            writer,
            host_field,
            diagnostic,
            time,
            window_start,
            t;
            output_dir,
            rename_when_complete = true,
        ),
    )
    return nothing
end

"""
    synchronous_reason(field)

Return why an asynchronous `HDF5Writer` writes `field` synchronously.

Return `nothing` if it writes `field` asynchronously.
"""
function synchronous_reason(field)
    field isa Fields.Field ||
        return "asynchronous writes support only outputs of type ClimaCore.Fields.Field"
    ClimaComms.context(field) isa ClimaComms.SingletonCommsContext ||
        return "asynchronous writes of fields distributed with MPI are not supported"
    if !(ClimaComms.device(axes(field)) isa ClimaComms.AbstractCPUDevice) &&
       !grid_on_host(axes(field))
        return "asynchronous writes on a GPU support no grid with topography or a mask, and no points"
    end
    return nothing
end

"""
    grid_on_host(space)

Return whether writing a field on `space` reads no grid data from the device.

The surface of a grid with topography, a grid mask, and the points of a point
space or of a multi-point grid are arrays on the device of the space, which
`InputOutput.write!` stores in the file.
"""
grid_on_host(space) = false
grid_on_host(space::Spaces.AbstractSpace) =
    !(space isa Spaces.AbstractPointSpace) && grid_on_host(Spaces.grid(space))
grid_on_host(::Grids.FiniteDifferenceGrid) = true
grid_on_host(::Grids.SpectralElementGrid1D) = true
grid_on_host(grid::Grids.SpectralElementGrid2D) =
    Grids.get_mask(grid) isa DataLayouts.NoMask
grid_on_host(grid::Grids.ExtrudedFiniteDifferenceGrid) =
    Grids.hypsography(grid) isa Grids.Flat && grid_on_host(grid.horizontal_grid)
grid_on_host(grid::Grids.LevelGrid) = grid_on_host(grid.full_grid)

"""
    write_to_file!(
        writer::HDF5Writer,
        field,
        diagnostic,
        time,
        window_start,
        t;
        output_dir = writer.output_dir,
        rename_when_complete = false,
    )

Write `field` to the file of `diagnostic` in `output_dir`.

With `rename_when_complete = true`, a file of one output time is written as
`<output_short_name>_<time>.h5.part` and renamed to
`<output_short_name>_<time>.h5` once it is closed, and the partial file is
removed if the write throws.
"""
function write_to_file!(
    writer::HDF5Writer,
    field,
    diagnostic,
    time,
    window_start,
    t;
    output_dir = writer.output_dir,
    rename_when_complete = false,
)
    write_to_time_file!(
        field,
        diagnostic,
        time,
        window_start,
        t;
        output_dir,
        rename_when_complete,
    )
    return nothing
end

function variable_attributes(diagnostic)
    var = diagnostic.variable
    return Dict(
        "short_name" => diagnostic.output_short_name,
        "long_name" => diagnostic.output_long_name,
        "variable_units" => var.units,
        "standard_variable_name" => var.standard_name,
    )
end

time_attributes(time, window_start, t) = Dict(
    "time" => time isa ITime ? float(time) : time,
    "time_bnds" => [float(window_start), float(t)],
)

function write_attributes!(obj, attributes)
    for (k, v) in attributes
        InputOutput.HDF5.write_attribute(obj, k, v)
    end
    return nothing
end

function write_to_time_file!(
    field,
    diagnostic,
    time,
    window_start,
    t;
    output_dir,
    rename_when_complete = false,
)
    output_path = joinpath(
        output_dir,
        "$(diagnostic.output_short_name)_$(float(time)).h5",
    )
    if !rename_when_complete
        create_time_file!(output_path, field, diagnostic, time, window_start, t)
        return nothing
    end
    partial_path = output_path * ".part"
    try
        create_time_file!(
            partial_path,
            field,
            diagnostic,
            time,
            window_start,
            t,
        )
    catch
        rm(partial_path; force = true)
        rethrow()
    end
    mv(partial_path, output_path; force = true)
    return nothing
end

function create_time_file!(path, field, diagnostic, time, window_start, t)
    hdfwriter = InputOutput.HDF5Writer(path, ClimaComms.context(field))
    try
        InputOutput.write!(hdfwriter, field, "$(diagnostic.output_short_name)")
        write_attributes!(hdfwriter.file, variable_attributes(diagnostic))
        write_attributes!(
            hdfwriter.file,
            time_attributes(time, window_start, t),
        )
    finally
        Base.close(hdfwriter)
    end
    return nothing
end
