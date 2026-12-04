import ClimaComms
import ClimaCore: InputOutput
import ClimaUtilities.TimeManager: ITime

import NVTX

"""
    HDF5Writer(output_dir; single_file = false)

Save a `ScheduledDiagnostic` to a HDF5 file inside the `output_dir`.

With `single_file = true`, the outputs of a diagnostic are appended to one file,
`<output_short_name>.h5`, instead of one file per output.

!!! note

    This writer is not very efficient, but it is currently the only writer that
    can save `ClimaCore.Fields`. Please, get in touch if you need this
    capability.
"""
struct HDF5Writer <: AbstractWriter
    output_dir::String
    single_file::Bool
end

HDF5Writer(output_dir; single_file = false) =
    HDF5Writer(output_dir, single_file)

"""
    close(writer::HDF5Writer)

Close all the files open in `writer`. (Currently no-op.)
"""
function Base.close(writer::HDF5Writer)
    return nothing
end

"""
    write_field!(writer::HDF5Writer, field, diagnostic, u, p, t, window_start)

Save a `ScheduledDiagnostic` to a HDF5 file inside the `output_dir`.

For instantaneous diagnostics, the output is saved at time `t`. For time-reduced
diagnostics, it is saved at `window_start`, the start of the output window that
ends at `t`. The name of the file is determined by the `output_short_name` of
the output `ScheduledDiagnostic` and this time. New files are created for each
timestep. The `time_bnds` attribute stores `[window_start, t]`.

With `single_file = true`, the output is appended to `<output_short_name>.h5`
instead, and its times to the datasets `time` and `time_bnds`, in seconds.

`Field`s can be read back using the `InputOutput` module in `ClimaCore`.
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
    writer.single_file &&
        return append_output!(writer, field, diagnostic, t, window_start)

    time = isnothing(diagnostic.reduction_time_func) ? t : window_start

    output_path = joinpath(
        writer.output_dir,
        "$(diagnostic.output_short_name)_$(float(time)).h5",
    )

    comms_ctx = ClimaComms.context(field)
    hdfwriter = InputOutput.HDF5Writer(output_path, comms_ctx)
    InputOutput.write!(hdfwriter, field, "$(diagnostic.output_short_name)")
    attributes = Dict(
        "time" => time,
        "time_bnds" => [float(window_start), float(t)],
        variable_attributes(diagnostic)...,
    )

    for (k, v) in attributes
        (v isa ITime) && (v = float(v))
        InputOutput.HDF5.write_attribute(hdfwriter.file, k, v)
    end

    Base.close(hdfwriter)
    return nothing
end

"""
    variable_attributes(diagnostic)

Return the attributes that describe the variable of `diagnostic`.
"""
variable_attributes(diagnostic) = (
    "short_name" => diagnostic.output_short_name,
    "long_name" => diagnostic.output_long_name,
    "variable_units" => diagnostic.variable.units,
    "standard_variable_name" => diagnostic.variable.standard_name,
)

"""
    append_output!(writer::HDF5Writer, field, diagnostic, t, window_start)

Append `field` and its times to the file of `diagnostic` in single-file mode.
"""
function append_output!(writer::HDF5Writer, field, diagnostic, t, window_start)
    name = diagnostic.output_short_name
    time = isnothing(diagnostic.reduction_time_func) ? t : window_start
    path = joinpath(writer.output_dir, "$name.h5")
    comms_ctx = ClimaComms.context(field)
    InputOutput.HDF5Writer(path, comms_ctx; overwrite = false) do hdfwriter
        file = hdfwriter.file
        if !haskey(file, "time")
            for (k, v) in variable_attributes(diagnostic)
                InputOutput.HDF5.write_attribute(file, k, v)
            end
            # `time` is created last, so it exists only once the file is set up
            for (key, dims) in ("time_bnds" => (2,), "time" => ())
                dataset = InputOutput.HDF5.create_dataset(
                    file,
                    key,
                    Float64,
                    ((dims..., 0), (dims..., -1));
                    chunk = (dims..., 1024),
                    fill_time = :never,
                )
                close(dataset)
            end
        end
        times = file["time"]
        time_bnds = file["time_bnds"]
        n = length(times)
        InputOutput.write!(hdfwriter, field, name; index = n + 1)
        # `time` grows last, so its length counts the complete outputs
        InputOutput.HDF5.set_extent_dims(time_bnds, (2, n + 1))
        time_bnds[:, n + 1] = [float(window_start), float(t)]
        InputOutput.HDF5.set_extent_dims(times, (n + 1,))
        times[n + 1] = float(time)
        close(time_bnds)
        close(times)
    end
    return nothing
end
