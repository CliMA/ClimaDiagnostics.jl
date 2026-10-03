import HDF5_jll
import NCDatasets

"""
    WriteQueue

Jobs that one task runs in the order in which they were submitted.

Every `NetCDFWriter` constructed with `asynchronous = true` submits its writes to the same
`WriteQueue`, and its task makes every call of these writers into the NetCDF library.
"""
mutable struct WriteQueue
    """Jobs submitted and not yet taken by the task."""
    jobs::Channel{Any}

    """Task that runs the jobs, or `nothing` before the first submission and after the task
    stopped."""
    task::Union{Nothing, Task}

    """Lock of the counters of the queue and of the exceptions of every
    `AsynchronousWrites`, notified after each job."""
    condition::Threads.Condition

    """Number of jobs submitted."""
    submitted::Int

    """Number of jobs finished."""
    completed::Int
end

WriteQueue() = WriteQueue(Channel{Any}(Inf), nothing, Threads.Condition(), 0, 0)

"""The `WriteQueue` of the process, created when the module is loaded."""
const WRITE_QUEUE = Ref{WriteQueue}()

"""
    HostArrays

Two host arrays that hold the output of one diagnostic in turn, with the number of the job
that last read each of them.
"""
mutable struct HostArrays{A <: Array}
    arrays::NTuple{2, A}
    jobs::Vector{Int}
    next::Int
end

HostArrays(output) = HostArrays(
    ntuple(_ -> Array{eltype(output)}(undef, size(output)), 2),
    [0, 0],
    1,
)

"""
    AsynchronousWrites

State of a `NetCDFWriter` that submits its writes to the `WriteQueue`.
"""
mutable struct AsynchronousWrites
    """`HostArrays` of each diagnostic."""
    host_arrays::Dict{Any, HostArrays}

    """Whether a write was submitted after the last submitted sync."""
    unsynced::Bool

    """Number of the last job submitted for this writer."""
    last_job::Int

    """First exception thrown by a job of this writer, with its backtrace."""
    exception::Union{Nothing, CapturedException}

    """Whether `exception` was thrown to a caller."""
    exception_reported::Bool
end

"""
    hdf5_is_threadsafe()

Return whether the HDF5 library of the NetCDF library serializes calls from different
threads.
"""
function hdf5_is_threadsafe()
    threadsafe = Ref{UInt32}(0)
    status = ccall(
        (:H5is_library_threadsafe, HDF5_jll.libhdf5),
        Cint,
        (Ptr{UInt32},),
        threadsafe,
    )
    return status >= 0 && threadsafe[] != 0
end

"""
    asynchronous_writes_supported()

Return whether the loaded NCDatasets and HDF5 libraries serialize calls from different
threads, as asynchronous writes require.
"""
asynchronous_writes_supported() =
    pkgversion(NCDatasets) >= v"0.14.12" && hdf5_is_threadsafe()

"""
    asynchronous_writes(asynchronous)

Return a new `AsynchronousWrites` if `asynchronous` is `true` and the loaded libraries
support asynchronous writes, and `nothing` otherwise.
"""
function asynchronous_writes(asynchronous)
    asynchronous || return nothing
    if !asynchronous_writes_supported()
        @warn(
            "The NetCDFWriter writes synchronously, because asynchronous writes require NCDatasets 0.14.12 or later and a thread-safe HDF5 library (loaded: NCDatasets $(pkgversion(NCDatasets)), thread-safe HDF5 $(hdf5_is_threadsafe())).",
            maxlog = 1,
        )
        return nothing
    end
    if Threads.nthreads(:default) == 1 && Threads.threadpool() == :default
        @warn(
            "The NetCDFWriter writes asynchronously, but the default thread pool has no thread other than the current one, so the writes do not run concurrently with the caller. Start Julia with `--threads=2` or more.",
            maxlog = 1,
        )
    end
    return AsynchronousWrites(Dict{Any, HostArrays}(), false, 0, nothing, false)
end

"""
    disable_hdf5_error_printing()

Stop the HDF5 library from printing error stacks on the current thread.
"""
function disable_hdf5_error_printing()
    H5E_DEFAULT = 0
    ccall(
        (:H5Eset_auto2, HDF5_jll.libhdf5),
        Cint,
        (Int64, Ptr{Cvoid}, Ptr{Cvoid}),
        H5E_DEFAULT,
        C_NULL,
        C_NULL,
    )
    return nothing
end

"""
    submit!(writes::AsynchronousWrites, f; after_error = false)

Submit `f`, a function without arguments, to the `WriteQueue` for the writer with state
`writes`, and return the number of the job.

The job does not run if an earlier job of the same writer threw, unless `after_error` is
`true`. An exception thrown by `f` is kept in `writes`. Unless `after_error` is `true`, a
kept exception is thrown here instead of submitting `f`.
"""
function submit!(writes::AsynchronousWrites, f; after_error = false)
    after_error || throw_if_failed(writes)
    queue = WRITE_QUEUE[]
    job = () -> run_job(writes, f, after_error)
    return lock(queue.condition) do
        start_task!(queue)
        queue.submitted += 1
        put!(queue.jobs, job)
        writes.last_job = queue.submitted
        return queue.submitted
    end
end

"""
    start_task!(queue::WriteQueue)

Start a task that runs the jobs of `queue` if no task runs them.

The caller holds the lock `queue.condition`.
"""
function start_task!(queue::WriteQueue)
    if isnothing(queue.task)
        queue.task = Threads.@spawn run_jobs(queue)
    end
    return nothing
end

function run_jobs(queue::WriteQueue)
    try
        for job in queue.jobs
            try
                Base.invokelatest(job)
            finally
                lock(queue.condition) do
                    queue.completed += 1
                    notify(queue.condition)
                end
            end
        end
    catch err
        @error(
            "The task of the asynchronous NetCDF writes stopped. The next write or wait starts a new task.",
            exception = (err, catch_backtrace())
        )
    finally
        lock(queue.condition) do
            queue.task = nothing
            notify(queue.condition)
        end
    end
    return nothing
end

function run_job(writes::AsynchronousWrites, f, after_error)
    queue = WRITE_QUEUE[]
    failed = lock(() -> !isnothing(writes.exception), queue.condition)
    failed && !after_error && return nothing
    try
        disable_hdf5_error_printing()
        f()
    catch err
        captured = CapturedException(err, catch_backtrace())
        lock(queue.condition) do
            isnothing(writes.exception) && (writes.exception = captured)
        end
    end
    return nothing
end

"""
    wait_for_job(n)

Return once the job number `n` of the `WriteQueue`, and every job before it, has finished.

If the task of the `WriteQueue` stopped, start a new one for the jobs not yet run.
"""
function wait_for_job(n)
    queue = WRITE_QUEUE[]
    lock(queue.condition) do
        while queue.completed < n
            start_task!(queue)
            wait(queue.condition)
        end
    end
    return nothing
end

"""
    wait_for_queued_jobs()

Return once every job submitted to the `WriteQueue` has finished.
"""
function wait_for_queued_jobs()
    queue = WRITE_QUEUE[]
    wait_for_job(lock(() -> queue.submitted, queue.condition))
    return nothing
end

"""
    throw_if_failed(writes::AsynchronousWrites; unreported_only = false)

Throw the exception kept in `writes`, if any. With `unreported_only = true`, throw it only
if it was not thrown before.
"""
function throw_if_failed(writes::AsynchronousWrites; unreported_only = false)
    exception = lock(WRITE_QUEUE[].condition) do
        exception = writes.exception
        if isnothing(exception) ||
           (unreported_only && writes.exception_reported)
            return nothing
        end
        writes.exception_reported = true
        return exception
    end
    isnothing(exception) || throw(exception)
    return nothing
end

"""
    host_array!(writes::AsynchronousWrites, diagnostic, output)

Copy `output` to the host array of `diagnostic` that the next write reads, once the job
that last read that array has finished, and return the `HostArrays` and the index of the
array.
"""
function host_array!(writes::AsynchronousWrites, diagnostic, output)
    host_arrays = get!(() -> HostArrays(output), writes.host_arrays, diagnostic)
    i = host_arrays.next
    wait_for_job(host_arrays.jobs[i])
    copyto!(host_arrays.arrays[i], output)
    host_arrays.next = 3 - i
    return host_arrays, i
end
