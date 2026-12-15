import ClimaCore.InputOutput: HDF5
import HDF5_jll

"""
    WriteQueue

Jobs that one task runs in the order in which they were submitted.

Every `NetCDFWriter` and `HDF5Writer` with asynchronous writes
submits its writes to the same `WriteQueue`, and its task runs them.
"""
mutable struct WriteQueue
    """Jobs submitted and not yet taken by the task."""
    jobs::Channel{Any}

    """Task that runs the jobs,
    or `nothing` before the first submission and after the task stopped."""
    task::Union{Nothing, Task}

    """Lock of the counters of the queue
    and of the exceptions of every `AsynchronousWrites`,
    notified after each job."""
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

Two host arrays that hold the outputs of one diagnostic in turn.
"""
mutable struct HostArrays{A <: Array}
    """The two arrays."""
    arrays::NTuple{2, A}

    """Number of the job that last read each array."""
    jobs::Vector{Int}

    """Index of the array that the next output is copied to."""
    next::Int
end

HostArrays(output) = HostArrays(
    ntuple(_ -> Array{eltype(output)}(undef, size(output)), 2),
    [0, 0],
    1,
)

"""
    AsynchronousWrites

State of a writer that submits its writes to the `WriteQueue`.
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

Return whether the loaded HDF5 library serializes calls from different threads.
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
    asynchronous_writes_supported(W::Type)

Return whether the loaded libraries support asynchronous writes of `W`.
"""
function asynchronous_writes_supported end

"""
    asynchronous_writes_requirement(W::Type)

Return the libraries that asynchronous writes of `W` require, as text.

The text also states the loaded versions.
"""
function asynchronous_writes_requirement end

"""
    asynchronous_writes(asynchronous, W::Type)

Return the state of asynchronous writes of a writer of type `W`, or `nothing`.

`nothing` means that the writer writes synchronously.
That is the case if `asynchronous` is `false`,
or if the loaded libraries do not support asynchronous writes of `W`,
which a warning reports.
"""
function asynchronous_writes(asynchronous, W::Type)
    asynchronous || return nothing
    if !asynchronous_writes_supported(W)
        @warn(
            "The $(nameof(W)) writes synchronously, because its asynchronous writes require $(asynchronous_writes_requirement(W)).",
            maxlog = 1,
            _id = Symbol(nameof(W), :_without_library_support),
        )
        return nothing
    end
    if Threads.nthreads(:default) == 1 && Threads.threadpool() == :default
        @warn(
            "The $(nameof(W)) writes asynchronously, but the default thread pool has no thread other than the current one, so the writes do not run concurrently with the caller. Start Julia with `--threads=2` or more.",
            maxlog = 1,
            _id = Symbol(nameof(W), :_without_spare_thread),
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

Submit `f` to the `WriteQueue` for the writer with state `writes`.

`f` is a function without arguments.
Return the number of the job.

The job does not run if an earlier job of the same writer threw,
unless `after_error` is `true`.
An exception thrown by `f` is kept in `writes`.
Unless `after_error` is `true`, a kept exception is thrown here
instead of submitting `f`.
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
    submit_write!(writes::AsynchronousWrites, f; after_error = false)

Submit `f`, a write of the writer with state `writes`, as `submit!` does.

The job calls `f` while it holds the lock of HDF5.jl, `HDF5.API.liblock`,
after it turns off the printing of HDF5 error stacks on its thread.
Another task that calls HDF5 through HDF5.jl waits for the job that runs.
Because the lock is not fair, that task can also wait for the queued jobs
after the one that runs.
"""
submit_write!(writes::AsynchronousWrites, f; after_error = false) =
    submit!(writes, () -> locked_write(f); after_error)

function locked_write(f)
    lock(HDF5.API.liblock) do
        disable_hdf5_error_printing()
        f()
    end
    return nothing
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
            "The task of the asynchronous writes stopped. The next write or wait starts a new task.",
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

Return once the jobs of the `WriteQueue` up to the job number `n` are finished.

If the task of the `WriteQueue` stopped,
start a new one for the jobs not yet run.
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

Throw the exception kept in `writes`, if there is one.

With `unreported_only = true`, throw it only if it was not thrown before.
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

Copy `output` to the next host array of `diagnostic`.

Return the `HostArrays` and the index of that array.
The copy waits until the job that last read the array is finished.
"""
function host_array!(writes::AsynchronousWrites, diagnostic, output)
    host_arrays = get!(() -> HostArrays(output), writes.host_arrays, diagnostic)
    i = host_arrays.next
    wait_for_job(host_arrays.jobs[i])
    copyto!(host_arrays.arrays[i], output)
    host_arrays.next = 3 - i
    return host_arrays, i
end
