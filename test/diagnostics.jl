using Test
import ClimaDiagnostics
import ClimaDiagnostics.Schedules
import ClimaDiagnostics.ScheduledDiagnostics
import ClimaDiagnostics.Writers

import ClimaTimeSteppers

include("TestTools.jl")

@testset "Diagnostics" begin
    t0 = 0.0
    tf = 1.0
    dt = 0.1

    space = ColumnCenterFiniteDifferenceSpace()
    Y = ClimaCore.Fields.FieldVector(; my_var = ones(space))
    p = (; tau = -0.1)

    function exp_tendency!(dY, Y, p, t)
        @. dY.my_var = p.tau * Y.my_var
    end

    prob = ClimaTimeSteppers.ODEProblem(
        ClimaTimeSteppers.ClimaODEFunction(T_exp! = exp_tendency!),
        Y,
        (t0, tf),
        p,
    )
    algo = ClimaTimeSteppers.ExplicitAlgorithm(ClimaTimeSteppers.RK4())

    function computet!(out, u, p, t)
        if isnothing(out)
            return [t]
        else
            out .= t
            return nothing
        end
    end

    # A simple diagnostic that just saves the time at every timestep
    simple_var = ClimaDiagnostics.DiagnosticVariable(;
        compute! = computet!,
        short_name = "YO",
        long_name = "YO YO",
    )

    dict_writer = Writers.DictWriter()

    # Let's start with a simple diagnostic that is computed and output
    # at every time step (the default)
    diagnostic_every_step = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var,
        output_writer = dict_writer,
    )
    short_name = ScheduledDiagnostics.output_short_name(diagnostic_every_step)

    diagnostic_handler = ClimaDiagnostics.DiagnosticsHandler(
        [diagnostic_every_step],
        Y,
        p,
        t0;
        dt,
    )

    diag_cb = ClimaDiagnostics.DiagnosticsCallback(diagnostic_handler)

    prob = ClimaTimeSteppers.ODEProblem(
        ClimaTimeSteppers.ClimaODEFunction(T_exp! = exp_tendency!),
        Y,
        (t0, tf),
        p,
    )
    algo = ClimaTimeSteppers.ExplicitAlgorithm(ClimaTimeSteppers.RK4())

    ClimaTimeSteppers.solve(prob, algo, dt = dt, callback = diag_cb)

    @test length(keys(dict_writer.dict[short_name])) ==
          convert(Int, 1 + (tf - t0) / dt)
    @test dict_writer[short_name][t0] == [t0]
    @test dict_writer[short_name][tf] == [tf]

    # Now test accumulation and average
    dict_writer = Writers.DictWriter()

    diagnostic_accumulate_every_step = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var,
        output_writer = dict_writer,
        reduction_time_func = +,
        output_schedule_func = Schedules.DivisorSchedule(5),
        pre_output_hook! = ClimaDiagnostics.average_pre_output_hook!,
    )
    short_name =
        ScheduledDiagnostics.output_short_name(diagnostic_accumulate_every_step)
    diagnostic_min_every_step = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var,
        output_writer = dict_writer,
        reduction_time_func = min,
        output_schedule_func = Schedules.DivisorSchedule(5),
    )
    min_short_name =
        ScheduledDiagnostics.output_short_name(diagnostic_min_every_step)

    diagnostic_handler = ClimaDiagnostics.DiagnosticsHandler(
        [diagnostic_accumulate_every_step, diagnostic_min_every_step],
        Y,
        p,
        t0;
        dt,
    )

    diag_cb = ClimaDiagnostics.DiagnosticsCallback(diagnostic_handler)

    prob = ClimaTimeSteppers.ODEProblem(
        ClimaTimeSteppers.ClimaODEFunction(T_exp! = exp_tendency!),
        Y,
        (t0, tf),
        p,
    )
    algo = ClimaTimeSteppers.ExplicitAlgorithm(ClimaTimeSteppers.RK4())

    ClimaTimeSteppers.solve(prob, algo, dt = dt, callback = diag_cb)

    @test length(keys(dict_writer.dict[short_name])) ==
          convert(Int, (tf - t0) / 5dt)

    # Each window averages the samples in (start, end]
    first_window = (t0 + dt):dt:(tf / 2)
    second_window = (tf / 2 + dt):dt:tf
    @test dict_writer[short_name][t0][] ≈
          sum(first_window) / length(first_window)
    @test dict_writer[short_name][0.5][] ≈
          sum(second_window) / length(second_window)
    @test dict_writer[min_short_name][t0][] ≈ first(first_window)

    # Incompatible timestep in output
    diagnostic_incompatible_timestep = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var,
        output_writer = dict_writer,
        reduction_time_func = +,
        output_schedule_func = Schedules.EveryDtSchedule(1.5dt),
    )
    @test_throws ErrorException ClimaDiagnostics.DiagnosticsHandler(
        [diagnostic_incompatible_timestep],
        Y,
        p,
        t0;
        dt,
    )
    # Incompatible timestep in compute
    diagnostic_incompatible_timestep = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var,
        output_writer = dict_writer,
        reduction_time_func = +,
        compute_schedule_func = Schedules.EveryDtSchedule(1.5dt),
    )
    @test_throws ErrorException ClimaDiagnostics.DiagnosticsHandler(
        [diagnostic_incompatible_timestep],
        Y,
        p,
        t0;
        dt,
    )

    # Test duplicated diagnostics
    diagnostic1 = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var,
        output_writer = dict_writer,
    )
    diagnostic2 = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var,
        output_writer = dict_writer,
    )
    diagnostic3 = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var,
        output_writer = dict_writer,
        reduction_time_func = +,
    )

    @test_logs (
        :warn,
        "Given list of diagnostics contains duplicates, removing them",
    ) handler_dup = ClimaDiagnostics.DiagnosticsHandler(
        [diagnostic1, diagnostic2, diagnostic3],
        Y,
        p,
        t0;
        dt,
    )

    handler_dup = ClimaDiagnostics.DiagnosticsHandler(
        [diagnostic1, diagnostic2, diagnostic3],
        Y,
        p,
        t0;
        dt,
    )

    @test length(handler_dup.scheduled_diagnostics) == 2

end

@testset "ScheduledDiagnostic and DiagnosticsHandler show" begin
    t0 = 0.0
    dt = 0.1

    space = ColumnCenterFiniteDifferenceSpace()
    Y = ClimaCore.Fields.FieldVector(; my_var = ones(space))
    p = (; tau = -0.1)

    simple_var = ClimaDiagnostics.DiagnosticVariable(;
        compute! = (out, u, p, t) -> isnothing(out) ? [t] : (out .= t),
        short_name = "YO",
        long_name = "YO YO",
    )
    dict_writer = Writers.DictWriter()
    diagnostic = ClimaDiagnostics.ScheduledDiagnostic(
        variable = simple_var,
        output_writer = dict_writer,
    )

    out = sprint(show, MIME("text/plain"), diagnostic)
    @test occursin("ScheduledDiagnostic", out)
    @test count(==('\n'), out) <= 10

    out2 = sprint(show, diagnostic)
    @test occursin("ScheduledDiagnostic", out2)
    @test !occursin('\n', out2)

    out3 =
        sprint(show, MIME("text/plain"), diagnostic; context = :compact => true)
    @test out2 == out3

    out_summary = sprint(summary, diagnostic)
    @test occursin("ScheduledDiagnostic", out_summary)
    @test !occursin('\n', out_summary)

    handler = ClimaDiagnostics.DiagnosticsHandler([diagnostic], Y, p, t0; dt)

    out = sprint(show, MIME("text/plain"), handler)
    @test occursin("DiagnosticsHandler", out)
    @test count(==('\n'), out) <= 10

    out2 = sprint(show, handler)
    @test occursin("DiagnosticsHandler", out2)
    @test !occursin('\n', out2)

    out3 = sprint(show, MIME("text/plain"), handler; context = :compact => true)
    @test out2 == out3

    out_summary = sprint(summary, handler)
    @test occursin("DiagnosticsHandler", out_summary)
    @test !occursin('\n', out_summary)
end

@testset "reinitialize!" begin
    t0 = 0.0
    tf = 1.0
    dt = 0.1
    space = ColumnCenterFiniteDifferenceSpace()

    function compute_my_var!(out, u, p, t)
        if isnothing(out)
            return copy(u.my_var)
        else
            out .= u.my_var
            return nothing
        end
    end
    my_var = ClimaDiagnostics.DiagnosticVariable(;
        compute! = compute_my_var!,
        short_name = "YO",
        long_name = "YO YO",
    )

    # A state of ones, its ODE problem, and diagnostics of the state with and
    # without a time reduction
    function problem_and_diagnostics()
        (prob, algo), _ = create_problem(space; t0, tf)
        dict_writer = Writers.DictWriter()
        diagnostics = [
            ClimaDiagnostics.ScheduledDiagnostic(
                variable = my_var,
                output_writer = dict_writer,
            ),
            ClimaDiagnostics.ScheduledDiagnostic(
                variable = my_var,
                output_writer = dict_writer,
                reduction_time_func = +,
                output_schedule_func = Schedules.DivisorSchedule(5),
                pre_output_hook! = ClimaDiagnostics.average_pre_output_hook!,
            ),
        ]
        return prob, algo, diagnostics, dict_writer
    end

    # The handler is constructed after the state is changed
    prob, algo, diagnostics, expected = problem_and_diagnostics()
    (; u0, p) = prob
    u0.my_var .= 2
    handler = ClimaDiagnostics.DiagnosticsHandler(diagnostics, u0, p, t0; dt)
    diag_cb = ClimaDiagnostics.DiagnosticsCallback(handler)
    ClimaTimeSteppers.solve(prob, algo; dt, callback = diag_cb)
    @test length(expected.dict) == 2

    # The handler is constructed before the state is changed
    prob, algo, diagnostics, dict_writer = problem_and_diagnostics()
    (; u0, p) = prob
    inst_name = ScheduledDiagnostics.output_short_name(diagnostics[1])
    handler = ClimaDiagnostics.DiagnosticsHandler(diagnostics, u0, p, t0; dt)
    u0.my_var .= 2
    ClimaDiagnostics.reinitialize!(handler, u0, p, t0)
    # A time reduction has no output before its first window ends
    @test only(keys(dict_writer)) == inst_name
    diag_cb = ClimaDiagnostics.DiagnosticsCallback(handler)
    ClimaTimeSteppers.solve(prob, algo; dt, callback = diag_cb)
    @test dict_writer.dict == expected.dict

    # With two handlers on one integrator. The handler of the average comes
    # first, so `reinitialize!` has to go on to the second handler to
    # reinitialize anything. `init` also adds a callback that `reinitialize!`
    # has to skip
    prob, algo, diagnostics, dict_writer = problem_and_diagnostics()
    (; u0, p) = prob
    handlers = map(reverse(diagnostics)) do diagnostic
        ClimaDiagnostics.DiagnosticsHandler([diagnostic], u0, p, t0; dt)
    end
    callbacks = ClimaTimeSteppers.CallbackSet(
        ClimaDiagnostics.DiagnosticsCallback.(handlers)...,
    )
    integrator = ClimaTimeSteppers.init(prob, algo; dt, callback = callbacks)
    integrator.u.my_var .= 2
    ClimaDiagnostics.reinitialize!(integrator)
    ClimaTimeSteppers.solve!(integrator)
    @test dict_writer.dict == expected.dict
end
