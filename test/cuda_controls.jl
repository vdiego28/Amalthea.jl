# Include after backend_controls.jl (directly or via native_comparison.jl).
function with_native_library(f)
    required = get(ENV, "AMALTHEA_REQUIRE_CUDA_TESTS", "0") == "1"
    if !isfile(RK45._LIBAMALTHEA_RK45)
        required && error("CUDA tests require the local Rust library")
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
        return
    end
    with_backend_defaults(f)
end

# Probe only the small resident handle. After a successful probe, failures
# in geometry setup, dispatch, numerical kernels and teardown are test errors.
function with_cuda(f)
    with_native_library() do
        ready = withenv("AMALTHEA_USE_RUST_CUDA_NATIVE" => "1") do
            probe = RK45.RustNativeSimHandle(zeros(ComplexF64, 8); use_gpu=true)
            try
                probe.ptr != C_NULL
            finally
                finalize(probe)
            end
        end
        if !ready
            get(ENV, "AMALTHEA_REQUIRE_CUDA_TESTS", "0") == "1" &&
                error("Required CUDA resident allocation failed")
            @test_skip ready
            return
        end
        f()
    end
end

function device_stepper(backend, rhs, linop, input, dt; t0=0.0, kwargs...)
    @test backend in (:cpu, :cuda)
    cuda = backend === :cuda
    withenv("AMALTHEA_USE_RUST_CUDA_NATIVE" => "1",
            "AMALTHEA_NATIVE_GPU" => (cuda ? "on" : "off")) do
        @test RK45._gpu_native_eligible(rhs, linop, length(input)) == cuda
        s = RK45.RustNativeStepper(rhs, linop, copy(input), t0, dt; kwargs...)
        @test RK45._native_backend(s) === backend
        return s
    end
end

function with_device_pair(f, rhs, linop, input, dt; kwargs...)
    cpu = device_stepper(:cpu, rhs, linop, input, dt; kwargs...)
    try
        gpu = device_stepper(:cuda, rhs, linop, input, dt; kwargs...)
        try
            f(cpu, gpu)
        finally
            finalize(gpu._handle)
        end
    finally
        finalize(cpu._handle)
    end
end

function native_stage(s, index=0, buffer=similar(s.yn))
    rc = GC.@preserve s ccall((:get_ks_stage, RK45._LIBAMALTHEA_RK45), Cint,
        (Ptr{Cvoid}, Csize_t, Ptr{ComplexF64}, Csize_t),
        s._handle.ptr, index, buffer, length(buffer))
    rc == 0 || error("get_ks_stage($index) failed with rc=$rc")
    buffer
end

# At launch the two polarizations add linearly. Rebuild the two partial
# responses here so this check can run independently of sibling testsets.
function check_combined_lines(case, gpu, thg)
    (; input, linop, off, build, grid) = case
    function stage(rotation)
        rr = Raman.raman_response(grid.to, :N2; rotation, vibration=!rotation)
        launch, rhs = build(rr, thg)
        @test launch == input
        s = device_stepper(:cuda, rhs, linop, launch, gpu.dtn)
        try
            native_stage(s)
        finally
            finalize(s._handle)
        end
    end
    vibration, rotation = stage(false), stage(true)
    kerr = similar(input)
    off(kerr, input, 0.0)
    combined = native_stage(gpu)
    expected = @. vibration + rotation - kerr
    println("Raman sum error=$(relative_error(combined, expected)), ",
            "vibration=$(relative_error(combined, rotation)), ",
            "rotation=$(relative_error(combined, vibration))")
    @test relative_error(combined, expected) < 1e-9
    @test relative_error(combined, rotation) > 1e-6
    @test relative_error(combined, vibration) > 1e-6
end

function check_device_retry!(cpu, gpu; controller=1e-10, retry_tol=1e-12, attempts=10,
                             retry_error=max(controller, 1e-10))
    start = copy(cpu.yn)
    @test isequal(start, gpu.yn)
    trial = (RK45.step!(cpu), RK45.step!(gpu))
    @test trial == (false, false)
    any(trial) && return
    for s in (cpu, gpu)
        @test isequal(s.yn, start)
        @test s.tn == 0
        @test 1 < s.err < Inf
        @test 0 < s.dtn < s.dt
    end
    @test gpu.err ≈ cpu.err rtol=controller
    @test gpu.errlast ≈ cpu.errlast rtol=controller
    @test gpu.dtn ≈ cpu.dtn rtol=controller
    for i in 1:attempts
        accepted = RK45.step!(cpu)
        @test RK45.step!(gpu) == accepted
        @test gpu.err ≈ cpu.err rtol=retry_error
        if accepted
            @test cpu.tn > 0
            @test cpu.tn ≈ gpu.tn rtol=max(controller, 1e-10)
            println("Retry times $(gpu.tn) / $(cpu.tn), field error=$(relative_error(gpu.yn, cpu.yn))")
            @test relative_error(gpu.yn, cpu.yn) < retry_tol
            @test relative_error(cpu.yn, start) > retry_tol
            return
        end
        @test isequal(cpu.yn, start) && isequal(gpu.yn, start)
        @test cpu.tn == gpu.tn == 0
    end
    error("No accepted step in $attempts automatic retries")
end

function propagated(s, field, t)
    result = copy(field)
    rc = GC.@preserve s ccall((:native_apply_prop, RK45._LIBAMALTHEA_RK45), Cint,
        (Ptr{Cvoid}, Ptr{ComplexF64}, Csize_t, Float64, Float64),
        s._handle.ptr, result, length(result), s.t, t)
    @test rc == 0
    return result
end

# Reconstruct the original seven-stage quartic from the native stage
# buffers. The CPU fifth-order extension must measurably differ from it.
function quartic(s, θ)
    result = zero(s.y)
    buf = similar(result)
    for i in 1:7
        weight = sum(θ^j * RK45.interpC[j, i] for j in 1:4)
        native_stage(s, i-1, buf)
        result .+= buf .* weight
    end
    return propagated(s, s.y .+ s.dt .* result, s.t + θ*s.dt)
end

function check_explicit_policy(rhs, linop, n)
    @test RK45._gpu_kernel_supports(rhs, linop)
    for policy in ("on", "auto", "off")
        withenv("AMALTHEA_USE_RUST_CUDA_NATIVE" => "1", "AMALTHEA_NATIVE_GPU" => policy) do
            @test RK45._gpu_native_eligible(rhs, linop, n) == (policy == "on")
        end
    end
end

# This low-level setter refreshes the resident k1. Restore the original
# input before calling step! so the Julia field mirror agrees with it.
function replace_stage(s, field)
    size(field) == size(s.yn) || error("Incompatible native field dimensions")
    rc = GC.@preserve s ccall((:set_field, RK45._LIBAMALTHEA_RK45), Cint,
        (Ptr{Cvoid}, Ptr{ComplexF64}, Csize_t), s._handle.ptr, field, length(field))
    rc == 0 || error("set_field failed with rc=$rc")
    native_stage(s)
end

function compare_adaptive!(cpu, gpu, distance; rtol=1e-6)
    cpu_end = field_at!(cpu, distance)
    gpu_end = field_at!(gpu, distance)
    @test relative_error(gpu.yn, cpu.yn) < rtol
    # CPU dense output is fifth order. Match the GPU's quartic using
    # the CPU stages at this same distance.
    reference = quartic(cpu, (distance - cpu.t) / cpu.dt)
    println("Adaptive quartic error=$(relative_error(gpu_end, reference)), ",
            "fifth-order gap=$(relative_error(gpu_end, cpu_end))")
    @test relative_error(gpu_end, reference) < rtol
end
