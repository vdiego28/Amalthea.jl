function set_radial(s, grid, matrix, forward, inverse, window, kerr, weights;
                    nr=size(s.yn, 2), missing_matrix=false)
    @assert size(matrix) == (size(s.yn, 2), size(s.yn, 2))
    @assert length(weights) == length(s.yn) && length(window) == length(grid.to)
    GC.@preserve s ccall((:native_set_radial_params, RK45._LIBAMALTHEA_RK45), Cint,
        (Ptr{Cvoid}, Csize_t, Csize_t, Csize_t, Ptr{Float64}, Float64, Float64,
         Ptr{Float64}, Float64, Ptr{Float64}, Ptr{Float64}),
        s._handle.ptr, length(grid.t), length(grid.to), nr, missing_matrix ? C_NULL : matrix,
        forward, inverse, window, kerr, real.(weights), imag.(weights))
end

function set_free(s, grid, window, kerr, weights; ny=size(s.yn, 2), missing_real=false)
    @assert length(weights) == length(s.yn) && length(window) == length(grid.to)
    GC.@preserve s ccall((:native_set_free_params, RK45._LIBAMALTHEA_RK45), Cint,
        (Ptr{Cvoid}, Csize_t, Csize_t, Csize_t, Csize_t, Cuint, Ptr{Float64}, Float64,
         Ptr{Float64}, Ptr{Float64}), s._handle.ptr, length(grid.t), length(grid.to),
        ny, size(s.yn, 3), 64, window, kerr, missing_real ? C_NULL : real.(weights), imag.(weights))
end
