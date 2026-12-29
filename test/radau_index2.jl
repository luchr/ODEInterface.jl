# Source regression for radau.f. Pass the directory containing both rebuilt
# radau and radau_i32 libraries. Use the packaged fixed-order solvers as controls.
using Test, ODEInterface, Libdl
@ODEInterface.import_huge

let localdir = realpath(only(ARGS)), libs = (DL_RADAU, DL_RADAU_I32)
    loaded = loadODESolvers([localdir], libs; ignore_jll = true)
    for name in libs
        info = loaded[name]
        isnothing(info.error) || throw(info.error)
        @assert dirname(realpath(Libdl.dlpath(info.libhandle))) == localdir
    end
end
loadODESolvers()

@testset "Variable-order Radau on an index-2 DAE" begin
    rate = 10.0^1.2
    function prescribed(t)
        q = tanh(rate * (t - 0.75))
        return [2 + 2q, 2 * rate * (1 - q^2)]
    end
    function rhs(t, u, du)
        du[1] = u[2]
        du[2] = exp(u[1]) - exp(first(prescribed(t)))
        return nothing
    end
    function jac(t, u, J)
        J[1, 1] = J[2, 2] = 0
        J[1, 2] = 1
        J[2, 1] = exp(u[1])
        return nothing
    end
    opt = OptionsODE(
        OPT_RTOL => 1.0e-7,
        OPT_ATOL => 1.0e-10,
        OPT_INITIALSS => 1.0e-6,
        OPT_DIMOFIND1VAR => 1,
        OPT_DIMOFIND2VAR => 1,
        OPT_MASSMATRIX => [1.0 0.0; 0.0 0.0],
        OPT_JACOBIMATRIX => jac,
        OPT_RHS_CALLMODE => RHS_CALL_INSITU
    )
    for solver in (radau, radau_i32, radau5, radau5_i32)
        @testset "$solver" begin
            t, u, code, _ = solver(rhs, 0.0, 2.0, prescribed(0.0), opt)
            @test code == 1
            @test t == 2.0
            @test isapprox(u, prescribed(2.0); atol = 1.0e-7, rtol = 0)
        end
    end
end
