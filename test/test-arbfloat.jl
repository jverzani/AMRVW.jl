# Optional test for #7. From the checkout, in a fresh Julia session:
# import Pkg; Pkg.activate(; temp=true); Pkg.develop(path="."); Pkg.add("ArbNumerics")
# include("test/test-arbfloat.jl")
using Test
import AMRVW
using ArbNumerics: ArbFloat

@testset "ArbFloat roots (#7)" begin
    T = ArbFloat{128}
    # Exercise both signs and zero in the direct quadratic solver, then
    # the two-by-two blocks used by the higher-degree solver.
    for (coeffs, expected) in (([2, -3, 1], [1, 2]),
                               ([2, 3, 1], [-2, -1]),
                               ([-1, 0, 1], [-1, 1]),
                               ([24, -50, 35, -10, 1], [1, 2, 3, 4]))
        @testset "coefficients $coeffs" begin
            roots = AMRVW.roots(T.(coeffs))
            @test eltype(roots) == Complex{T}
            @test sort(Complex{BigFloat}.(roots); by=real) ≈ expected rtol=big"1e-20"
        end
    end
end
