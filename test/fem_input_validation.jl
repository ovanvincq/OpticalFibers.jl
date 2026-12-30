using OpticalFibers
using OpticalFibers.ModeSolvers
using Gridap
using Unitful
using Test

@testset "FEM input validation before assembly" begin
    line = CartesianDiscreteModel((0, 1), (2,)) * u"µm"
    plane = CartesianDiscreteModel((0, 1, 0, 1), (2, 2)) * u"µm"
    ri = x -> 1.45
    λ = 1.0u"µm"
    # Check both exception type and value, not just that an error was raised.
    function expect_domain(f, value)
        err = try
            f()
            nothing
        catch ex
            ex
        end
        @test err isa DomainError
        @test err isa DomainError && isequal(err.val, value)
    end
    expect_domain(() -> FEM1D(-λ, 0, ri, line), -λ)
    expect_domain(() -> FEM2D(-λ, ri, plane), -λ)
    expect_domain(() -> FEM2D(λ, ri, line), line.model)
    expect_domain(() -> FEM2D(λ, ri, plane; type=:bad), :bad)
    expect_domain(() -> FEM2D_periodic(-λ, ri, plane), -λ)
    expect_domain(() -> FEM2D_periodic(λ, ri, plane; type=:bad), :bad)
    @test_throws DimensionMismatch FEM2D_periodic(λ, ri, plane; kt=[0.]u"m^-1")
    @test_throws DimensionMismatch FEM2D_periodic(λ, ri, plane; kt=zeros(3) * u"m^-1")
    for solve in (ModeSolvers.FEM2D_scalar, ModeSolvers.FEM2D_vector_guided,
                  ModeSolvers.FEM2D_vector_leaky)
        expect_domain(() -> solve(-λ, ri, plane), -λ)
        expect_domain(() -> solve(λ, ri, plane; neigs=0), 0)
    end
    expect_domain(() -> ModeSolvers.FEM2D_anisotropic(-λ, ri, ri, plane), -λ)
    expect_domain(() -> ModeSolvers.FEM2D_anisotropic(λ, ri, ri, plane; neigs=0), 0)
end

@testset "Periodic mode retains the wavelength without fields" begin
    plane = CartesianDiscreteModel((0.,1.,0.,1.), (4,4); isperiodic=(true,true)) * u"µm"
    λ = 0.8u"µm"
    for polarization in (:Scalar, :Vector)
        modes = FEM2D_periodic(λ, x -> 1.45, plane; neigs=1, order=1, type=polarization,
                              approx_neff=1.46, field=false, kt=[0.1,0.2]u"µm^-1")
        @test !isempty(modes)
        @test first(modes).lambda == λ
        # In homogeneous material the periodic amplitude may be constant.
        expected = sqrt(1.45^2 - (0.1^2 + 0.2^2) * (0.8/(2π))^2)
        @test isapprox(real(first(modes).neff), expected; atol=5e-5)
    end
end
