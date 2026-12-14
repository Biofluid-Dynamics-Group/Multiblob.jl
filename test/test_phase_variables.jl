using LinearAlgebra
using StaticArrays
using Test

using Multiblob
using Multiblob: EuclideanSpace, Circle, RotationGroup,
    component_labels, dof_labels, component_periods, orientation_from_unit_quaternion

# Bodies whose state is far from its construction defaults, so that a state
# copied by `unpack_phase_state!` cannot pass by accident. Each orientation is
# a few units in the last place off unit norm: `Orientation(q0, qv)` would
# renormalise it and change those digits; the stored numbers must survive as
# they are — specs/bodies/body.md §Phase State Packing.
function _off_norm_orientation(::Type{T}) where {T<:AbstractFloat}
    q0 = nextfloat(nextfloat(T(0.6)))
    return orientation_from_unit_quaternion(q0, SVector{3,T}(0.8, 0, 0))
end

_force_free(::Type{T}, d) where {T} =
    ntuple(_ -> PrescribedGeneralisedForce(ConstantSource(zero(T))), Val(d))

function _rigid_body(::Type{T}; moved::Bool) where {T<:AbstractFloat}
    body = RigidSphere(12, T(2.1), SVector{3,T}(0, 0, 0), Orientation{T}(), _force_free(T, 6))
    if moved
        body.centre_position = SVector{3,T}(1.5, -2.25, 3.125)
        body.orientation = _off_norm_orientation(T)
    end
    return body
end

function _dumbbell(::Type{T}; moved::Bool) where {T<:AbstractFloat}
    body = BeadSpringDumbbell(
        T(2), T(3), SVector{3,T}(0, 0, 0), SVector{3,T}(1, 0, 0),
    )
    if moved
        body.first_bead_position = SVector{3,T}(-0.5, 4.0, 2.75)
        body.orientation = _off_norm_orientation(T)
        body.spring_length = T(3.7)
    end
    return body
end

function _cilium(::Type{T}; moved::Bool) where {T<:AbstractFloat}
    return Cilium(
        fulford_blake_beat(T), T(20), SVector{3,T}(0, 0, 0),
        SVector{3,T}(0, 0, 1), SVector{3,T}(1, 0, 0), 8;
        initial_phase = moved ? T(13.7) : zero(T),
    )
end

_bodies(T; moved = false) =
    (_rigid_body(T; moved), _dumbbell(T; moved), _cilium(T; moved))

# Allocation is measured inside a function: at @testset scope, Julia 1.11 also
# charges the boxing of the returned value (CLAUDE.md §Conventions).
_count_bytes(body) = @allocated(phase_state_count(body)) + @allocated(phase_dof_count(body))
_unpack_bytes(body, values) = @allocated unpack_phase_state!(body, values, 0)

@testset "Phase variables" begin

    @testset "Each space answers its own geometry" begin
        position = EuclideanSpace("x", "y", "z")
        @test component_labels(position) == ("x", "y", "z")
        @test dof_labels(position) == ("x", "y", "z")
        @test length(component_periods(position)) == 3
        @test all(isnan, component_periods(position))

        scalar = EuclideanSpace()
        @test component_labels(scalar) == ("",)
        @test dof_labels(scalar) == ("",)
        @test all(isnan, component_periods(scalar))

        angle = Circle(2π)
        @test component_labels(angle) == ("",)
        @test dof_labels(angle) == ("",)
        @test component_periods(angle) == (2π,)

        rotation = RotationGroup()
        @test component_labels(rotation) == ("q0", "q1", "q2", "q3")
        @test dof_labels(rotation) == ("x", "y", "z")
        @test length(component_periods(rotation)) == 4
        @test all(isnan, component_periods(rotation))
    end

    @testset "A circle's period must be positive" begin
        @test_throws ArgumentError Circle(0.0)
        @test_throws ArgumentError Circle(-1.0)
    end

    @testset "Rigid body: position in ℝ³, orientation in the rotation group" begin
        body = _rigid_body(Float64; moved = false)
        variables = phase_variables(body)
        @test map(variable -> variable.name, variables) == ("position", "orientation")
        @test variables[1].space == EuclideanSpace("x", "y", "z")
        @test variables[2].space == RotationGroup()
        @test phase_state_count(body) == 7
        @test phase_dof_count(body) == 6
        @test phase_state_names(body) == [
            "position_x", "position_y", "position_z",
            "orientation_q0", "orientation_q1", "orientation_q2", "orientation_q3",
        ]
        @test phase_dof_names(body) == [
            "position_x", "position_y", "position_z",
            "orientation_x", "orientation_y", "orientation_z",
        ]
        @test all(isnan, phase_state_periods(body))
    end

    @testset "Dumbbell: the rigid body's variables plus a length" begin
        body = _dumbbell(Float64; moved = false)
        @test map(variable -> variable.name, phase_variables(body)) ==
            ("position", "orientation", "length")
        @test phase_state_count(body) == 8
        @test phase_dof_count(body) == 7
        @test phase_state_names(body)[end] == "length"
        @test phase_dof_names(body)[end] == "length"
        @test all(isnan, phase_state_periods(body))
    end

    @testset "Cilium: one angle of period 2π" begin
        body = _cilium(Float64; moved = false)
        variables = phase_variables(body)
        @test length(variables) == 1
        @test variables[1].name == "phase"
        @test variables[1].space == Circle(2π)
        @test phase_state_count(body) == 1
        @test phase_dof_count(body) == 1
        @test phase_state_names(body) == ["phase"]
        @test phase_dof_names(body) == ["phase"]
        @test phase_state_periods(body) == [2π]
    end

    @testset "Declarations follow the naming rules" begin
        for body in _bodies(Float64)
            names = [variable.name for variable in phase_variables(body)]
            @test allunique(names)
            @test all(isascii, names)
            @test !any(name -> occursin('/', name), names)
            @test length(phase_state_names(body)) == phase_state_count(body)
            @test length(phase_dof_names(body)) == phase_dof_count(body)
            @test length(phase_state_periods(body)) == phase_state_count(body)
        end
    end

    @testset "unpack_phase_state! restores what pack_phase_state! wrote, exactly" begin
        for T in (Float64, Float32)
            for (source, target) in zip(_bodies(T; moved = true), _bodies(T))
                n = phase_state_count(source)
                packed = fill(T(NaN), n + 3)
                @test pack_phase_state!(packed, source, 2) == 2 + n
                @test unpack_phase_state!(target, packed, 2) == 2 + n
                repacked = fill(T(NaN), n + 3)
                pack_phase_state!(repacked, target, 2)
                @test all(map(===, repacked, packed))
            end
        end
    end

    @testset "Derived counts fold to constants; unpacking allocates nothing" begin
        for body in _bodies(Float64)
            @test (@inferred phase_state_count(body)) isa Int
            @test (@inferred phase_dof_count(body)) isa Int
            _count_bytes(body)
            @test _count_bytes(body) == 0

            values = zeros(phase_state_count(body))
            pack_phase_state!(values, body, 0)
            _unpack_bytes(body, values)
            @test _unpack_bytes(body, values) == 0
        end
    end
end
