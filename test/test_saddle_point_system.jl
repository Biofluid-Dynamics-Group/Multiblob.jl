using LinearAlgebra
using StaticArrays
using Test

using Multiblob
using Multiblob: GrandKinematicMatrix, saddle_point_system, update_configuration!

# The stored columns of the grand kinematic matrix and the operator A built on them
# — specs/solver/saddle_point_operator.md.

_system_test_source(::Type{T}, prescribed) where {T} =
    prescribed ? PrescribedPhaseVelocity(ConstantSource(zero(T))) :
    PrescribedGeneralisedForce(ConstantSource(zero(T)))

# One body of every type, above the wall. `prescribed(body, dof)` says which phase
# velocities are prescribed.
function _system_test_bodies(::Type{T}, prescribed = (body, dof) -> false) where {T}
    tilted = orientation_exp(SVector{3,T}(0.3, -0.5, 0.2))
    # Through an untyped vector: inferring every mix of the two kinds of prescription
    # takes the compiler minutes.
    prescriptions_of(body, count) =
        Tuple(Any[_system_test_source(T, prescribed(body, dof)) for dof in 1:count])
    sphere = RigidSphere(
        8, T(1.7), SVector{3,T}(0, 0, 9), tilted, prescriptions_of(1, 6),
    )
    dumbbell = BeadSpringDumbbell(
        T(1), T(3), SVector{3,T}(8, 0, 5), SVector{3,T}(0.2, 1, 0.4);
        initial_length = T(4), prescriptions = prescriptions_of(2, 7),
    )
    cilium = Cilium(
        fulford_blake_beat(T), T(12), SVector{3,T}(-8, 0, 0), SVector{3,T}(0, 0, 1),
        SVector{3,T}(1, 0, 0), 5;
        initial_phase = T(0.7), prescriptions = prescriptions_of(3, 1),
    )
    blob = RigidBody(
        SVector{3,T}(0, 9, 4), Orientation{T}(), [SVector{3,T}(0, 0, 0)],
        prescriptions_of(4, 6),
    )
    return (sphere, dumbbell, cilium, blob)
end

# The same sum as a mobility product and K work done one after the other must
# come out when the mobility says it runs on a GPU.
struct _StandInGPUMobility{Mobility<:AbstractMobility} <: AbstractMobility
    mobility::Mobility
end
Multiblob.runs_on_gpu(::_StandInGPUMobility) = true
Multiblob.apply_mobility!(velocities, stand_in::_StandInGPUMobility, positions, forces) =
    apply_mobility!(velocities, stand_in.mobility, positions, forces)

@testset "Grand kinematic matrix" begin
    @testset "Same products as the bodies' own maps, $T" for T in (Float64, Float32)
        workspace = SystemWorkspace(_system_test_bodies(T), T)
        update_configuration!(workspace)
        K = workspace.grand_kinematic_matrix
        @test size(K) == (3 * workspace.n_blobs, workspace.n_unknown_dofs) == (48, 20)
        # The offsets are the workspace's own tables, not copies of them.
        @test K.blob_ranges === workspace.body_blob_ranges
        @test K.first_columns === workspace.body_unknown_packed_start

        phase_velocities = T[sin(j) for j in 1:size(K, 2)]
        blob_forces = T[cos(3i) for i in 1:size(K, 1)]
        blob_velocities = zeros(T, size(K, 1))
        generalised_forces = zeros(T, size(K, 2))
        for (i, body) in enumerate(workspace.bodies)
            dofs = workspace.body_phase_ranges[i]
            blobs = workspace.body_blob_ranges[i]
            apply_kinematics!(blob_velocities, body, phase_velocities[dofs], blobs)
            apply_adjoint_kinematics!(
                view(generalised_forces, dofs), body, blob_forces, blobs,
                collect(eachindex(dofs)),
            )
        end
        @test K * phase_velocities ≈ blob_velocities
        @test K' * blob_forces ≈ generalised_forces
        # The adjoint test: f ⋅ Kv = Kᵀf ⋅ v.
        @test dot(blob_forces, K * phase_velocities) ≈
            dot(K' * blob_forces, phase_velocities)
    end

    @testset "Holds the columns of the unknown phase velocities only" begin
        everything = SystemWorkspace(_system_test_bodies(Float64), Float64)
        update_configuration!(everything)
        # Mixed bodies, and a cilium with nothing unknown.
        prescribed(body, dof) = body == 3 || (body < 3 && isodd(dof))
        some = SystemWorkspace(_system_test_bodies(Float64, prescribed), Float64)
        update_configuration!(some)
        phase_dofs = [(body, dof) for (body, n) in enumerate((6, 7, 1, 6)) for dof in 1:n]
        unknown = findall(((body, dof),) -> !prescribed(body, dof), phase_dofs)
        columns = Matrix(some.grand_kinematic_matrix)
        @test size(columns, 2) == length(unknown) == 12
        @test columns == Matrix(everything.grand_kinematic_matrix)[:, unknown]
    end

    @testset "Follows the bodies when they move" begin
        workspace = SystemWorkspace(_system_test_bodies(Float64), Float64)
        update_configuration!(workspace)
        before = Matrix(workspace.grand_kinematic_matrix)
        cilium = workspace.bodies[3]
        update_state!(cilium, [1.0], 0.4)
        update_configuration!(workspace)
        after = Matrix(workspace.grand_kinematic_matrix)
        cilium_column = 14
        @test after[:, cilium_column] != before[:, cilium_column]
        others = setdiff(1:20, cilium_column)
        @test after[:, others] == before[:, others]
        # The blob positions follow too.
        cilium_blobs = workspace.body_blob_ranges[3]
        positions = zeros(48)
        write_blob_positions!(positions, cilium, cilium_blobs)
        cilium_rows = (3 * first(cilium_blobs) - 2):(3 * last(cilium_blobs))
        @test workspace.blob_positions[cilium_rows] == positions[cilium_rows]
    end

    @testset "Products for blocks that share rows and for tall blocks" begin
        # A body of 700 blobs that carries the others: its block reaches their rows
        # and is taller than one chunk of rows. The third has nothing unknown.
        blob_ranges = [1:700, 11:30, 20:25, 31:700]
        first_columns = [1, 4, 5, 5]
        numbers(rows, columns) = [sin(0.37 * i + 5.1 * j) for i in 1:rows, j in 1:columns]
        blocks = [numbers(2100, 3), numbers(60, 1), numbers(18, 0), numbers(2010, 2)]
        K = GrandKinematicMatrix(blocks, blob_ranges, first_columns, (2100, 6))
        dense = zeros(2100, 6)
        dense[:, 1:3] = blocks[1]
        dense[31:90, 4:4] = blocks[2]
        dense[91:2100, 5:6] = blocks[4]
        @test Matrix(K) == dense
        x, f = [cos(j) for j in 1:6], [sin(2.0 * i) for i in 1:2100]
        for (α, β) in ((true, false), (-1, true), (0.5, -2.0))
            y, g = collect(range(-1, 1, 2100)), collect(1.0:6)
            @test mul!(copy(y), K, x, α, β) ≈ α * dense * x + β * y
            @test mul!(copy(g), K', f, α, β) ≈ α * dense' * f + β * g
        end
        # β = 0 overwrites whatever the output held.
        @test mul!(fill(NaN, 2100), K, x, true, false) ≈ dense * x
        @test mul!(fill(NaN, 6), K', f, true, false) ≈ dense' * f
    end

    @testset "Wrong sizes are refused" begin
        workspace = SystemWorkspace(_system_test_bodies(Float64), Float64)
        K = workspace.grand_kinematic_matrix
        @test_throws DimensionMismatch mul!(zeros(48), K, zeros(19))
        @test_throws DimensionMismatch mul!(zeros(47), K, zeros(20))
        @test_throws DimensionMismatch mul!(zeros(20), K', zeros(47))
        @test_throws DimensionMismatch mul!(zeros(19), K', zeros(48))
    end
end

@testset "Saddle-point system" begin
    system_of(workspace, mobility) =
        saddle_point_system(workspace, mobility, Ref(zero(UInt64)))

    @testset "Equals the matrix A, $(nameof(typeof(mobility)))" for mobility in
        (RPYMobility{Float64}(), RPBMobility{Float64}())

        prescribed(body, dof) = body == 2 && dof == 7
        workspace = SystemWorkspace(_system_test_bodies(Float64, prescribed), Float64)
        update_configuration!(workspace)
        n_rows, n_columns = size(workspace.grand_kinematic_matrix)
        M = zeros(n_rows, n_rows)
        for j in 1:n_rows
            force = [Float64(i == j) for i in 1:n_rows]
            apply_mobility!(view(M, :, j), mobility, workspace.blob_positions, force)
        end
        K = Matrix(workspace.grand_kinematic_matrix)
        A =[M -K; -K' zeros(n_columns, n_columns)]
        system = system_of(workspace, mobility)
        @test size(system) == size(A)
        @test eltype(system) == Float64
        @test issymmetric(system)
        @test Matrix(system) ≈ A
    end

    @testset "K work done during a GPU product gives the same result, $T" for T in
        (Float64, Float32)

        workspace = SystemWorkspace(_system_test_bodies(T), T)
        update_configuration!(workspace)
        mobility = RPYMobility{T}()
        plain = system_of(workspace, mobility)
        overlapped = system_of(workspace, _StandInGPUMobility(mobility))
        x = T[sin(5i) for i in 1:size(plain, 2)]
        for _ in 1:20
            @test overlapped * x ≈ plain * x
        end
    end

    @testset "Times the mobility" begin
        workspace = SystemWorkspace(_system_test_bodies(Float64), Float64)
        update_configuration!(workspace)
        x = ones(48 + 20)
        on_cpu = RPYMobility{Float64}()
        for mobility in (on_cpu, _StandInGPUMobility(on_cpu))
            time_ns = Ref(zero(UInt64))
            system = saddle_point_system(workspace, mobility, time_ns)
            system * x
            after_one = time_ns[]
            system * x
            @test 0 < after_one < time_ns[]
        end
    end

    @testset "Leaves the workspace's results alone" begin
        workspace = SystemWorkspace(_system_test_bodies(Float64), Float64)
        update_configuration!(workspace)
        fill!(workspace.blob_forces, 7)
        fill!(workspace.blob_velocities, 7)
        system_of(workspace, RPYMobility{Float64}()) * ones(68)
        @test all(==(7), workspace.blob_forces)
        @test all(==(7), workspace.blob_velocities)
    end

    @testset "Type stable and free of allocations, $T, $(nameof(M))" for
        T in (Float32, Float64), M in (RPYMobility, RPBMobility)

        # Every body type in one simulation.
        workspace = SystemWorkspace(_system_test_bodies(T), T)
        update_configuration!(workspace)
        system = @inferred system_of(workspace, M{T}())
        x, y = ones(T, 68), zeros(T, 68)
        @test (@inferred system.prod!(y, x)) === nothing
        product_bytes() = @allocated mul!(y, system, x)
        product_bytes()
        @test product_bytes() == 0
    end

    @testset "Updating the configuration allocates nothing" begin
        for bodies in (_system_test_bodies(Float64)[1:1], _system_test_bodies(Float64)[3:3])
            workspace = SystemWorkspace(bodies, Float64)
            update_bytes() = @allocated update_configuration!(workspace)
            update_bytes()
            @test update_bytes() == 0
        end
    end
end
