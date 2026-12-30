using LinearAlgebra
using StaticArrays
using Test

using Multiblob

# Bead-spring dumbbell: two single-blob beads joined by a massless linear
# spring — the first dynamical body (its elastic energy generates part of its
# own generalised force). Contracts under test:
#   specs/bodies/bead_spring_dumbbell.md (type, maps, packing, state update)
#   theory/dynamical-bodies/bead_spring_dumbbell.md (formulas, cited per set)
#   specs/bodies/body.md §Elastic generalised force
#   specs/solver/simulation_loop.md §3, §6 (elastic RHS path, via relaxation)

# Local helper: spring direction e(q) = R(q) x̂ from the body's stored
# orientation — specs/bodies/bead_spring_dumbbell.md §Core Idea.
function _spring_direction(body::BeadSpringDumbbell{T}) where {T}
    return rotate(body.orientation, SVector{3,T}(1, 0, 0))
end

@testset "BeadSpringDumbbell" begin

    @testset "Construction and geometry" begin
        T = Float64
        spring_constant = T(2)
        resting_length = T(3)
        first_bead_position = SVector{3,T}(1, -2, 0.5)

        # Non-unit direction is normalised; bead 2 sits at x₁ + l·e with
        # l = resting_length by default — spec §Core Idea, §Constructor.
        body = BeadSpringDumbbell(
            spring_constant, resting_length, first_bead_position,
            SVector{3,T}(0, 0, 2),
        )
        @test blob_count(body) == 2
        @test phase_dof_count(body) == 7
        @test body.spring_length == resting_length
        @test _spring_direction(body) ≈ SVector{3,T}(0, 0, 1) atol = 1e-14

        positions = zeros(T, 6)
        write_blob_positions!(positions, body, 1:2)
        @test positions[1:3] ≈ Vector(first_bead_position) atol = 1e-14
        @test positions[4:6] ≈
            Vector(first_bead_position + resting_length * SVector{3,T}(0, 0, 1)) atol =
            1e-14

        # A generic direction reproduces its own normalisation.
        direction = SVector{3,T}(1, 1, 1)
        body_diag = BeadSpringDumbbell(
            spring_constant, resting_length, first_bead_position, direction,
        )
        @test _spring_direction(body_diag) ≈ direction / norm(direction) atol = 1e-14

        # Antiparallel direction picks the fixed 180° rotation — spec §Constructor.
        body_anti = BeadSpringDumbbell(
            spring_constant, resting_length, first_bead_position,
            SVector{3,T}(-2, 0, 0),
        )
        @test _spring_direction(body_anti) ≈ SVector{3,T}(-1, 0, 0) atol = 1e-14

        # initial_length keyword overrides the resting-length default.
        body_stretched = BeadSpringDumbbell(
            spring_constant, resting_length, first_bead_position,
            SVector{3,T}(1, 0, 0);
            initial_length = T(4),
        )
        @test body_stretched.spring_length == T(4)

        # Validation — spec §Constructor.
        @test_throws ArgumentError BeadSpringDumbbell(
            zero(T), resting_length, first_bead_position, SVector{3,T}(1, 0, 0),
        )
        @test_throws ArgumentError BeadSpringDumbbell(
            spring_constant, zero(T), first_bead_position, SVector{3,T}(1, 0, 0),
        )
        @test_throws ArgumentError BeadSpringDumbbell(
            spring_constant, resting_length, first_bead_position,
            SVector{3,T}(1, 0, 0);
            initial_length = zero(T),
        )
        @test_throws ArgumentError BeadSpringDumbbell(
            spring_constant, resting_length, first_bead_position,
            SVector{3,T}(0, 0, 0),
        )

        # Parameters record the physical, constructive inputs —
        # spec §Constructor; specs/data-handling/prescriptions.md §Body Parameters.
        params = body_parameters(body_stretched)
        @test params["kind"] == "BeadSpringDumbbell"
        @test params["spring_constant"] == spring_constant
        @test params["resting_length"] == resting_length
        @test params["initial_length"] == T(4)
        @test params["direction"] ≈ [1, 0, 0] atol = 1e-14

        # Default prescriptions: all u-type zero (a free dumbbell driven only
        # by its own elasticity) — spec §Constructor.
        default_tuple = prescriptions(body)
        @test default_tuple isa NTuple{7,PrescribedGeneralisedForce{ConstantSource{T}}}
        axis_state = prescription_axis_state_vector(body)
        @test axis_state isa SVector{0,T}
        @test prescription_axis_bounds(body) == ()
        for j in 1:7
            @test evaluate(default_tuple[j].source, axis_state, zero(T)) == zero(T)
        end
    end

    @testset "Kinematics against the formula" begin
        # v¹ = v₁, v² = v₁ + l (ω × e) + l̇ e —
        # theory/dynamical-bodies/bead_spring_dumbbell.md §3.
        T = Float64
        spring_length = T(2.5)
        direction = SVector{3,T}(1, -2, 2)
        body = BeadSpringDumbbell(
            T(1), T(3), SVector{3,T}(0, 0, 0), direction;
            initial_length = spring_length,
        )
        unit_direction = direction / norm(direction)

        translational_velocity = SVector{3,T}(0.3, -1.1, 0.7)
        angular_velocity = SVector{3,T}(0.2, 0.5, -0.4)
        length_rate = T(0.9)
        phase_velocity = vcat(
            Vector(translational_velocity), Vector(angular_velocity), [length_rate],
        )

        blob_velocities = zeros(T, 6)
        apply_kinematics!(blob_velocities, body, phase_velocity, 1:2)
        expected_second = translational_velocity +
            spring_length * cross(angular_velocity, unit_direction) +
            length_rate * unit_direction
        @test blob_velocities[1:3] ≈ Vector(translational_velocity) atol = 1e-14
        @test blob_velocities[4:6] ≈ Vector(expected_second) atol = 1e-14

        # Accumulate (+=) semantics into an assigned global range —
        # specs/bodies/body.md §Kinematics.
        offset_velocities = ones(T, 12)
        apply_kinematics!(offset_velocities, body, phase_velocity, 3:4)
        @test offset_velocities[1:6] == ones(T, 6)
        @test offset_velocities[7:9] ≈ 1 .+ Vector(translational_velocity) atol = 1e-14
        @test offset_velocities[10:12] ≈ 1 .+ Vector(expected_second) atol = 1e-14
    end

    @testset "Adjoint via duality" begin
        # ⟨K ψ̇, Λ⟩ = ⟨ψ̇, Kᵀ Λ⟩ — the adjoint map of
        # theory/dynamical-bodies/bead_spring_dumbbell.md §4 must be the exact
        # transpose of the §3 kinematic map.
        T = Float64
        body = BeadSpringDumbbell(
            T(1), T(3), SVector{3,T}(0.4, 0.6, -1.0), SVector{3,T}(2, 1, -1);
            initial_length = T(1.8),
        )

        phase_velocity = T[0.3, -1.1, 0.7, 0.2, 0.5, -0.4, 0.9]
        blob_forces = T[0.5, -0.3, 0.2, 0.4, 0.1, -0.6]

        blob_velocities = zeros(T, 6)
        apply_kinematics!(blob_velocities, body, phase_velocity, 1:2)

        generalised_force = zeros(T, 7)
        apply_adjoint_kinematics!(
            generalised_force, body, blob_forces, 1:2, collect(1:7),
        )
        @test dot(blob_forces, blob_velocities) ≈
            dot(generalised_force, phase_velocity) atol = 1e-13

        # Selective contract at block granularity: the implementation skips
        # the force block when no selected DOF lies in 1:3, the torque block
        # when none lies in 4:6, and the axial entry when 7 is unselected —
        # specs/bodies/bead_spring_dumbbell.md §Adjoint Map. Entries in a
        # skipped block stay untouched; selected entries match the full call.
        _active_blocks(selected) = (
            any(d -> 1 <= d <= 3, selected),
            any(d -> 4 <= d <= 6, selected),
            7 in selected,
        )
        _block_of(j) = j <= 3 ? 1 : (j <= 6 ? 2 : 3)
        for selected in ([1, 2, 3], [4, 5, 6], [7], [2, 7], [4, 7])
            active = _active_blocks(selected)
            selective = zeros(T, 7)
            apply_adjoint_kinematics!(selective, body, blob_forces, 1:2, selected)
            for j in 1:7
                if j in selected
                    @test selective[j] ≈ generalised_force[j] atol = 1e-14
                elseif !active[_block_of(j)]
                    @test selective[j] == zero(T)
                end
            end
        end

        # Empty selection: early return, output untouched.
        untouched = fill(T(7), 7)
        apply_adjoint_kinematics!(untouched, body, blob_forces, 1:2, Int[])
        @test untouched == fill(T(7), 7)
    end

    @testset "Spin null direction" begin
        # K annihilates n = (0, e, 0) and the adjoint never produces spin
        # torque: e·Q₄:₆ = 0 for every Λ —
        # theory/dynamical-bodies/bead_spring_dumbbell.md §6.
        T = Float64
        body = BeadSpringDumbbell(
            T(1), T(3), SVector{3,T}(0, 0, 0), SVector{3,T}(1, 2, -0.5);
            initial_length = T(2.2),
        )
        unit_direction = _spring_direction(body)

        null_phase_velocity = vcat([0.0, 0.0, 0.0], Vector(unit_direction), [0.0])
        blob_velocities = zeros(T, 6)
        apply_kinematics!(blob_velocities, body, null_phase_velocity, 1:2)
        @test blob_velocities ≈ zeros(T, 6) atol = 1e-14

        blob_forces = T[0.5, -0.3, 0.2, 0.4, 0.1, -0.6]
        generalised_force = zeros(T, 7)
        apply_adjoint_kinematics!(
            generalised_force, body, blob_forces, 1:2, collect(1:7),
        )
        torque = SVector{3,T}(
            generalised_force[4], generalised_force[5], generalised_force[6],
        )
        @test abs(dot(unit_direction, torque)) < 1e-14
    end

    @testset "Elastic generalised force" begin
        # Q_elastic = (0, 0, -k(l - l₀)) on the axial DOF only —
        # theory/dynamical-bodies/bead_spring_dumbbell.md §5;
        # accumulate semantics per specs/bodies/body.md §Elastic generalised force.
        T = Float64
        spring_constant = T(2)
        resting_length = T(3)
        stretched_length = T(4.5)
        body = BeadSpringDumbbell(
            spring_constant, resting_length, SVector{3,T}(0, 0, 0),
            SVector{3,T}(1, 0, 0);
            initial_length = stretched_length,
        )

        generalised_force = T[1, 2, 3, 4, 5, 6, 7]
        result = add_elastic_generalised_force!(generalised_force, body)
        @test result === nothing
        @test generalised_force[1:6] == T[1, 2, 3, 4, 5, 6]
        @test generalised_force[7] ≈
            7 - spring_constant * (stretched_length - resting_length) atol = 1e-14

        # Compressed spring pushes outward: Q₇ = -k(l - l₀) > 0 for l < l₀.
        body_compressed = BeadSpringDumbbell(
            spring_constant, resting_length, SVector{3,T}(0, 0, 0),
            SVector{3,T}(1, 0, 0);
            initial_length = T(2),
        )
        compressed_force = zeros(T, 7)
        add_elastic_generalised_force!(compressed_force, body_compressed)
        @test compressed_force[7] ≈ spring_constant * (resting_length - T(2)) atol =
            1e-14

        # Hot-path contract: allocation-free — spec §Elastic Generalised Force.
        add_elastic_generalised_force!(generalised_force, body)  # warmup
        @test (@allocated add_elastic_generalised_force!(
            generalised_force, body,
        )) == 0
    end

    @testset "Phase state packing and state update" begin
        # 8 packed scalars: x₁, q0, qv, l — spec §Phase State Packing.
        T = Float64
        body = BeadSpringDumbbell(
            T(1), T(3), SVector{3,T}(1, 2, 3), SVector{3,T}(1, 0, 0);
            initial_length = T(2),
        )
        @test phase_state_count(body) == 8

        buffer = zeros(T, 10)
        next_offset = pack_phase_state!(buffer, body, 1)
        @test next_offset == 9
        @test buffer[2:4] ≈ [1, 2, 3] atol = 1e-14
        @test buffer[5] ≈ body.orientation.q0 atol = 1e-14
        @test buffer[6:8] ≈ Vector(body.orientation.qv) atol = 1e-14
        @test buffer[9] ≈ T(2) atol = 1e-14
        @test buffer[1] == zero(T)
        @test buffer[10] == zero(T)

        # State update: explicit Euler on x₁ and l; quaternion exponential-map
        # update from ω — spec §State Update,
        # theory/quaternions/quaternion_time_integration.md §4.2.
        dt = T(0.5)
        angular_speed = T(π) / 2
        phase_velocity = T[2, 4, 0, 0, 0, angular_speed, 3]
        update_state!(body, phase_velocity, dt)
        @test body.first_bead_position ≈ SVector{3,T}(2, 4, 3) atol = 1e-14
        @test body.spring_length ≈ T(3.5) atol = 1e-14
        # dt·ω = (0, 0, π/4) rotates e = x̂ by 45° in the xy-plane.
        expected_direction = SVector{3,T}(cos(T(π) / 4), sin(T(π) / 4), 0)
        @test _spring_direction(body) ≈ expected_direction atol = 1e-14
        @test is_unit_quaternion(body.orientation)
    end

    @testset "Closed-form relaxation regression" begin
        # A free dumbbell relaxes along the scalar ODE
        #   l̇ = -2 k (l - l₀) (μ_self - μ∥(l)),
        # with stationary midpoint, constant direction, and ω = 0 up to the
        # spin gauge — theory/dynamical-bodies/bead_spring_dumbbell.md §7.
        # The mobility factors are written inline from the published RPY
        # tensor (theory/mobility/rpy.md §2, nondimensional a = μ = 1), NOT
        # taken from the production kernel — independent physics check:
        #   μ_self = 1/(6π),   μ∥(r) = (1 - 2/(3r²)) / (4πr)   for r ≥ 2a.
        T = Float64
        mu_self = 1 / (6 * T(π))
        mu_parallel(r) = (1 - 2 / (3 * r^2)) / (4 * T(π) * r)
        length_rate(l, k, l0) = -2 * k * (l - l0) * (mu_self - mu_parallel(l))

        spring_constant = T(1)
        resting_length = T(3)
        direction = SVector{3,T}(1, 2, -0.5)  # off-axis initial direction
        unit_direction = direction / norm(direction)

        # Stretched and compressed starts; separations stay > 2a = 2 so the
        # far-field RPY branch (and the inline μ∥ formula) applies throughout.
        for (initial_length, n_steps) in ((T(4.0), 250), (T(2.5), 200))
            body = BeadSpringDumbbell(
                spring_constant, resting_length, SVector{3,T}(0.3, -0.2, 0.1),
                direction;
                initial_length = initial_length,
            )
            workspace = SystemWorkspace((body,), T)
            sim = Simulation(
                workspace, RPYMobility{T}(), ExplicitEulerIntegrator();
                solver_config = SolverConfig{T}(
                    # Without the absolute tolerance, 1e-12 of the starting
                    # residual is below round-off.
                    relative_tolerance = T(1e-12), absolute_tolerance = T(1e-14),
                ),
            )
            advance_timestep!(sim, zero(T))

            dt = T(0.1)
            reference_length = initial_length
            lengths = T[body.spring_length]
            max_rate_error = zero(T)
            max_midpoint_speed = zero(T)
            max_angular_speed = zero(T)
            max_force_error = zero(T)
            for _ in 1:n_steps
                # Same-scheme reference: explicit Euler on the scalar ODE.
                reference_length += dt * length_rate(
                    reference_length, spring_constant, resting_length,
                )
                advance_timestep!(sim, dt)

                current_length = body.spring_length
                push!(lengths, current_length)
                phase_velocity = workspace.phase_velocity_u

                # l̇ matches the ODE right-hand side at the current length.
                rate_error = abs(
                    phase_velocity[7] - length_rate(
                        current_length, spring_constant, resting_length,
                    ),
                )
                max_rate_error = max(max_rate_error, rate_error)

                # Midpoint stationary: v₁ = -(l̇/2) e — theory §7.
                first_velocity = SVector{3,T}(
                    phase_velocity[1], phase_velocity[2], phase_velocity[3],
                )
                midpoint_velocity = first_velocity +
                    phase_velocity[7] / 2 * unit_direction
                max_midpoint_speed = max(max_midpoint_speed, norm(midpoint_velocity))

                # ω = 0 up to the spin gauge (theory §6-7).
                angular_velocity = SVector{3,T}(
                    phase_velocity[4], phase_velocity[5], phase_velocity[6],
                )
                max_angular_speed = max(max_angular_speed, norm(angular_velocity))

                # Blob forces: λ² = -k(l - l₀) e, λ¹ = -λ² — theory §7.
                second_force = SVector{3,T}(
                    workspace.blob_forces[4],
                    workspace.blob_forces[5],
                    workspace.blob_forces[6],
                )
                first_force = SVector{3,T}(
                    workspace.blob_forces[1],
                    workspace.blob_forces[2],
                    workspace.blob_forces[3],
                )
                expected_second = -spring_constant *
                    (current_length - resting_length) * unit_direction
                max_force_error = max(
                    max_force_error,
                    norm(second_force - expected_second),
                    norm(first_force + second_force),
                )
            end

            # Trajectory tracks the same-scheme scalar reference to solver
            # tolerance (relative tolerance 1e-12, mildly amplified over the run).
            @test body.spring_length ≈ reference_length rtol = 1e-8
            @test max_rate_error < 1e-9
            @test max_midpoint_speed < 1e-9
            @test max_angular_speed < 1e-9
            @test max_force_error < 1e-8

            # Monotonic relaxation towards l₀: the elastic energy
            # U = ½k(l-l₀)² decays since dU/dt = -ΛᵀMΛ ≤ 0 (M is PSD).
            extension = abs.(lengths .- resting_length)
            @test all(d -> d <= 1e-12, diff(extension))
            # ≥ ~1 relaxation time elapsed (τ = 1/(2k(μ_self - μ∥(l₀))) ≈ 17.6)
            @test extension[end] < T(0.5) * extension[1]

            # Direction constant over the run (up to the spin gauge).
            @test _spring_direction(body) ≈ unit_direction atol = 1e-8
        end
    end

    @testset "Mixed population: rigid sphere + dumbbells" begin
        # Heterogeneous body tuple in one workspace: deterministic indexing,
        # statically resolved hot path, allocation-free operator —
        # specs/bodies/bead_spring_dumbbell.md §Performance Notes,
        # specs/solver/simulation_loop.md §Type stability of the bundle.
        T = Float64
        zero_force = PrescribedGeneralisedForce(ConstantSource(zero(T)))
        sphere = RigidSphere(
            8, T(2), SVector{3,T}(0, 0, 12), Orientation{T}(),
            ntuple(_ -> zero_force, Val(6)),
        )
        dumbbell_a = BeadSpringDumbbell(
            T(1), T(3), SVector{3,T}(8, 0, 0), SVector{3,T}(0, 1, 0);
            initial_length = T(4),
        )
        dumbbell_b = BeadSpringDumbbell(
            T(2), T(2.5), SVector{3,T}(-8, 0, 0), SVector{3,T}(1, 1, 0),
        )
        workspace = SystemWorkspace((sphere, dumbbell_a, dumbbell_b), T)

        # Deterministic global layout — specs/array-layout/indexing_and_state.md.
        @test workspace.body_blob_ranges == [1:8, 9:10, 11:12]
        @test workspace.body_phase_ranges == [1:6, 7:13, 14:20]
        @test workspace.body_unknown_packed_start == [1, 7, 14]
        @test workspace.n_blobs == 12
        @test workspace.n_unknown_dofs == 20
        @test workspace.total_phase_dof_count == 20

        sim = Simulation(
            workspace, RPYMobility{T}(), ExplicitEulerIntegrator();
            solver_config = SolverConfig{T}(relative_tolerance = T(1e-10)),
        )
        for i in eachindex(workspace.bodies)
            write_blob_positions!(
                workspace.blob_positions, workspace.bodies[i],
                workspace.body_blob_ranges[i],
            )
        end
        total_size = 3 * workspace.n_blobs + workspace.n_unknown_dofs
        x = zeros(T, total_size)
        y = zeros(T, total_size)
        x[1] = one(T)

        result = @inferred apply_saddle_point!(y, sim.saddle, x)
        @test result === nothing

        count_bytes() = @allocated apply_saddle_point!(y, sim.saddle, x)
        count_bytes()  # warmup
        @test count_bytes() == 0

        # End-to-end smoke: priming solve + one step; the stretched dumbbell
        # starts relaxing while the resting one stays near its resting length
        # (not exactly at it: the relaxing dumbbell's flow field weakly
        # strains its neighbour — an O(10⁻⁵) physical hydrodynamic coupling
        # at this separation, not solver noise).
        advance_timestep!(sim, zero(T))
        advance_timestep!(sim, T(0.05))
        @test dumbbell_a.spring_length < T(4)
        @test dumbbell_b.spring_length ≈ T(2.5) atol = 1e-4
        @test is_unit_quaternion(dumbbell_a.orientation)
        @test is_unit_quaternion(dumbbell_b.orientation)
    end

    @testset "Builder integration" begin
        # `eltype(body)` is a derived interface view with a default on
        # `AbstractBody`, so `PhysicsConfig` resolves the element type of any
        # conforming body without per-type registration —
        # specs/bodies/body.md §Element type.
        T = Float64
        dumbbell = BeadSpringDumbbell(
            T(1), T(3), SVector{3,T}(0, 0, 0), SVector{3,T}(1, 0, 0),
        )
        @test eltype(dumbbell) === T
        physics = PhysicsConfig(bodies = (dumbbell,), domain = FreeSpace())
        @test physics isa PhysicsConfig
        @test physics.mobility isa RPYMobility{T}
    end

end
