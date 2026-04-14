
The full list of SKILL files
What each one covers in one sentence
The dependency graph — which skills depend on which
Which skills are pure mathematics, which are computational, which are both

SKILL_*.md (leaves)	Instruction	Pure math/computation, no dependencies	After OVERVIEW
SKILL_*.md (roots)	Instruction	Wiring, assembly, integration	After leaves are done

SKILL_oseen_burgers_tensor          [leaf, pure computation]
SKILL_blake_tensor                  [leaf, pure computation]
    └── SKILL_RPY_tensor            [depends on oseen_burgers]
            └── SKILL_mobility_tensor [depends on RPY, blake]

SKILL_rotation_representation       [leaf, pure computation]
    └── SKILL_rigid_body_kinematics [depends on rotation]
        └── SKILL_kinematic_tensor  [depends on rigid_body_kinematics]
            └── SKILL_kinematic_matrix_assembly [depends on kinematic_tensor]
                └── SKILL_composite_body_assembly [depends on kinematic_matrix_assembly]

SKILL_multibob_discretisation       [leaf, mathematical + computational]

SKILL_saddle_point_system           [depends on mobility_tensor,
                                     kinematic_matrix_assembly]

SKILL_cilium_geometry               [leaf, mathematical + computational]
    └── SKILL_cilium_kinematic_tensor [depends on cilium_geometry]
        └── SKILL_composite_body_assembly [also depends on this]

SKILL_model_tuning                  [depends on mobility_tensor,
                                     cilium_kinematic_tensor, blake_tensor]

SKILL_time_integration              [depends on saddle_point_system]

SKILL_metachronal_wave_analysis     [leaf, post-processing only]