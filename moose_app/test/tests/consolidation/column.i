# Bottom x=0; drained top x=0.1. First step ends at t=0 under sealed load.
[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 40
  xmax = 0.1
  elem_type = EDGE3
[]
[Variables]
  [u]
    scaling = 0.0001
    order = SECOND
  []
  [p]
    scaling = 1e5
  []
  [phi]
    scaling = 1e4
    initial_condition = 0.75
  []
[]
[AuxVariables]
  [water_residual]
  []
  [force_residual]
    order = SECOND
  []
[]
[Materials]
  [kinematics]
    type = ADSolidReferenceKinematics
    displacements = u
  []
  [pressure]
    type = ADOlivineReconstruction
    backbone = p
    value = pressure
    gradient = grad_pressure
  []
  [fraction]
    type = ADOlivineReconstruction
    backbone = phi
    value = solid_phi
    gradient = grad_solid_phi
  []
  [mineral]
    type = ADLogarithmicMinerals
    deformation_gradient = solid_reference_F
    jacobian = solid_reference_J
    pressure = pressure
    volume_fractions = solid_phi
    reference_fractions = 0.75
    reference_densities = 3300
    allocated_bulk_moduli = 6e9
    mineral_bulk_moduli = 60e9
    shear_moduli = 4e9
    densities = grain_density
    mineral_jacobians = grain_J
    stress = P
    biot = B
  []
  [water]
    type = ADConsolidationWater
    pressure = p
    solid_fraction = phi
    reference_density = 1000
    bulk_modulus = 2e9
    mobility = 1e-13
  []
  [solid_mass]
    type = ADReferenceMass
    jacobian = solid_reference_J
    volume_fraction = solid_phi
    density = grain_density
    storage = solid_mass
  []
  [water_mass]
    type = ADReferenceMass
    jacobian = solid_reference_J
    volume_fraction = water_fraction
    density = water_density
    storage = water_mass
  []
  [load]
    type = ADGenericConstantVectorMaterial
    prop_names = traction
    prop_values = '-10000 0 0'
  []
  [zero_source]
    type = ADGenericConstantMaterial
    prop_names = source
    prop_values = 0
  []
[]
[Kernels]
  [momentum]
    type = ADCarbonationMomentum
    save_in = force_residual
    variable = u
    component = 0
    stress = P
    deformation_gradient = solid_reference_F
    jacobian = solid_reference_J
    # Density multiplies zero gravity in this benchmark.
    density = partial_water_density
    fluid_density = partial_water_density
    fluid_production = source
    relative_flux = water_flux
  []
  [solid_storage]
    type = ADReferenceMassStorage
    variable = phi
    storage = solid_mass
  []
  [water_storage]
    type = ADReferenceMassStorage
    variable = p
    storage = water_mass
    save_in = water_residual
  []
  [darcy]
    type = ADReferenceSpeciesBalance
    variable = p
    flux = water_flux
    save_in = water_residual
    source = source
  []
[]
[BCs]
  [fixed_bottom]
    type = DirichletBC
    boundary = left
    variable = u
    value = 0
  []
  [load_top]
    type = ADReferenceTraction
    boundary = right
    variable = u
    component = 0
    traction = traction
  []
  [drain_top]
    type = DirichletBC
    boundary = right
    variable = p
    value = 0
    enable = false
  []
[]
[Controls]
  [open_drain]
    type = TimePeriod
    enable_objects = 'BCs::drain_top'
    start_time = 0.00001
    end_time = 1000
    set_sync_times = false
    execute_on = TIMESTEP_BEGIN
  []
[]
[Postprocessors]
  [top_water_residual_kg_s]
    type = PointValue
    variable = water_residual
    point = '0.1 0 0'
  []
  [bottom_reaction_N]
    type = PointValue
    variable = force_residual
    point = '0 0 0'
  []
  [bottom_Pa]
    type = PointValue
    variable = p
    point = '0 0 0'
  []
  [mid_Pa]
    type = PointValue
    variable = p
    point = '0.05 0 0'
  []
  [top_u_m]
    type = PointValue
    variable = u
    point = '0.1 0 0'
  []
  [solid_mass_kg]
    type = ADElementIntegralMaterialProperty
    mat_prop = solid_mass
  []
  [water_mass_kg]
    type = ADElementIntegralMaterialProperty
    mat_prop = water_mass
  []
[]
[Preconditioning]
  [fully_coupled]
    type = SMP
    full = true
  []
[]
[Executioner]
  type = Transient
  solve_type = NEWTON
  scheme = implicit-euler
  start_time = -0.05420833333333334
  dt = 0.05420833333333334
  end_time = 65.05
  automatic_scaling = false
  nl_rel_tol = 1e-10
  nl_abs_tol = 1e-8
  petsc_options_iname = '-ksp_type -pc_type'
  petsc_options_value = 'preonly lu'
[]
[Outputs]
  csv = true
[]
