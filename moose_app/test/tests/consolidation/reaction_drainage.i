!include column.i
# Mechanical forcing: prescribed positive silica extent for 0 < t <= 4 s.
# Rates are per reference volume. Mass transferred to solid equals net
# aqueous mass loss for H4SiO4 -> SiO2 + 2 H2O. This is a phase-sum test.
[Functions]
  [extent]
    type = ParsedFunction
    symbol_names = amplitude
    symbol_values = 1
    expression = 'if(t>1e-9 & t<4.000000001,amplitude*0.001/(4*0.060083),0)'
  []
[]
[Materials]
  [load]
    prop_values := '0 0 0'
  []
  [extent_rate]
    type = ADGenericFunctionMaterial
    prop_names = r_ref
    prop_values = extent
  []
  [solid_source]
    type = ADParsedMaterial
    property_name = solid_gain
    material_property_names = r_ref
    expression = '0.060083*r_ref'
  []
  [fluid_source]
    type = ADParsedMaterial
    property_name = fluid_gain
    material_property_names = solid_gain
    expression = '-solid_gain'
  []
  [current_fluid_source]
    type = ADParsedMaterial
    property_name = current_gain
    material_property_names = 'fluid_gain solid_reference_J'
    expression = 'fluid_gain/solid_reference_J'
  []
  [reference_pore_volume]
    type = ADParsedMaterial
    property_name = pore_volume
    material_property_names = 'solid_reference_J water_fraction'
    expression = 'solid_reference_J*water_fraction'
  []
[]
[Kernels]
  [darcy]
    source := fluid_gain
  []
  [solid_exchange]
    type = ADReferenceSpeciesBalance
    variable = phi
    source = solid_gain
  []
  [momentum]
    fluid_production := current_gain
  []
[]
[Controls]
  inactive = open_drain
[]
[BCs]
  [drain_top]
    enable := true
  []
[]
[Postprocessors]
  [pore_volume_m3]
    type = ADElementIntegralMaterialProperty
    mat_prop = pore_volume
  []
[]
[Executioner]
  start_time := -0.03125
  dt := 0.03125
  end_time := 32
[]
