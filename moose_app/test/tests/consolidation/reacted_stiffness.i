!include reaction_drainage.i
# Homogeneous confined material test. Both linear pressure DOFs are prescribed.
# The production pulse stops at t=4. All increments probe fixed mineral mass.
[Mesh]
  nx := 1
[]
[Functions]
  [traction_probe]
    type = PiecewiseLinear
    x = '0 5 6 7 8 9 10 16'
    y = '0 0 100000 -100000 50000 -50000 0 0'
  []
  [pressure_probe]
    type = PiecewiseLinear
    x = '0 10 11 12 13 14 15 16'
    y = '0 0 100000 -100000 50000 -50000 0 0'
  []
[]
[Materials]
  [probe_load]
    type = ADGenericFunctionVectorMaterial
    prop_names = probe_traction
    prop_values = 'traction_probe 0 0'
  []
[]
[BCs]
  inactive = drain_top
  [load_top]
    traction := probe_traction
  []
  [uniform_pressure]
    type = FunctionDirichletBC
    variable = p
    function = pressure_probe
    boundary = 'left right'
  []
[]
[Postprocessors]
  [mean_biot]
    type = ADElementAverageMaterialProperty
    mat_prop = B
  []
[]
[Executioner]
  nl_abs_tol := 1e-10
[]
