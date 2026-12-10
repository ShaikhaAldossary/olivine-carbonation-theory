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
  [load]
    type := ADGenericFunctionVectorMaterial
    prop_values := 'traction_probe 0 0'
  []
[]
[BCs]
  inactive = drain_top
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
  start_time := -0.25
  dt := 0.25
  end_time := 16
  nl_abs_tol := 1e-10
[]
