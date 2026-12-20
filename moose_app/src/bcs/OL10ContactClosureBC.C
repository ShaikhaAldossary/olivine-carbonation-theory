// SPDX-License-Identifier: Apache-2.0
#include "OL10ContactClosureBC.h"
#include "Function.h"
#include <algorithm>

registerMooseObject("OlivineCarbonationApp", OL10ContactClosureBC);

InputParameters
OL10ContactClosureBC::validParams()
{
  auto params = DirichletBCBase::validParams();
  params.addRequiredParam<FunctionName>("effective_mpa", "Imposed effective compression in MPa against time");
  params.addRequiredParam<FunctionName>("lower", "Lower closure bound in metres against stress in MPa");
  params.addRequiredParam<FunctionName>("upper", "Upper closure bound in metres against stress in MPa");
  params.addRequiredParam<PostprocessorName>("support", "Signed displacement at this support at the previous converged step");
  return params;
}

OL10ContactClosureBC::OL10ContactClosureBC(const InputParameters & params)
  : DirichletBCBase(params),
    _stress(getFunction("effective_mpa")),
    _lower(getFunction("lower")),
    _upper(getFunction("upper")),
    _old_support(getPostprocessorValueOld("support"))
{
}

Real
OL10ContactClosureBC::computeQpValue()
{
  const Real pressure = _stress.value(_t, *_current_node);
  const Real lower = _lower.value(pressure, *_current_node);
  const Real upper = _upper.value(pressure, *_current_node);
  if (lower > upper)
    mooseError("OL-10 contact closure bounds cross at ", pressure, " MPa.");
  return -std::clamp(-_old_support, lower, upper);
}
