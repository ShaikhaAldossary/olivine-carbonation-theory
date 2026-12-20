// SPDX-License-Identifier: Apache-2.0
#include "ADConfinedCycleLag.h"
registerMooseObject("OlivineCarbonationApp", ADConfinedCycleLag);

InputParameters
ADConfinedCycleLag::validParams()
{
  auto p = Material::validParams();
  p.addRequiredParam<MaterialPropertyName>("base_piola", "Equilibrium axial contact and mineral stress");
  p.addRequiredParam<MaterialPropertyName>("deformation_gradient", "Skeleton deformation gradient");
  p.addRequiredRangeCheckedParam<Real>("axial_viscosity","axial_viscosity>=0","Pa times the deck time unit");
  p.addRequiredParam<Real>("hold_end","End of the separately modeled first high-load hold");
  p.addRequiredParam<MaterialPropertyName>("output_piola","Combined first Piola stress");
  return p;
}

ADConfinedCycleLag::ADConfinedCycleLag(const InputParameters & p)
  : Material(p),
    _base(getADMaterialProperty<RankTwoTensor>("base_piola")),
    _F(getADMaterialProperty<RankTwoTensor>("deformation_gradient")),
    _old_F(getMaterialPropertyOld<RankTwoTensor>("deformation_gradient")),
    _viscosity(getParam<Real>("axial_viscosity")),
    _hold_end(getParam<Real>("hold_end")),
    _P(declareADProperty<RankTwoTensor>("output_piola"))
{
}

void
ADConfinedCycleLag::computeQpProperties()
{
  _P[_qp] = _base[_qp];
  if (_t > _hold_end && _dt > 0)
    _P[_qp](0,0) += _viscosity * (_F[_qp](0,0) - _old_F[_qp](0,0)) / _dt;
}
