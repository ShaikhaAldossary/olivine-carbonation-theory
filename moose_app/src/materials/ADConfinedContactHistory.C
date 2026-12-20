// SPDX-License-Identifier: Apache-2.0
#include "ADConfinedContactHistory.h"

registerMooseObject("OlivineCarbonationApp", ADConfinedContactHistory);

InputParameters
ADConfinedContactHistory::validParams()
{
  auto params = Material::validParams();
  params.addRequiredParam<MaterialPropertyName>("base_piola", "Mineral aggregate first Piola stress");
  params.addRequiredParam<MaterialPropertyName>("deformation_gradient", "Skeleton deformation gradient");
  params.addRequiredParam<MaterialPropertyName>("progress", "Prescribed contact state from zero to one");
  params.addRequiredRangeCheckedParam<Real>("modulus", "modulus>=0", "Additional axial modulus, Pa");
  params.addRequiredRangeCheckedParam<Real>("lock_stretch", "lock_stretch>0", "Axial stretch at hold onset");
  params.addRequiredParam<MaterialPropertyName>("output_piola", "Combined first Piola stress");
  return params;
}

ADConfinedContactHistory::ADConfinedContactHistory(const InputParameters & parameters)
  : Material(parameters),
    _base(getADMaterialProperty<RankTwoTensor>("base_piola")),
    _F(getADMaterialProperty<RankTwoTensor>("deformation_gradient")),
    _progress(getADMaterialProperty<Real>("progress")),
    _modulus(getParam<Real>("modulus")),
    _lock_stretch(getParam<Real>("lock_stretch")),
    _combined(declareADProperty<RankTwoTensor>("output_piola"))
{
}

void
ADConfinedContactHistory::computeQpProperties()
{
  _combined[_qp] = _base[_qp];
  // d/dFxx of 0.5 * h * E * (Fxx - Flock)^2 per reference volume.
  _combined[_qp](0, 0) += _modulus * _progress[_qp] * (_F[_qp](0, 0) - _lock_stretch);
}
