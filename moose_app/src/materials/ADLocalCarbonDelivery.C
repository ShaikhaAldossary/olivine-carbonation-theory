// SPDX-License-Identifier: Apache-2.0
// Isolated diagnostic: actual local through-flow available carbon, in
// kg magnesite equivalent per reference mixture m^3 per deck hour.
#include "Material.h"

class ADLocalCarbonDelivery : public Material
{
public:
  static InputParameters validParams();
  ADLocalCarbonDelivery(const InputParameters & parameters);
protected:
  void computeQpProperties() override;
  const ADMaterialProperty<RealVectorValue> & _grad;
  const ADMaterialProperty<Real> & _kr;
  const ADMaterialProperty<Real> & _active;
  const Real _height;
  const Real _scale;
  ADMaterialProperty<Real> & _delivery;
};
registerMooseObject("OlivineCarbonationApp", ADLocalCarbonDelivery);

InputParameters
ADLocalCarbonDelivery::validParams()
{
  auto p = Material::validParams();
  p.addRequiredParam<MaterialPropertyName>("pressure_gradient", "Reference pressure gradient");
  p.addRequiredParam<MaterialPropertyName>("relative_permeability", "Relative hydraulic conductivity");
  p.addRequiredParam<MaterialPropertyName>("active_dp", "Reactive stage mask, positive during inflow");
  p.addRequiredRangeCheckedParam<Real>("height", "height>0", "Initial specimen height, m");
  p.addRequiredRangeCheckedParam<Real>("scale", "scale>0", "Archived delivery coefficient");
  p.addRequiredParam<MaterialPropertyName>("output", "Available carbon delivery");
  return p;
}

ADLocalCarbonDelivery::ADLocalCarbonDelivery(const InputParameters & parameters)
  : Material(parameters),
    _grad(getADMaterialProperty<RealVectorValue>("pressure_gradient")),
    _kr(getADMaterialProperty<Real>("relative_permeability")),
    _active(getADMaterialProperty<Real>("active_dp")),
    _height(getParam<Real>("height")),
    _scale(getParam<Real>("scale")),
    _delivery(declareADProperty<Real>("output"))
{
}
void
ADLocalCarbonDelivery::computeQpProperties()
{
  // Flow is left-to-right in the archived specimen. No reactive supply
  // before or after Step VI. The AD pressure gradient couples the actual
  // pressure field to reaction delivery instead of prescribing a flux.
  _delivery[_qp] = 0.0;
  if (_active[_qp] > 0.0)
  {
    const ADReal q = -_scale * _height * _kr[_qp] * _grad[_qp](0);
    if (q > 0.0)
      _delivery[_qp] = q;
  }
}
