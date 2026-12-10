// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "Material.h"
#include "RankTwoTensor.h"

class ADConsolidationWater : public Material
{
public:
  static InputParameters validParams();
  ADConsolidationWater(const InputParameters & parameters);

protected:
  void initQpStatefulProperties() override { computeQpProperties(); }
  void computeQpProperties() override;
  const ADVariableValue & _pressure;
  const ADVariableGradient & _gradient;
  const ADVariableValue & _solid_fraction;
  const ADMaterialProperty<Real> & _jacobian;
  const ADMaterialProperty<RankTwoTensor> & _inverse;
  const Real _reference_density;
  const Real _bulk_modulus;
  const Real _mobility;
  ADMaterialProperty<Real> & _porosity;
  ADMaterialProperty<Real> & _density;
  ADMaterialProperty<Real> & _partial_density;
  ADMaterialProperty<RealVectorValue> & _flux;
};
