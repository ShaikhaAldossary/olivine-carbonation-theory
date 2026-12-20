// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "Material.h"
#include "RankTwoTensor.h"

class ADConfinedCycleLag : public Material
{
public:
  static InputParameters validParams();
  ADConfinedCycleLag(const InputParameters & parameters);

protected:
  void computeQpProperties() override;
  const ADMaterialProperty<RankTwoTensor> & _base;
  const ADMaterialProperty<RankTwoTensor> & _F;
  const MaterialProperty<RankTwoTensor> & _old_F;
  const ADMaterialProperty<RankTwoTensor> & _minerals;
  const Real _scale;
  const Real _viscosity;
  const Real _hold_end;
  ADMaterialProperty<RankTwoTensor> & _P;
};
