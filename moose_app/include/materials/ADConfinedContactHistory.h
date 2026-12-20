// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "Material.h"
#include "RankTwoTensor.h"

/** Incremental axial contact energy for a confined, one-dimensional protocol. */
class ADConfinedContactHistory : public Material
{
public:
  static InputParameters validParams();
  ADConfinedContactHistory(const InputParameters & parameters);

protected:
  void computeQpProperties() override;
  const ADMaterialProperty<RankTwoTensor> & _base;
  const ADMaterialProperty<RankTwoTensor> & _F;
  const ADMaterialProperty<Real> & _progress;
  const Real _modulus;
  const Real _lock_stretch;
  ADMaterialProperty<RankTwoTensor> & _combined;
};
