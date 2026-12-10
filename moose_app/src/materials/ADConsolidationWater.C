// SPDX-License-Identifier: Apache-2.0
#include "ADConsolidationWater.h"
#include <cmath>

registerMooseObject("OlivineCarbonationApp", ADConsolidationWater);

InputParameters
ADConsolidationWater::validParams()
{
  auto p = Material::validParams();
  p.addClassDescription("Single isothermal fluid for the nonreactive consolidation test.");
  p.addRequiredCoupledVar("pressure", "Gauge pressure in Pa");
  p.addRequiredCoupledVar("solid_fraction", "Current volume fraction of the single mineral");
  p.addRequiredRangeCheckedParam<Real>("reference_density", "reference_density>0", "kg/m^3");
  p.addRequiredRangeCheckedParam<Real>("bulk_modulus", "bulk_modulus>0", "Pa");
  p.addRequiredRangeCheckedParam<Real>("mobility", "mobility>0", "Permeability / viscosity");
  return p;
}

ADConsolidationWater::ADConsolidationWater(const InputParameters & p)
  : Material(p),
    _pressure(adCoupledValue("pressure")),
    _gradient(adCoupledGradient("pressure")),
    _solid_fraction(adCoupledValue("solid_fraction")),
    _jacobian(getADMaterialProperty<Real>("solid_reference_J")),
    _inverse(getADMaterialProperty<RankTwoTensor>("solid_reference_F_inv")),
    _reference_density(getParam<Real>("reference_density")),
    _bulk_modulus(getParam<Real>("bulk_modulus")),
    _mobility(getParam<Real>("mobility")),
    _porosity(declareADProperty<Real>("water_fraction")),
    _density(declareADProperty<Real>("water_density")),
    _partial_density(declareADProperty<Real>("partial_water_density")),
    _flux(declareADProperty<RealVectorValue>("water_flux"))
{
  getMaterialPropertyOld<Real>("solid_reference_J");
  getMaterialPropertyOld<RankTwoTensor>("solid_reference_F_inv");
}

void
ADConsolidationWater::computeQpProperties()
{
  using std::exp;
  _porosity[_qp] = 1.0 - _solid_fraction[_qp];
  _density[_qp] = _reference_density * exp(_pressure[_qp] / _bulk_modulus);
  _partial_density[_qp] = _porosity[_qp] * _density[_qp];
  // Reference mass flux: pull the pressure gradient forward and Darcy flux back.
  _flux[_qp] = -_jacobian[_qp] * _density[_qp] * _mobility *
                (_inverse[_qp] * (_inverse[_qp].transpose() * _gradient[_qp]));
}
