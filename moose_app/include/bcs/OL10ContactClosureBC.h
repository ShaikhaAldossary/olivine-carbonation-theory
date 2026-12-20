// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "DirichletBCBase.h"

class Function;

/// Force-controlled lumped contact in series with the confined column.
/// Positive contact closure moves the supported end in the negative x direction.
class OL10ContactClosureBC : public DirichletBCBase
{
public:
  static InputParameters validParams();
  OL10ContactClosureBC(const InputParameters & parameters);

protected:
  Real computeQpValue() override;

  const Function & _stress;
  const Function & _lower;
  const Function & _upper;
  const PostprocessorValue & _old_support;
};
