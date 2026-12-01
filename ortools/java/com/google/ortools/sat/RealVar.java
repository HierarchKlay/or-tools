// Copyright 2010-2025 Google LLC
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

package com.google.ortools.sat;

/** A continuous variable. Its finite domain endpoints denote closed bounds over the reals. */
public final class RealVar implements NumericVariable {
  private final CpModelProto.Builder model;
  private final int index;
  private final IntegerVariableProto.Builder variable;

  RealVar(CpModelProto.Builder model, int index) {
    this.model = model;
    this.index = index;
    this.variable = model.getVariablesBuilder(index);
    if (!variable.hasRealDomain()) {
      throw new IllegalArgumentException("Expected a real variable");
    }
  }

  @Override
  public int getIndex() {
    return index;
  }

  @Override
  public CpModelProto.Builder getModelBuilder() {
    return model;
  }

  public IntegerVariableProto.Builder getBuilder() {
    return variable;
  }

  public String getName() {
    return variable.getName();
  }
}
