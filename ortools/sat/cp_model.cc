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

#include "ortools/sat/cp_model.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <ostream>
#include <string>
#include <vector>

#include "absl/container/flat_hash_map.h"
#include "absl/log/check.h"
#include "absl/numeric/int128.h"
#include "absl/strings/str_cat.h"
#include "absl/strings/str_format.h"
#include "absl/strings/string_view.h"
#include "absl/types/span.h"
#include "ortools/base/types.h"
#include "ortools/sat/cp_model.pb.h"
#include "ortools/sat/cp_model_utils.h"
#include "ortools/util/sorted_interval_list.h"

namespace operations_research {
namespace sat {

BoolVar::BoolVar(int index, CpModelBuilder* builder)
    : builder_(builder), index_(index) {}

BoolVar BoolVar::WithName(absl::string_view name) {
  DCHECK(builder_ != nullptr);
  if (builder_ == nullptr) return *this;
  builder_->MutableProto()
      ->mutable_variables(PositiveRef(index_))
      ->set_name(name);
  return *this;
}

std::string BoolVar::Name() const {
  if (builder_ == nullptr) return "null";
  absl::string_view name =
      builder_->Proto().variables(PositiveRef(index_)).name();
  if (RefIsPositive(index_)) {
    return std::string(name);
  } else {
    return absl::StrCat("Not(", name, ")");
  }
}

bool BoolVar::IsFixedToTrue() const {
  const IntegerVariableProto& var_proto =
      builder_->Proto().variables(PositiveRef(index_));
  DCHECK_EQ(var_proto.domain().size(), 2);
  return RefIsPositive(index_) ? var_proto.domain(0) == 1
                               : var_proto.domain(1) == 0;
}

bool BoolVar::IsFixedToFalse() const {
  const IntegerVariableProto& var_proto =
      builder_->Proto().variables(PositiveRef(index_));
  DCHECK_EQ(var_proto.domain().size(), 2);
  return RefIsPositive(index_) ? var_proto.domain(1) == 0
                               : var_proto.domain(0) == 1;
}

std::string BoolVar::DebugString() const {
  if (builder_ == nullptr) return "null";
  if (index_ < 0) {
    return absl::StrFormat("Not(%s)", Not().DebugString());
  } else {
    std::string output;
    const IntegerVariableProto& var_proto = builder_->Proto().variables(index_);
    // Special case for constant variables without names.
    if (var_proto.name().empty() && var_proto.domain_size() == 2 &&
        var_proto.domain(0) == var_proto.domain(1)) {
      output.append(var_proto.domain(0) == 0 ? "false" : "true");
    } else {
      if (var_proto.name().empty()) {
        absl::StrAppendFormat(&output, "BoolVar%i(", index_);
      } else {
        absl::StrAppendFormat(&output, "%s(", var_proto.name());
      }
      if (var_proto.domain(0) == var_proto.domain(1)) {
        output.append(var_proto.domain(0) == 0 ? "false)" : "true)");
      } else {
        absl::StrAppend(&output, var_proto.domain(0), ", ", var_proto.domain(1),
                        ")");
      }
    }
    return output;
  }
}

BoolVar Not(BoolVar x) { return x.Not(); }

std::ostream& operator<<(std::ostream& os, const BoolVar& var) {
  os << var.DebugString();
  return os;
}

IntVar::IntVar(int index, CpModelBuilder* builder)
    : builder_(builder), index_(index) {
  DCHECK(RefIsPositive(index_));
}

IntVar::IntVar(const BoolVar& var) {
  if (var.builder_ == nullptr) {
    *this = IntVar();
    return;
  }
  builder_ = var.builder_;
  index_ = builder_->GetOrCreateIntegerView(var.index());
  DCHECK(RefIsPositive(index_));
}

BoolVar IntVar::ToBoolVar() const {
  if (builder_ != nullptr) return builder_->GetBoolVarFromProtoIndex(index_);
  return BoolVar(index_, builder_);
}

IntVar IntVar::WithName(absl::string_view name) {
  DCHECK(builder_ != nullptr);
  if (builder_ == nullptr) return *this;
  builder_->MutableProto()->mutable_variables(index_)->set_name(name);
  return *this;
}

std::string IntVar::Name() const {
  if (builder_ == nullptr) return "null";
  return builder_->Proto().variables(index_).name();
}

::operations_research::Domain IntVar::Domain() const {
  if (builder_ == nullptr) return ::operations_research::Domain();
  return ReadDomainFromProto(builder_->Proto().variables(index_));
}

std::string IntVar::DebugString() const {
  if (builder_ == nullptr) return "null";
  return VarDebugString(builder_->Proto(), index_);
}

RealVar RealVar::WithName(absl::string_view name) {
  CHECK(builder_ != nullptr);
  builder_->MutableProto()->mutable_variables(index_)->set_name(name);
  return *this;
}

std::string RealVar::Name() const {
  return builder_ == nullptr ? "null"
                             : builder_->Proto().variables(index_).name();
}

::operations_research::Domain RealVar::Domain() const {
  if (builder_ == nullptr)
    return ::operations_research::Domain::FromRealIntervals({});
  return ReadDomainFromProto(builder_->Proto().variables(index_));
}

std::string RealVar::DebugString() const {
  return builder_ == nullptr ? "null"
                             : VarDebugString(builder_->Proto(), index_);
}

std::ostream& operator<<(std::ostream& os, const RealVar& var) {
  return os << var.DebugString();
}

// TODO(user): unfortunately, we need this indirection to get a DebugString()
// in a const way from an index. Because building an IntVar is non-const.
std::string VarDebugString(const CpModelProto& proto, int index) {
  std::string output;

  // Special case for constant variables without names.
  const IntegerVariableProto& var_proto = proto.variables(index);
  if (var_proto.has_real_domain()) {
    const std::string name =
        var_proto.name().empty() ? absl::StrCat("V", index) : var_proto.name();
    return absl::StrCat(name, "(", ReadDomainFromProto(var_proto).ToString(),
                        ")");
  }
  if (var_proto.name().empty() && var_proto.domain_size() == 2 &&
      var_proto.domain(0) == var_proto.domain(1)) {
    absl::StrAppend(&output, var_proto.domain(0));
  } else {
    if (var_proto.name().empty()) {
      absl::StrAppend(&output, "V", index, "(");
    } else {
      absl::StrAppend(&output, var_proto.name(), "(");
    }

    // TODO(user): Use domain pretty print function.
    if (var_proto.domain_size() == 2 &&
        var_proto.domain(0) == var_proto.domain(1)) {
      absl::StrAppend(&output, var_proto.domain(0), ")");
    } else {
      absl::StrAppend(&output, var_proto.domain(0), ", ", var_proto.domain(1),
                      ")");
    }
  }

  return output;
}

std::ostream& operator<<(std::ostream& os, const IntVar& var) {
  os << var.DebugString();
  return os;
}

LinearExpr::LinearExpr(BoolVar var) {
  DCHECK(var.builder_ != nullptr);
  const int index = var.index();
  if (RefIsPositive(index)) {
    variables_.push_back(index);
    coefficients_.push_back(1);
  } else {
    // We add 1 - var instead.
    variables_.push_back(PositiveRef(index));
    coefficients_.push_back(-1);
    constant_ += 1;
  }
}

LinearExpr::LinearExpr(IntVar var) {
  DCHECK(var.builder_ != nullptr);
  variables_.push_back(var.index());
  coefficients_.push_back(1);
}

LinearExpr::LinearExpr(RealVar var) {
  DCHECK_GE(var.index(), 0);
  variables_.push_back(var.index());
  coefficients_.push_back(1);
}

LinearExpr::LinearExpr(int64_t constant) { constant_ = constant; }

LinearExpr LinearExpr::FromProto(const LinearExpressionProto& expr_proto) {
  LinearExpr result(expr_proto.offset());
  for (int i = 0; i < expr_proto.vars_size(); ++i) {
    result.variables_.push_back(expr_proto.vars(i));
    result.coefficients_.push_back(expr_proto.coeffs(i));
  }
  return result;
}

LinearExpr LinearExpr::Sum(absl::Span<const IntVar> vars) {
  LinearExpr result;
  for (const IntVar& var : vars) {
    result += var;
  }
  return result;
}

LinearExpr LinearExpr::Sum(absl::Span<const RealVar> vars) {
  LinearExpr result;
  for (const RealVar& var : vars) {
    result += var;
  }
  return result;
}

LinearExpr LinearExpr::Sum(absl::Span<const BoolVar> vars) {
  LinearExpr result;
  for (const BoolVar& var : vars) {
    result += var;
  }
  return result;
}

LinearExpr LinearExpr::WeightedSum(absl::Span<const IntVar> vars,
                                   absl::Span<const int64_t> coeffs) {
  CHECK_EQ(vars.size(), coeffs.size());
  LinearExpr result;
  for (int i = 0; i < vars.size(); ++i) {
    result += vars[i] * coeffs[i];
  }
  return result;
}

LinearExpr LinearExpr::WeightedSum(absl::Span<const RealVar> vars,
                                   absl::Span<const int64_t> coeffs) {
  CHECK_EQ(vars.size(), coeffs.size());
  LinearExpr result;
  for (int i = 0; i < vars.size(); ++i) {
    result += vars[i] * coeffs[i];
  }
  return result;
}

LinearExpr LinearExpr::WeightedSum(absl::Span<const BoolVar> vars,
                                   absl::Span<const int64_t> coeffs) {
  CHECK_EQ(vars.size(), coeffs.size());
  LinearExpr result;
  for (int i = 0; i < vars.size(); ++i) {
    result += vars[i] * coeffs[i];
  }
  return result;
}

LinearExpr LinearExpr::Term(IntVar var, int64_t coefficient) {
  LinearExpr result;
  result += var * coefficient;
  return result;
}

LinearExpr LinearExpr::Term(RealVar var, int64_t coefficient) {
  LinearExpr result;
  result += var * coefficient;
  return result;
}

LinearExpr LinearExpr::Term(BoolVar var, int64_t coefficient) {
  LinearExpr result;
  result += var * coefficient;
  return result;
}

namespace {
int64_t CheckedExprValue(absl::int128 value) {
  CHECK(value >= kint64min && value <= kint64max)
      << "LinearExpr coefficient or offset exceeds int64";
  return static_cast<int64_t>(value);
}

// All linear proto representations store int64 coefficients. Write +2^63
// exactly as INT64_MAX + 1 on two occurrences of the same variable.
template <typename Proto>
void AppendNegatedTerm(int var, int64_t coeff, Proto* proto) {
  proto->add_vars(var);
  if (coeff == kint64min) {
    proto->add_coeffs(kint64max);
    proto->add_vars(var);
    proto->add_coeffs(1);
  } else {
    proto->add_coeffs(-coeff);
  }
}
}  // namespace

LinearExpr& LinearExpr::operator+=(const LinearExpr& other) {
  if (&other == this) return *this += LinearExpr(other);
  constant_ = CheckedExprValue(absl::int128(constant_) + other.constant_);
  variables_.insert(variables_.end(), other.variables_.begin(),
                    other.variables_.end());
  coefficients_.insert(coefficients_.end(), other.coefficients_.begin(),
                       other.coefficients_.end());
  return *this;
}

LinearExpr& LinearExpr::operator-=(const LinearExpr& other) {
  if (&other == this) return *this -= LinearExpr(other);
  constant_ = CheckedExprValue(absl::int128(constant_) - other.constant_);
  variables_.insert(variables_.end(), other.variables_.begin(),
                    other.variables_.end());
  for (const int64_t coeff : other.coefficients_) {
    coefficients_.push_back(CheckedExprValue(-absl::int128(coeff)));
  }
  return *this;
}

LinearExpr& LinearExpr::operator*=(int64_t factor) {
  constant_ = CheckedExprValue(absl::int128(constant_) * factor);
  for (int64_t& coeff : coefficients_) {
    coeff = CheckedExprValue(absl::int128(coeff) * factor);
  }
  return *this;
}

std::string LinearExpr::DebugString(const CpModelProto* proto) const {
  std::string result;
  for (int i = 0; i < variables_.size(); ++i) {
    const int64_t coeff = coefficients_[i];
    const std::string var_string = proto == nullptr
                                       ? absl::StrCat("V", variables_[i])
                                       : VarDebugString(*proto, variables_[i]);
    if (i == 0) {
      if (coeff == 1) {
        absl::StrAppend(&result, var_string);
      } else if (coeff == -1) {
        absl::StrAppend(&result, "-", var_string);
      } else if (coeff != 0) {
        absl::StrAppend(&result, coeff, " * ", var_string);
      }
    } else if (coeff == 1) {
      absl::StrAppend(&result, " + ", var_string);
    } else if (coeff > 0) {
      absl::StrAppend(&result, " + ", coeff, " * ", var_string);
    } else if (coeff == -1) {
      absl::StrAppend(&result, " - ", var_string);
    } else if (coeff < 0) {
      absl::StrAppend(&result, " - ",
                      uint64_t{0} - static_cast<uint64_t>(coeff), " * ",
                      var_string);
    }
  }

  if (constant_ != 0) {
    if (variables_.empty()) {
      return absl::StrCat(constant_);
    } else if (constant_ > 0) {
      absl::StrAppend(&result, " + ", constant_);
    } else {
      absl::StrAppend(&result, " - ",
                      uint64_t{0} - static_cast<uint64_t>(constant_));
    }
  }
  return result;
}

std::ostream& operator<<(std::ostream& os, const LinearExpr& e) {
  os << e.DebugString();
  return os;
}

DoubleLinearExpr::DoubleLinearExpr() = default;

DoubleLinearExpr::DoubleLinearExpr(BoolVar var) { AddTerm(var, 1); }

DoubleLinearExpr::DoubleLinearExpr(IntVar var) { AddTerm(var, 1); }

DoubleLinearExpr::DoubleLinearExpr(RealVar var) { AddTerm(var, 1); }

DoubleLinearExpr::DoubleLinearExpr(double constant) { constant_ = constant; }

DoubleLinearExpr DoubleLinearExpr::Sum(absl::Span<const IntVar> vars) {
  DoubleLinearExpr result;
  for (const IntVar& var : vars) {
    result.AddTerm(var, 1.0);
  }
  return result;
}

DoubleLinearExpr DoubleLinearExpr::Sum(absl::Span<const RealVar> vars) {
  DoubleLinearExpr result;
  for (const RealVar& var : vars) {
    result.AddTerm(var, 1.0);
  }
  return result;
}

DoubleLinearExpr DoubleLinearExpr::Sum(absl::Span<const BoolVar> vars) {
  DoubleLinearExpr result;
  for (const BoolVar& var : vars) {
    result.AddTerm(var, 1.0);
  }
  return result;
}

DoubleLinearExpr DoubleLinearExpr::WeightedSum(
    absl::Span<const IntVar> vars, absl::Span<const double> coeffs) {
  CHECK_EQ(vars.size(), coeffs.size());
  DoubleLinearExpr result;
  for (int i = 0; i < vars.size(); ++i) {
    result.AddTerm(vars[i], coeffs[i]);
  }
  return result;
}

DoubleLinearExpr DoubleLinearExpr::WeightedSum(
    absl::Span<const RealVar> vars, absl::Span<const double> coeffs) {
  CHECK_EQ(vars.size(), coeffs.size());
  DoubleLinearExpr result;
  for (int i = 0; i < vars.size(); ++i) {
    result.AddTerm(vars[i], coeffs[i]);
  }
  return result;
}

DoubleLinearExpr DoubleLinearExpr::WeightedSum(
    absl::Span<const BoolVar> vars, absl::Span<const double> coeffs) {
  CHECK_EQ(vars.size(), coeffs.size());
  DoubleLinearExpr result;
  for (int i = 0; i < vars.size(); ++i) {
    result.AddTerm(vars[i], coeffs[i]);
  }
  return result;
}

DoubleLinearExpr& DoubleLinearExpr::operator+=(double value) {
  constant_ += value;
  return *this;
}

DoubleLinearExpr& DoubleLinearExpr::operator+=(IntVar var) {
  AddTerm(var, 1);
  return *this;
}

DoubleLinearExpr& DoubleLinearExpr::operator+=(RealVar var) {
  AddTerm(var, 1);
  return *this;
}

DoubleLinearExpr& DoubleLinearExpr::operator+=(BoolVar var) {
  AddTerm(var, 1);
  return *this;
}

DoubleLinearExpr& DoubleLinearExpr::operator+=(const DoubleLinearExpr& expr) {
  if (&expr == this) return *this += DoubleLinearExpr(expr);
  constant_ += expr.constant_;
  variables_.insert(variables_.end(), expr.variables_.begin(),
                    expr.variables_.end());
  coefficients_.insert(coefficients_.end(), expr.coefficients_.begin(),
                       expr.coefficients_.end());
  return *this;
}

DoubleLinearExpr& DoubleLinearExpr::AddTerm(IntVar var, double coeff) {
  variables_.push_back(var.index());
  coefficients_.push_back(coeff);
  return *this;
}

DoubleLinearExpr& DoubleLinearExpr::AddTerm(RealVar var, double coeff) {
  variables_.push_back(var.index());
  coefficients_.push_back(coeff);
  return *this;
}

DoubleLinearExpr& DoubleLinearExpr::AddTerm(BoolVar var, double coeff) {
  const int index = var.index();
  if (RefIsPositive(index)) {
    variables_.push_back(index);
    coefficients_.push_back(coeff);
  } else {
    variables_.push_back(PositiveRef(index));
    coefficients_.push_back(-coeff);
    constant_ += coeff;
  }
  return *this;
}

DoubleLinearExpr& DoubleLinearExpr::AddExpression(const LinearExpr& expr,
                                                  double coeff) {
  const std::vector<int>& indices = expr.variables();
  const std::vector<int64_t> coefficients = expr.coefficients();
  for (int i = 0; i < indices.size(); ++i) {
    variables_.push_back(indices[i]);
    coefficients_.push_back(static_cast<double>(coefficients[i]) * coeff);
  }
  constant_ += static_cast<double>(expr.constant()) * coeff;

  return *this;
}

DoubleLinearExpr& DoubleLinearExpr::operator-=(double value) {
  constant_ -= value;
  return *this;
}

DoubleLinearExpr& DoubleLinearExpr::operator-=(IntVar var) {
  AddTerm(var, -1.0);
  return *this;
}

DoubleLinearExpr& DoubleLinearExpr::operator-=(RealVar var) {
  AddTerm(var, -1.0);
  return *this;
}

DoubleLinearExpr& DoubleLinearExpr::operator-=(const DoubleLinearExpr& expr) {
  if (&expr == this) return *this -= DoubleLinearExpr(expr);
  constant_ -= expr.constant_;
  variables_.insert(variables_.end(), expr.variables_.begin(),
                    expr.variables_.end());
  for (const double coeff : expr.coefficients()) {
    coefficients_.push_back(-coeff);
  }
  return *this;
}

DoubleLinearExpr& DoubleLinearExpr::operator*=(double coeff) {
  constant_ *= coeff;
  for (double& c : coefficients_) {
    c *= coeff;
  }
  return *this;
}

std::string DoubleLinearExpr::DebugString(const CpModelProto* proto) const {
  std::string result;
  for (int i = 0; i < variables_.size(); ++i) {
    const double coeff = coefficients_[i];
    const std::string var_string = proto == nullptr
                                       ? absl::StrCat("V", variables_[i])
                                       : VarDebugString(*proto, variables_[i]);
    if (i == 0) {
      if (coeff == 1.0) {
        absl::StrAppend(&result, var_string);
      } else if (coeff == -1.0) {
        absl::StrAppend(&result, "-", var_string);
      } else if (coeff != 0.0) {
        absl::StrAppend(&result, coeff, " * ", var_string);
      }
    } else if (coeff == 1.0) {
      absl::StrAppend(&result, " + ", var_string);
    } else if (coeff > 0.0) {
      absl::StrAppend(&result, " + ", coeff, " * ", var_string);
    } else if (coeff == -1.0) {
      absl::StrAppend(&result, " - ", var_string);
    } else if (coeff < 0.0) {
      absl::StrAppend(&result, " - ", -coeff, " * ", var_string);
    }
  }

  if (constant_ != 0.0) {
    if (variables_.empty()) {
      return absl::StrCat(constant_);
    } else if (constant_ > 0.0) {
      absl::StrAppend(&result, " + ", constant_);
    } else {
      absl::StrAppend(&result, " - ", -constant_);
    }
  }
  return result;
}

std::ostream& operator<<(std::ostream& os, const DoubleLinearExpr& e) {
  os << e.DebugString();
  return os;
}

Constraint::Constraint(ConstraintProto* proto) : proto_(proto) {}

Constraint Constraint::WithName(absl::string_view name) {
  proto_->set_name(name);
  return *this;
}

absl::string_view Constraint::Name() const { return proto_->name(); }

Constraint Constraint::OnlyEnforceIf(absl::Span<const BoolVar> literals) {
  for (const BoolVar& var : literals) {
    proto_->add_enforcement_literal(var.index());
  }
  return *this;
}

Constraint Constraint::OnlyEnforceIf(BoolVar literal) {
  proto_->add_enforcement_literal(literal.index());
  return *this;
}

CircuitConstraint& CircuitConstraint::AddArc(int tail, int head,
                                             BoolVar literal) {
  proto_->mutable_circuit()->add_tails(tail);
  proto_->mutable_circuit()->add_heads(head);
  proto_->mutable_circuit()->add_literals(literal.index());
  return *this;
}

MultipleCircuitConstraint& MultipleCircuitConstraint::AddArc(int tail, int head,
                                                             BoolVar literal) {
  proto_->mutable_routes()->add_tails(tail);
  proto_->mutable_routes()->add_heads(head);
  proto_->mutable_routes()->add_literals(literal.index());
  return *this;
}

BoolOrConstraint& BoolOrConstraint::AddLiteral(BoolVar literal) {
  proto_->mutable_bool_or()->add_literals(literal.index());
  return *this;
}

BoolOrConstraint& BoolOrConstraint::AddLiterals(
    absl::Span<const BoolVar> literals) {
  auto* const ct = proto_->mutable_bool_or();
  ct->mutable_literals()->Reserve(ct->literals_size() + literals.size());
  for (const BoolVar& literal : literals) {
    ct->add_literals(literal.index());
  }
  return *this;
}

BoolAndConstraint& BoolAndConstraint::AddLiteral(BoolVar literal) {
  proto_->mutable_bool_and()->add_literals(literal.index());
  return *this;
}

BoolAndConstraint& BoolAndConstraint::AddLiterals(
    absl::Span<const BoolVar> literals) {
  auto* const ct = proto_->mutable_bool_and();
  ct->mutable_literals()->Reserve(ct->literals_size() + literals.size());
  for (const BoolVar& literal : literals) {
    ct->add_literals(literal.index());
  }
  return *this;
}

AtMostOneConstraint& AtMostOneConstraint::AddLiteral(BoolVar literal) {
  proto_->mutable_at_most_one()->add_literals(literal.index());
  return *this;
}

AtMostOneConstraint& AtMostOneConstraint::AddLiterals(
    absl::Span<const BoolVar> literals) {
  auto* const ct = proto_->mutable_at_most_one();
  ct->mutable_literals()->Reserve(ct->literals_size() + literals.size());
  for (const BoolVar& literal : literals) {
    ct->add_literals(literal.index());
  }
  return *this;
}

ExactlyOneConstraint& ExactlyOneConstraint::AddLiteral(BoolVar literal) {
  proto_->mutable_exactly_one()->add_literals(literal.index());
  return *this;
}

ExactlyOneConstraint& ExactlyOneConstraint::AddLiterals(
    absl::Span<const BoolVar> literals) {
  auto* const ct = proto_->mutable_exactly_one();
  ct->mutable_literals()->Reserve(ct->literals_size() + literals.size());
  for (const BoolVar& literal : literals) {
    ct->add_literals(literal.index());
  }
  return *this;
}

BoolXorConstraint& BoolXorConstraint::AddLiteral(BoolVar literal) {
  proto_->mutable_bool_xor()->add_literals(literal.index());
  return *this;
}

BoolXorConstraint& BoolXorConstraint::AddLiterals(
    absl::Span<const BoolVar> literals) {
  for (const BoolVar& literal : literals) {
    proto_->mutable_bool_xor()->add_literals(literal.index());
  }
  return *this;
}

TableConstraint& TableConstraint::AddTuple(absl::Span<const int64_t> tuple) {
  CHECK_EQ(tuple.size(), proto_->table().exprs_size());
  for (const int64_t t : tuple) {
    proto_->mutable_table()->add_values(t);
  }
  return *this;
}

ReservoirConstraint::ReservoirConstraint(ConstraintProto* proto,
                                         CpModelBuilder* builder)
    : Constraint(proto), builder_(builder) {}

ReservoirConstraint& ReservoirConstraint::AddEvent(LinearExpr time,
                                                   int64_t level_change) {
  return AddEvent(std::move(time), LinearExpr(level_change));
}

ReservoirConstraint& ReservoirConstraint::AddEvent(LinearExpr time,
                                                   LinearExpr level_change) {
  return AddOptionalEvent(std::move(time), std::move(level_change),
                          builder_->TrueVar());
}

ReservoirConstraint& ReservoirConstraint::AddOptionalEvent(LinearExpr time,
                                                           int64_t level_change,
                                                           BoolVar is_active) {
  return AddOptionalEvent(std::move(time), LinearExpr(level_change), is_active);
}

ReservoirConstraint& ReservoirConstraint::AddOptionalEvent(
    LinearExpr time, LinearExpr level_change, BoolVar is_active) {
  auto* reservoir = proto_->mutable_reservoir();
  *reservoir->add_time_exprs() = builder_->LinearExprToProto(time);
  *reservoir->add_level_changes() = builder_->LinearExprToProto(level_change);
  reservoir->add_active_literals(is_active.index());
  return *this;
}

AutomatonConstraint& AutomatonConstraint::AddTransition(
    int tail, int head, int64_t transition_label) {
  proto_->mutable_automaton()->add_transition_tail(tail);
  proto_->mutable_automaton()->add_transition_head(head);
  proto_->mutable_automaton()->add_transition_label(transition_label);
  return *this;
}

NoOverlapConstraint& NoOverlapConstraint::AddInterval(IntervalVar interval) {
  proto_->mutable_no_overlap()->add_intervals(interval.index());
  return *this;
}

NoOverlap2DConstraint& NoOverlap2DConstraint::AddRectangle(
    IntervalVar x_coordinate, IntervalVar y_coordinate) {
  proto_->mutable_no_overlap_2d()->add_x_intervals(x_coordinate.index());
  proto_->mutable_no_overlap_2d()->add_y_intervals(y_coordinate.index());
  return *this;
}

CumulativeConstraint::CumulativeConstraint(ConstraintProto* proto,
                                           CpModelBuilder* builder)
    : Constraint(proto), builder_(builder) {}

CumulativeConstraint& CumulativeConstraint::AddDemand(IntervalVar interval,
                                                      LinearExpr demand) {
  proto_->mutable_cumulative()->add_intervals(interval.index());
  *proto_->mutable_cumulative()->add_demands() =
      builder_->LinearExprToProto(demand);
  return *this;
}

IntervalVar::IntervalVar() : builder_(nullptr), index_() {}

IntervalVar::IntervalVar(int index, CpModelBuilder* builder)
    : builder_(builder), index_(index) {}

IntervalVar IntervalVar::WithName(absl::string_view name) {
  DCHECK(builder_ != nullptr);
  if (builder_ == nullptr) return *this;
  builder_->MutableProto()->mutable_constraints(index_)->set_name(name);
  return *this;
}

LinearExpr IntervalVar::StartExpr() const {
  DCHECK(builder_ != nullptr);
  if (builder_ == nullptr) return LinearExpr();
  return LinearExpr::FromProto(
      builder_->Proto().constraints(index_).interval().start());
}

LinearExpr IntervalVar::SizeExpr() const {
  DCHECK(builder_ != nullptr);
  if (builder_ == nullptr) return LinearExpr();
  return LinearExpr::FromProto(
      builder_->Proto().constraints(index_).interval().size());
}

LinearExpr IntervalVar::EndExpr() const {
  DCHECK(builder_ != nullptr);
  if (builder_ == nullptr) return LinearExpr();
  return LinearExpr::FromProto(
      builder_->Proto().constraints(index_).interval().end());
}

BoolVar IntervalVar::PresenceBoolVar() const {
  DCHECK(builder_ != nullptr);
  if (builder_ == nullptr) return BoolVar();
  if (builder_->Proto().constraints(index_).enforcement_literal_size() == 0) {
    return builder_->TrueVar();
  }
  return BoolVar(builder_->Proto().constraints(index_).enforcement_literal(0),
                 builder_);
}

std::string IntervalVar::Name() const {
  if (builder_ == nullptr) return "null";
  return builder_->Proto().constraints(index_).name();
}

std::string IntervalVar::DebugString() const {
  if (builder_ == nullptr) return "null";

  CHECK_GE(index_, 0);
  const CpModelProto& proto = builder_->Proto();
  const ConstraintProto& ct_proto = proto.constraints(index_);
  std::string output;
  if (ct_proto.name().empty()) {
    absl::StrAppend(&output, "IntervalVar", index_, "(");
  } else {
    absl::StrAppend(&output, ct_proto.name(), "(");
  }
  absl::StrAppend(&output, StartExpr().DebugString(&proto), ", ",
                  SizeExpr().DebugString(&proto), ", ",
                  EndExpr().DebugString(&proto), ", ",
                  PresenceBoolVar().DebugString(), ")");
  return output;
}

std::ostream& operator<<(std::ostream& os, const IntervalVar& var) {
  os << var.DebugString();
  return os;
}

void CpModelBuilder::SetName(absl::string_view name) {
  cp_model_.set_name(name);
}

int CpModelBuilder::IndexFromConstant(int64_t value) {
  if (!constant_to_index_map_.contains(value)) {
    const int index = cp_model_.variables_size();
    IntegerVariableProto* const var_proto = cp_model_.add_variables();
    var_proto->add_domain(value);
    var_proto->add_domain(value);
    constant_to_index_map_[value] = index;
  }
  return constant_to_index_map_[value];
}

int CpModelBuilder::GetOrCreateIntegerView(int bool_index) {
  if (bool_index >= 0) {
    return bool_index;
  }
  if (!negative_bool_index_to_integer_index_map_.contains(bool_index)) {
    const IntegerVariableProto& bool_var =
        cp_model_.variables(PositiveRef(bool_index));
    const int new_index = cp_model_.variables_size();
    IntegerVariableProto* const new_var = cp_model_.add_variables();
    new_var->add_domain(0);
    new_var->add_domain(1);
    if (!bool_var.name().empty()) {
      new_var->set_name(absl::StrCat("Not(", bool_var.name(), ")"));
    }
    AddEquality(IntVar(new_index, this), BoolVar(bool_index, this));
    negative_bool_index_to_integer_index_map_[bool_index] = new_index;
    return new_index;
  }
  return negative_bool_index_to_integer_index_map_[bool_index];
}

IntVar CpModelBuilder::NewIntVar(const Domain& domain) {
  CHECK(!domain.IsReal()) << "Use NewRealVar() for a real domain";
  const int index = cp_model_.variables_size();
  FillDomainInProto(domain, cp_model_.add_variables());
  return IntVar(index, this);
}

RealVar CpModelBuilder::NewRealVar(const Domain& domain) {
  CHECK(domain.IsReal() && !domain.IsEmpty())
      << "Expected a nonempty real domain";
  const int index = cp_model_.variables_size();
  FillDomainInProto(domain, cp_model_.add_variables());
  return RealVar(index, this);
}

RealVar CpModelBuilder::NewRealVar(double lower, double upper) {
  return NewRealVar(Domain::FromRealIntervals({{lower, upper}}));
}

RealVar CpModelBuilder::NewRealConstant(double value) {
  return NewRealVar(value, value);
}

BoolVar CpModelBuilder::NewBoolVar() {
  const int index = cp_model_.variables_size();
  IntegerVariableProto* const var_proto = cp_model_.add_variables();
  var_proto->add_domain(0);
  var_proto->add_domain(1);
  return BoolVar(index, this);
}

IntVar CpModelBuilder::NewConstant(int64_t value) {
  return IntVar(IndexFromConstant(value), this);
}

BoolVar CpModelBuilder::TrueVar() {
  return BoolVar(IndexFromConstant(1), this);
}

BoolVar CpModelBuilder::FalseVar() {
  return BoolVar(IndexFromConstant(0), this);
}

IntervalVar CpModelBuilder::NewIntervalVar(const LinearExpr& start,
                                           const LinearExpr& size,
                                           const LinearExpr& end) {
  const int index = cp_model_.constraints_size();
  ConstraintProto* const ct = cp_model_.add_constraints();
  IntervalConstraintProto* const interval = ct->mutable_interval();
  *interval->mutable_start() = LinearExprToProto(start);
  *interval->mutable_size() = LinearExprToProto(size);
  *interval->mutable_end() = LinearExprToProto(end);
  return IntervalVar(index, this);
}

IntervalVar CpModelBuilder::NewFixedSizeIntervalVar(const LinearExpr& start,
                                                    int64_t size) {
  return NewIntegerFixedSizeInterval(start, size, nullptr);
}

IntervalVar CpModelBuilder::NewIntegerFixedSizeInterval(
    const LinearExpr& start, int64_t size, const BoolVar* presence) {
  const absl::int128 offset = absl::int128(start.constant()) + size;
  if (offset > kint64max || offset < kint64min) {
    CHECK(HasRealTerm(start)) << "Integer interval end offset exceeds int64";
    const RealVar end = NewRealVar();
    // Keep the two integer offsets in separate expressions. Forming
    // start + size as one LinearExpr would overflow its int64 offset.
    LinearExpr endpoint = start;
    endpoint += LinearExpr::Term(NewConstant(1), size);
    AddEquality(end, endpoint);
    return presence == nullptr
               ? NewIntervalVar(start, size, end)
               : NewOptionalIntervalVar(start, size, end, *presence);
  }
  const int index = cp_model_.constraints_size();
  ConstraintProto* const ct = cp_model_.add_constraints();
  if (presence != nullptr) ct->add_enforcement_literal(presence->index());
  IntervalConstraintProto* const interval = ct->mutable_interval();
  *interval->mutable_start() = LinearExprToProto(start);
  interval->mutable_size()->set_offset(size);
  *interval->mutable_end() = LinearExprToProto(start);
  interval->mutable_end()->set_offset(static_cast<int64_t>(offset));
  return IntervalVar(index, this);
}

IntervalVar CpModelBuilder::NewOptionalIntervalVar(const LinearExpr& start,
                                                   const LinearExpr& size,
                                                   const LinearExpr& end,
                                                   BoolVar presence) {
  const int index = cp_model_.constraints_size();
  ConstraintProto* const ct = cp_model_.add_constraints();
  ct->add_enforcement_literal(presence.index());
  IntervalConstraintProto* const interval = ct->mutable_interval();
  *interval->mutable_start() = LinearExprToProto(start);
  *interval->mutable_size() = LinearExprToProto(size);
  *interval->mutable_end() = LinearExprToProto(end);
  return IntervalVar(index, this);
}

IntervalVar CpModelBuilder::NewOptionalFixedSizeIntervalVar(
    const LinearExpr& start, int64_t size, BoolVar presence) {
  return NewIntegerFixedSizeInterval(start, size, &presence);
}

IntervalVar CpModelBuilder::NewRealFixedSizeInterval(const LinearExpr& start,
                                                     double size,
                                                     const BoolVar* presence) {
  const RealVar duration = NewRealConstant(size);
  const RealVar end = NewRealVar();
  // Interval endpoints must be affine. Keep the auxiliary endpoint defined
  // even when the optional interval is absent.
  AddEquality(end, start + duration);
  return presence == nullptr
             ? NewIntervalVar(start, duration, end)
             : NewOptionalIntervalVar(start, duration, end, *presence);
}

void CpModelBuilder::FixVariable(RealVar var, double value) {
  CHECK(var.builder_ == this);
  FillDomainInProto(Domain::FromRealIntervals({{value, value}}),
                    cp_model_.mutable_variables(var.index()));
}

void CpModelBuilder::FixVariable(IntVar var, int64_t value) {
  FillDomainInProto(Domain(value), cp_model_.mutable_variables(var.index()));
}

void CpModelBuilder::FixVariable(BoolVar var, bool value) {
  const int index = var.index();
  if (RefIsPositive(index)) {
    FillDomainInProto(Domain(value), cp_model_.mutable_variables(index));
  } else {
    FillDomainInProto(Domain(!value),
                      cp_model_.mutable_variables(NegatedRef(index)));
  }
}

BoolOrConstraint CpModelBuilder::AddBoolOr(absl::Span<const BoolVar> literals) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  BoolArgumentProto* const bool_or = proto->mutable_bool_or();
  bool_or->mutable_literals()->Reserve(literals.size());
  for (const BoolVar& lit : literals) bool_or->add_literals(lit.index());
  return BoolOrConstraint(proto);
}

BoolOrConstraint CpModelBuilder::AddAtLeastOne(
    absl::Span<const BoolVar> literals) {
  return AddBoolOr(literals);
}

AtMostOneConstraint CpModelBuilder::AddAtMostOne(
    absl::Span<const BoolVar> literals) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  BoolArgumentProto* const at_most_one = proto->mutable_at_most_one();
  at_most_one->mutable_literals()->Reserve(literals.size());
  for (const BoolVar& lit : literals) {
    at_most_one->add_literals(lit.index());
  }
  return AtMostOneConstraint(proto);
}

ExactlyOneConstraint CpModelBuilder::AddExactlyOne(
    absl::Span<const BoolVar> literals) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  BoolArgumentProto* const exactly_one = proto->mutable_exactly_one();
  exactly_one->mutable_literals()->Reserve(literals.size());
  for (const BoolVar& lit : literals) exactly_one->add_literals(lit.index());
  return ExactlyOneConstraint(proto);
}

BoolAndConstraint CpModelBuilder::AddBoolAnd(
    absl::Span<const BoolVar> literals) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  BoolArgumentProto* const bool_and = proto->mutable_bool_and();
  bool_and->mutable_literals()->Reserve(literals.size());
  for (const BoolVar& lit : literals) {
    bool_and->add_literals(lit.index());
  }
  return BoolAndConstraint(proto);
}

BoolXorConstraint CpModelBuilder::AddBoolXor(
    absl::Span<const BoolVar> literals) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  BoolArgumentProto* const bool_xor = proto->mutable_bool_xor();
  bool_xor->mutable_literals()->Reserve(literals.size());
  for (const BoolVar& lit : literals) {
    bool_xor->add_literals(lit.index());
  }
  return BoolXorConstraint(proto);
}

Constraint CpModelBuilder::AddScalarBound(const LinearExpr& expr, double bound,
                                          bool lower, bool upper) {
  CHECK(!std::isnan(bound));
  constexpr double inf = std::numeric_limits<double>::infinity();
  if ((lower && bound == inf) || (upper && bound == -inf)) {
    return AddLinearConstraint(expr, Domain::FromRealIntervals({}));
  }
  return AddLinearConstraint(
      expr,
      Domain::FromRealIntervals({{lower ? bound : -inf, upper ? bound : inf}}));
}

LinearExpr CpModelBuilder::IntegerValueInDomain(const Domain& domain) {
  const int64_t lo = domain.Min();
  const int64_t hi = domain.Max();
  constexpr int64_t limit = kint64max / 2;
  if (lo >= -limit && hi <= limit &&
      std::max<int64_t>(0, hi) - std::min<int64_t>(0, lo) <= limit) {
    return NewIntVar(domain);
  }

  // CP-SAT restricts integer variable bounds and span to avoid overflow.
  // Two bounded integer digits represent the complete int64 lattice exactly.
  constexpr int64_t base = int64_t{1} << 32;
  const IntVar high = NewIntVar(Domain(-base / 2, base / 2 - 1));
  const IntVar low = NewIntVar(Domain(0, base - 1));
  const RealVar value = NewRealVar();
  AddEquality(value, base * high + low);
  std::vector<BoolVar> selectors;
  for (const auto& interval : domain) {
    const BoolVar selected =
        domain.NumIntervals() == 1 ? TrueVar() : NewBoolVar();
    if (interval.start != kint64min) {
      AddGreaterOrEqual(value, interval.start).OnlyEnforceIf(selected);
    }
    if (interval.end != kint64max) {
      AddLessOrEqual(value, interval.end).OnlyEnforceIf(selected);
    }
    if (domain.NumIntervals() > 1) selectors.push_back(selected);
  }
  if (!selectors.empty()) AddExactlyOne(selectors);
  return value;
}

bool CpModelBuilder::HasRealTerm(const LinearExpr& expr) const {
  for (const int i : expr.variables()) {
    if (i >= 0 && i < cp_model_.variables_size() &&
        cp_model_.variables(i).has_real_domain())
      return true;
  }
  return false;
}

Constraint CpModelBuilder::AddRealComparison(const LinearExpr& left,
                                             const LinearExpr& right,
                                             double lower, double upper) {
  ConstraintProto* ct = cp_model_.add_constraints();
  auto* row = ct->mutable_linear();
  FillLinearTerms(left, right, row);
  // The symbolic offsets are int64. Move small values to the RHS exactly.
  // Keep larger offsets as integer coefficients of fixed variables to avoid
  // losing a feasible point during binary64 conversion or int64 subtraction.
  constexpr int64_t kLimit = int64_t{1} << 52;
  if (left.constant() >= -kLimit && left.constant() <= kLimit &&
      right.constant() >= -kLimit && right.constant() <= kLimit) {
    const double shift =
        static_cast<double>(right.constant() - left.constant());
    lower += shift;
    upper += shift;
  } else {
    if (left.constant() != 0) {
      row->add_vars(IndexFromConstant(1));
      row->add_coeffs(left.constant());
    }
    if (right.constant() != 0) {
      row->add_vars(IndexFromConstant(-1));
      row->add_coeffs(right.constant());
    }
  }
  FillDomainInProto(Domain::FromRealIntervals({{lower, upper}}), row);
  return Constraint(ct);
}

void CpModelBuilder::FillLinearTerms(const LinearExpr& left,
                                     const LinearExpr& right,
                                     LinearConstraintProto* proto) {
  for (const int x : left.variables()) {
    proto->add_vars(x);
  }
  for (const int64_t coeff : left.coefficients()) {
    proto->add_coeffs(coeff);
  }
  for (int i = 0; i < right.variables().size(); ++i) {
    AppendNegatedTerm(right.variables()[i], right.coefficients()[i], proto);
  }
}

Constraint CpModelBuilder::AddEquality(const LinearExpr& left,
                                       const LinearExpr& right) {
  if (HasRealTerm(left) || HasRealTerm(right)) {
    return AddRealComparison(left, right, 0.0, 0.0);
  }
  ConstraintProto* const proto = cp_model_.add_constraints();
  FillLinearTerms(left, right, proto->mutable_linear());
  const int64_t rhs = right.constant() - left.constant();
  proto->mutable_linear()->add_domain(rhs);
  proto->mutable_linear()->add_domain(rhs);
  return Constraint(proto);
}

Constraint CpModelBuilder::AddGreaterOrEqual(const LinearExpr& left,
                                             const LinearExpr& right) {
  if (HasRealTerm(left) || HasRealTerm(right)) {
    return AddRealComparison(left, right, 0.0,
                             std::numeric_limits<double>::infinity());
  }
  ConstraintProto* const proto = cp_model_.add_constraints();
  FillLinearTerms(left, right, proto->mutable_linear());
  const int64_t rhs = right.constant() - left.constant();
  proto->mutable_linear()->add_domain(rhs);
  proto->mutable_linear()->add_domain(kint64max);
  return Constraint(proto);
}

Constraint CpModelBuilder::AddLessOrEqual(const LinearExpr& left,
                                          const LinearExpr& right) {
  if (HasRealTerm(left) || HasRealTerm(right)) {
    return AddRealComparison(left, right,
                             -std::numeric_limits<double>::infinity(), 0.0);
  }
  ConstraintProto* const proto = cp_model_.add_constraints();
  FillLinearTerms(left, right, proto->mutable_linear());
  const int64_t rhs = right.constant() - left.constant();
  proto->mutable_linear()->add_domain(kint64min);
  proto->mutable_linear()->add_domain(rhs);
  return Constraint(proto);
}

Constraint CpModelBuilder::AddGreaterThan(const LinearExpr& left,
                                          const LinearExpr& right) {
  if (HasRealTerm(left) || HasRealTerm(right)) {
    // max(left,right) differs from right exactly when left > right.
    // The auxiliary definition stays valid for either enforcement value.
    const RealVar maximum = NewRealVar();
    AddMaxEquality(maximum, {left, right});
    return AddAllDifferent({maximum, right});
  }
  ConstraintProto* const proto = cp_model_.add_constraints();
  FillLinearTerms(left, right, proto->mutable_linear());
  const int64_t rhs = right.constant() - left.constant();
  proto->mutable_linear()->add_domain(rhs + 1);
  proto->mutable_linear()->add_domain(kint64max);
  return Constraint(proto);
}

Constraint CpModelBuilder::AddLessThan(const LinearExpr& left,
                                       const LinearExpr& right) {
  if (HasRealTerm(left) || HasRealTerm(right)) {
    return AddGreaterThan(right, left);
  }
  ConstraintProto* const proto = cp_model_.add_constraints();
  FillLinearTerms(left, right, proto->mutable_linear());
  const int64_t rhs = right.constant() - left.constant();
  proto->mutable_linear()->add_domain(kint64min);
  proto->mutable_linear()->add_domain(rhs - 1);
  return Constraint(proto);
}

Constraint CpModelBuilder::AddLinearConstraint(const LinearExpr& expr,
                                               const Domain& domain) {
  if (!domain.IsReal() && HasRealTerm(expr) && !domain.IsEmpty()) {
    // An explicit integer Domain restricts the activity to lattice points,
    // including for x in [0,1] over the reals. Channel it to an integer.
    if (domain.IsFixed()) return AddEquality(expr, domain.FixedValue());
    return AddEquality(expr, IntegerValueInDomain(domain));
  }
  if (domain.IsReal() || HasRealTerm(expr)) {
    ConstraintProto* ct = cp_model_.add_constraints();
    auto* row = ct->mutable_linear();
    FillLinearTerms(expr, LinearExpr(), row);
    if (expr.constant() != 0) {
      row->add_vars(IndexFromConstant(1));
      row->add_coeffs(expr.constant());
    }
    if (domain.IsReal()) {
      FillDomainInProto(domain, row);
    } else {
      row->mutable_real_domain();  // Present, empty real union.
    }
    return Constraint(ct);
  }
  ConstraintProto* const proto = cp_model_.add_constraints();
  for (const int x : expr.variables()) {
    proto->mutable_linear()->add_vars(x);
  }
  for (const int64_t coeff : expr.coefficients()) {
    proto->mutable_linear()->add_coeffs(coeff);
  }
  const int64_t cst = expr.constant();
  for (const auto& i : domain) {
    proto->mutable_linear()->add_domain(i.start - cst);
    proto->mutable_linear()->add_domain(i.end - cst);
  }
  return Constraint(proto);
}

Constraint CpModelBuilder::AddNotEqual(const LinearExpr& left,
                                       const LinearExpr& right) {
  if (HasRealTerm(left) || HasRealTerm(right)) {
    return AddAllDifferent({left, right});
  }
  ConstraintProto* const proto = cp_model_.add_constraints();
  FillLinearTerms(left, right, proto->mutable_linear());
  const int64_t rhs = right.constant() - left.constant();
  proto->mutable_linear()->add_domain(kint64min);
  proto->mutable_linear()->add_domain(rhs - 1);
  proto->mutable_linear()->add_domain(rhs + 1);
  proto->mutable_linear()->add_domain(kint64max);
  return Constraint(proto);
}

namespace {
std::vector<LinearExpr> Expressions(absl::Span<const RealVar> vars) {
  return std::vector<LinearExpr>(vars.begin(), vars.end());
}
}  // namespace

Constraint CpModelBuilder::AddAllDifferent(absl::Span<const RealVar> vars) {
  return AddAllDifferent(Expressions(vars));
}

Constraint CpModelBuilder::AddAllDifferent(absl::Span<const IntVar> vars) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  for (const IntVar& var : vars) {
    auto* expr = proto->mutable_all_diff()->add_exprs();
    expr->add_vars(var.index());
    expr->add_coeffs(1);
  }
  return Constraint(proto);
}

Constraint CpModelBuilder::AddAllDifferent(absl::Span<const LinearExpr> exprs) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  for (const LinearExpr& expr : exprs) {
    *proto->mutable_all_diff()->add_exprs() = LinearExprToProto(expr);
  }
  return Constraint(proto);
}

Constraint CpModelBuilder::AddAllDifferent(
    std::initializer_list<LinearExpr> exprs) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  for (const LinearExpr& expr : exprs) {
    *proto->mutable_all_diff()->add_exprs() = LinearExprToProto(expr);
  }
  return Constraint(proto);
}

Constraint CpModelBuilder::AddVariableElement(
    LinearExpr index, absl::Span<const RealVar> variables, LinearExpr target) {
  return AddElement(index, Expressions(variables), target);
}

Constraint CpModelBuilder::AddVariableElement(
    LinearExpr index, absl::Span<const IntVar> variables, LinearExpr target) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  *proto->mutable_element()->mutable_linear_index() = LinearExprToProto(index);
  *proto->mutable_element()->mutable_linear_target() =
      LinearExprToProto(target);
  for (const IntVar& var : variables) {
    *proto->mutable_element()->add_exprs() = LinearExprToProto(var);
  }
  return Constraint(proto);
}

Constraint CpModelBuilder::AddElement(LinearExpr index,
                                      absl::Span<const int64_t> values,
                                      LinearExpr target) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  *proto->mutable_element()->mutable_linear_index() = LinearExprToProto(index);
  *proto->mutable_element()->mutable_linear_target() =
      LinearExprToProto(target);
  for (int64_t value : values) {
    proto->mutable_element()->add_exprs()->set_offset(value);
  }
  return Constraint(proto);
}

Constraint CpModelBuilder::AddElement(LinearExpr index,
                                      absl::Span<const LinearExpr> expressions,
                                      LinearExpr target) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  *proto->mutable_element()->mutable_linear_index() = LinearExprToProto(index);
  *proto->mutable_element()->mutable_linear_target() =
      LinearExprToProto(target);
  for (const LinearExpr& expr : expressions) {
    *proto->mutable_element()->add_exprs() = LinearExprToProto(expr);
  }
  return Constraint(proto);
}

Constraint CpModelBuilder::AddElement(
    LinearExpr index, std::initializer_list<LinearExpr> expressions,
    LinearExpr target) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  *proto->mutable_element()->mutable_linear_index() = LinearExprToProto(index);
  *proto->mutable_element()->mutable_linear_target() =
      LinearExprToProto(target);
  for (const LinearExpr& expr : expressions) {
    *proto->mutable_element()->add_exprs() = LinearExprToProto(expr);
  }
  return Constraint(proto);
}

CircuitConstraint CpModelBuilder::AddCircuitConstraint() {
  return CircuitConstraint(cp_model_.add_constraints());
}

MultipleCircuitConstraint CpModelBuilder::AddMultipleCircuitConstraint() {
  return MultipleCircuitConstraint(cp_model_.add_constraints());
}

TableConstraint CpModelBuilder::AddAllowedAssignments(
    absl::Span<const RealVar> variables) {
  return AddAllowedAssignments(Expressions(variables));
}

TableConstraint CpModelBuilder::AddAllowedAssignments(
    absl::Span<const LinearExpr> expressions) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  for (const LinearExpr& expr : expressions) {
    *proto->mutable_table()->add_exprs() = LinearExprToProto(expr);
  }
  return TableConstraint(proto);
}

TableConstraint CpModelBuilder::AddAllowedAssignments(
    absl::Span<const IntVar> variables) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  for (const IntVar var : variables) {
    LinearExpressionProto* expr = proto->mutable_table()->add_exprs();
    expr->add_vars(var.index());
    expr->add_coeffs(1);
  }
  return TableConstraint(proto);
}

TableConstraint CpModelBuilder::AddAllowedAssignments(
    std::initializer_list<LinearExpr> expressions) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  for (const LinearExpr& expr : expressions) {
    *proto->mutable_table()->add_exprs() = LinearExprToProto(expr);
  }
  return TableConstraint(proto);
}

TableConstraint CpModelBuilder::AddForbiddenAssignments(
    absl::Span<const RealVar> variables) {
  return AddForbiddenAssignments(Expressions(variables));
}

TableConstraint CpModelBuilder::AddForbiddenAssignments(
    absl::Span<const LinearExpr> expressions) {
  TableConstraint ct = AddAllowedAssignments(expressions);
  ct.MutableProto()->mutable_table()->set_negated(true);
  return ct;
}

TableConstraint CpModelBuilder::AddForbiddenAssignments(
    absl::Span<const IntVar> variables) {
  TableConstraint ct = AddAllowedAssignments(variables);
  ct.MutableProto()->mutable_table()->set_negated(true);
  return ct;
}

TableConstraint CpModelBuilder::AddForbiddenAssignments(
    std::initializer_list<LinearExpr> expressions) {
  TableConstraint ct = AddAllowedAssignments(expressions);
  ct.MutableProto()->mutable_table()->set_negated(true);
  return ct;
}

Constraint CpModelBuilder::AddInverseConstraint(
    absl::Span<const IntVar> variables,
    absl::Span<const IntVar> inverse_variables) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  for (const IntVar& var : variables) {
    proto->mutable_inverse()->add_f_direct(var.index());
  }
  for (const IntVar& var : inverse_variables) {
    proto->mutable_inverse()->add_f_inverse(var.index());
  }
  return Constraint(proto);
}

ReservoirConstraint CpModelBuilder::AddReservoirConstraint(int64_t min_level,
                                                           int64_t max_level) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  proto->mutable_reservoir()->set_min_level(min_level);
  proto->mutable_reservoir()->set_max_level(max_level);
  return ReservoirConstraint(proto, this);
}

AutomatonConstraint CpModelBuilder::AddAutomaton(
    absl::Span<const LinearExpr> transition_expressions, int starting_state,
    absl::Span<const int> final_states) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  for (const LinearExpr& expr : transition_expressions) {
    *proto->mutable_automaton()->add_exprs() = LinearExprToProto(expr);
  }
  proto->mutable_automaton()->set_starting_state(starting_state);
  for (const int final_state : final_states) {
    proto->mutable_automaton()->add_final_states(final_state);
  }
  return AutomatonConstraint(proto);
}

AutomatonConstraint CpModelBuilder::AddAutomaton(
    absl::Span<const IntVar> transition_variables, int starting_state,
    absl::Span<const int> final_states) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  for (const IntVar& var : transition_variables) {
    LinearExpressionProto* expr = proto->mutable_automaton()->add_exprs();
    expr->add_vars(var.index());
    expr->add_coeffs(1);
  }
  proto->mutable_automaton()->set_starting_state(starting_state);
  for (const int final_state : final_states) {
    proto->mutable_automaton()->add_final_states(final_state);
  }
  return AutomatonConstraint(proto);
}

AutomatonConstraint CpModelBuilder::AddAutomaton(
    std::initializer_list<LinearExpr> transition_expressions,
    int starting_state, absl::Span<const int> final_states) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  for (const LinearExpr& expr : transition_expressions) {
    *proto->mutable_automaton()->add_exprs() = LinearExprToProto(expr);
  }
  proto->mutable_automaton()->set_starting_state(starting_state);
  for (const int final_state : final_states) {
    proto->mutable_automaton()->add_final_states(final_state);
  }
  return AutomatonConstraint(proto);
}

LinearExpressionProto CpModelBuilder::LinearExprToProto(const LinearExpr& expr,
                                                        bool negate) {
  LinearExpressionProto expr_proto;
  if (!negate) {
    expr_proto.mutable_vars()->Assign(expr.variables().begin(),
                                      expr.variables().end());
    expr_proto.mutable_coeffs()->Assign(expr.coefficients().begin(),
                                        expr.coefficients().end());
    expr_proto.set_offset(expr.constant());
    return expr_proto;
  }
  for (int i = 0; i < expr.variables().size(); ++i) {
    AppendNegatedTerm(expr.variables()[i], expr.coefficients()[i], &expr_proto);
  }
  if (expr.constant() == kint64min) {
    expr_proto.set_offset(kint64max);
    expr_proto.add_vars(IndexFromConstant(1));
    expr_proto.add_coeffs(1);
  } else {
    expr_proto.set_offset(-expr.constant());
  }
  return expr_proto;
}

Constraint CpModelBuilder::AddMinEquality(const LinearExpr& target,
                                          absl::Span<const RealVar> vars) {
  return AddMinEquality(target, Expressions(vars));
}

Constraint CpModelBuilder::AddMinEquality(const LinearExpr& target,
                                          absl::Span<const IntVar> vars) {
  ConstraintProto* ct = cp_model_.add_constraints();
  *ct->mutable_lin_max()->mutable_target() =
      LinearExprToProto(target, /*negate=*/true);
  for (const IntVar& var : vars) {
    *ct->mutable_lin_max()->add_exprs() =
        LinearExprToProto(var, /*negate=*/true);
  }
  return Constraint(ct);
}

Constraint CpModelBuilder::AddMinEquality(const LinearExpr& target,
                                          absl::Span<const LinearExpr> exprs) {
  ConstraintProto* ct = cp_model_.add_constraints();
  *ct->mutable_lin_max()->mutable_target() =
      LinearExprToProto(target, /*negate=*/true);
  for (const LinearExpr& expr : exprs) {
    *ct->mutable_lin_max()->add_exprs() =
        LinearExprToProto(expr, /*negate=*/true);
  }
  return Constraint(ct);
}

Constraint CpModelBuilder::AddMinEquality(
    const LinearExpr& target, std::initializer_list<LinearExpr> exprs) {
  ConstraintProto* ct = cp_model_.add_constraints();
  *ct->mutable_lin_max()->mutable_target() =
      LinearExprToProto(target, /*negate=*/true);
  for (const LinearExpr& expr : exprs) {
    *ct->mutable_lin_max()->add_exprs() =
        LinearExprToProto(expr, /*negate=*/true);
  }
  return Constraint(ct);
}

Constraint CpModelBuilder::AddMaxEquality(const LinearExpr& target,
                                          absl::Span<const RealVar> vars) {
  return AddMaxEquality(target, Expressions(vars));
}

Constraint CpModelBuilder::AddMaxEquality(const LinearExpr& target,
                                          absl::Span<const IntVar> vars) {
  ConstraintProto* ct = cp_model_.add_constraints();
  *ct->mutable_lin_max()->mutable_target() = LinearExprToProto(target);
  for (const IntVar& var : vars) {
    *ct->mutable_lin_max()->add_exprs() = LinearExprToProto(var);
  }
  return Constraint(ct);
}

Constraint CpModelBuilder::AddMaxEquality(const LinearExpr& target,
                                          absl::Span<const LinearExpr> exprs) {
  ConstraintProto* ct = cp_model_.add_constraints();
  *ct->mutable_lin_max()->mutable_target() = LinearExprToProto(target);
  for (const LinearExpr& expr : exprs) {
    *ct->mutable_lin_max()->add_exprs() = LinearExprToProto(expr);
  }
  return Constraint(ct);
}

Constraint CpModelBuilder::AddMaxEquality(
    const LinearExpr& target, std::initializer_list<LinearExpr> exprs) {
  ConstraintProto* ct = cp_model_.add_constraints();
  *ct->mutable_lin_max()->mutable_target() = LinearExprToProto(target);
  for (const LinearExpr& expr : exprs) {
    *ct->mutable_lin_max()->add_exprs() = LinearExprToProto(expr);
  }
  return Constraint(ct);
}

Constraint CpModelBuilder::AddDivisionEquality(const LinearExpr& target,
                                               const LinearExpr& numerator,
                                               const LinearExpr& denominator) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  *proto->mutable_int_div()->mutable_target() = LinearExprToProto(target);
  *proto->mutable_int_div()->add_exprs() = LinearExprToProto(numerator);
  *proto->mutable_int_div()->add_exprs() = LinearExprToProto(denominator);
  return Constraint(proto);
}

Constraint CpModelBuilder::AddAbsEquality(const LinearExpr& target,
                                          const LinearExpr& expr) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  *proto->mutable_lin_max()->mutable_target() = LinearExprToProto(target);
  *proto->mutable_lin_max()->add_exprs() = LinearExprToProto(expr);
  *proto->mutable_lin_max()->add_exprs() =
      LinearExprToProto(expr, /*negate=*/true);
  return Constraint(proto);
}

Constraint CpModelBuilder::AddModuloEquality(const LinearExpr& target,
                                             const LinearExpr& var,
                                             const LinearExpr& mod) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  *proto->mutable_int_mod()->mutable_target() = LinearExprToProto(target);
  *proto->mutable_int_mod()->add_exprs() = LinearExprToProto(var);
  *proto->mutable_int_mod()->add_exprs() = LinearExprToProto(mod);
  return Constraint(proto);
}

Constraint CpModelBuilder::AddMultiplicationEquality(
    const LinearExpr& target, absl::Span<const RealVar> vars) {
  return AddMultiplicationEquality(target, Expressions(vars));
}

Constraint CpModelBuilder::AddMultiplicationEquality(
    const LinearExpr& target, absl::Span<const IntVar> vars) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  *proto->mutable_int_prod()->mutable_target() = LinearExprToProto(target);
  for (const IntVar& var : vars) {
    *proto->mutable_int_prod()->add_exprs() = LinearExprToProto(var);
  }
  return Constraint(proto);
}

Constraint CpModelBuilder::AddMultiplicationEquality(
    const LinearExpr& target, absl::Span<const LinearExpr> exprs) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  *proto->mutable_int_prod()->mutable_target() = LinearExprToProto(target);
  for (const LinearExpr& expr : exprs) {
    *proto->mutable_int_prod()->add_exprs() = LinearExprToProto(expr);
  }
  return Constraint(proto);
}

Constraint CpModelBuilder::AddMultiplicationEquality(
    const LinearExpr& target, std::initializer_list<LinearExpr> exprs) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  *proto->mutable_int_prod()->mutable_target() = LinearExprToProto(target);
  for (const LinearExpr& expr : exprs) {
    *proto->mutable_int_prod()->add_exprs() = LinearExprToProto(expr);
  }
  return Constraint(proto);
}
Constraint CpModelBuilder::AddMultiplicationEquality(const LinearExpr& target,
                                                     const LinearExpr& left,
                                                     const LinearExpr& right) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  *proto->mutable_int_prod()->mutable_target() = LinearExprToProto(target);
  *proto->mutable_int_prod()->add_exprs() = LinearExprToProto(left);
  *proto->mutable_int_prod()->add_exprs() = LinearExprToProto(right);

  return Constraint(proto);
}

NoOverlapConstraint CpModelBuilder::AddNoOverlap(
    absl::Span<const IntervalVar> vars) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  for (const IntervalVar& var : vars) {
    proto->mutable_no_overlap()->add_intervals(var.index());
  }
  return NoOverlapConstraint(proto);
}

NoOverlap2DConstraint CpModelBuilder::AddNoOverlap2D() {
  return NoOverlap2DConstraint(cp_model_.add_constraints());
}

CumulativeConstraint CpModelBuilder::AddCumulative(LinearExpr capacity) {
  ConstraintProto* const proto = cp_model_.add_constraints();
  *proto->mutable_cumulative()->mutable_capacity() =
      LinearExprToProto(capacity);
  return CumulativeConstraint(proto, this);
}

void CpModelBuilder::Minimize(const LinearExpr& expr) {
  ClearObjective();
  for (const int x : expr.variables()) {
    cp_model_.mutable_objective()->add_vars(x);
  }
  for (const int64_t coeff : expr.coefficients()) {
    cp_model_.mutable_objective()->add_coeffs(coeff);
  }
  if (HasRealTerm(expr) && (expr.constant() > (int64_t{1} << 53) ||
                            expr.constant() < -(int64_t{1} << 53))) {
    cp_model_.mutable_objective()->add_vars(IndexFromConstant(1));
    cp_model_.mutable_objective()->add_coeffs(expr.constant());
  } else {
    cp_model_.mutable_objective()->set_offset(expr.constant());
  }
}

void CpModelBuilder::Maximize(const LinearExpr& expr) {
  ClearObjective();
  auto* objective = cp_model_.mutable_objective();
  for (int i = 0; i < expr.variables().size(); ++i) {
    AppendNegatedTerm(expr.variables()[i], expr.coefficients()[i], objective);
  }
  if (HasRealTerm(expr) && (expr.constant() > (int64_t{1} << 53) ||
                            expr.constant() < -(int64_t{1} << 53))) {
    objective->add_vars(IndexFromConstant(-1));
    objective->add_coeffs(expr.constant());
  } else {
    objective->set_offset(expr.constant() == kint64min
                              ? 0x1p63
                              : static_cast<double>(-expr.constant()));
  }
  cp_model_.mutable_objective()->set_scaling_factor(-1.0);
}

void CpModelBuilder::Minimize(const DoubleLinearExpr& expr) {
  ClearObjective();
  for (int i = 0; i < expr.variables().size(); ++i) {
    cp_model_.mutable_floating_point_objective()->add_vars(expr.variables()[i]);
    cp_model_.mutable_floating_point_objective()->add_coeffs(
        expr.coefficients()[i]);
  }
  cp_model_.mutable_floating_point_objective()->set_offset(expr.constant());
  cp_model_.mutable_floating_point_objective()->set_maximize(false);
}

void CpModelBuilder::Maximize(const DoubleLinearExpr& expr) {
  ClearObjective();
  for (int i = 0; i < expr.variables().size(); ++i) {
    cp_model_.mutable_floating_point_objective()->add_vars(expr.variables()[i]);
    cp_model_.mutable_floating_point_objective()->add_coeffs(
        expr.coefficients()[i]);
  }
  cp_model_.mutable_floating_point_objective()->set_offset(expr.constant());
  cp_model_.mutable_floating_point_objective()->set_maximize(true);
}

void CpModelBuilder::SetObjectiveDomain(const Domain& domain) {
  CHECK(cp_model_.has_objective())
      << "Set an integer-coefficient objective first.";
  const auto& vars = cp_model_.objective().vars();
  if (!domain.IsReal()) {
    if (domain.IsEmpty()) {
      // An empty legacy repeated field denotes an unrestricted activity.
      FillDomainInProto(Domain::FromRealIntervals({}),
                        cp_model_.mutable_objective());
      return;
    }
    for (const int v : vars) {
      CHECK(!cp_model_.variables(v).has_real_domain())
          << "A real variable in the objective requires a real activity "
             "domain.";
    }
  }
  FillDomainInProto(domain, cp_model_.mutable_objective());
}

void CpModelBuilder::ClearObjectiveDomain() {
  if (!cp_model_.has_objective()) return;
  cp_model_.mutable_objective()->clear_domain();
  cp_model_.mutable_objective()->clear_real_domain();
}

void CpModelBuilder::ClearObjective() {
  cp_model_.clear_objective();
  cp_model_.clear_floating_point_objective();
}

bool CpModelBuilder::HasObjective() const {
  return cp_model_.has_objective() || cp_model_.has_floating_point_objective();
}

void CpModelBuilder::AddDecisionStrategy(
    absl::Span<const RealVar> variables,
    DecisionStrategyProto::VariableSelectionStrategy var_strategy,
    DecisionStrategyProto::DomainReductionStrategy domain_strategy) {
  AddDecisionStrategy(Expressions(variables), var_strategy, domain_strategy);
}

void CpModelBuilder::AddDecisionStrategy(
    absl::Span<const IntVar> variables,
    DecisionStrategyProto::VariableSelectionStrategy var_strategy,
    DecisionStrategyProto::DomainReductionStrategy domain_strategy) {
  DecisionStrategyProto* const proto = cp_model_.add_search_strategy();
  for (const IntVar& var : variables) {
    LinearExpressionProto* expr = proto->add_exprs();
    if (var.index() >= 0) {
      expr->add_vars(var.index());
      expr->add_coeffs(1);
    } else {
      expr->add_vars(PositiveRef(var.index()));
      expr->add_coeffs(-1);
      expr->set_offset(1);
    }
  }
  proto->set_variable_selection_strategy(var_strategy);
  proto->set_domain_reduction_strategy(domain_strategy);
}

void CpModelBuilder::AddDecisionStrategy(
    absl::Span<const BoolVar> variables,
    DecisionStrategyProto::VariableSelectionStrategy var_strategy,
    DecisionStrategyProto::DomainReductionStrategy domain_strategy) {
  DecisionStrategyProto* const proto = cp_model_.add_search_strategy();
  for (const BoolVar& var : variables) {
    LinearExpressionProto* expr = proto->add_exprs();
    if (var.index() >= 0) {
      expr->add_vars(var.index());
      expr->add_coeffs(1);
    } else {
      expr->add_vars(PositiveRef(var.index()));
      expr->add_coeffs(-1);
      expr->set_offset(1);
    }
  }
  proto->set_variable_selection_strategy(var_strategy);
  proto->set_domain_reduction_strategy(domain_strategy);
}

void CpModelBuilder::AddDecisionStrategy(
    absl::Span<const LinearExpr> expressions,
    DecisionStrategyProto::VariableSelectionStrategy var_strategy,
    DecisionStrategyProto::DomainReductionStrategy domain_strategy) {
  DecisionStrategyProto* const proto = cp_model_.add_search_strategy();
  for (const LinearExpr& expr : expressions) {
    *proto->add_exprs() = LinearExprToProto(expr);
  }
  proto->set_variable_selection_strategy(var_strategy);
  proto->set_domain_reduction_strategy(domain_strategy);
}

void CpModelBuilder::AddDecisionStrategy(
    std::initializer_list<LinearExpr> expressions,
    DecisionStrategyProto::VariableSelectionStrategy var_strategy,
    DecisionStrategyProto::DomainReductionStrategy domain_strategy) {
  DecisionStrategyProto* const proto = cp_model_.add_search_strategy();
  for (const LinearExpr& expr : expressions) {
    *proto->add_exprs() = LinearExprToProto(expr);
  }
  proto->set_variable_selection_strategy(var_strategy);
  proto->set_domain_reduction_strategy(domain_strategy);
}

void CpModelBuilder::AddHint(RealVar var, double value) {
  CHECK_EQ(var.builder_, this);
  CHECK(std::isfinite(value));
  cp_model_.mutable_solution_hint()->add_real_vars(var.index());
  cp_model_.mutable_solution_hint()->add_real_values(value);
}

void CpModelBuilder::AddHint(IntVar var, int64_t value) {
  cp_model_.mutable_solution_hint()->add_vars(var.index());
  cp_model_.mutable_solution_hint()->add_values(value);
}

void CpModelBuilder::AddHint(BoolVar var, bool value) {
  if (var.index() >= 0) {
    cp_model_.mutable_solution_hint()->add_vars(var.index());
    cp_model_.mutable_solution_hint()->add_values(value);
  } else {
    cp_model_.mutable_solution_hint()->add_vars(PositiveRef(var.index()));
    cp_model_.mutable_solution_hint()->add_values(!value);
  }
}

void CpModelBuilder::ClearHints() {
  cp_model_.mutable_solution_hint()->Clear();
}

void CpModelBuilder::AddAssumption(BoolVar lit) {
  cp_model_.mutable_assumptions()->Add(lit.index());
}

void CpModelBuilder::AddAssumptions(absl::Span<const BoolVar> literals) {
  for (const BoolVar& lit : literals) {
    cp_model_.mutable_assumptions()->Add(lit.index());
  }
}

void CpModelBuilder::ClearAssumptions() {
  cp_model_.mutable_assumptions()->Clear();
}

CpModelBuilder CpModelBuilder::Clone() const {
  CpModelBuilder clone;
  clone.ResetFromProto(cp_model_);
  return clone;
}

void CpModelBuilder::ResetFromProto(const CpModelProto& model_proto) {
  cp_model_ = model_proto;

  // Rebuild constant to index map.
  constant_to_index_map_.clear();
  for (int i = 0; i < cp_model_.variables_size(); ++i) {
    const IntegerVariableProto& var = cp_model_.variables(i);
    if (var.domain_size() == 2 && var.domain(0) == var.domain(1)) {
      constant_to_index_map_[var.domain(0)] = i;
    }
  }

  // This one would be more complicated to rebuild. Let's just clear it.
  negative_bool_index_to_integer_index_map_.clear();
}

BoolVar CpModelBuilder::GetBoolVarFromProtoIndex(int index) {
  CHECK_GE(index, 0);
  CHECK_LT(index, cp_model_.variables_size());
  const IntegerVariableProto& proto = cp_model_.variables(index);
  CHECK(!proto.has_real_domain())
      << "A continuous variable cannot be a Boolean";
  CHECK_EQ(2, proto.domain_size())
      << "CpModelBuilder::GetBoolVarFromProtoIndex: The domain of the variable "
         "is not Boolean";
  CHECK_GE(proto.domain(0), 0)
      << "CpModelBuilder::GetBoolVarFromProtoIndex: The domain of the variable "
         "is not Boolean";
  CHECK_LE(proto.domain(1), 1)
      << "CpModelBuilder::GetBoolVarFromProtoIndex: The domain of the variable "
         "is not Boolean";
  return BoolVar(index, this);
}

IntVar CpModelBuilder::GetIntVarFromProtoIndex(int index) {
  CHECK_GE(index, 0);
  CHECK_LT(index, cp_model_.variables_size());
  CHECK(!cp_model_.variables(index).has_real_domain())
      << "Expected an integer variable";
  return IntVar(index, this);
}

RealVar CpModelBuilder::GetRealVarFromProtoIndex(int index) {
  CHECK_GE(index, 0);
  CHECK_LT(index, cp_model_.variables_size());
  CHECK(cp_model_.variables(index).has_real_domain())
      << "Expected a real variable";
  return RealVar(index, this);
}

IntervalVar CpModelBuilder::GetIntervalVarFromProtoIndex(int index) {
  CHECK_GE(index, 0);
  CHECK_LT(index, cp_model_.constraints_size());
  const ConstraintProto& ct = cp_model_.constraints(index);
  CHECK_EQ(ct.constraint_case(), ConstraintProto::kInterval)
      << "CpModelBuilder::GetIntervalVarFromProtoIndex: the referenced "
         "object is not an interval variable";
  return IntervalVar(index, this);
}

bool CpModelBuilder::ExportToFile(absl::string_view filename) const {
  return WriteModelProtoToFile(cp_model_, filename);
}

int64_t SolutionIntegerValue(const CpSolverResponse& r,
                             const LinearExpr& expr) {
  int64_t result = expr.constant();
  const std::vector<int>& variables = expr.variables();
  const std::vector<int64_t>& coefficients = expr.coefficients();
  for (int i = 0; i < variables.size(); ++i) {
    result += r.solution(variables[i]) * coefficients[i];
  }
  return result;
}

bool SolutionBooleanValue(const CpSolverResponse& r, BoolVar x) {
  const int ref = x.index();
  if (RefIsPositive(ref)) {
    return r.solution(ref) == 1;
  } else {
    return r.solution(PositiveRef(ref)) == 0;
  }
}

}  // namespace sat
}  // namespace operations_research
