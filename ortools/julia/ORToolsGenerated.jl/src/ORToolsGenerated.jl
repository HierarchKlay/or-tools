module ORToolsGenerated

module Proto
include("genproto/operations_research/operations_research.jl")
end

# Older CP-SAT clients construct the wire messages positionally. Supply the
# protobuf defaults for fields added since that interface was generated.
import .Proto.operations_research.sat

sat.IntegerVariableProto(name, domain) = sat.IntegerVariableProto(name, domain, nothing)
sat.LinearConstraintProto(vars, coeffs, domain) =
    sat.LinearConstraintProto(vars, coeffs, domain, nothing)
sat.PartialVariableAssignment(vars, values) =
    sat.PartialVariableAssignment(vars, values, Int32[], Float64[])
sat.CpObjectiveProto(vars, coeffs, offset, scale, domain, exact, before, after, factor) =
    sat.CpObjectiveProto(vars, coeffs, offset, scale, domain, exact, before, after, factor, nothing)
sat.FloatObjectiveProto(vars, coeffs, offset, maximize) =
    sat.FloatObjectiveProto(vars, coeffs, offset, maximize, Int64[], Int64[])
sat.InverseConstraintProto(direct, inverse) =
    sat.InverseConstraintProto(direct, inverse, sat.LinearExpressionProto[], sat.LinearExpressionProto[])

# The new inner_objective_value follows inner_objective_lower_bound.
sat.CpSolverResponse(old::Vararg{Any,24}) =
    sat.CpSolverResponse(old[1:9]..., zero(Int64), old[10:end]...)

end
