using Test
import ORToolsGenerated.Proto.operations_research.sat as Sat
import ProtoBuf as PB

function roundtrip(message)
    io = IOBuffer()
    bytes = PB.encode(PB.ProtoEncoder(io), message)
    @test bytes == PB._encoded_size(message)
    seekstart(io)
    return PB.decode(PB.ProtoDecoder(io), typeof(message))
end

@testset "CP-SAT legacy constructors" begin
    big = Int64(2)^53 + 1
    n = roundtrip(Sat.IntegerVariableProto("n", [big, big + 2]))
    @test n.domain == [big, big + 2]
    @test isnothing(n.real_domain)

    row = roundtrip(Sat.LinearConstraintProto(Int32[0], [big], [big, big]))
    @test row.coeffs == [big]
    @test isnothing(row.real_domain)
    hint = roundtrip(Sat.PartialVariableAssignment(Int32[0], [big]))
    @test hint.values == [big]
    @test isempty(hint.real_vars) && isempty(hint.real_values)

    obj = roundtrip(Sat.CpObjectiveProto(Int32[0], [big], 0, 1, Int64[], false, 0, 0, 0))
    @test obj.coeffs == [big] && isnothing(obj.real_domain)
    f = roundtrip(Sat.FloatObjectiveProto(Int32[0], [0.125], 1, true))
    @test f.maximize && isempty(f.domain_mins) && isempty(f.domain_maxs)
    i = roundtrip(Sat.InverseConstraintProto(Int32[2], Int32[3]))
    @test i.f_inverse == [3] && isempty(i.f_expr_direct) && isempty(i.f_expr_inverse)

    response = roundtrip(Sat.CpSolverResponse(
        Sat.CpSolverStatus.UNKNOWN, Int64[], 0, 0, Sat.CpSolverSolution[],
        Sat.IntegerVariableProto[], Int32[], nothing, big, 3, 4, 5, 6, 7,
        8, 9, 10, 11, 0.25, 0.5, 1, 2, "info", "log"))
    @test response.inner_objective_lower_bound == big
    @test response.inner_objective_value == 0 && response.num_integers == 3
    @test response.solve_log == "log"
end

@testset "CP-SAT mixed wire model" begin
    big = Int64(2)^53 + 1
    n = Sat.IntegerVariableProto("n", [big, big + 2])
    r = Sat.IntegerVariableProto("r", Int64[], Sat.RealDomainProto([-Inf, -0.5, 0.25, 1.5]))
    rhs = Sat.RealDomainProto([-3.0, -0.75, 1.25, 4.0])
    empty = Sat.RealDomainProto(Float64[])
    row(domain) = Sat.ConstraintProto("", Int32[], PB.OneOf(:linear,
        Sat.LinearConstraintProto(Int32[1], [big], Int64[], domain)))
    obj(domain) = Sat.CpObjectiveProto(Int32[1], [big], 7, -2, Int64[], false, 0, 0, 0, domain)
    hint = Sat.PartialVariableAssignment(Int32[0], [big], Int32[1], [0.25])
    model = Sat.CpModelProto("", [n, r], [row(rhs), row(empty)], obj(rhs),
                             nothing, Sat.DecisionStrategyProto[], hint, Int32[], nothing)
    decoded = roundtrip(model)
    @test decoded.variables[1].domain == [big, big + 2]
    @test decoded.variables[2].real_domain.intervals == r.real_domain.intervals
    @test decoded.constraints[1].constraint[].real_domain.intervals == rhs.intervals
    @test decoded.constraints[1].constraint[].coeffs == [big]
    @test isempty(decoded.constraints[2].constraint[].real_domain.intervals)
    @test decoded.objective.real_domain.intervals == rhs.intervals
    @test decoded.objective.offset == 7 && decoded.objective.scaling_factor == -2
    @test decoded.solution_hint.vars == [0] && decoded.solution_hint.values == [big]
    @test decoded.solution_hint.real_vars == [1] && decoded.solution_hint.real_values == [0.25]
    @test isempty(roundtrip(obj(empty)).real_domain.intervals)
    @test isnothing(roundtrip(obj(nothing)).real_domain)
end

# Set PROTOC to the C++ protoc binary to verify the Julia wire representation
# against the CP-SAT schema from this checkout.
if haskey(ENV, "PROTOC")
    @testset "C++ and Julia wire interchange" begin
        root = normpath(joinpath(@__DIR__, "..", "..", "..", ".."))
        schema = joinpath(root, "ortools", "sat", "cp_model.proto")
        function check_native_roundtrip(T, text)
            type_name = "operations_research.sat.$(nameof(T))"
            protoc = `$(ENV["PROTOC"]) -I$root`
            bytes = read(pipeline(`$protoc --encode=$type_name $schema`, stdin=IOBuffer(text)))
            message = PB.decode(PB.ProtoDecoder(IOBuffer(bytes)), T)
            io = IOBuffer()
            PB.encode(PB.ProtoEncoder(io), message)
            julia_bytes = take!(io)
            decode(buf) = read(pipeline(`$protoc --decode=$type_name $schema`, stdin=IOBuffer(buf)), String)
            @test decode(bytes) == decode(julia_bytes)
        end

        check_native_roundtrip(Sat.CpModelProto, """
            variables { domain: [9007199254740993, 9007199254740995] }
            constraints { linear { vars: 0 coeffs: 1 domain: [9007199254740993, 9007199254740995] } }
            objective { vars: 0 coeffs: 1 }
            solution_hint { vars: 0 values: 9007199254740993 }
        """)
        check_native_roundtrip(Sat.CpModelProto, """
            variables { domain: [9007199254740993, 9007199254740995] }
            variables { real_domain { intervals: [-inf, -0.5, 0.25, 1.5] } }
            constraints { linear { vars: 1 coeffs: 9007199254740993 real_domain { intervals: [-3, -0.75, 1.25, 4] } } }
            constraints { linear { real_domain {} } }
            objective { vars: 1 coeffs: 9007199254740993 offset: 7 scaling_factor: -2
                        real_domain { intervals: [-0.5, -0.25, 1.5, inf] } }
            solution_hint { vars: 0 values: 9007199254740993 real_vars: 1 real_values: 0.25 }
        """)
        check_native_roundtrip(Sat.CpModelProto, "objective { real_domain {} }")
        check_native_roundtrip(Sat.CpSolverResponse, """
            tightened_variables { real_domain { intervals: [-0.5, 0.5, 2.25, 3] } }
            inner_objective_value: 9007199254740993
        """)
    end
end
