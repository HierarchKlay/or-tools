# ORToolsGenerated

This package provides generated wire types for use by `ORTools.jl`.

For now, there is a single type of generated files: those from
[ProtoBuf.jl](https://github.com/JuliaIO/ProtoBuf.jl), the Julia compiler for
[Protocol Buffers](https://protobuf.dev/).

## For users

You probably do not need to use this package directly in your application. The
MathOptInterface wrapper in `ORTools.jl` should provide you with all the
required features. This package is likely to be installed as a dependency of
`ORTools.jl`

### CP-SAT continuous model I/O

This fork exposes continuous CP-SAT domains through the generated wire types.
For example, `Sat.RealDomainProto([-1.0, 0.5, 2.0, 3.0])` represents the
union of two closed intervals. With `import ORToolsGenerated.Proto.operations_research.sat as Sat`,
construct a real variable with
`Sat.IntegerVariableProto("x", Int64[], Sat.RealDomainProto([0.0, 1.0]))`.
Variable IDs in the protobuf are zero-based. Real domains on linear rows and
integer-coefficient objectives use the same type. An absent objective domain is
unrestricted, and an explicitly empty real objective domain is infeasible.
`PartialVariableAssignment` has separate integer and real variable/value pairs.

Use `ProtoBuf.encode` and `ProtoBuf.decode` for binary exchange with the
continuous presolver built from this fork. The released Julia MOI optimizer
uses the solver provided by its `ORTools_jll` dependency.

## For maintainers

Human and agent-authored commits in `src` are discouraged, apart from the entry
point `ORToolsGenerated.jl` to include the relevant generated files (which
should not change regularly if at all).

To regenerate the files in `src/genproto`, use the script in
`scripts/run_gen_pb_docker.sh`. Technically, it will use Docker or Podman with a
predefined LTS version of Julia to run `ProtoBuf.jl` and update all the
generated files. You can then proceed with making a new release of
`ORToolsGenerated.jl`.

The script requires a single argument, the path to the `ORToolsGenerated.jl`
package (where the output is written). For instance, if running from the
`scripts` folder, use:

```
bash run_gen_pb_docker.sh ../
```

**Warning:** This script uses the proto files from the installed version of
`ORTools_jll`. You must therefore update the JLL package before running the
script.

To regenerate the CP-SAT mirror for this fork alone, run the following from the
repository root using Julia 1.10.10 with ProtoBuf.jl 1.3.0 installed. This uses
the fork's schema and leaves the other generated modules in place.

```julia
using ProtoBuf
mktempdir() do output
    protojl("ortools/sat/cp_model.proto", pwd(), output)
    rel = joinpath("operations_research", "sat", "cp_model_pb.jl")
    cp(joinpath(output, rel), joinpath("ortools", "julia", "ORToolsGenerated.jl",
                                      "src", "genproto", rel); force=true)
end
```


From the repository root, the package tests run with
`julia --project=ortools/julia/ORToolsGenerated.jl -e 'using Pkg; Pkg.test()'`.
Set `PROTOC` to a C++ protoc executable to include the four native-to-Julia
round trips with the schema from this checkout.
