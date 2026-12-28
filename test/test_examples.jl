module ExampleTests

import ElectricDriveDemoComponents as EDC
import JSON
using Test

"""
    case_settings(name)

Read the run settings in the `tests` metadata of the example `name`.
"""
function case_settings(name)
    source = read(joinpath(pkgdir(EDC), "dyad", "Examples", "$name.dyad"), String)
    metadata = match(r"^metadata (\{.*^\})\nend"ms, source)[1]
    return JSON.parse(metadata)["Dyad"]["tests"]["case1"]
end

const EXAMPLES = ("FirstDrive", "FrictionCurves")

# With different settings, the documented run and the tested run disagree.
@testset "Analysis of $name uses its test settings" for name in EXAMPLES
    spec = getfield(EDC.Examples, Symbol(name, "Transient__Spec"))()
    case = case_settings(name)
    @test spec.stop == case["stop"]
    @test spec.abstol == case["abstol"]
    @test spec.reltol == case["reltol"]
    @test string(spec.alg) == case["solver"]
end

end
