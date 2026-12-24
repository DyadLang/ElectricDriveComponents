using ElectricDriveComponents
using Test
using DyadInterface: symbolic_container
using SciMLBase: successful_retcode

const EDC = ElectricDriveComponents
const T = EDC.Tests

# TEST_GROUP selects "Generated", "Reference" or "Physics"; the default runs all of them.
const GROUP = get(ENV, "TEST_GROUP", "All")

if GROUP in ("All", "Generated")
    include("../generated/tests.jl")
end
if GROUP in ("All", "Reference")
    include("reference_tests.jl")
end
if GROUP in ("All", "Physics")
    include("physics_tests.jl")
end
