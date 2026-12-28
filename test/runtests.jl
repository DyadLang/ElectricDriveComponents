# `GROUP` selects "Generated", "Reference", "Physics" or "Examples". `All` runs every group.
const GROUP = get(ENV, "GROUP", "All")

if GROUP in ("All", "Generated")
    include("test_generated.jl")
end
if GROUP in ("All", "Reference")
    include("test_current_reference.jl")
end
if GROUP in ("All", "Physics")
    include("test_physics.jl")
end
if GROUP in ("All", "Examples")
    include("test_examples.jl")
end
