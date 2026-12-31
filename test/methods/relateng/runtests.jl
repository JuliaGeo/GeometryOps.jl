using SafeTestsets

@safetestset "DE9IM" begin include("de9im.jl") end
@safetestset "Predicates" begin include("predicates.jl") end
@safetestset "Kernel" begin include("kernel.jl") end
@safetestset "Kernel conformance" begin include("kernel_conformance.jl") end
@safetestset "Kernel along-segment ordering" begin include("kernel_along_segment.jl") end
@safetestset "Spherical kernel conformance" begin include("kernel_conformance_spherical.jl") end
@safetestset "S2 edge-crossing conformance" begin include("s2_crossings_conformance.jl") end
@safetestset "Point locator" begin include("point_locator.jl") end
@safetestset "Indexed point-in-area locator" begin include("indexed_point_in_area.jl") end
@safetestset "RelateGeometry" begin include("relate_geometry.jl") end
@safetestset "Node topology" begin include("node_topology.jl") end
@safetestset "TopologyComputer" begin include("topology_computer.jl") end
@safetestset "Edge intersector" begin include("edge_intersector.jl") end
@safetestset "XML harness" begin include("xml_harness.jl") end
@safetestset "RelateNG engine" begin include("relate_ng.jl") end
@safetestset "JTS XML suite" begin include("xml_suite.jl") end
@safetestset "Spherical relate end-to-end" begin include("spherical_end_to_end.jl") end
@safetestset "Spherical crossing node location" begin include("spherical_crossing_nodes.jl") end
@safetestset "Spherical preparation reuse" begin include("preparation_reuse.jl") end
@safetestset "LibGEOS differential fuzz" begin include("fuzz.jl") end
@safetestset "Allocations and type stability" begin include("allocations.jl") end
@safetestset "Typed storage" begin include("typed_storage.jl") end
@safetestset "Prepared geometry under concurrent queries" begin include("prepared_concurrency.jl") end
@safetestset "Point-in-area index threshold" begin include("point_in_area_threshold.jl") end
@safetestset "Throwaway geometries" begin include("throwaway_geometry.jl") end
# Further files appended here as tasks land:
# ...
