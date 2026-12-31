# Storage typing guarantees of the RelateNG pipeline.
#
# Every structure the pipeline keeps — the `RelateGeometry`, its point
# locator, the segment strings, the node sections, the topology computer, a
# `PreparedRelate` — has field and element types that follow from the input
# geometry type, the manifold and the algorithm settings. Nothing is stored
# in an `Any` container or behind an abstract field, with one documented
# exception (`TopologyComputer.source_a` / `source_b`, see below). These
# tests fail if untyped storage comes back.

using Test
import GeometryOps as GO
import GeoInterface as GI
import GeometryOps: Planar, Spherical, True

const USP = GO.UnitSpherical.UnitSphericalPoint{Float64}
usp(lon, lat) = USP(GO.UnitSphereFromGeographic()((lon, lat)))

# -- what counts as typed storage ---------------------------------------------

# A type whose values the compiler can store and dispatch on without a
# run-time lookup: a concrete type, or a union of concrete types (which
# Julia stores inline with a tag and splits on).
is_typed(T) = T isa Union ? all(is_typed, Base.uniontypes(T)) : isconcretetype(T)

# Collect `(owner type, field)` for every field which is not typed storage,
# following the pipeline's own structures (types defined in GeometryOps) and
# the containers holding them. The geometry a structure wraps is the caller's
# type and is not looked into.
function untyped_fields!(found, T, seen = Set{Any}())
    if T isa Union
        foreach(U -> untyped_fields!(found, U, seen), Base.uniontypes(T))
        return found
    end
    (T isa DataType && !(T in seen)) || return found
    push!(seen, T)
    if T <: Union{AbstractArray, AbstractDict, AbstractSet, Ref, Tuple}
        for U in T.parameters
            U isa Type || continue
            is_typed(U) || push!(found, (T, :eltype))
            untyped_fields!(found, U, seen)
        end
        return found
    end
    parentmodule(T) === GO || return found
    for (name, FT) in zip(fieldnames(T), fieldtypes(T))
        is_typed(FT) || push!(found, (nameof(T), name))
        untyped_fields!(found, FT, seen)
    end
    return found
end
untyped_fields(T) = untyped_fields!(Tuple{Any, Symbol}[], T)

# -- operands -----------------------------------------------------------------

poly = GI.Polygon([[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 0.0)]])
polyh = GI.Polygon([[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 0.0)],
    [(5.0, 2.0), (6.0, 2.0), (6.0, 3.0), (5.0, 2.0)]])
line = GI.LineString([(0.0, 0.0), (1.0, 1.0)])
ring = GI.LinearRing([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 0.0)])
pt = GI.Point(0.2, 0.1)
mpoly = GI.MultiPolygon([[[(4.0, 0.0), (5.0, 0.0), (5.0, 1.0), (4.0, 0.0)]]])
mpt = GI.MultiPoint([(0.0, 0.0), (5.0, 5.0)])
mline = GI.MultiLineString([[(0.0, 0.0), (1.0, 1.0)], [(2.0, 0.0), (3.0, 1.0)]])
gc_same = GI.GeometryCollection([poly, polyh])
gc_mixed = GI.GeometryCollection([poly, line, pt])
gc_nested = GI.GeometryCollection([GI.GeometryCollection([poly, pt]), mline])
usp_poly = GI.Polygon([GI.LinearRing([usp(0.0, 0.0), usp(10.0, 0.0), usp(10.0, 10.0), usp(0.0, 0.0)])])

# Operands whose type says what they hold. For these, construction of every
# pipeline structure is inferable.
typed_operands = [
    "tuple point" => (0.2, 0.1), "Point" => pt, "LineString" => line,
    "LinearRing" => ring, "Polygon" => poly, "Polygon with hole" => polyh,
    "MultiPoint" => mpt, "MultiLineString" => mline, "MultiPolygon" => mpoly,
    "GeometryCollection of one type" => gc_same,
]
# Collections whose own type leaves the element type open (a
# `Vector{<:WrapperGeometry}` of different geometry kinds). Their
# `RelateGeometry` type is only known at run time, but what is stored is
# typed all the same.
open_operands = [
    "GeometryCollection of mixed types" => gc_mixed,
    "nested GeometryCollection" => gc_nested,
]
spherical_only = ["unit-sphere point" => usp(0.2, 0.1), "unit-sphere Polygon" => usp_poly]

relate_geometry(m, g) = GO.RelateGeometry(m, g; exact = True())
point_locator(m, g) = GO.RelatePointLocator(m, g; exact = True())

@testset "$(nameof(typeof(m)))" for m in (Planar(), Spherical())
    P = GO._kernel_point_type(m)
    LOC = GO._locator_type(m, True(), GO.Mod2Boundary())
    kp = GO._to_kernel_point(m, (0.3, 0.1))
    alg = GO.RelateNG(; manifold = m)
    typed = m isa Spherical ? vcat(typed_operands, spherical_only) : typed_operands

    @testset "the locator type does not depend on the geometry" begin
        @test isconcretetype(LOC)
        @test isempty(untyped_fields(LOC))
        for (_, g) in vcat(typed, open_operands)
            @test GO._get_locator(relate_geometry(m, g)) isa LOC
        end
    end

    @testset "$name" for (name, g) in typed
        rg = @inferred relate_geometry(m, g)
        @test isempty(untyped_fields(typeof(rg)))
        #-- the lazily built locator, and locating through it
        @test @inferred(GO._get_locator(rg)) isa LOC
        @test @inferred(point_locator(m, rg.geom)) isa LOC
        @test @inferred(GO.locate_with_dim(rg, kp)) isa Integer
        @test @inferred(GO.locate_line_end_with_dim(rg, kp)) isa Integer
        @test @inferred(GO.locate_node(rg, kp, GO.NO_POLYGONAL)) isa Integer
        #-- effective points, unique points and edges are kernel-typed
        @test @inferred(GO.get_effective_points(rg)) isa Vector{P}
        @test @inferred(GO.get_unique_points(rg)) isa Set{P}
        @test @inferred(GO.extract_segment_strings(rg, GO.GEOM_A, nothing)) isa
            Vector{GO.RelateSegmentString{P}}
        #-- evaluation, unprepared and prepared, on either side
        @test @inferred(GO.relate_predicate(alg, GO.pred_intersects(), poly, g)) isa Bool
        @test @inferred(GO.relate_predicate(alg, GO.pred_intersects(), g, poly)) isa Bool
        prep = GO.prepare(alg, g)
        @test isempty(untyped_fields(typeof(prep)))
        @test @inferred(GO.relate_predicate(prep, GO.pred_intersects(), poly)) isa Bool
        @test @inferred(GO.relate(prep, poly)) isa GO.DE9IM
    end

    @testset "$name" for (name, g) in open_operands
        rg = relate_geometry(m, g)
        @test isempty(untyped_fields(typeof(rg)))
        @test GO.get_effective_points(rg) isa Vector{P}
        #-- behind the one dispatch on the collection's run-time type,
        #-- everything is inferable again
        @test @inferred(GO._get_locator(rg)) isa LOC
        @test @inferred(GO.locate_with_dim(rg, kp)) isa Integer
        @test @inferred(GO.relate_predicate(alg, GO.pred_intersects(), poly, g)) isa Bool
        prep = GO.prepare(alg, g)
        @test isempty(untyped_fields(typeof(prep)))
        @test @inferred(GO.relate_predicate(prep, GO.pred_intersects(), poly)) isa Bool
    end

    @testset "topology computer" begin
        for (_, g) in vcat(typed, open_operands)
            rga, rgb = relate_geometry(m, poly), relate_geometry(m, g)
            tc = GO.TopologyComputer(GO.pred_intersects(), rga, rgb)
            #-- the computer's type does not depend on the geometry types
            @test typeof(tc) === typeof(GO.TopologyComputer(GO.pred_intersects(), rgb, rga))
            #-- `source_a` / `source_b` are the only untyped fields: opaque
            #-- references to the input `RelateGeometry`s, read in one place
            #-- (to build a point locator the first time a node needs one),
            #-- so that the computer and everything called with it compile
            #-- once per manifold rather than once per pair of geometry types
            @test Set(untyped_fields(typeof(tc))) ==
                Set([(:TopologyComputer, :source_a), (:TopologyComputer, :source_b)])
        end
    end

    @testset "element types" begin
        @test isconcretetype(GO.RelateSegmentString{P})
        @test isempty(untyped_fields(GO.RelateSegmentString{P}))
        @test isconcretetype(GO.NodeSection{P})
        @test isempty(untyped_fields(GO.NodeSection{P}))
        @test isempty(untyped_fields(GO.NodeSections{P}))
        @test fieldtype(GO.NodeSection{P}, :polygonal) === Int32
        @test fieldtype(GO.RelateSegmentString{P}, :parent_polygonal) === Int32
        PIA = GO.IndexedPointInAreaLocator{typeof(m), True}
        @test isconcretetype(PIA)
        @test isempty(untyped_fields(PIA))
        #-- the lazy locator slots of OverlayNG hold the same locator type
        @test isconcretetype(GO._OvLocRef{typeof(m), True})
        @test is_typed(eltype(GO._OvLocRef{typeof(m), True}))
        @test is_typed(eltype(GO._EdgeRingLocRef{typeof(m), True}))
    end
end

# -- allocation budgets for prepared queries ----------------------------------

# A prepared query against a small operand allocates a fixed, small number of
# objects: the operand's `RelateGeometry` shell, the topology computer and,
# for a polygon, its segment strings. An untyped container or a dynamic
# dispatch on the query path shows up as extra allocations per call, so the
# counts are budgeted.
function allocs_per_call(f::F, n) where {F}
    f()
    stats = @timed for _ in 1:n
        f()
    end
    return Base.gc_alloc_count(stats.gcstats) / n
end

@testset "prepared query allocations" begin
    california = GI.Polygon([[(-124.2, 41.99), (-120.0, 41.99), (-120.0, 39.0),
        (-114.6, 35.0), (-114.6, 32.7), (-117.1, 32.5), (-118.5, 34.0), (-120.6, 34.5),
        (-121.9, 36.6), (-122.5, 37.8), (-123.8, 39.8), (-124.4, 40.4), (-124.2, 41.99)]])
    hexagon(lon, lat; r = 0.12) = begin
        pts = [(lon + r * cosd(a) / cosd(lat), lat + r * sind(a)) for a in 0:60:300]
        push!(pts, pts[1])
        pts
    end

    # Measured 2026-12 (Julia 1.13) as allocations per call, with the counts
    # of the previous, untyped storage in parentheses:
    #
    #                           Spherical    Planar
    #   point inside             6  (25)      6  (25)
    #   point outside            2   (2)      2   (2)
    #   polygon inside          11  (43)      8  (33)
    #   polygon on the boundary 47  (91)     25  (49)
    #   polygon outside          7  (13)      4   (5)
    #
    # Each budget sits between the two. The spherical polygon counts include
    # no allocation for ring orientation, which is decided in place.
    @testset "$(nameof(typeof(m)))" for (m, inside_budget, boundary_budget, outside_budget) in
            ((Spherical(), 14, 56, 10), (Planar(), 12, 32, 4))
        prep = GO.prepare(GO.RelateNG(; manifold = m), california)
        point(lon, lat) = m isa Spherical ? usp(lon, lat) : (lon, lat)
        cell(lon, lat) = m isa Spherical ?
            GI.Polygon([GI.LinearRing([usp(p...) for p in hexagon(lon, lat)])]) :
            GI.Polygon([hexagon(lon, lat)])
        inside, outside = point(-119.0, 37.0), point(-100.0, 37.0)
        cell_in, cell_edge, cell_out = cell(-119.0, 37.0), cell(-120.0, 40.5), cell(-100.0, 37.0)
        @test GO.relate_predicate(prep, GO.pred_contains(), inside)
        @test !GO.relate_predicate(prep, GO.pred_contains(), outside)
        @test GO.relate_predicate(prep, GO.pred_contains(), cell_in)
        @test GO.relate_predicate(prep, GO.pred_intersects(), cell_edge)
        @test !GO.relate_predicate(prep, GO.pred_contains(), cell_edge)
        @test !GO.relate_predicate(prep, GO.pred_intersects(), cell_out)
        @test allocs_per_call(() -> GO.relate_predicate(prep, GO.pred_contains(), inside), 1000) <= 12
        @test allocs_per_call(() -> GO.relate_predicate(prep, GO.pred_intersects(), inside), 1000) <= 12
        @test allocs_per_call(() -> GO.relate_predicate(prep, GO.pred_contains(), outside), 1000) <= 12
        @test allocs_per_call(() -> GO.relate_predicate(prep, GO.pred_intersects(), cell_in), 1000) <= inside_budget
        @test allocs_per_call(() -> GO.relate_predicate(prep, GO.pred_intersects(), cell_edge), 1000) <= boundary_budget
        @test allocs_per_call(() -> GO.relate_predicate(prep, GO.pred_intersects(), cell_out), 1000) <= outside_budget
    end
end
