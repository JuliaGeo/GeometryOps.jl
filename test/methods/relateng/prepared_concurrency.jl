# A `PreparedRelate` is read-only once built: `prepare` fills every cache an
# evaluation would otherwise fill on first use, and segment-string extraction
# keeps its counters in the walk. These tests fail if an evaluation writes to
# the prepared geometry again, or if concurrent queries disagree with serial
# ones.

using Test
import GeometryOps as GO
import GeoInterface as GI
import GeometryOps: Planar, Spherical

square(x, y, s) = GI.Polygon([[(x, y), (x + s, y), (x + s, y + s), (x, y + s), (x, y)]])

# Self-noding inputs (every predicate but intersects/disjoint re-extracts
# their edges on each evaluation): crossing lines, and a collection whose two
# polygons share an edge, so points on it are located by the adjacent-edge
# locator.
const MULTILINE = GI.MultiLineString([
    [(0.0, 0.0), (10.0, 10.0), (20.0, 0.0)],
    [(0.0, 10.0), (10.0, 0.0), (20.0, 10.0)],
    [(5.0, -2.0), (5.0, 12.0)],
])
const MIXED = GI.GeometryCollection([
    square(0.0, 0.0, 10.0),
    square(10.0, 0.0, 10.0),
    GI.Polygon([[(22.0, 0.0), (28.0, 0.0), (25.0, 6.0), (22.0, 0.0)]]),
    GI.LineString([(-3.0, 5.0), (25.0, 5.0)]),
    GI.LineString([(10.0, -3.0), (10.0, 13.0)]),
    GI.Point((30.0, 9.0)),
])
const POLY_COLLECTION = GI.GeometryCollection([square(0.0, 0.0, 10.0), square(10.0, 0.0, 10.0)])
const POINTS = GI.MultiPoint([(1.0, 1.0), (5.0, 5.0), (10.0, 3.0)])

# Query geometries of every dimension, on and off the linework of the inputs.
function queries()
    qs = Any[]
    for x in -4.0:3.5:30.0, y in -4.0:3.5:13.0
        push!(qs, GI.Point((x, y)))
        push!(qs, square(x, y, 3.0))
        push!(qs, GI.LineString([(x, y), (x + 4.0, y + 2.5)]))
    end
    append!(qs, [GI.Point((10.0, 3.0)), GI.Point((10.0, 5.0)), GI.Point((5.0, 5.0)),
        GI.LineString([(10.0, 1.0), (10.0, 9.0)]), square(0.0, 0.0, 10.0),
        GI.MultiPoint([(1.0, 1.0), (10.0, 3.0), (40.0, 40.0)])])
    return qs
end

answer(prep, b) = (
    GO.relate(prep, b),
    GO.relate_predicate(prep, GO.pred_contains(), b),
    GO.relate_predicate(prep, GO.pred_covers(), b),
    GO.relate_predicate(prep, GO.pred_touches(), b),
    GO.relate_predicate(prep, GO.pred_crosses(), b),
    GO.relate_predicate(prep, GO.pred_intersects(), b),
)

# The lazily filled slots reachable from a prepared geometry.
function lazy_slots(prep)
    core = prep.geom_a.core
    loc = core.locator
    return (core.locator, core.unique_points, loc.adj_edge_locator, copy(loc.poly_locator))
end
same_slots(x, y) = x[1] === y[1] && x[2] === y[2] && x[3] === y[3] &&
    length(x[4]) == length(y[4]) && all(x[4] .=== y[4])

@testset "$(nameof(typeof(m)))" for m in (Planar(), Spherical())
    alg = GO.RelateNG(; manifold = m)
    qs = queries()

    @testset "prepare fills every lazy cache" begin
        # elements on both sides of the point-in-area index threshold
        big = GI.Polygon([[[(5.0 + 4cos(t), 5.0 + 4sin(t)) for t in range(0, 2pi; length = 101)[1:100]]..., (9.0, 5.0)]])
        for a in (MULTILINE, MIXED, POLY_COLLECTION, POINTS, square(0.0, 0.0, 10.0), big,
                GI.GeometryCollection([big, square(10.0, 0.0, 10.0)]),
                GI.MultiPolygon([square(0.0, 0.0, 10.0), square(12.0, 0.0, 5.0)]))
            prep = GO.prepare(alg, a)
            loc = prep.geom_a.core.locator
            @test loc !== nothing
            @test all(!isnothing, loc.poly_locator)
            @test length(loc.poly_locator) == loc.num_polygons
            @test (loc.adj_edge_locator !== nothing) == (loc.num_polygons > 1)
            @test (prep.geom_a.core.unique_points !== nothing) == (a === POINTS)
            before = lazy_slots(prep)
            foreach(b -> answer(prep, b), qs)
            @test same_slots(before, lazy_slots(prep))
        end
    end

    @testset "extraction gives an element the same id every time" begin
        for (a, box) in ((MULTILINE, square(4.0, 10.5, 2.0)), (MIXED, square(21.0, -1.0, 8.0)))
            prep = GO.prepare(alg, a)
            rg = prep.geom_a
            ids(sss) = [(ss.id, ss.ring_id, ss.dim) for ss in sss]
            first_ids = ids(GO.extract_segment_strings(rg, GO.GEOM_A, nothing))
            @test first_ids == ids(prep.segs_a)
            @test first_ids == ids(GO.extract_segment_strings(rg, GO.GEOM_A, nothing))
            @test first(first_ids)[1] == 1
            @test issorted(first.(first_ids))
            # a filtered extraction skips elements without renumbering the rest
            by_points = Dict(ss.pts => ss.id for ss in prep.segs_a)
            filter = GO.rk_interaction_bounds(m, box)
            some = GO.extract_segment_strings(rg, GO.GEOM_A, filter)
            @test 0 < length(some) < length(prep.segs_a)
            @test all(ss -> by_points[ss.pts] == ss.id, some)
        end
    end

    @testset "concurrent queries agree with serial ones" begin
        ntasks = max(2, 2 * Threads.nthreads())
        for a in (MULTILINE, MIXED)
            prep = GO.prepare(alg, a)
            @test GO.is_self_noding_required(prep.geom_a)
            serial = [answer(prep, b) for b in qs]
            before = lazy_slots(prep)
            # every task runs all the queries, each starting at a different
            # one, so the same evaluation overlaps with different neighbours
            tasks = map(1:ntasks) do t
                Threads.@spawn begin
                    out = Vector{Any}(undef, length(qs))
                    for round in 1:3, k in eachindex(qs)
                        i = mod1(k + t * 7, length(qs))
                        out[i] = answer(prep, qs[i])
                    end
                    out
                end
            end
            @test all(fetch(task) == serial for task in tasks)
            @test same_slots(before, lazy_slots(prep))
            # and against an unprepared evaluation
            @test all(GO.relate(alg, a, qs[i]) == serial[i][1] for i in eachindex(qs))
        end
    end
end
