# A prepared polygonal element is located through a point-in-area index or by
# the ring scan (`_indexes_point_in_area`): on the plane by a size threshold,
# on the sphere always through the index. Both routes stay supported, and the
# answers must not depend on which one an element takes.

using Test
import GeometryOps as GO
import GeoInterface as GI
import GeometryOps: Planar, Spherical

const CX, CY = 10.3, 20.2

# A ring of `n` stored points (the closing point included) around the centre.
function ring(n, r; cx = CX, cy = CY, reversed = false)
    pts = [(cx + r * cos(t + 0.1), cy + r * sin(t + 0.1)) for t in range(0, 2pi; length = n)[1:(n - 1)]]
    reversed && reverse!(pts)
    return push!(pts, pts[1])
end

# Polygonal elements of exactly `n` stored points: one ring; a ring with two
# holes; a multipolygon of two polygons, one of them with a hole.
function elements(n)
    out = Any[GI.Polygon([ring(n, 2.0)])]
    if 8 <= n < 12
        push!(out, GI.Polygon([ring(n - 4, 2.0), ring(4, 0.4; cx = CX + 0.9, reversed = true)]))
    elseif n >= 12
        push!(out, GI.Polygon([ring(n - 8, 2.0), ring(4, 0.4; cx = CX - 0.9, reversed = true),
            ring(4, 0.4; cx = CX + 0.9, reversed = true)]))
        push!(out, GI.MultiPolygon([
            GI.Polygon([ring(n - 8, 2.0), ring(4, 0.4; cx = CX + 0.9, reversed = true)]),
            GI.Polygon([ring(4, 1.0; cx = CX + 6.0)])]))
    end
    return out
end

# Points inside, outside but within the extent, outside the extent, in a hole,
# on shell and hole vertices; and polygons inside, across and outside.
function queries(a)
    qs = Any[GI.Point((CX + 0.05, CY + 0.03)), GI.Point((CX + 1.9, CY + 1.9)),
        GI.Point((CX + 9.0, CY + 9.0)), GI.Point((CX + 0.9, CY)), GI.Point((CX - 0.9, CY)),
        GI.Point((CX + 6.0, CY + 0.1))]
    polys = GI.trait(a) isa GI.MultiPolygonTrait ? collect(GI.getgeom(a)) : [a]
    for p in polys, r in GI.getring(p), i in (1, 2, GI.npoint(r) - 1)
        v = GI.getpoint(r, i)
        push!(qs, GI.Point((GI.x(v), GI.y(v))))
    end
    for (x, y, r) in ((CX, CY + 0.9, 0.3), (CX + 2.0, CY, 0.5), (CX + 0.9, CY, 0.2), (CX - 7.0, CY, 0.5))
        push!(qs, GI.Polygon([ring(7, r; cx = x, cy = y)]))
    end
    return qs
end

has_index(prep) = GO._pia_index(only(prep.geom_a.core.locator.poly_locator)) !== nothing

# A longitude/latitude rectangle: on the sphere its meridian edges make the
# index build take the exact-arithmetic route.
const RECTANGLE = GI.Polygon([[(CX - 2.0, CY - 1.5), (CX + 2.0, CY - 1.5), (CX + 2.0, CY + 1.5),
    (CX - 2.0, CY + 1.5), (CX - 2.0, CY - 1.5)]])

@testset "$(nameof(typeof(m)))" for m in (Planar(), Spherical())
    alg = GO.RelateNG(; manifold = m)
    threshold = GO._pia_index_min_points(m)
    # the plane indexes from a threshold, the sphere always
    @test (threshold > 4) == (m isa Planar)
    sizes = m isa Planar ? (threshold - 1, threshold) : (4, 5, 7, 8, 16)
    cases = Any[(n, a) for n in sizes for a in elements(n)]
    push!(cases, (5, RECTANGLE))
    for (n, a) in cases
        @test GI.npoint(a) == n
        prep = GO.prepare(alg, a)
        @test has_index(prep) == (n >= threshold)
        # the unprepared evaluation always scans
        for b in queries(a)
            @test GO.relate(prep, b) == GO.relate(alg, a, b)
            for pred in (GO.pred_contains, GO.pred_covers, GO.pred_intersects, GO.pred_touches)
                @test GO.relate_predicate(prep, pred(), b) == GO.relate_predicate(alg, pred(), a, b)
            end
        end
    end
    # the same element located through the scan and through the index, with
    # each locator built directly
    @testset "scan and index agree on one element" begin
        shapes = Any[a for n in (5, 7, 16, 65) for a in elements(n)]
        push!(shapes, RECTANGLE)
        for a in shapes, p in filter(q -> GI.trait(q) isa GI.PointTrait, queries(a))
            w = GO._relate_cache_extents(m, a)
            k = GO._to_kernel_point(m, p)
            indexed = GO.IndexedPointInAreaLocator(m, w; exact = GO.True())
            unindexed = GO.IndexedPointInAreaLocator(m, w; exact = GO.True(), indexed = false)
            @test GO._pia_index(indexed) !== nothing && GO._pia_index(unindexed) === nothing
            scanned = GO._scans_geometry(unindexed) ?
                GO._locate_point_in_polygonal(m, k, GI.trait(w), w; exact = GO.True()) :
                GO.locate(unindexed, k)
            @test GO.locate(indexed, k) == scanned
        end
    end
    # a collection decides per element
    small, large = GI.Polygon([ring(7, 1.0)]), GI.Polygon([ring(101, 1.0; cx = CX + 5.0)])
    prep = GO.prepare(alg, GI.GeometryCollection([small, large]))
    locators = prep.geom_a.core.locator.poly_locator
    @test [GO._pia_index(l) !== nothing for l in locators] ==
        [GO._indexes_point_in_area(m, small), GO._indexes_point_in_area(m, large)]
    @test GO._indexes_point_in_area(m, large) && GO._indexes_point_in_area(m, small) == (m isa Spherical)
    # an unprepared locator never indexes
    unprepared = GO.RelatePointLocator(m, GO._relate_cache_extents(m, large); exact = GO.True())
    GO.locate_with_dim(unprepared, GO._relate_cache_extents(m, large), GO._to_kernel_point(m, (CX + 5.0, CY)))
    @test all(l -> l === nothing || GO._pia_index(l) === nothing, unprepared.poly_locator)
end
