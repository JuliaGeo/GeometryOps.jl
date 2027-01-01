using Test
import GeoInterface as GI
import GeometryOps as GO
import LibGEOS as LG
import ArchGDAL as AG
using GeometryOpsTestHelpers
using Random: Xoshiro

# `within` is false on the boundary, so this tests that the point is strictly inside
inside(geom) = GO.within(GO.point_on_surface(geom), geom)

square(x, y, s) = [(x, y), (x + s, y), (x + s, y + s), (x, y + s), (x, y)]

convex = GI.Polygon([square(0.0, 0.0, 4.0)])
lshape = GI.Polygon([[(0.0, 0.0), (4.0, 0.0), (4.0, 1.0), (1.0, 1.0), (1.0, 4.0), (0.0, 4.0), (0.0, 0.0)]])
ushape = GI.Polygon([[(0.0, 0.0), (5.0, 0.0), (5.0, 4.0), (4.0, 4.0), (4.0, 1.0), (2.0, 1.0), (2.0, 4.0), (0.0, 4.0), (0.0, 0.0)]])
holed = GI.Polygon([square(0.0, 0.0, 4.0), square(1.0, 1.0, 2.0)])
# the envelope's middle height is 2: one vertex there, then a horizontal edge there
middle_vertex = GI.Polygon([[(0.0, 2.0), (2.0, 0.0), (4.0, 2.0), (2.0, 4.0), (0.0, 2.0)]])
middle_edge = GI.Polygon([[(0.0, 0.0), (4.0, 0.0), (4.0, 2.0), (2.0, 2.0), (2.0, 4.0), (0.0, 4.0), (0.0, 0.0)]])
parts = GI.MultiPolygon([[square(0.0, 0.0, 1.0)], [square(4.0, 0.0, 1.5)]])

@testset_implementations "Polygons" begin
    @test GO.point_on_surface($convex) == (2.0, 2.0)
    @test GO.point_on_surface($lshape) == (0.5, 2.5)
    @test GO.point_on_surface($ushape) == (1.0, 2.5)
    @test GO.point_on_surface($holed) == (0.5, 2.0)
    @test GO.point_on_surface($middle_vertex) == (2.0, 3.0)
    @test GO.point_on_surface($middle_edge) == (1.0, 3.0)
    @test inside($convex) && inside($lshape) && inside($ushape) && inside($holed)
    @test inside($middle_vertex) && inside($middle_edge)
end

@testset "The centroid is outside these geometries" begin
    @test all(g -> !GO.within(GO.centroid(g), g), (lshape, ushape, holed, parts))
end

@testset_implementations "Multipolygon" begin
    @test GO.point_on_surface($parts) == (4.75, 0.75)
    @test inside($parts)
end

@testset "The largest part wins over a wider one" begin
    wide = [[(0.0, 0.0), (10.0, 0.0), (10.0, 1.0), (0.0, 1.0), (0.0, 0.0)]]
    tall = [[(20.0, 0.0), (24.0, 0.0), (24.0, 9.0), (20.0, 9.0), (20.0, 0.0)]]
    @test GO.point_on_surface(GI.MultiPolygon([wide, tall])) == (22.0, 4.5)
    @test GO.point_on_surface(GI.MultiPolygon([tall, wide])) == (22.0, 4.5)
end

@testset "Ring direction and closure do not matter" begin
    for poly in (convex, lshape, ushape, holed, middle_vertex, middle_edge)
        rings = [collect(GI.getpoint(r)) for r in GI.getring(poly)]
        p = GO.point_on_surface(poly)
        @test GO.point_on_surface(GI.Polygon(reverse.(rings))) == p
        @test GO.point_on_surface(GI.Polygon([r[1:end-1] for r in rings])) == p
    end
end

@testset "Points, features and manifolds" begin
    @test GO.point_on_surface((1, 2)) === (1.0, 2.0)
    @test GO.point_on_surface(GI.Point(1.0, 2.0, 3.0)) === (1.0, 2.0)
    @test GO.point_on_surface(GI.Feature(holed; properties = (; a = 1))) == (0.5, 2.0)
    @test GO.point_on_surface(GO.Planar(), holed) == (0.5, 2.0)
    @test_throws "not implemented" GO.point_on_surface(GO.Spherical(), holed)
    @test_throws ArgumentError GO.point_on_surface(GO.Geodesic(), holed)
end

@testset "Unsupported and empty geometries throw" begin
    line = GI.LineString([(0.0, 0.0), (1.0, 1.0)])
    for geom in (line, GI.LinearRing(square(0.0, 0.0, 1.0)), GI.MultiPoint([(0.0, 0.0)]),
            GI.MultiLineString([line]), GI.GeometryCollection([convex]))
        @test_throws "but got a geometry with trait" GO.point_on_surface(geom)
    end
    @test_throws "not a geometry" GO.point_on_surface([convex])
    for wkt in ("POLYGON EMPTY", "MULTIPOLYGON EMPTY", "POINT EMPTY")
        @test_throws "empty geometry" GO.point_on_surface(LG.readgeom(wkt))
    end
end

@testset "No area: the first vertex" begin
    @test GO.point_on_surface(GI.Polygon([[(1.0, 2.0), (3.0, 2.0), (5.0, 2.0), (1.0, 2.0)]])) == (1.0, 2.0)
    @test GO.point_on_surface(GI.Polygon([[(1.0, 2.0), (3.0, 4.0), (5.0, 6.0), (1.0, 2.0)]])) == (1.0, 2.0)
    @test GO.point_on_surface(GI.Polygon([fill((1.0, 2.0), 4)])) == (1.0, 2.0)
end

# Star-shaped rings about the origin, and skylines on an integer grid, which have many
# vertices and horizontal edges at the same height. Both are simple by construction.
function star(rng, n, radius)
    ring = map(1:n) do k
        r = radius * (0.2 + 0.8 * rand(rng))
        (r * cospi(2k / n), r * sinpi(2k / n))
    end
    return push!(ring, ring[1])
end
function skyline(rng, n)
    ring = [(0.0, 0.0), (Float64(n), 0.0)]
    for k in n:-1:1
        h = Float64(rand(rng, 1:6))
        push!(ring, (k, h), (k - 1, h))
    end
    return push!(ring, ring[1])
end
function random_polygon(rng, k)
    kind = mod(k, 3)
    kind == 0 && return GI.Polygon([star(rng, rand(rng, 5:40), 1.0)])
    kind == 1 && return GI.Polygon([star(rng, rand(rng, 5:40), 1.0), star(rng, 7, 0.1)])
    return GI.Polygon([skyline(rng, rand(rng, 1:12))])
end

@testset "Random polygons" begin
    rng = Xoshiro(7)
    polys = [random_polygon(rng, k) for k in 1:20_000]
    @test all(inside, polys)
    # LibGEOS agrees that our point is inside, and we agree about its point
    @test all(polys[1:2000]) do poly
        geos_poly = GI.convert(LG, poly)
        x, y = GO.point_on_surface(poly)
        LG.within(LG.Point(x, y), geos_poly) && GO.within(LG.pointOnSurface(geos_poly), poly)
    end
end

@testset "Type stability and allocations" begin
    allocated(geom) = @allocated GO.point_on_surface(geom)
    for geom in (convex, holed, parts, (1.0, 2.0))
        @test (@inferred GO.point_on_surface(geom)) isa Tuple{Float64, Float64}
        @test (@inferred GO.point_on_surface(geom, Float32)) isa Tuple{Float32, Float32}
        allocated(geom)
        @test allocated(geom) == 0 skip = VERSION < v"1.12"
    end
end
