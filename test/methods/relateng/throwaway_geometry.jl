# The unprepared path is the one for a geometry used in a single evaluation:
# nothing is built for it ahead of the step that needs it, it never gets an
# index, and what its constructor works out about a spherical polygon's shell
# is reused instead of being recomputed.

using Test, Random
import GeometryOps as GO
import GeoInterface as GI
import GeometryOps: Planar, Spherical, True, False

ring(cx, cy, r, n; reversed = false) = begin
    pts = [(cx + r * cos(t + 0.1), cy + r * sin(t + 0.1)) for t in range(0, 2pi; length = n + 1)[1:n]]
    reversed && reverse!(pts)
    push!(pts, pts[1])
end
poly(cx, cy, r, n; kw...) = GI.Polygon([ring(cx, cy, r, n; kw...)])

unprepared(alg, g) = GO.RelateGeometry(GO.manifold(alg), g; exact = alg.exact, boundary_rule = alg.boundary_rule)
indexed(loc) = any(l -> l !== nothing && GO._pia_index(l) !== nothing, loc.poly_locator)

@testset "$(nameof(typeof(m)))" for m in (Planar(), Spherical())
    alg = GO.RelateNG(; manifold = m)
    big = poly(10.3, 20.2, 2.0, 100)
    others = (poly(10.4, 20.2, 0.3, 6), poly(12.3, 20.2, 0.5, 6), poly(10.3, 20.2, 5.0, 6),
        GI.Point((10.4, 20.3)), GI.LineString([(9.0, 20.0), (13.0, 20.5)]),
        GI.GeometryCollection([poly(10.4, 20.2, 0.3, 6), poly(12.3, 20.2, 0.5, 100)]))
    preds = (GO.pred_intersects, GO.pred_contains, GO.pred_within, GO.pred_touches, GO.RelateMatrixPredicate)

    @testset "nothing is built before it is needed, and never an index" begin
        for a in (big, others...), b in (big, others...), pred in preds
            rg = unprepared(alg, a)
            # construction makes the extent pass and nothing else
            @test rg.core.locator === nothing && rg.core.unique_points === nothing
            GO.evaluate!(alg, rg, b, pred())
            loc = rg.core.locator
            @test loc === nothing || !indexed(loc)
        end
        # the same geometry prepared does get one
        @test indexed(GO.prepare(alg, big).geom_a.core.locator)
    end

    @testset "prepared and unprepared agree" begin
        prep = GO.prepare(alg, big)
        for b in others, pred in preds
            @test GO.relate_predicate(prep, pred(), b) == GO.relate_predicate(alg, pred(), big, b)
        end
        @test all(GO.relate(prep, b) == GO.relate(alg, big, b) for b in others)
    end
end

@testset "shell points kept by the constructor" begin
    m = Spherical(); alg = GO.RelateNG(; manifold = m)
    rng = Xoshiro(5)
    # only a polygon, on the sphere, with exact predicates
    @test unprepared(GO.RelateNG(), poly(1.0, 1.0, 1.0, 6)).shell === nothing
    @test unprepared(alg, GI.MultiPolygon([poly(1.0, 1.0, 1.0, 6)])).shell === nothing
    @test unprepared(alg, GI.LineString([(0.0, 0.0), (1.0, 1.0)])).shell === nothing
    @test GO.RelateGeometry(m, poly(1.0, 1.0, 1.0, 6); exact = False()).shell === nothing
    @test GO.RelateGeometry(m, poly(1.0, 1.0, 1.0, 6); exact = True()).shell isa GO.ShellPoints

    shapes = Any[poly(10.0, 20.0, 2.0, 6), poly(10.0, 20.0, 2.0, 6; reversed = true),
        GI.Polygon([ring(10.0, 20.0, 2.0, 12), ring(10.0, 20.0, 0.5, 5; reversed = true)]),
        GI.Polygon([ring(10.0, 20.0, 2.0, 7; reversed = true), ring(10.0, 20.0, 0.5, 5)]),
        GI.Polygon([ring(10.0, 20.0, 2.0, 5)[1:5]]),                       # not closed
        GI.Polygon([[(0.0, 0.0), (0.0, 0.0), (4.0, 0.0), (4.0, 3.0), (4.0, 3.0), (0.0, 0.0)]])]
    for _ in 1:200
        n = rand(rng, 3:10)
        c = (rand(rng) * 340 - 170, rand(rng) * 150 - 75)
        ts = sort(rand(rng, n) .* 2pi; rev = rand(rng, Bool))
        pts = [(c[1] + (0.5 + 3rand(rng)) * cos(t), c[2] + (0.5 + 3rand(rng)) * sin(t)) for t in ts]
        push!(shapes, GI.Polygon([push!(pts, pts[1])]))
    end
    for p in shapes
        rg = unprepared(alg, p)
        shell = rg.shell
        @test shell !== nothing
        kept = GO._to_kernel_points(m, GI.getexterior(p))
        @test shell.pts == kept
        @test shell.interior_on_left == GO._ring_interior_on_left(m, kept, false; exact = True())
        # segment strings: the same as from a geometry without kept points
        # (the same polygon inside a collection)
        plain = unprepared(alg, GI.GeometryCollection([p]))
        @test plain.shell === nothing
        for filter in (nothing, GO.get_extent(rg))
            a = GO.extract_segment_strings(rg, true, filter)
            b = GO.extract_segment_strings(plain, true, filter)
            @test length(a) == length(b)
            @test all(x.pts == y.pts && x.ring_id == y.ring_id for (x, y) in zip(a, b))
        end
        # ring locator: the same as one built without the kept orientation
        seeded = only(GO._get_locator(rg).poly_locator)
        direct = GO.IndexedPointInAreaLocator(m, rg.geom; exact = True(), indexed = false)
        @test GO._pia_index(seeded) === nothing
        @test length(seeded.polys) == length(direct.polys) == 1
        s, d = seeded.polys[1].shell, direct.polys[1].shell
        @test s.pts == d.pts && s.n == d.n && s.interior_on_left == d.interior_on_left && s.anchor == d.anchor
        # and the prepared one, which keeps its index
        prep = GO.prepare(alg, p; validate = false)
        @test only(prep.geom_a.core.locator.poly_locator).polys[1].shell.interior_on_left == d.interior_on_left
    end
end
