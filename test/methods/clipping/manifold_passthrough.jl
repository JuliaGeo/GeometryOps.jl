using Test
import GeoInterface as GI
import GeometryOps as GO
using StaticArrays: SVector

# Wrapped longitudes distinguish spherical dispatch from planar bounds and predicates.
function passthrough_box(x1, y1, x2, y2, ::Type{T} = Float64) where T
    pts = [(x1,y1), (x2,y1), (x2,y2), (x1,y2), (x1,y1)]
    GI.Polygon([[T.((mod(x + 180, 360) - 180, y)) for (x,y) in pts]])
end
passthrough_xyz(p) = GO.apply(GI.PointTrait(), p) do pt
    GO.UnitSpherical.UnitSphericalPoint(pt)
end
passthrough_area(m, polys) = sum(p -> GO.area(m, p), polys; init = 0.0)

@testset "Manifold and numeric type through clipping" begin
    for T in (Float32, Float64), xyz in (false, true)
        m = GO.Spherical()
        convertpoly = xyz ? passthrough_xyz : identity
        a = convertpoly(passthrough_box(170,-10,190,10,T))
        b = convertpoly(passthrough_box(175,-5,195,15,T))
        expected_type = xyz ? GO.UnitSpherical.UnitSphericalPoint{T} : Tuple{T,T}
        for op in (GO.intersection, GO.union, GO.difference)
            reference = op(m, a, b, T; target = GI.PolygonTrait())
            @test !isempty(reference)
            @test all(p -> all(pt -> pt isa expected_type, GI.getpoint(p)), reference)
            for aa in (a, GI.MultiPolygon([a,a])), bb in (b, GI.MultiPolygon([b,b]))
                result = op(m, aa, bb, T; target = GI.PolygonTrait())
                @test passthrough_area(m, result) ≈ passthrough_area(m, reference) rtol=(T === Float32 ? 2e-5 : 1e-12)
                @test all(p -> all(pt -> pt isa expected_type, GI.getpoint(p)), result)
                multi = op(m, aa, bb, T; target = GI.MultiPolygonTrait())
                @test GO.area(m, multi) ≈ passthrough_area(m, reference) rtol=(T === Float32 ? 2e-5 : 1e-12)
            end
        end
        for correction in (GO.UnionIntersectingPolygons(m,T), GO.DiffIntersectingPolygons(m,T))
            result = correction(GI.MultiPolygon([a,a]))
            @test GI.ngeom(result) == 1
            @test GO.area(m,result) ≈ GO.area(m,a)
            @test first(GI.getpoint(first(GI.getgeom(result)))) isa expected_type
        end
    end
end

@testset "Spherical holes" begin
    m = GO.Spherical()
    for xyz in (false,true)
        conv = xyz ? passthrough_xyz : identity
        outer = conv(passthrough_box(160,-20,200,20))
        hole = conv(passthrough_box(172,-8,188,8))
        island = conv(passthrough_box(176,-4,184,4))
        donut = GI.Polygon([GI.getexterior(outer),GI.getexterior(hole)])
        # Containment uses holes, including when every longitude box spans the dateline.
        @test isempty(GO.intersection(m,donut,island;target=GI.PolygonTrait()))
        united = GO.union(m,donut,island;target=GI.PolygonTrait())
        @test length(united) == 2
        @test passthrough_area(m,united) ≈ GO.area(m,donut)+GO.area(m,island)
        @test passthrough_area(m,GO.difference(m,outer,hole;target=GI.PolygonTrait())) ≈ GO.area(m,donut)
        # Test overlapping holes and holes that cut a notch through the exterior.
        hole2 = conv(passthrough_box(180,-6,192,6))
        donut2 = GI.Polygon([GI.getexterior(outer),GI.getexterior(hole2)])
        for b in (donut2,conv(passthrough_box(182,-15,205,15)))
            i = GO.intersection(m,donut,b;target=GI.PolygonTrait())
            u = GO.union(m,donut,b;target=GI.PolygonTrait())
            d = GO.difference(m,donut,b;target=GI.PolygonTrait())
            @test passthrough_area(m,i)+passthrough_area(m,u) ≈ GO.area(m,donut)+GO.area(m,b) rtol=1e-10
            @test passthrough_area(m,i)+passthrough_area(m,d) ≈ GO.area(m,donut) rtol=1e-10
        end
    end
end

@testset "Spherical intersection points and accelerators" begin
    m = GO.Spherical()
    # The great-circle arc bulges north of both endpoints: vertex envelopes are disjoint.
    a = GI.Line([(-45.0,60.0),(45.0,60.0)])
    b = GI.Line([(0.0,65.0),(0.0,80.0)])
    for T in (Float32,Float64), xyz in (false,true)
        aa,bb = xyz ? (passthrough_xyz(a),passthrough_xyz(b)) : (a,b)
        result = GO.intersection_points(m,aa,bb,T)
        @test length(result) == 1
        @test first(result) isa (xyz ? GO.UnitSpherical.UnitSphericalPoint{T} : Tuple{T,T})
        @test result == GO.intersection_points(m,GO.AutoAccelerator(),aa,bb,T)
        @test result == GO.intersection(m,aa,bb,T;target=GI.PointTrait())
    end
    for accelerator in (GO.SingleSTRtree(),GO.SingleNaturalTree(),GO.DoubleNaturalTree(),GO.ThinnedDoubleNaturalTree())
        @test_throws ArgumentError GO.intersection_points(m,accelerator,a,b)
    end
end

@testset "Spherical cut preserves representation" begin
    for T in (Float32,Float64), xyz in (false,true)
        conv = xyz ? passthrough_xyz : identity
        p = conv(passthrough_box(170,-10,190,10,T))
        line = conv(GI.Line([T.((180,-20)),T.((180,20))]))
        pieces = GO.cut(GO.Spherical(),p,line,T)
        @test length(pieces) == 2
        @test passthrough_area(GO.Spherical(),pieces) ≈ GO.area(GO.Spherical(),p) rtol=(T === Float32 ? 2e-6 : 1e-12)
        @test all(poly -> all(pt -> pt isa (xyz ? GO.UnitSpherical.UnitSphericalPoint{T} : Tuple{T,T}), GI.getpoint(poly)),pieces)
    end
end

@testset "Correction metadata and empty multipolygons" begin
    crs = :test_crs
    p = passthrough_box(0,0,5,5)
    multi = GI.MultiPolygon([p,p]; crs)
    for correction in (GO.UnionIntersectingPolygons(),GO.DiffIntersectingPolygons())
        @test GI.crs(correction(multi)) == crs
    end
    empty_multi = GO.difference(p,p;target=GI.MultiPolygonTrait())
    @test GI.ngeom(empty_multi) == 0
    for op in (GO.union,GO.intersection,GO.difference)
        result = op(empty_multi,empty_multi;target=GI.MultiPolygonTrait())
        @test GI.ngeom(result) == 0
    end
end

include(joinpath(@__DIR__, "..", "..", "external", "s2geography", "s2geography.jl"))
using .S2Geog
using GeometryOpsTestHelpers: write_wkb

@testset "Spherical holes agree with S2" begin
    if s2_available()
        outer = passthrough_box(160,-20,200,20)
        hole = passthrough_box(172,-8,188,8)
        hole2 = passthrough_box(180,-6,192,6)
        donut = GI.Polygon([GI.getexterior(outer),GI.getexterior(hole)])
        donut2 = GI.Polygon([GI.getexterior(outer),GI.getexterior(hole2)])
        m = GO.Spherical(radius = S2Geog.S2_RADIUS)
        for b in (donut2,passthrough_box(182,-15,205,15),passthrough_box(176,-4,184,4)),
            (name,op) in ((:intersection,GO.intersection),(:union,GO.union),(:difference,GO.difference))
            expected = s2_area(s2_overlay(name,write_wkb(donut),write_wkb(b)))
            scale = s2_area(write_wkb(donut)) + s2_area(write_wkb(b))
            for conv in (identity,passthrough_xyz)
                result = op(m,conv(donut),conv(b);target=GI.PolygonTrait())
                @test abs(passthrough_area(m,result)-expected) ≤ 1e-10*scale
            end
        end
    else
        @test_skip false
    end
end

@testset "Cut line-order pairing on concave polygons" begin
    points = [(0.,0.),(6.,0.),(6.,6.),(4.,6.),(4.,2.),(2.,2.),(2.,6.),(0.,6.)]
    for m in (GO.Planar(), GO.Spherical()), reverse_ring in (false,true), offset in eachindex(points)
        pts = circshift(reverse_ring ? reverse(points) : points, offset)
        p = GI.Polygon([vcat(pts,[pts[1]])])
        fully_crossing = GI.Line([(-1.,4.),(7.,4.)])
        pieces = GO.cut(m,p,fully_crossing)
        @test length(pieces) == 3
        @test passthrough_area(m,pieces) ≈ GO.area(m,p) rtol=1e-12
        # Both endpoints lie in different lobes. Two crossings do not mean a full cut.
        partial = GI.Line([(1.,4.),(5.,4.)])
        @test GI.coordinates(only(GO.cut(m,p,partial))) == GI.coordinates(p)
    end
end

@testset "Mixed spherical representations" begin
    a = passthrough_box(170,-10,190,10)
    b = passthrough_box(175,-5,195,15)
    m = GO.Spherical()
    for xyz_a in (false,true), xyz_b in (false,true), op in (GO.intersection,GO.union,GO.difference)
        aa = xyz_a ? passthrough_xyz(a) : a
        bb = xyz_b ? passthrough_xyz(b) : b
        expected_type = xyz_a ? GO.UnitSpherical.UnitSphericalPoint{Float64} : Tuple{Float64,Float64}
        reference = op(m,a,b;target=GI.PolygonTrait())
        for firstarg in (aa,GI.MultiPolygon([aa])), lastarg in (bb,GI.MultiPolygon([bb]))
            result = op(m,firstarg,lastarg;target=GI.PolygonTrait())
            @test passthrough_area(m,result) ≈ passthrough_area(m,reference) rtol=1e-12
            @test all(p -> all(pt -> pt isa expected_type,GI.getpoint(p)),result)
            multi = op(m,firstarg,lastarg;target=GI.MultiPolygonTrait())
            @test GO.area(m,multi) ≈ passthrough_area(m,reference) rtol=1e-12
            @test all(p -> all(pt -> pt isa expected_type,GI.getpoint(p)),GI.getpolygon(multi))
        end
    end
end

@testset "Planar numeric-type forwarding" begin
    a = passthrough_box(0,0,2,2)
    b = passthrough_box(1,-1,3,1)
    for op in (GO.union,GO.intersection,GO.difference), prefix in ((),(GO.Planar(),))
        ps = op(prefix...,a,b,Float32;target=GI.PolygonTrait())
        @test first(GI.getpoint(first(ps))) isa Tuple{Float32,Float32}
    end
end

@testset "Mixed representation passthrough is bit-exact" begin
    m = GO.Spherical()
    a = GI.Polygon([[ (170.123456789,-2.123456789), (174.987654321,-1.987654321),
        (173.765432109,3.123456789), (170.123456789,-2.123456789) ]])
    outer = passthrough_xyz(passthrough_box(165,-10,180,10))
    disjoint = passthrough_xyz(passthrough_box(140,-5,145,5))
    ma = GI.MultiPolygon([a])
    result = GO.intersection(m,ma,outer;target=GI.PolygonTrait())
    @test collect(GI.getpoint(only(result))) == collect(GI.getpoint(a))
    for result in (GO.union(m,ma,disjoint;target=GI.PolygonTrait()), GO.difference(m,ma,disjoint;target=GI.PolygonTrait()))
        pts = collect(Iterators.flatten(GI.getpoint.(result)))
        @test all(p -> p in pts, GI.getpoint(a))
    end
end

# StaticArrays' comprehension preserves the input shape as a SizedVector. No-crossing
# results must instead use the same concrete Vector storage as traced polygons.
function static_passthrough_polygon(rings)
    GI.Polygon(SVector((GI.LinearRing(SVector(points...)) for points in rings)...))
end

@testset "Static polygon storage in no-crossing results" begin
    for (m, point) in ((GO.Planar(), identity), (GO.Spherical(radius=1.0), identity),
                      (GO.Spherical(radius=1.0), GO.UnitSphereFromGeographic()))
        box(x1, y1, x2, y2) = point.([(x1,y1), (x2,y1), (x2,y2), (x1,y2), (x1,y1)])
        outer = static_passthrough_polygon([box(0.,0.,4.,4.)])
        inner = static_passthrough_polygon([box(1.,1.,2.,2.)])
        far = static_passthrough_polygon([box(10.,0.,11.,1.)])
        donut = static_passthrough_polygon([box(0.,0.,4.,4.), box(1.,1.,2.,2.)])
        for (op, a, b, expected, n) in (
            (GO.intersection, outer, inner, GO.area(m, inner), 1),
            (GO.intersection, inner, outer, GO.area(m, inner), 1),
            (GO.union, outer, far, GO.area(m, outer)+GO.area(m, far), 2),
            (GO.union, donut, far, GO.area(m, donut)+GO.area(m, far), 2),
            (GO.difference, donut, far, GO.area(m, donut), 1),
        )
            result = op(m, a, b; target=GI.PolygonTrait())
            @test length(result) == n
            @test passthrough_area(m, result) ≈ expected
            op === GO.difference && @test GI.nhole(only(result)) == 1
        end
        line = GI.Line([point((20.,20.)), point((21.,21.))])
        pieces = GO.cut(m, donut, line)
        @test length(pieces) == 1
        @test GO.area(m, only(pieces)) ≈ GO.area(m, donut)
        @test GI.nhole(only(pieces)) == 1
    end
end

# The same holds for the lists of components: a multipolygon over an `SVector` of polygons
# must be rebuilt into `Vector` storage before `UnionIntersectingPolygons` and
# `DiffIntersectingPolygons` (the default `fix_multipoly`) and the multipolygon clips
# hand it to the tracer. Each case is compared with the same geometry backed by `Vector`s.
function static_passthrough_multipolygon(polys)
    GI.MultiPolygon(SVector((static_passthrough_polygon(rings) for rings in polys)...))
end
function vector_passthrough_multipolygon(polys)
    GI.MultiPolygon([GI.Polygon([GI.LinearRing(points) for points in rings]) for rings in polys])
end

@testset "Static multipolygon storage" begin
    for (m, point) in ((GO.Planar(), identity), (GO.Spherical(radius=1.0), identity),
                      (GO.Spherical(radius=1.0), GO.UnitSphereFromGeographic()))
        box(x1, y1, x2, y2) = point.([(x1,y1), (x2,y1), (x2,y2), (x1,y2), (x1,y1)])
        # (components of a, components of b); a's first two components overlap
        a_components = [[box(0.,0.,2.,2.)], [box(1.,1.,3.,3.)], [box(10.,0.,12.,2.), box(10.5,0.5,11.,1.)]]
        b_components = [[box(1.5,0.5,2.5,1.5)], [box(5.,5.,6.,6.)]]
        for (a_comp, b_comp) in ((a_components, b_components), (a_components, [b_components[1]]),
                                 (a_components[1:1], b_components))
            static_a, static_b = static_passthrough_multipolygon(a_comp), static_passthrough_multipolygon(b_comp)
            vector_a, vector_b = vector_passthrough_multipolygon(a_comp), vector_passthrough_multipolygon(b_comp)
            static_poly, vector_poly = static_passthrough_polygon(b_comp[1]), GI.Polygon([GI.LinearRing(r) for r in b_comp[1]])
            for op in (GO.intersection, GO.union, GO.difference)
                for (sa, sb, va, vb) in ((static_a, static_b, vector_a, vector_b),
                                         (static_a, static_poly, vector_a, vector_poly),
                                         (static_poly, static_b, vector_poly, vector_b))
                    reference = op(m, va, vb; target = GI.PolygonTrait())
                    result = op(m, sa, sb; target = GI.PolygonTrait())
                    @test length(result) == length(reference)
                    @test passthrough_area(m, result) ≈ passthrough_area(m, reference)
                    multi_reference = op(m, va, vb; target = GI.MultiPolygonTrait())
                    multi_result = op(m, sa, sb; target = GI.MultiPolygonTrait())
                    @test GI.npolygon(multi_result) == GI.npolygon(multi_reference)
                    @test GO.area(m, multi_result) ≈ GO.area(m, multi_reference)
                    @test GI.getgeom(multi_result) isa Vector
                end
            end
        end
        for correction in (GO.UnionIntersectingPolygons(m), GO.DiffIntersectingPolygons(m))
            reference = correction(vector_passthrough_multipolygon(a_components))
            result = correction(static_passthrough_multipolygon(a_components))
            @test GI.getgeom(result) isa Vector
            @test GI.npolygon(result) == GI.npolygon(reference)
            @test GO.area(m, result) ≈ GO.area(m, reference)
        end
        # With no correction applied, an empty static multipolygon's components are returned as is
        static_b = static_passthrough_multipolygon(b_components)
        no_components = SVector{0, typeof(static_passthrough_polygon(first(b_components)))}()
        empty_static = GI.MultiPolygon{false, false, typeof(no_components), Nothing, Nothing}(no_components, nothing, nothing)
        union_with_empty = GO.union(m, empty_static, static_b; target = GI.MultiPolygonTrait(), fix_multipoly = nothing)
        @test GI.npolygon(union_with_empty) == 2
        @test GO.area(m, union_with_empty) ≈ GO.area(m, static_b)
        difference_from_empty = GO.difference(m, static_b, empty_static; target = GI.MultiPolygonTrait(), fix_multipoly = nothing)
        @test GI.npolygon(difference_from_empty) == 2
        @test GO.area(m, difference_from_empty) ≈ GO.area(m, static_b)
        # the two overlapping components merge (union) or become disjoint pieces (diff)
        @test GI.npolygon(GO.UnionIntersectingPolygons(m)(static_passthrough_multipolygon(a_components))) == 2
        @test GI.npolygon(GO.DiffIntersectingPolygons(m)(static_passthrough_multipolygon(a_components))) == 3
    end
end
