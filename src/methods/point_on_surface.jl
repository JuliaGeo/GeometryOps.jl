# # Point on surface

export point_on_surface

#=
## What is a point on surface?

A point on surface is a point that is guaranteed to lie inside a polygon. The
[`centroid`](@ref) gives no such guarantee: it can fall in a hole, in the notch of a concave
polygon, or between the parts of a multipolygon. That makes a point on surface the better
choice for placing a label, or for finding out which region a polygon belongs to.

To provide an example, consider this concave polygon in the shape of a 'C':
```@example pointonsurface
import GeometryOps as GO
import GeoInterface as GI
using Makie
using CairoMakie

cshape = GI.Polygon([[(0,0), (0,3), (3,3), (3,2), (1,2), (1,1), (3,1), (3,0), (0,0)]])
f, a, p = poly(collect(GI.getpoint(cshape)); axis = (; aspect = DataAspect()))
```
The centroid (in red) is outside the polygon, and the point on surface (in black) is inside:
```@example pointonsurface
scatter!(GO.centroid(cshape); color = :red)
scatter!(GO.point_on_surface(cshape); color = :black)
f
```

## Implementation

This is the scan line method of `InteriorPointArea` in JTS:

1. Choose a horizontal line halfway between two vertex heights: the nearest at or below the
   middle of the envelope, and the nearest above it. The line then passes through no vertex,
   and along no edge, of a polygon that has an area.
2. Find where the line crosses the edges of all rings. Going from left to right, the line is
   inside the polygon after an odd number of crossings.
3. Return the midpoint of the widest stretch that is inside.

JTS collects the crossings in a list and sorts it. Here, each crossing instead looks for the
next one by going over the edges again. This allocates nothing, and is fast because a scan line
usually crosses few edges. The cost is the number of vertices times the number of crossings, so
it is quadratic for a polygon like a comb, whose every tooth crosses the line.

For a multipolygon, the point is in the part with the largest area. JTS instead takes the widest
stretch over all parts, which can be in a smaller part that is wide and flat.
=#

"""
    point_on_surface([manifold = Planar()], geom, [T = Float64])::Tuple{T, T}

Return a point that lies inside `geom`, away from its boundary, as an `(x, y)` tuple.

Unlike the [`centroid`](@ref), the point is never in a hole or outside a concave polygon.

- For a polygon, the point is on a horizontal line near the middle of the polygon's extent,
  halfway along the widest stretch of that line inside the polygon.
- For a multipolygon, it is the point for the part with the largest area.
- For a point, it is the point itself.
- For a feature, it is the point for the feature's geometry.

Any other geometry, and an empty one, throws an `ArgumentError`. To process a collection or a
table column, broadcast over its geometries.

Only `Planar()` is implemented. Any other manifold throws an `ArgumentError`.

A polygon with no area has no inside, so the result is its first vertex. The same can happen
when a polygon is so thin that no number of type `T` lies between its sides. Polygons must be
valid: if rings cross themselves or each other, the point may be outside.

## Example

```jldoctest
import GeometryOps as GO, GeoInterface as GI

ushape = GI.Polygon([[(0, 0), (5, 0), (5, 4), (4, 4), (4, 1), (2, 1), (2, 4), (0, 4), (0, 0)]])
GO.point_on_surface(ushape)

# output

(1.0, 2.5)
```
"""
point_on_surface(geom, ::Type{T} = Float64) where T <: AbstractFloat =
    point_on_surface(Planar(), geom, T)
point_on_surface(::Planar, geom, ::Type{T} = Float64) where T <: AbstractFloat =
    _point_on_surface(T, GI.trait(geom), geom)
point_on_surface(m::Manifold, geom, ::Type{T} = Float64) where T <: AbstractFloat =
    throw(ArgumentError("`point_on_surface` is not implemented for the manifold $m, only for `Planar()`."))

_point_on_surface(::Type{T}, trait, geom) where T = throw(ArgumentError(
    "`point_on_surface` needs a polygon, multipolygon, point, or feature, but got " *
    (isnothing(trait) ? "a `$(typeof(geom))`, which is not a geometry." : "a geometry with trait `$trait`.")
))

_point_on_surface(::Type{T}, ::GI.FeatureTrait, feature) where T =
    point_on_surface(Planar(), GI.geometry(feature), T)

function _point_on_surface(::Type{T}, ::GI.PointTrait, point) where T
    GI.isempty(point) && _throw_empty_point_on_surface()
    return _pos_xy(T, point)
end

function _point_on_surface(::Type{T}, ::GI.MultiPolygonTrait, multipoly) where T
    largest, largest_area = 0, -one(T)
    for i in 1:GI.ngeom(multipoly)
        poly = GI.getgeom(multipoly, i)
        _has_no_exterior(poly) && continue
        poly_area = area(Planar(), poly, T)
        if poly_area > largest_area
            largest, largest_area = i, poly_area
        end
    end
    largest == 0 && _throw_empty_point_on_surface()
    return _polygon_point_on_surface(T, GI.getgeom(multipoly, largest))
end

function _point_on_surface(::Type{T}, ::GI.AbstractPolygonTrait, poly) where T
    _has_no_exterior(poly) && _throw_empty_point_on_surface()
    return _polygon_point_on_surface(T, poly)
end

_has_no_exterior(poly) = GI.nring(poly) == 0 || GI.npoint(GI.getexterior(poly)) == 0
@noinline _throw_empty_point_on_surface() =
    throw(ArgumentError("`point_on_surface` got an empty geometry, which contains no point."))

@inline _pos_xy(::Type{T}, p) where T = (T(GI.x(p)), T(GI.y(p)))

function _polygon_point_on_surface(::Type{T}, poly) where T
    y = _scan_line_height(T, poly)
    best = _pos_xy(T, GI.getpoint(GI.getexterior(poly), 1)) # kept if the polygon is flat
    width = zero(T)
    for ring in GI.getring(poly)
        n = GI.npoint(ring)
        n == 0 && continue
        #-- Starting from the last point closes an open ring. In a closed ring this
        #-- edge has no length, so it crosses nothing.
        p1 = _pos_xy(T, GI.getpoint(ring, n))
        for i in 1:n
            p2 = _pos_xy(T, GI.getpoint(ring, i))
            if _crosses_height(p1, p2, y)
                x = _crossing_x(p1, p2, y)
                count, next = _crossings_around(poly, x, y)
                if isodd(count) && next - x > width
                    width = next - x
                    best = ((x + next) / 2, y)
                end
            end
            p1 = p2
        end
    end
    return best
end

# The height halfway between the nearest vertex at or below the middle of the envelope
# and the nearest vertex above it.
function _scan_line_height(::Type{T}, poly) where T
    exterior = GI.getexterior(poly)
    low, high = typemax(T), typemin(T)
    for i in 1:GI.npoint(exterior)
        y = T(GI.y(GI.getpoint(exterior, i)))
        low, high = min(low, y), max(high, y)
    end
    middle = (low + high) / 2
    for ring in GI.getring(poly), i in 1:GI.npoint(ring)
        y = T(GI.y(GI.getpoint(ring, i)))
        if y <= middle
            low = max(low, y)
        else
            high = min(high, y)
        end
    end
    return (low + high) / 2
end

@inline _crosses_height((_, y1), (_, y2), y) = (y1 > y) != (y2 > y)
@inline _crossing_x((x1, y1), (x2, y2), y) = x1 + (y - y1) * (x2 - x1) / (y2 - y1)

# The number of edges that cross height `y` at or left of `x`, and the first crossing
# to the right of `x`.
function _crossings_around(poly, x::T, y::T) where T
    count, next = 0, typemax(T)
    for ring in GI.getring(poly)
        n = GI.npoint(ring)
        n == 0 && continue
        p1 = _pos_xy(T, GI.getpoint(ring, n))
        for i in 1:n
            p2 = _pos_xy(T, GI.getpoint(ring, i))
            if _crosses_height(p1, p2, y)
                crossing = _crossing_x(p1, p2, y)
                if crossing <= x
                    count += 1
                else
                    next = min(next, crossing)
                end
            end
            p1 = p2
        end
    end
    return count, next
end
