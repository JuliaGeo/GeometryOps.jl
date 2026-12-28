# NOTE: This functionality is experimental and may change at any time.

# # RelateNG point location
#
# Point-location machinery for RelateNG. This file holds the ports of three
# small, tightly coupled JTS classes, in this order (JTS file boundaries
# preserved as clearly marked sections):
#
# 1. `LinearBoundary`        (JTS LinearBoundary.java)
# 2. `AdjacentEdgeLocator`   (JTS AdjacentEdgeLocator.java) — Task 11
# 3. `RelatePointLocator`    (JTS RelatePointLocator.java)  — Task 12
#
# with one section that has no JTS counterpart between 2 and 3: how the
# locator stores the elements of its geometry (JTS keeps `Geometry`
# references; see "Element storage" below).

#==========================================================================
## LinearBoundary (port of JTS LinearBoundary.java)
==========================================================================#

"""
    LinearBoundary(lines, rule::BoundaryNodeRule)

Determines the boundary points of a linear geometry, using a
[`BoundaryNodeRule`](@ref). `lines` is an iterable of linestrings
(any GeoInterface linestring-like geometries); the endpoint degree of
every line endpoint is counted and the rule decides which degrees are
boundary points.

Coordinate keys are normalized via `_node_point` (kernel.jl): exact
`(Float64, Float64)` tuples with signed zeros normalized (`-0.0 → +0.0`),
so lookups here agree with the `NodeKey` vertex-node identity from the
kernel (Task 7) under Dict bit-pattern hashing.

Faithful to Java: only *empty* lines are skipped. Closed lines are NOT
special-cased — a closed line contributes degree 2 to its closure vertex
(both endpoints coincide), which is never a boundary under the Mod-2 or
monovalent rules but would be under e.g. the endpoint rule.
"""
struct LinearBoundary{BR <: BoundaryNodeRule, P}
    vertex_degree::Dict{P, Int}
    has_boundary::Bool
    rule::BR
end

function LinearBoundary(m::Manifold, lines, rule::BoundaryNodeRule)
    # assert: dim(geom) == 1
    return LinearBoundary(_compute_boundary_points(m, lines), rule)
end

# From an endpoint-degree map already accumulated by the caller
# (`RelatePointLocator` counts endpoints during its one element walk).
LinearBoundary(vertex_degree::Dict, rule::BoundaryNodeRule) =
    LinearBoundary(vertex_degree, _check_boundary(vertex_degree, rule), rule)

function _check_boundary(vertex_degree::Dict, rule::BoundaryNodeRule)
    for degree in values(vertex_degree)
        if is_in_boundary(rule, degree)
            return true
        end
    end
    return false
end

has_boundary(lb::LinearBoundary) = lb.has_boundary

function is_boundary(lb::LinearBoundary, pt)
    key = _node_point(pt)
    haskey(lb.vertex_degree, key) || return false
    degree = lb.vertex_degree[key]
    return is_in_boundary(lb.rule, degree)
end

function _compute_boundary_points(m::Manifold, lines)
    vertex_degree = Dict{_kernel_point_type(m), Int}()
    for line in lines
        _add_line_endpoints!(vertex_degree, m, line)
    end
    return vertex_degree
end

# Count both endpoints of one line (an empty line has none).
function _add_line_endpoints!(vertex_degree::Dict, m::Manifold, line)
    n = GI.npoint(line)
    n == 0 && return nothing
    _add_endpoint!(_to_kernel_point(m, GI.getpoint(line, 1)), vertex_degree)
    _add_endpoint!(_to_kernel_point(m, GI.getpoint(line, n)), vertex_degree)
    return nothing
end

function _add_endpoint!(p, degree::Dict)
    dim = get(degree, p, 0)
    dim += 1
    degree[p] = dim
    return nothing
end

#==========================================================================
## AdjacentEdgeLocator (port of JTS AdjacentEdgeLocator.java)
==========================================================================#

"""
    AdjacentEdgeLocator(m::Manifold, geom; exact)

Determines the location for a point which is known to lie on at least one
edge of a set of polygons. This provides the union-semantics for determining
point location in a GeometryCollection, which may have polygons with
adjacent edges which are effectively in the interior of the geometry.
Note that it is also possible to have adjacent edges which lie on the
boundary of the geometry (e.g. a polygon contained within another polygon
with adjacent edges).

The manifold `m` and the `exact` flag are stored in the struct (rather than
threaded through every call) for consistency with how `RelateGeometry`
holds them (Task 13); [`locate`](@ref locate(::AdjacentEdgeLocator, ::Any))
uses the stored values for all kernel queries.

The Java constructor signature is `AdjacentEdgeLocator(Geometry geom)`; the
manifold/exact parameters are the only additions.
"""
struct AdjacentEdgeLocator{M <: Manifold, E, P}
    m::M
    exact::E
    ring_list::Vector{Vector{P}}
end

function AdjacentEdgeLocator(m::Manifold, geom; exact)
    ring_list = Vector{_kernel_point_type(m)}[]
    _ael_init!(m, ring_list, geom; exact)
    return AdjacentEdgeLocator(m, exact, ring_list)
end

# The same locator over a list of polygonal elements: the rings of the
# elements in list order, which is the order the walk above visits them in.
# `RelatePointLocator` builds it this way from its normalised elements.
function _adjacent_edge_locator(m::Manifold, polygonals::AbstractVector; exact)
    ring_list = Vector{_kernel_point_type(m)}[]
    for polygonal in polygonals
        _ael_init!(m, ring_list, polygonal; exact)
    end
    return AdjacentEdgeLocator(m, exact, ring_list)
end

"""
    locate(ael::AdjacentEdgeLocator, p)

Location (`LOC_INTERIOR` or `LOC_BOUNDARY`) of point `p`, which must lie on
at least one polygon edge of the locator's geometry, under union semantics.
"""
function locate(ael::AdjacentEdgeLocator, p)
    pt = _node_point(p)
    sections = NodeSections(vertex_node(pt))
    for ring in ael.ring_list
        _add_sections!(ael, pt, ring, sections)
    end
    node = create_node(ael.m, sections; exact = ael.exact)
    #node.finish(false, false);
    return has_exterior_edge(node, true) ? LOC_BOUNDARY : LOC_INTERIOR
end

# Port of AdjacentEdgeLocator.addSections.
function _add_sections!(ael::AdjacentEdgeLocator, p, ring, sections::NodeSections)
    for i in 1:(length(ring) - 1)
        p0 = ring[i]
        pnext = ring[i + 1]

        #-- kernel-point equality (all coordinates; the Java equals2D is
        #-- planar-only — spherical kernel points can differ in z alone)
        if p == pnext
            #-- segment final point is assigned to next segment
            continue
        elseif p == p0
            iprev = i > 1 ? i - 1 : length(ring) - 1
            pprev = ring[iprev]
            add_node_section!(sections, _create_section(ael, p, pprev, pnext))
        elseif rk_point_on_segment(ael.m, p, p0, pnext; exact = ael.exact)
            add_node_section!(sections, _create_section(ael, p, p0, pnext))
        end
    end
    return nothing
end

# Port of AdjacentEdgeLocator.createSection. (The Java prints a debug warning
# for zero-length section segments; here they are simply constructed — they
# only arise from invalid rings with repeated points.)
function _create_section(::AdjacentEdgeLocator, p, prev, next)
    return NodeSection(true, DIM_A, Int32(1), Int32(0), NO_POLYGONAL, false, prev, vertex_node(p), next)
end

# Port of AdjacentEdgeLocator.init + addRings: collect the polygon rings of
# the (possibly collection) geometry as canonically oriented coordinate
# vectors. (Java leaves `ringList` null for an empty geometry; here it just
# stays empty.)
function _ael_init!(m, ring_list, geom; exact)
    _add_rings!(m, GI.trait(geom), geom, ring_list; exact)
    return nothing
end

_add_rings!(m, geom, ring_list; exact) =
    _add_rings!(m, GI.trait(geom), geom, ring_list; exact)

function _add_rings!(m, ::GI.PolygonTrait, poly, ring_list; exact)
    shell = GI.getexterior(poly)
    _add_ring!(m, shell, true, ring_list; exact)
    for hole in GI.gethole(poly)
        _add_ring!(m, hole, false, ring_list; exact)
    end
    return nothing
end

#-- recurse through collections (Java `instanceof GeometryCollection` covers
#-- MultiPolygon etc.; multi-point/line elements fall through to the no-op)
function _add_rings!(m, ::GI.AbstractGeometryCollectionTrait, geom, ring_list; exact)
    for g in GI.getgeom(geom)
        _add_rings!(m, g, ring_list; exact)
    end
    return nothing
end

_add_rings!(m, ::GI.AbstractTrait, geom, ring_list; exact) = nothing

# Port of AdjacentEdgeLocator.addRing. (`_orient_ring` — the port of
# RelateGeometry.orient — lived here until Task 13; it now resides with the
# rest of the RelateGeometry port in relate_geometry.jl, together with its
# helper `_ring_is_ccw`.)
function _add_ring!(m, ring, require_cw::Bool, ring_list; exact)
    #TODO: remove repeated points?
    pts = _to_kernel_points(m, ring)
    #-- callers request CW for shells and CCW for holes, so `!require_cw`
    #-- is the ring's role
    pts = _orient_ring(m, pts, require_cw, !require_cw; exact)
    push!(ring_list, pts)
    return nothing
end

#==========================================================================
## Element storage

JTS `RelatePointLocator` keeps three lists of `Geometry` references — points,
lines, polygonal elements — because every Java geometry shares one class.
Here a list of element references is only concretely typed if every element
has the same type, and the type of a `GeometryCollection`'s elements is not
known until run time. So the locator never stores element references:

- **Points** are stored as kernel points (`Set{P}`), as in JTS.
- **Lines** contribute their endpoints to the [`LinearBoundary`](@ref) when
  the locator is built. Their coordinates are only needed again by a scan
  for a point that is not a node.
- **Polygonal elements** are located through one
  [`IndexedPointInAreaLocator`](@ref) slot per element, or on the plane
  unprepared by scanning the element's rings directly.

Where the coordinates of lines and polygonal elements are read from depends
on the input geometry's trait, in two cases:

1. A curve, a multi-curve, a polygon or a multi-polygon **holds its elements
   in place**: a curve or a (multi)polygon is its own single element, and a
   multi-curve's lines are its children. Their type follows from the
   geometry's type, so the locator reads them through the geometry itself,
   which the caller passes in as `src` (`_inplace_lines`,
   `_inplace_polygonal`). Nothing is copied.
2. Any other collection (a `GeometryCollection`, in practice) has elements
   of types unknown until run time. They are **normalised** once, when the
   locator is built, into the kernel-space element types below
   (`_kernel_line_type`, `_kernel_polygonal_type`): GeoInterface wrappers
   over `Vector{P}` coordinates with the element's interaction bounds stored
   on them. Those types depend on the manifold alone, so the lists are
   concretely typed for any collection, and every function that reads an
   element works on both forms unchanged.

The walk that builds the locator is therefore the only place that dispatches
dynamically on a collection's elements, once per element; every point
location afterwards is statically dispatched. A locator's type depends on
the manifold, `exact` and the boundary rule only — not on the geometry it
was built from.
==========================================================================#

# Kernel-space element types: what the elements of a collection are
# normalised into. `Z` is whether the manifold's kernel points are 3D.
_kernel_ring_type(m::Manifold) = GI.Wrappers.LinearRing{
    _kernel_point_is3d(m), false, Vector{_kernel_point_type(m)}, _kernel_extent_type(m), Nothing}
_kernel_line_type(m::Manifold) = GI.Wrappers.LineString{
    _kernel_point_is3d(m), false, Vector{_kernel_point_type(m)}, _kernel_extent_type(m), Nothing}
_kernel_polygon_type(m::Manifold) = GI.Wrappers.Polygon{
    _kernel_point_is3d(m), false, Vector{_kernel_ring_type(m)}, _kernel_extent_type(m), Nothing}
# A polygonal element is a Polygon or a MultiPolygon; both normalise to a
# multi-polygon (of one polygon, for a Polygon), so the list has one type.
_kernel_polygonal_type(m::Manifold) = GI.Wrappers.MultiPolygon{
    _kernel_point_is3d(m), false, Vector{_kernel_polygon_type(m)}, _kernel_extent_type(m), Nothing}

# The wrappers are built with their default (field) constructors: the
# keyword constructors inspect the first child to find `Z`/`M`, which fails
# for a polygonal element with no non-empty polygon.
_kernel_line(m::Manifold, line) = _kernel_line_type(m)(
    _to_kernel_points(m, line), _kernel_extent(m, rk_interaction_bounds(m, line)), nothing)
_kernel_ring(m::Manifold, ring) = _kernel_ring_type(m)(
    _to_kernel_points(m, ring), _kernel_extent(m, rk_interaction_bounds(m, ring)), nothing)

# Empty rings and polygons contribute nothing to any consumer and cannot be
# given bounds, so they are dropped. A polygon is dropped with its shell.
function _kernel_polygon!(polys::Vector, m::Manifold, poly)
    GI.isempty(poly) && return nothing
    shell = GI.getexterior(poly)
    GI.isempty(shell) && return nothing
    rings = _kernel_ring_type(m)[_kernel_ring(m, shell)]
    for hole in GI.gethole(poly)
        GI.isempty(hole) || push!(rings, _kernel_ring(m, hole))
    end
    push!(polys, _kernel_polygon_type(m)(
        rings, _kernel_extent(m, rk_interaction_bounds(m, poly)), nothing))
    return nothing
end

function _kernel_polygonal(m::Manifold, ::GI.PolygonTrait, poly)
    polys = _kernel_polygon_type(m)[]
    _kernel_polygon!(polys, m, poly)
    return _kernel_polygonal_type(m)(
        polys, _kernel_extent(m, rk_interaction_bounds(m, poly)), nothing)
end
function _kernel_polygonal(m::Manifold, ::GI.MultiPolygonTrait, mp)
    polys = _kernel_polygon_type(m)[]
    for poly in GI.getgeom(mp)
        _kernel_polygon!(polys, m, poly)
    end
    return _kernel_polygonal_type(m)(
        polys, _kernel_extent(m, rk_interaction_bounds(m, mp)), nothing)
end

# Whether a geometry of this trait holds its line and polygonal elements in
# place (case 1 above).
_holds_elements_in_place(::Union{GI.AbstractCurveTrait, GI.AbstractMultiCurveTrait,
    GI.PolygonTrait, GI.MultiPolygonTrait}) = true
_holds_elements_in_place(_) = false

# The lines `src` holds in place: itself for a curve, its children for a
# multi-curve, none otherwise (including `src === nothing`).
_inplace_lines(src) = _inplace_lines(GI.trait(src), src)
_inplace_lines(::GI.AbstractCurveTrait, src) = (src,)
_inplace_lines(::GI.AbstractMultiCurveTrait, src) = GI.getgeom(src)
_inplace_lines(_, src) = ()

# The polygonal element `src` holds in place: itself for a (multi)polygon,
# `nothing` otherwise (including `src === nothing`).
_inplace_polygonal(src) = _inplace_polygonal(GI.trait(src), src)
_inplace_polygonal(::Union{GI.PolygonTrait, GI.MultiPolygonTrait}, src) = src
_inplace_polygonal(_, src) = nothing

#==========================================================================
## RelatePointLocator (port of JTS RelatePointLocator.java)
==========================================================================#

"""
    RelatePointLocator(m::Manifold, geom; exact, is_prepared = false,
                       boundary_rule = Mod2Boundary())

Locates a point on a geometry, including mixed-type collections.
The dimension of the containing geometry element is also determined.
GeometryCollections are handled with union semantics;
i.e. the location of a point is that location of that point
on the union of the elements of the collection.

Union semantics for GeometryCollections has the following behaviours:

1. For a mixed-dimension (heterogeneous) collection a point may lie on two
   geometry elements with different dimensions. In this case the location on
   the largest-dimension element is reported.
2. For a collection with overlapping or adjacent polygons, points on polygon
   element boundaries may lie in the effective interior of the collection
   geometry.

Supports specifying the [`BoundaryNodeRule`](@ref) to use for line endpoints
(`RelateGeometry` passes its rule down here; the default matches Java's
`BoundaryNodeRule.OGC_SFS_BOUNDARY_RULE`, i.e. Mod-2).

The Java constructor signature is `RelatePointLocator(geom, isPrepared,
bnRule)`; the manifold/`exact` parameters are the only additions (consistent
with [`AdjacentEdgeLocator`](@ref)). As in JTS, prepared mode swaps the
per-polygon `SimplePointInAreaLocator` ring loop for a cached
[`IndexedPointInAreaLocator`](@ref) (indexed_point_in_area.jl), created
lazily on the first use per polygonal element (Task 22); unprepared planar
mode scans the rings directly on every query, while the spherical path
caches a per-element locator in both modes (its kernel-space ring cache is
what makes queries conversion-free). Repeated point location against one
geometry is what [`prepare`](@ref) is for.

Unlike the Java class the locator does not keep `geom`: the methods that may
need to read an element's coordinates take the geometry as `src` (see
"Element storage" above), and the locator's type does not depend on it. A
`src` of `nothing` is allowed where no in-place element can be reached: for
a collection, and for locating a node (`locate_node`).
"""
mutable struct RelatePointLocator{M <: Manifold, E, BR <: BoundaryNodeRule, P, KL, KA}
    const m::M
    const exact::E
    const is_prepared::Bool
    const boundary_rule::BR
    # the geometry is a Polygon or MultiPolygon (Java: `geom instanceof
    # Polygonal`), in which every node lies on the boundary
    const is_polygonal::Bool
    # Java caches `isEmpty = geom.isEmpty()` (recursive emptiness); since
    # `extractElements` skips empty elements, the input is recursively empty
    # iff nothing was extracted.
    const is_empty::Bool
    # `P` is the manifold's kernel point type (Phase 3).
    const points::Set{P}
    # the number of (non-empty) line and polygonal elements, wherever their
    # coordinates are held
    const num_lines::Int
    const num_polygons::Int
    const line_boundary::LinearBoundary{BR, P}
    # the normalised elements of a collection; both empty when the geometry
    # holds its elements in place
    const lines::Vector{KL}
    const polygons::Vector{KA}
    # per-polygonal-element locators (prepared mode, and every spherical
    # mode), created lazily by `_get_poly_locator` on the element's first
    # query (Java: polyLocator, filled by getLocator)
    const poly_locator::Vector{Union{Nothing, IndexedPointInAreaLocator{M, E}}}
    # lazily built on the first multi-boundary point (Java: adjEdgeLocator)
    adj_edge_locator::Union{Nothing, AdjacentEdgeLocator{M, E, P}}
end

# The locator type for a manifold, `exact` flag and boundary rule: the lazy
# locator slot of a `RelateGeometry` is typed with it before any locator
# exists.
_locator_type(m::M, ::E, ::BR) where {M <: Manifold, E, BR <: BoundaryNodeRule} =
    RelatePointLocator{M, E, BR, _kernel_point_type(m), _kernel_line_type(m),
        _kernel_polygonal_type(m)}

function RelatePointLocator(m::Manifold, geom; exact,
        is_prepared::Bool = false, boundary_rule::BoundaryNodeRule = Mod2Boundary())
    #-- init(geom)
    P = _kernel_point_type(m)
    points = Set{P}()
    vertex_degree = Dict{P, Int}()
    lines = _kernel_line_type(m)[]
    polygons = _kernel_polygonal_type(m)[]
    trait = GI.trait(geom)
    num_lines, num_polygons = _extract_elements!(m, points, vertex_degree, lines, polygons,
        !_holds_elements_in_place(trait), trait, geom)
    is_empty = isempty(points) && num_lines == 0 && num_polygons == 0
    # Java builds `lineBoundary` only when lines exist; an empty
    # LinearBoundary behaves identically (no boundary, no boundary points),
    # so it is built unconditionally here.
    line_boundary = LinearBoundary(vertex_degree, boundary_rule)
    # Java allocates `polyLocator` for both modes (its unprepared arm caches
    # SimplePointInAreaLocator objects); the planar direct ring scan here is
    # stateless, so on Planar only prepared mode fills it — the spherical
    # path fills it in both modes (kernel-space ring cache).
    PL = IndexedPointInAreaLocator{typeof(m), typeof(exact)}
    poly_locator = Vector{Union{Nothing, PL}}(nothing,
        _uses_poly_locators(m, is_prepared) ? num_polygons : 0)
    is_polygonal = trait isa Union{GI.PolygonTrait, GI.MultiPolygonTrait}
    #-- P cannot be inferred from the `nothing` adj_edge_locator, so spell out
    #-- every type parameter
    return _locator_type(m, exact, boundary_rule)(
        m, exact, is_prepared, boundary_rule, is_polygonal, is_empty,
        points, num_lines, num_polygons, line_boundary, lines, polygons, poly_locator,
        nothing)
end

# Whether polygonal elements are located through cached per-element
# locators: prepared mode queries the interval-indexed locator (y-intervals
# on the plane, lon-intervals on the sphere); the spherical unprepared arm
# also goes through the cached per-element locator, in scan mode over its
# kernel-space rings — the JTS shape too: Java's unprepared arm caches
# per-element SimplePointInAreaLocators in the same slot.
_uses_poly_locators(::Manifold, is_prepared::Bool) = is_prepared
_uses_poly_locators(::Spherical, is_prepared::Bool) = true

has_boundary(loc::RelatePointLocator) = has_boundary(loc.line_boundary)

#=
Port of RelatePointLocator.extractElements + addPoint/addLine/addPolygonal:
trait-dispatched traversal of the (possibly nested) collection structure.
Returns the number of line and polygonal elements found. With `normalise`
their kernel-space forms are appended to `lines`/`polygons` as well; without
it (a geometry holding its elements in place) they are only counted.

For a collection whose elements have different types the recursive call is
dispatched at run time, once per element. This is the one such dispatch in
the locator, and it runs once, when the locator is built.
=#
_extract_elements!(m, points, vertex_degree, lines, polygons, normalise::Bool, geom) =
    _extract_elements!(m, points, vertex_degree, lines, polygons, normalise, GI.trait(geom), geom)

function _extract_elements!(m, points, vertex_degree, lines, polygons, normalise::Bool,
        ::GI.PointTrait, geom)
    GI.isempty(geom) && return (0, 0)
    #-- addPoint: normalized kernel points, as in LinearBoundary
    push!(points, _to_kernel_point(m, geom))
    return (0, 0)
end
function _extract_elements!(m, points, vertex_degree, lines, polygons, normalise::Bool,
        ::GI.AbstractCurveTrait, geom)
    GI.isempty(geom) && return (0, 0)
    #-- addLine (Java LinearRing extends LineString, hence AbstractCurve)
    _add_line_endpoints!(vertex_degree, m, geom)
    normalise && push!(lines, _kernel_line(m, geom))
    return (1, 0)
end
function _extract_elements!(m, points, vertex_degree, lines, polygons, normalise::Bool,
        trait::Union{GI.PolygonTrait, GI.MultiPolygonTrait}, geom)
    GI.isempty(geom) && return (0, 0)
    #-- addPolygonal: whole polygonal geometry kept as one element
    normalise && push!(polygons, _kernel_polygonal(m, trait, geom))
    return (0, 1)
end
function _extract_elements!(m, points, vertex_degree, lines, polygons, normalise::Bool,
        ::GI.AbstractGeometryCollectionTrait, geom)
    GI.isempty(geom) && return (0, 0)
    #-- covers GeometryCollection, MultiPoint, MultiLineString
    num_lines = num_polygons = 0
    for g in GI.getgeom(geom)
        nl, np = _extract_elements!(m, points, vertex_degree, lines, polygons,
            normalise, g)::Tuple{Int, Int}
        num_lines += nl
        num_polygons += np
    end
    return (num_lines, num_polygons)
end
_extract_elements!(m, points, vertex_degree, lines, polygons, normalise::Bool,
    ::GI.AbstractTrait, geom) = (0, 0)

"""
    locate(loc::RelatePointLocator, src, p)

The location (`LOC_*` code) of point `p` relative to the locator's geometry,
under GC union semantics.
"""
locate(loc::RelatePointLocator, src, p) = dimloc_location(locate_with_dim(loc, src, p))

"""
    locate_line_end_with_dim(loc::RelatePointLocator, src, p)

Locates a line endpoint, as a `DL_*` dimension-location code.
In a mixed-dim GC, the line end point may also lie in an area.
In this case the area location is reported.
Otherwise, the dimloc is either `DL_LINE_BOUNDARY` or `DL_LINE_INTERIOR`,
depending on the endpoint valence and the [`BoundaryNodeRule`](@ref) in place.
"""
function locate_line_end_with_dim(loc::RelatePointLocator, src, p)
    #-- if a GC with areas, check for point on area
    if loc.num_polygons > 0
        loc_poly = locate_on_polygons(loc, src, p, false, NO_POLYGONAL)
        loc_poly != LOC_EXTERIOR && return dimloc_area(loc_poly)
    end
    #-- not in area, so return line end location
    return is_boundary(loc.line_boundary, p) ? DL_LINE_BOUNDARY : DL_LINE_INTERIOR
end

"""
    locate_node(loc::RelatePointLocator, p, parent_polygonal)

The location (`LOC_*` code) of a point `p` which is known to be a node of
the geometry (i.e. a vertex or on an edge). `parent_polygonal` is the index
of the polygonal element the point is a node of (or `NO_POLYGONAL`).
"""
locate_node(loc::RelatePointLocator, p, parent_polygonal::Integer) =
    dimloc_location(locate_node_with_dim(loc, p, parent_polygonal))

"""
    locate_node_with_dim(loc::RelatePointLocator, p, parent_polygonal)

The dimension-location (`DL_*` code) of a point `p` which is known to be a
node of the geometry.

A node never reaches an element held in place — in a polygonal geometry it
is on the boundary, and lines are not scanned for a node — so this needs no
`src`.
"""
locate_node_with_dim(loc::RelatePointLocator, p, parent_polygonal::Integer) =
    locate_with_dim(loc, nothing, p, true, parent_polygonal)

"""
    locate_with_dim(loc::RelatePointLocator, src, p)

Computes the topological location (`DL_*` dimension-location code) of a
single point in a geometry, including the dimension of the geometry element
the point is located in (if not in the exterior). It handles both
single-element and multi-element geometries. The algorithm for multi-part
geometries takes into account the SFS Boundary Determination Rule.
"""
locate_with_dim(loc::RelatePointLocator, src, p) =
    locate_with_dim(loc, src, p, false, NO_POLYGONAL)

# Private 5-argument form (Java `locateWithDim(p, isNode, parentPolygonal)`):
# `is_node` indicates the coordinate is a node (on an edge) of the geometry.
function locate_with_dim(loc::RelatePointLocator, src, p, is_node::Bool,
        parent_polygonal::Integer)
    loc.is_empty && return DL_EXTERIOR

    #=
    In a polygonal geometry a node must be on the boundary.
    (This is not the case for a mixed collection, since
    the node may be in the interior of a polygon.)
    =#
    if is_node && loc.is_polygonal
        return DL_AREA_BOUNDARY
    end

    dim_loc = compute_dim_location(loc, src, p, is_node, parent_polygonal)
    return dim_loc
end

# Port of RelatePointLocator.computeDimLocation.
function compute_dim_location(loc::RelatePointLocator, src, p, is_node::Bool,
        parent_polygonal::Integer)
    #-- check dimensions in order of precedence
    if loc.num_polygons > 0
        loc_poly = locate_on_polygons(loc, src, p, is_node, parent_polygonal)
        loc_poly != LOC_EXTERIOR && return dimloc_area(loc_poly)
    end
    if loc.num_lines > 0
        loc_line = locate_on_lines(loc, src, p, is_node)
        loc_line != LOC_EXTERIOR && return dimloc_line(loc_line)
    end
    if !isempty(loc.points)
        loc_pt = locate_on_points(loc, p)
        loc_pt != LOC_EXTERIOR && return dimloc_point(loc_pt)
    end
    return DL_EXTERIOR
end

# Port of RelatePointLocator.locateOnPoints.
function locate_on_points(loc::RelatePointLocator, p)
    return _node_point(p) in loc.points ? LOC_INTERIOR : LOC_EXTERIOR
end

# Port of RelatePointLocator.locateOnLines.
function locate_on_lines(loc::RelatePointLocator, src, p, is_node::Bool)
    if is_boundary(loc.line_boundary, p)
        return LOC_BOUNDARY
    end
    #-- must be on line, in interior
    is_node && return LOC_INTERIOR

    #TODO: index the lines
    #-- have to check every line, since any/all may contain point: the
    #-- normalised lines of a collection, then the lines held in place
    for line in loc.lines
        l = locate_on_line(loc, p, is_node, line)
        l != LOC_EXTERIOR && return l
        #TODO: minor optimization - some BoundaryNodeRules can short-circuit
    end
    for line in _inplace_lines(src)
        GI.isempty(line) && continue
        l = locate_on_line(loc, p, is_node, line)
        l != LOC_EXTERIOR && return l
    end
    return LOC_EXTERIOR
end

# Port of RelatePointLocator.locateOnLine, including Java's short-circuit on
# the cached line envelope (the lines come from the RelateGeometry wrapper
# tree, or are normalised from it; either way they carry a stored extent).
# `is_node` is unused, as in Java (kept for signature parity).
function locate_on_line(loc::RelatePointLocator, p, is_node::Bool, line)
    #-- Java: lineEnv.intersects(p) short-circuit (p is already a kernel point)
    pt_ext = _kernel_point_box(p)
    if !Extents.intersects(rk_interaction_bounds(loc.m, line), pt_ext)
        return LOC_EXTERIOR
    end
    #-- Java: PointLocation.isOnLine over the coordinate sequence
    n = GI.npoint(line)
    q0 = _to_kernel_point(loc.m, GI.getpoint(line, 1))
    for i in 2:n
        q1 = _to_kernel_point(loc.m, GI.getpoint(line, i))
        if rk_point_on_segment(loc.m, p, q0, q1; exact = loc.exact)
            return LOC_INTERIOR
        end
        q0 = q1
    end
    return LOC_EXTERIOR
end

# Port of RelatePointLocator.locateOnPolygons.
function locate_on_polygons(loc::RelatePointLocator, src, p, is_node::Bool,
        parent_polygonal::Integer)
    num_bdy = 0
    #TODO: use a spatial index on the polygons
    for i in 1:loc.num_polygons
        l = locate_on_polygonal(loc, src, p, is_node, parent_polygonal, i)
        if l == LOC_INTERIOR
            return LOC_INTERIOR
        end
        if l == LOC_BOUNDARY
            num_bdy += 1
        end
    end
    if num_bdy == 1
        return LOC_BOUNDARY
    #-- check for point lying on adjacent boundaries
    elseif num_bdy > 1
        #-- more than one polygonal element: a collection, whose elements
        #-- are the normalised `loc.polygons`
        ael = loc.adj_edge_locator
        if ael === nothing
            ael = _adjacent_edge_locator(loc.m, loc.polygons; exact = loc.exact)
            loc.adj_edge_locator = ael
        end
        return locate(ael, p)
    end
    return LOC_EXTERIOR
end

# Port of RelatePointLocator.locateOnPolygonal: Java dispatches to a
# per-polygonal PointOnGeometryLocator — a cached IndexedPointInAreaLocator
# when prepared, a SimplePointInAreaLocator otherwise. Same here (Task 22).
# Java compares `parentPolygonal` with the element by reference; here both
# are the element's index.
function locate_on_polygonal(loc::RelatePointLocator, src, p, is_node::Bool,
        parent_polygonal::Integer, index::Int)
    if is_node && parent_polygonal == index
        return LOC_BOUNDARY
    end
    return _locate_in_polygonal(loc, _inplace_polygonal(src), p, index)
end

# Element `index` is a normalised one (a collection)...
function _locate_in_polygonal(loc::RelatePointLocator, ::Nothing, p, index::Int)
    index <= length(loc.polygons) || _throw_no_element_source()
    return _locate_in_polygonal(loc, loc.polygons[index], p, index)
end
# ...or it is `polygonal`, the geometry itself or its normalised form.
function _locate_in_polygonal(loc::RelatePointLocator, polygonal, p, index::Int)
    if _uses_poly_locators(loc.m, loc.is_prepared)
        return locate(_get_poly_locator(loc, polygonal, index), p)
    end
    return _locate_point_in_polygonal(loc.m, p, GI.trait(polygonal), polygonal; exact = loc.exact)
end

@noinline _throw_no_element_source() = throw(ArgumentError(
    "RelatePointLocator: this geometry holds its polygonal element in place, " *
    "so locating a point that is not a node needs the geometry as `src`"))

# Port of RelatePointLocator.getLocator (indexed arm): lazily create and
# cache the indexed locator for polygonal element `index`, which is
# `polygonal`.
function _get_poly_locator(loc::RelatePointLocator, polygonal, index::Int)
    locator = loc.poly_locator[index]
    if locator === nothing
        locator = _new_poly_locator(loc.m, polygonal, loc.is_prepared; exact = loc.exact)
        loc.poly_locator[index] = locator
    end
    return locator
end

_new_poly_locator(m::Manifold, geom, is_prepared::Bool; exact) =
    IndexedPointInAreaLocator(m, geom; exact)
#-- the spherical unprepared arm stays in scan mode: a one-shot query
#-- cannot amortize the lon-interval index + pole-anchor build
_new_poly_locator(m::Spherical, geom, is_prepared::Bool; exact) =
    IndexedPointInAreaLocator(m, geom; exact, indexed = is_prepared)

#=
Port of the SimplePointInAreaLocator logic used by `locateOnPolygonal`
(SimplePointInAreaLocator.locate → locateInGeometry → locatePointInPolygon),
with point-in-ring routed through the kernel: shell first, then standard
even-odd composition over the holes. The Java envelope short-circuits —
`locate` checks the geometry envelope, `locatePointInRing` each ring's —
are kept, like the line envelope check in `locate_on_line`; the elements
normally come from the RelateGeometry wrapper tree (or an extent-stamped
input), whose stored extents make them O(1) reads.
=#
function _locate_point_in_polygonal(m, p, ::GI.PolygonTrait, poly; exact)
    GI.isempty(poly) && return LOC_EXTERIOR
    _area_env_disjoint(m, p, poly) && return LOC_EXTERIOR
    shell_loc = _locate_point_in_ring(m, p, GI.getexterior(poly); exact)
    shell_loc != LOC_INTERIOR && return shell_loc
    #-- now test if the point lies in or on the holes
    for hole in GI.gethole(poly)
        hole_loc = _locate_point_in_ring(m, p, hole; exact, is_hole = true)
        hole_loc == LOC_BOUNDARY && return LOC_BOUNDARY
        hole_loc == LOC_INTERIOR && return LOC_EXTERIOR
        #-- if in EXTERIOR of this hole keep checking the other ones
    end
    return LOC_INTERIOR
end

function _locate_point_in_polygonal(m, p, ::GI.MultiPolygonTrait, mp; exact)
    _area_env_disjoint(m, p, mp) && return LOC_EXTERIOR
    for poly in GI.getgeom(mp)
        l = _locate_point_in_polygonal(m, p, GI.trait(poly), poly; exact)
        l != LOC_EXTERIOR && return l
    end
    return LOC_EXTERIOR
end

# Port of SimplePointInAreaLocator.locatePointInRing, including its ring
# envelope short-circuit.
function _locate_point_in_ring(m, p, ring; exact, is_hole::Bool = false)
    _area_env_disjoint(m, p, ring) && return LOC_EXTERIOR
    return rk_point_in_ring(m, p, ring; exact, is_hole)
end

#=
An envelope miss is conclusive for point-in-area EXTERIOR only where the
linework's interaction bounds cover the enclosed region: true on the plane
(a ring's coordinate box is its region's box), but not on the sphere,
where a ring's arc-extent box may exclude an enclosed region (e.g. a polar
cap's pole) — so `Spherical` scans unconditionally.
=#
_area_env_disjoint(m::Planar, p, geom) =
    !Extents.intersects(rk_interaction_bounds(m, geom), _kernel_point_box(p))
_area_env_disjoint(::Manifold, p, geom) = false
