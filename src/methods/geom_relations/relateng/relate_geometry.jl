# NOTE: This functionality is experimental and may change at any time.

# # RelateNG input geometry facade
#
# Ports of two tightly coupled JTS classes (JTS file boundaries preserved as
# marked sections):
#
# 1. `RelateGeometry`       (JTS RelateGeometry.java)       — Task 13
# 2. `RelateSegmentString`  (JTS RelateSegmentString.java)  — Task 13
#
# `RelateGeometry` wraps one input geometry of a relate operation and caches
# the metadata the topology computer needs: dimension analysis, emptiness,
# extent, plus lazy access to unique points and a `RelatePointLocator`.
# `RelateSegmentString` models one linear edge (line or ring) extracted from
# it.

#==========================================================================
## RelateGeometry (port of JTS RelateGeometry.java)
==========================================================================#

# `GEOM_A`/`GEOM_B` (JTS `RelateGeometry.GEOM_A/GEOM_B`) are defined in
# relate_predicates.jl (Task 4) and are not redefined here.

# Port of RelateGeometry.name(isA).
geom_name(is_a::Bool) = is_a ? "A" : "B"

"""
    RelateGeometryCore{M, E, BR, P, LOC}

The part of a [`RelateGeometry`](@ref) whose type does not depend on the input
geometry: the cached metadata and the lazily created unique points and [`RelatePointLocator`](@ref) (of type `LOC`). The
[`TopologyComputer`](@ref) and the edge and node machinery read these through
it, and so compile once per manifold rather than once per pair of input
geometry types. Whatever walks the geometry itself takes the `RelateGeometry`.
"""
mutable struct RelateGeometryCore{M <: Manifold, E, BR <: BoundaryNodeRule, P, LOC}
    const m::M
    const exact::E
    const is_prepared::Bool
    const boundary_rule::BR
    const dim::Int8
    const has_points::Bool
    const has_lines::Bool
    const has_areas::Bool
    const is_line_zero_len::Bool
    const is_geom_empty::Bool
    # the geometry is a Polygon or MultiPolygon (Java `instanceof Polygonal`):
    # every node of it lies on its boundary, so node location never needs the
    # locator. `is_polygonal_empty` is `GI.isempty` of such a geometry, for
    # which every location is EXTERIOR.
    const is_polygonal::Bool
    const is_polygonal_empty::Bool
    # Java `isSelfNodingRequired()`, a function of the geometry's trait and
    # the flags above
    const is_self_noding_required::Bool
    # lazy caches. `P` is the manifold's kernel point type (Phase 3): the
    # coordinate type of every node point and segment-string vertex.
    unique_points::Union{Nothing, Set{P}}
    locator::Union{Nothing, LOC}
end

"""
    ShellPoints{P}

The kernel points of a polygon's shell, in stored order, and whether the
shell's interior is on their left. On the sphere the extent pass of the
[`RelateGeometry`](@ref) constructor has to convert and orient the shell to
bound the region, so it keeps both: segment-string extraction and the point
locator would otherwise convert and orient the same ring again, which for a
geometry used in one evaluation is most of what those steps cost. Filled once,
by the constructor, and never written afterwards.
"""
mutable struct ShellPoints{P}
    const pts::Vector{P}
    interior_on_left::Bool
    filled::Bool
end

"""
    RelateGeometry(m::Manifold, geom; exact, is_prepared = false,
                   boundary_rule = Mod2Boundary())

The input-geometry facade of RelateNG: wraps one of the two operand
geometries and caches its metadata — recursive emptiness, extent,
dimension analysis (`has_points`/`has_lines`/`has_areas`), zero-length-line
degeneracy — plus lazily created unique points and a
[`RelatePointLocator`](@ref).

The Java constructor signature is `RelateGeometry(Geometry input, boolean
isPrepared, BoundaryNodeRule bnRule)`; the manifold/`exact` parameters are
the only additions (consistent with [`RelatePointLocator`](@ref)). Where the
Java caches `geomEnv = input.getEnvelopeInternal()`, here `extent` is the
union of the interaction bounds (`rk_interaction_bounds`) of the non-empty
elements, or `nothing` if the geometry is empty.

The struct holds the geometry (`geom`, the extent-cached wrapper tree), its
`extent`, and a [`RelateGeometryCore`](@ref) with everything else; the core's
fields read as properties of the `RelateGeometry` (`rg.dim`, `rg.locator`,
...).
"""
struct RelateGeometry{M <: Manifold, E, G, BR <: BoundaryNodeRule, X, P, LOC}
    geom::G
    extent::Union{Nothing, X}
    core::RelateGeometryCore{M, E, BR, P, LOC}
    #-- what the extent pass worked out about the shell of a spherical
    #-- `Polygon` input (`ShellPoints`); `nothing` for any other input
    shell::Union{Nothing, ShellPoints{P}}
end

# The record the extent pass fills, for the inputs it does so for: a single
# polygon on the sphere, with the exact predicates the pass itself uses.
_new_shell_points(::Manifold, exact, trait) = nothing
_new_shell_points(m::Spherical, ::True, ::GI.PolygonTrait) =
    ShellPoints{_kernel_point_type(m)}(_kernel_point_type(m)[], false, false)

# The core's fields read as properties of the facade. (The name is a
# constant at every call site, so this folds to a direct field access.)
@inline function Base.getproperty(rg::RelateGeometry, name::Symbol)
    (name === :geom || name === :extent || name === :core || name === :shell) &&
        return getfield(rg, name)
    return getproperty(getfield(rg, :core), name)
end
Base.propertynames(rg::RelateGeometry) =
    (fieldnames(RelateGeometry)..., fieldnames(RelateGeometryCore)...)

function RelateGeometry(m::Manifold, geom; exact,
        is_prepared::Bool = false, boundary_rule::BoundaryNodeRule = Mod2Boundary())
    #-- cache geometry metadata
    is_geom_empty = _relate_is_empty(geom)
    trait = GI.trait(geom)
    is_polygonal = trait isa Union{GI.PolygonTrait, GI.MultiPolygonTrait}
    is_polygonal_empty = is_polygonal && GI.isempty(geom)
    #-- Hold an extent-cached wrapper tree instead of the raw input: one
    #-- coordinate pass here makes every downstream extent consult (the
    #-- engine's envelope checks, extraction filters, line-end walks, point
    #-- locator short-circuits) O(1) — the GI equivalent of the envelope
    #-- cache JTS carries on every Geometry. Coordinates are never copied:
    #-- the wrappers share the original linework objects. (An empty geometry
    #-- goes through the pass too, which returns empty elements as they are:
    #-- skipping it here would make the wrapped type depend on a run-time
    #-- value.)
    shell = _new_shell_points(m, exact, trait)
    geom = _relate_cache_extents(m, trait, geom, shell)
    (shell === nothing || shell.filled) || (shell = nothing)
    extent = _relate_extent(m, geom)
    dim = _geom_dimension(geom)
    dim, has_points, has_lines, has_areas = _analyze_dimensions(geom, dim, is_geom_empty)
    is_line_zero_len = _is_zero_length_line(geom, dim)
    is_self_noding = _is_self_noding_required(geom, has_lines, has_areas)
    #-- P (the kernel point type) and the locator type cannot be inferred
    #-- from the `nothing` lazy caches, so spell out every type parameter
    P = _kernel_point_type(m)
    LOC = _locator_type(m, exact, boundary_rule)
    core = RelateGeometryCore{typeof(m), typeof(exact), typeof(boundary_rule), P, LOC}(
        m, exact, is_prepared, boundary_rule,
        dim, has_points, has_lines, has_areas, is_line_zero_len, is_geom_empty,
        is_polygonal, is_polygonal_empty, is_self_noding,
        nothing, nothing)
    #-- an empty geometry has no extent; its `X` is the kernel's extent type,
    #-- which is also what a non-empty one of `Float64` coordinates has
    X = extent === nothing ? _kernel_extent_type(m) : typeof(extent)
    return RelateGeometry{typeof(m), typeof(exact), typeof(geom), typeof(boundary_rule),
        X, P, LOC}(geom, extent, core, shell)
end

# Recursive emptiness (Java `Geometry.isEmpty()`): a collection is empty iff
# every element is empty. `GI.isempty` is not recursive for collections.
_relate_is_empty(geom) = _relate_is_empty(GI.trait(geom), geom)
function _relate_is_empty(::GI.AbstractGeometryCollectionTrait, geom)
    for g in GI.getgeom(geom)
        _relate_is_empty(g) || return false
    end
    return true
end
_relate_is_empty(::GI.AbstractTrait, geom) = GI.isempty(geom)

# Equivalent of Java `Geometry.getEnvelopeInternal()` as interaction bounds:
# the union of `rk_interaction_bounds` over the non-empty atomic elements
# (empty elements contribute nothing in Java too), or `nothing` if the
# geometry is (recursively) empty.
_relate_extent(m::Manifold, geom) = _relate_extent(m, GI.trait(geom), geom)
function _relate_extent(m::Manifold, ::GI.AbstractGeometryCollectionTrait, geom)
    ext = nothing
    for g in GI.getgeom(geom)
        e = _relate_extent(m, g)
        e === nothing && continue
        ext = ext === nothing ? e : Extents.union(ext, e)
    end
    return ext
end
function _relate_extent(m::Manifold, ::GI.AbstractTrait, geom)
    GI.isempty(geom) && return nothing
    return rk_interaction_bounds(m, geom)
end

#==========================================================================
## Extent caching (the stand-in for Java's per-Geometry envelope cache)

Rebuild the input as a GeoInterface wrapper tree with the interaction
bounds embedded at every level, in one coordinate pass. Wrappers share the
original linework objects (a `GI.LinearRing(ring; extent)` around a
same-trait geometry stores `ring`'s coordinate backing, copying nothing),
so this costs O(#elements) small allocations plus the one extent scan the
constructor performed anyway. Levels whose stored extent is usable as
interaction bounds (`_reusable_stored_extent`) are reused as-is, so
re-wrapping an already-cached tree does no coordinate work.
==========================================================================#

_has_stored_extent(geom) =
    geom isa GI.Wrappers.WrapperGeometry && hasproperty(geom, :extent) &&
    geom.extent isa Extents.Extent

# A stored extent is reusable as interaction bounds only if it lives in the
# space the kernel prunes in: any stored extent on `Planar`, but only a 3D
# `(X, Y, Z)` extent on `Spherical` — user inputs typically carry lon/lat
# boxes, which must not be compared against unit-sphere boxes. Our own cache
# pass always stores `(X, Y, Z)`; a user storing one is trusted to mean it.
_reusable_stored_extent(::Manifold, geom) = _has_stored_extent(geom)
_reusable_stored_extent(::Spherical, geom) =
    _has_stored_extent(geom) && geom.extent isa Extents.Extent{(:X, :Y, :Z)}

_relate_cache_extents(m::Manifold, geom) = _relate_cache_extents(m, GI.trait(geom), geom)
# `shell` is the `ShellPoints` to fill, or `nothing`; only the spherical
# polygon pass has anything to put in it.
_relate_cache_extents(m::Manifold, trait, geom, shell) = _relate_cache_extents(m, trait, geom)
_relate_cache_extents(m::Spherical, trait::GI.AbstractPolygonTrait, poly) =
    _relate_cache_extents(m, trait, poly, nothing)

#-- point elements: their extent is themselves, nothing to cache
_relate_cache_extents(::Manifold, ::Union{GI.AbstractPointTrait, GI.AbstractMultiPointTrait}, geom) = geom

#-- linework leaves: lines and rings (the only level where coordinates are
#-- read, and hence where the manifold's edge validation runs)
function _relate_cache_extents(m::Manifold, trait::GI.AbstractCurveTrait, line)
    (GI.isempty(line) || _reusable_stored_extent(m, line)) && return line
    _validate_relate_edges(m, line)
    return GI.geointerface_geomtype(trait)(line;
        extent = rk_interaction_bounds(m, line), crs = GI.crs(line))
end

# Validation and bounds share the canonical ingest conversion. Shell points
# survive only within this preparation call; exact point-location coordinates
# continue to be read independently by `_ring_kernel_pts`.
function _relate_cache_extents(m::Spherical, trait::GI.AbstractCurveTrait, line)
    (GI.isempty(line) || _reusable_stored_extent(m, line)) && return line
    ext = _sph_validated_curve_extent(line, nothing)
    return GI.geointerface_geomtype(trait)(line;
        extent = _pad_bounds(ext), crs = GI.crs(line))
end

function _relate_cache_extents(m::Spherical, trait::GI.AbstractPolygonTrait, poly, shell_points)
    GI.isempty(poly) && return poly
    if _reusable_stored_extent(m, poly) && all(r -> GI.isempty(r) || _reusable_stored_extent(m, r), GI.getring(poly))
        return poly
    end
    shell = GI.getexterior(poly)
    # A reused shell has no transient coordinate metadata. Keep the established
    # region computation in that case, including its treatment of stored boxes.
    if GI.isempty(shell) || _reusable_stored_extent(m, shell) || _reusable_stored_extent(m, poly) ||
            any(r -> _reusable_stored_extent(m, r), GI.gethole(poly))
        rings = [_relate_cache_extents(m, GI.trait(r), r) for r in GI.getring(poly)]
        ext = _polygon_cache_extent(m, poly, rings)
        ext === nothing && return poly
        return GI.geointerface_geomtype(trait)(rings; extent = ext, crs = GI.crs(poly))
    end
    stored = shell_points === nothing ?
        Vector{UnitSpherical.UnitSphericalPoint{Float64}}() : shell_points.pts
    pts = stored
    sizehint!(pts, GI.npoint(shell))
    boundary = _sph_validated_curve_extent(shell, pts)
    cached_shell = GI.geointerface_geomtype(GI.trait(shell))(shell;
        extent = _pad_bounds(boundary), crs = GI.crs(shell))
    rings = [cached_shell; [_relate_cache_extents(m, GI.trait(r), r) for r in GI.gethole(poly)]]
    nstored = length(pts)
    n = (nstored > 1 && pts[end] == pts[1]) ? nstored - 1 : nstored
    # Region semantics include the implicit closing arc even for an open ring.
    boundary = Extents.union(boundary, UnitSpherical.spherical_arc_extent(pts[n], pts[1]))
    pts = _orient_ring(m, pts, false, false; exact = True())
    if shell_points !== nothing
        #-- `_orient_ring` reverses a copy when the interior is not on the left
        shell_points.interior_on_left = pts === stored
        shell_points.filled = true
    end
    ext = _spherical_region_extent(pts, n, boundary)
    for hole in Iterators.drop(rings, 1)
        GI.isempty(hole) && continue
        # Cached ring bounds are already padded; padding once more below is
        # conservative and avoids a second coordinate/arc scan of each hole.
        ext = Extents.union(ext, rk_interaction_bounds(m, hole))
    end
    return GI.geointerface_geomtype(trait)(rings; extent = _pad_bounds(ext), crs = GI.crs(poly))
end

function _relate_cache_extents(m::Manifold, trait::GI.AbstractPolygonTrait, poly)
    GI.isempty(poly) && return poly
    if _reusable_stored_extent(m, poly) && all(r -> GI.isempty(r) || _reusable_stored_extent(m, r), GI.getring(poly))
        return poly
    end
    rings = [_relate_cache_extents(m, GI.trait(r), r) for r in GI.getring(poly)]
    return _rewrap_with_extent(m, trait, poly, rings, _polygon_cache_extent(m, poly, rings))
end

# The extent stored on a polygon wrapper must be its interaction bounds, so
# `rk_interaction_bounds` can read it back. On `Planar` the region box IS
# the union of the ring boxes just stored on the wrapped rings; on
# `Spherical` the region box also covers enclosed axis points, so it is
# computed via the kernel (once, here — every later consult reads it).
_polygon_cache_extent(m::Manifold, poly, rings) = _union_child_extents(m, rings)
_polygon_cache_extent(m::Spherical, poly, rings) = rk_interaction_bounds(m, poly)

#-- collections (covers Multi* types too): recurse, union the child extents
function _relate_cache_extents(m::Manifold, trait::GI.AbstractGeometryCollectionTrait, geom)
    children = [_relate_cache_extents(m, GI.trait(g), g) for g in GI.getgeom(geom)]
    return _rewrap_with_extent(m, trait, geom, children, _union_child_extents(m, children))
end

#=
The extent of a level from its (already cached) children, and the wrapper
that stores it. If the children's type says they carry a stored kernel extent
(what this pass produces for linework and polygons of `Float64` coordinates),
the level's extent has that type even with no children (`_empty_kernel_extent`)
and the level is always re-wrapped, through the field constructor, since the
keyword ones read `Z`/`M` off the first child. So the result type follows from
the input type. Otherwise there may be no extent to store, and the level is
returned as it is.
=#
function _union_child_extents(m::Manifold, children::Vector{C}) where {C}
    _carries_kernel_extent(m, C) || return _union_stored_extents(m, children)
    ext = _empty_kernel_extent(m)
    for c in children
        ext = Extents.union(ext, c.extent)
    end
    return ext
end
#-- children in a non-`Vector` container (a comprehension over a static array)
_union_child_extents(m::Manifold, children) = _union_stored_extents(m, children)

_carries_kernel_extent(m::Manifold, ::Type{C}) where {C} =
    C <: GI.Wrappers.WrapperGeometry && isconcretetype(C) && hasfield(C, :extent) &&
    fieldtype(C, :extent) === _kernel_extent_type(m)

_rewrap_with_extent(m::Manifold, trait, geom, children, ::Nothing) = geom
function _rewrap_with_extent(m::Manifold, trait, geom, children::Vector{C}, ext::Extents.Extent) where {C}
    crs = GI.crs(geom)
    _carries_kernel_extent(m, C) ||
        return GI.geointerface_geomtype(trait)(children; extent = ext, crs)
    Z, M = _wrapper_zm(C)
    return GI.geointerface_geomtype(trait){Z, M, Vector{C}, typeof(ext), typeof(crs)}(
        children, ext, crs)
end
_rewrap_with_extent(m::Manifold, trait, geom, children, ext::Extents.Extent) =
    GI.geointerface_geomtype(trait)(children; extent = ext, crs = GI.crs(geom))

_wrapper_zm(::Type{<:GI.Wrappers.WrapperGeometry{Z, M}}) where {Z, M} = (Z, M)

#-- any other trait: leave untouched
_relate_cache_extents(::Manifold, ::GI.AbstractTrait, geom) = geom

# Union of the children's extents, reading stored ones and computing only
# for non-empty children that have none (e.g. point members of a GC);
# `nothing` when no child contributes one. Computed extents go through
# `rk_interaction_bounds` so they stay in the manifold's coordinate space.
function _union_stored_extents(m::Manifold, children)
    ext = nothing
    for c in children
        ce = if _reusable_stored_extent(m, c)
            c.extent
        elseif GI.isempty(c)
            nothing
        else
            rk_interaction_bounds(m, c)
        end
        ce === nothing && continue
        ext = ext === nothing ? ce : Extents.union(ext, ce)
    end
    return ext
end

# Equivalent of Java `Geometry.getDimension()`: the inherent dimension of the
# geometry type, including empty elements (an empty polygon still has
# dimension 2); collections report the maximum over their elements
# (`DIM_FALSE` when there are none).
_geom_dimension(geom) = _geom_dimension(GI.trait(geom), geom)
_geom_dimension(::Union{GI.AbstractPointTrait, GI.AbstractMultiPointTrait}, geom) = DIM_P
_geom_dimension(::Union{GI.AbstractCurveTrait, GI.AbstractMultiCurveTrait}, geom) = DIM_L
_geom_dimension(::Union{GI.AbstractPolygonTrait, GI.AbstractMultiPolygonTrait}, geom) = DIM_A
function _geom_dimension(::GI.AbstractGeometryCollectionTrait, geom)
    dim = DIM_FALSE
    for g in GI.getgeom(geom)
        d = _geom_dimension(g)
        d > dim && (dim = d)
    end
    return dim
end
_geom_dimension(::GI.AbstractTrait, geom) = DIM_FALSE

# Port of RelateGeometry.analyzeDimensions, returning
# `(dim, has_points, has_lines, has_areas)`. The Java `instanceof
# Point/LineString/Polygon` checks are widened to the corresponding GI
# abstract traits (e.g. `GI.AbstractPolygonTrait` also covers triangles
# etc.), per the Task 12 review.
function _analyze_dimensions(geom, dim0::Int8, is_geom_empty::Bool)
    is_geom_empty && return (dim0, false, false, false)
    return _analyze_dimensions(GI.trait(geom), geom, dim0)
end
_analyze_dimensions(::Union{GI.AbstractPointTrait, GI.AbstractMultiPointTrait}, geom, dim0) =
    (DIM_P, true, false, false)
_analyze_dimensions(::Union{GI.AbstractCurveTrait, GI.AbstractMultiCurveTrait}, geom, dim0) =
    (DIM_L, false, true, false)
_analyze_dimensions(::Union{GI.AbstractPolygonTrait, GI.AbstractMultiPolygonTrait}, geom, dim0) =
    (DIM_A, false, false, true)
#-- analyze a (possibly mixed type) collection
_analyze_dimensions(::GI.AbstractTrait, geom, dim0) =
    _analyze_collection_dimensions(geom, dim0, false, false, false)

# The recursive element walk of analyzeDimensions (Java uses a
# GeometryCollectionIterator; only atomic elements match the checks).
function _analyze_collection_dimensions(geom, dim, has_points, has_lines, has_areas)
    for g in GI.getgeom(geom)
        dim, has_points, has_lines, has_areas = _analyze_element_dimensions(
            GI.trait(g), g, dim, has_points, has_lines, has_areas)
    end
    return (dim, has_points, has_lines, has_areas)
end
_analyze_element_dimensions(::GI.AbstractGeometryCollectionTrait, g, dim, hp, hl, ha) =
    _analyze_collection_dimensions(g, dim, hp, hl, ha)
function _analyze_element_dimensions(::GI.AbstractPointTrait, g, dim, hp, hl, ha)
    GI.isempty(g) && return (dim, hp, hl, ha)
    return (max(dim, DIM_P), true, hl, ha)
end
function _analyze_element_dimensions(::GI.AbstractCurveTrait, g, dim, hp, hl, ha)
    GI.isempty(g) && return (dim, hp, hl, ha)
    return (max(dim, DIM_L), hp, true, ha)
end
function _analyze_element_dimensions(::GI.AbstractPolygonTrait, g, dim, hp, hl, ha)
    GI.isempty(g) && return (dim, hp, hl, ha)
    return (max(dim, DIM_A), hp, hl, true)
end
_analyze_element_dimensions(::GI.AbstractTrait, g, dim, hp, hl, ha) = (dim, hp, hl, ha)

# Port of RelateGeometry.isZeroLengthLine.
function _is_zero_length_line(geom, dim::Int8)
    #-- avoid expensive zero-length calculation if not linear
    dim == DIM_L || return false
    return _is_zero_length(geom)
end

# Port of RelateGeometry.isZeroLength(Geometry): tests if all linear elements
# are zero-length. For efficiency the test avoids computing actual length.
_is_zero_length(geom) = _is_zero_length(GI.trait(geom), geom)
function _is_zero_length(::GI.AbstractGeometryCollectionTrait, geom)
    for g in GI.getgeom(geom)
        _is_zero_length(g) || return false
    end
    return true
end
_is_zero_length(::GI.AbstractCurveTrait, geom) = _is_zero_length_linestring(geom)
_is_zero_length(::GI.AbstractTrait, geom) = true

# Port of RelateGeometry.isZeroLength(LineString): exact coordinate equality
# of every point with the first one.
function _is_zero_length_linestring(line)
    n = GI.npoint(line)
    if n >= 2
        p0 = _tuple_point(GI.getpoint(line, 1))
        for i in 1:n
            p = _tuple_point(GI.getpoint(line, i))
            #-- most non-zero-len lines will trigger this right away
            _equals2(p0, p) || return false
        end
    end
    return true
end

# Java getGeometry / isPrepared / getEnvelope / getDimension.
get_geometry(rg::RelateGeometry) = rg.geom
is_prepared(rg::RelateGeometry) = rg.is_prepared
get_extent(rg::RelateGeometry) = rg.extent
get_dimension(rg::RelateGeometry) = rg.dim

# The queries the topology computer makes of an input, on its core.
get_dimension(core::RelateGeometryCore) = core.dim
is_geom_empty(core::RelateGeometryCore) = core.is_geom_empty
has_area_and_line(core::RelateGeometryCore) = core.has_areas && core.has_lines
is_self_noding_required(core::RelateGeometryCore) = core.is_self_noding_required
_locator_type(::RelateGeometryCore{M, E, BR, P, LOC}) where {M, E, BR, P, LOC} = LOC

# Port of RelateGeometry.hasDimension(dim).
function has_dimension(rg::RelateGeometry, dim::Integer)
    dim == DIM_P && return rg.has_points
    dim == DIM_L && return rg.has_lines
    dim == DIM_A && return rg.has_areas
    return false
end

has_area_and_line(rg::RelateGeometry) = rg.has_areas && rg.has_lines

"""
    get_dimension_real(rg::RelateGeometry)

Gets the actual non-empty dimension of the geometry.
Zero-length LineStrings are treated as Points.
"""
function get_dimension_real(rg::RelateGeometry)
    rg.is_geom_empty && return DIM_FALSE
    get_dimension(rg) == DIM_L && rg.is_line_zero_len && return DIM_P
    rg.has_areas && return DIM_A
    rg.has_lines && return DIM_L
    return DIM_P
end

has_edges(rg::RelateGeometry) = rg.has_lines || rg.has_areas

# Port of RelateGeometry.getLocator (lazy).
function _get_locator(rg::RelateGeometry)
    core = rg.core
    loc = core.locator
    loc === nothing || return loc
    loc = RelatePointLocator(core.m, rg.geom; exact = core.exact,
        is_prepared = core.is_prepared, boundary_rule = core.boundary_rule)
    #-- a polygon whose shell the constructor kept gets its ring locator
    #-- here, from the kept orientation: the locator of a single polygon is
    #-- only ever built to locate a point in it
    shell = rg.shell
    if shell !== nothing && length(loc.poly_locator) == 1
        loc.poly_locator[1] = _new_poly_locator(core.m, rg.geom, core.is_prepared;
            exact = core.exact, shell)
    end
    core.locator = loc
    return loc
end

#=
Node location on the core. A node of a polygonal geometry lies on its boundary
(the isNode branch of `RelatePointLocator.locateWithDim`), which needs no
locator; for any other geometry the callers differ only in how they get the
locator (`_get_locator` here, `_node_locator` in the topology computer).
=#
@inline _is_polygonal_node(core::RelateGeometryCore) = core.is_polygonal
@inline _polygonal_node_dimloc(core::RelateGeometryCore) =
    core.is_polygonal_empty ? DL_EXTERIOR : DL_AREA_BOUNDARY

function locate_node_with_dim(rg::RelateGeometry, node_pt, parent_polygonal::Integer)
    core = rg.core
    _is_polygonal_node(core) && return _polygonal_node_dimloc(core)
    return locate_node_with_dim(_get_locator(rg), node_pt, parent_polygonal)
end

# Port of RelateGeometry.isNodeInArea.
is_node_in_area(rg::RelateGeometry, node_pt, parent_polygonal::Integer) =
    locate_node_with_dim(rg, node_pt, parent_polygonal) == DL_AREA_INTERIOR

locate_line_end_with_dim(rg::RelateGeometry, p) =
    locate_line_end_with_dim(_get_locator(rg), rg.geom, p)

"""
    locate_area_vertex(rg::RelateGeometry, pt)

Locates a vertex of a polygon. A vertex of a Polygon or MultiPolygon is on
the boundary; but a vertex of an overlapped polygon in a GeometryCollection
may be in the interior.
"""
function locate_area_vertex(rg::RelateGeometry, pt)
    #=
    Can pass no parent polygonal, because the point is an exact vertex,
    which will be detected as being on the boundary of its polygon
    =#
    return locate_node(rg, pt, NO_POLYGONAL)
end

locate_node(rg::RelateGeometry, pt, parent_polygonal::Integer) =
    dimloc_location(locate_node_with_dim(rg, pt, parent_polygonal))

locate_with_dim(rg::RelateGeometry, pt) = locate_with_dim(_get_locator(rg), rg.geom, pt)

"""
    is_self_noding_required(rg::RelateGeometry)

Indicates whether the geometry requires self-noding for correct evaluation
of specific spatial predicates. Self-noding is required for geometries which
may self-cross — i.e. lines, and overlapping elements in
GeometryCollections. Self-noding is not required for polygonal geometries,
since they can only touch at vertices.
"""
is_self_noding_required(rg::RelateGeometry) = rg.core.is_self_noding_required

# Computed once, in the constructor, where the geometry is at hand.
function _is_self_noding_required(geom, has_lines::Bool, has_areas::Bool)
    trait = GI.trait(geom)
    if trait isa Union{GI.AbstractPointTrait, GI.AbstractMultiPointTrait,
            GI.AbstractPolygonTrait, GI.AbstractMultiPolygonTrait}
        return false
    end
    #-- a GC with a single polygon does not need noding
    has_areas && _num_geometries(geom) == 1 && return false
    #-- GCs with only points do not need noding
    !has_areas && !has_lines && return false
    return true
end

# Java Geometry.getNumGeometries: element count for collections, 1 otherwise.
_num_geometries(geom) =
    GI.trait(geom) isa GI.AbstractGeometryCollectionTrait ? GI.ngeom(geom) : 1

"""
    is_polygonal(rg::RelateGeometry)

Tests whether the geometry has polygonal topology. This is not the case if
it is a GeometryCollection containing more than one polygon (since they may
overlap or be adjacent). The significance is that polygonal topology allows
more assumptions about the location of boundary vertices.
"""
function is_polygonal(rg::RelateGeometry)
    #TODO: also true for a GC containing one polygonal element (and possibly some lower-dimension elements)
    return GI.trait(rg.geom) isa Union{GI.AbstractPolygonTrait, GI.AbstractMultiPolygonTrait}
end

is_geom_empty(rg::RelateGeometry) = rg.is_geom_empty

has_boundary(rg::RelateGeometry) = has_boundary(_get_locator(rg))

function get_unique_points(rg::RelateGeometry)
    #-- will be re-used in prepared mode
    core = rg.core
    up = core.unique_points
    up === nothing || return up
    up = _create_unique_points(core.m, rg.geom)
    core.unique_points = up
    return up
end

# Port of RelateGeometry.createUniquePoints. Only called on P geometries.
# (Java uses ComponentCoordinateExtracter, which records the first coordinate
# of each point/line component; for point geometries that is every point.)
function _create_unique_points(m::Manifold, geom)
    set = Set{_kernel_point_type(m)}()
    _add_component_coordinates!(set, m, geom)
    return set
end

_add_component_coordinates!(set, m, geom) =
    _add_component_coordinates!(set, m, GI.trait(geom), geom)
function _add_component_coordinates!(set, m, ::GI.AbstractGeometryCollectionTrait, geom)
    for g in GI.getgeom(geom)
        _add_component_coordinates!(set, m, g)
    end
    return nothing
end
function _add_component_coordinates!(set, m, ::GI.AbstractPointTrait, geom)
    GI.isempty(geom) && return nothing
    push!(set, _to_kernel_point(m, geom))
    return nothing
end
function _add_component_coordinates!(set, m, ::GI.AbstractCurveTrait, geom)
    GI.isempty(geom) && return nothing
    push!(set, _to_kernel_point(m, GI.getpoint(geom, 1)))
    return nothing
end
_add_component_coordinates!(set, m, ::GI.AbstractTrait, geom) = nothing

#=
Port of RelateGeometry.getEffectivePoints: the point elements which are not
covered by an element of higher dimension. (This JTS version has no
MAX_EFFECTIVE_POINTS cap; all points are checked.)

Java returns a list of `Point` geometries. Such a list has no concrete element
type for a collection, and the engine only wants the coordinates, in order,
and may stop early. So the port is a traversal: `f` is called with the kernel
point of each effective point element until it returns `true`, and whether it
did is returned. Empty points are skipped. `get_effective_points` collects
them.
=#
function foreach_effective_point(f::F, rg::RelateGeometry) where {F}
    check_covered = get_dimension_real(rg) > DIM_P
    return _foreach_effective_point(f, rg, check_covered, rg.geom)
end

_foreach_effective_point(f::F, rg::RelateGeometry, check_covered::Bool, geom) where {F} =
    _foreach_effective_point(f, rg, check_covered, GI.trait(geom), geom)
function _foreach_effective_point(f::F, rg::RelateGeometry, check_covered::Bool,
        ::GI.AbstractPointTrait, geom) where {F}
    GI.isempty(geom) && return false
    pt = _to_kernel_point(rg.m, geom)
    #-- only Points not covered by another element are effective
    if check_covered && dimloc_dimension(locate_with_dim(rg, pt)) != DIM_P
        return false
    end
    return f(pt)::Bool
end
# Equivalent of Java PointExtracter.getPoints: every Point element, including
# those nested in collections.
function _foreach_effective_point(f::F, rg::RelateGeometry, check_covered::Bool,
        ::GI.AbstractGeometryCollectionTrait, geom) where {F}
    for g in GI.getgeom(geom)
        _foreach_effective_point(f, rg, check_covered, g)::Bool && return true
    end
    return false
end
_foreach_effective_point(f::F, rg::RelateGeometry, check_covered::Bool,
    ::GI.AbstractTrait, geom) where {F} = false

function get_effective_points(rg::RelateGeometry)
    pts = Vector{_kernel_point_type(rg.m)}()
    foreach_effective_point(rg) do pt
        push!(pts, pt)
        return false
    end
    return pts
end

"""
    extract_segment_strings(rg::RelateGeometry, is_a::Bool, ext_filter)

Extract [`RelateSegmentString`](@ref)s from the geometry which intersect a
given extent (one per line, one per polygon ring). If `ext_filter` is
`nothing` all edges are extracted.

!!! warning
    `nothing` here means *no filter* (Java's prepared-mode `null`), while
    `get_extent(rg)` returns `nothing` for an *empty* geometry, where JTS's
    null Envelope intersects nothing. Never forward an empty geometry's
    extent as the filter — callers (the engine's `computeAtEdges` port)
    must early-return on empty inputs before extraction.
"""
function extract_segment_strings(rg::RelateGeometry, is_a::Bool, ext_filter)
    #-- `RelateSegmentString{P}` is concrete (it refers to its parent
    #-- polygonal element by index), so the vector is concretely typed and
    #-- the per-segment loops downstream (`_segment_extent_table`, the
    #-- NestedLoop enumerator) stay statically dispatched, for any input
    #-- geometry type
    seg_strings = Vector{RelateSegmentString{_kernel_point_type(rg.m)}}()
    _extract_segment_strings!(rg, is_a, ext_filter, rg.geom, seg_strings,
        (Int32(0), Int32(0)), true)
    return seg_strings
end

#=
The walk threads two counts and returns their new values. Both start at zero
on every extraction, and the walk writes nothing to `rg`, so one geometry can
be extracted from several tasks at once (a prepared geometry is re-extracted
by every self-noding evaluation).

- `num_polygonal`, the number of polygonal elements passed so far, so that a
  segment string's `parent_polygonal` is the index `RelatePointLocator` gives
  the same element (non-empty `Polygon`s and `MultiPolygon`s, depth first).
  `listed` mirrors the locator's rule that an empty collection contributes no
  element.
- `element_id`, the number of non-empty atomic elements passed so far (Java
  `elementId`): a segment string's `id`. It counts the elements an extent
  filter skips too, so an element has the same id in every extraction.
=#
function _extract_segment_strings!(rg::RelateGeometry, is_a::Bool, ext_filter, geom,
        seg_strings, counts::Tuple{Int32, Int32}, listed::Bool)
    num_polygonal, element_id = counts
    trait = GI.trait(geom)
    # Java iterates getGeometryN over getNumGeometries: for an atomic
    # geometry that yields the geometry itself.
    if !(trait isa GI.AbstractGeometryCollectionTrait)
        #-- an atomic input geometry's extent is already cached on `rg`
        #-- (Java's getEnvelopeInternal cache); don't rescan it below
        elem_ext = geom === rg.geom ? get_extent(rg) : missing
        parent_polygonal = NO_POLYGONAL
        if listed && trait isa GI.PolygonTrait && !GI.isempty(geom)
            num_polygonal += Int32(1)
            parent_polygonal = num_polygonal
        end
        element_id = _extract_segment_strings_from_atomic!(rg, is_a, geom,
            parent_polygonal, element_id, ext_filter, seg_strings, elem_ext)
        return (num_polygonal, element_id)
    end

    listed = listed && !GI.isempty(geom)
    if trait isa GI.MultiPolygonTrait
        #-- record if parent is MultiPolygon: its polygons share its index
        parent_polygonal = NO_POLYGONAL
        if listed
            num_polygonal += Int32(1)
            parent_polygonal = num_polygonal
        end
        for g in GI.getgeom(geom)
            element_id = _extract_segment_strings_from_atomic!(rg, is_a, g,
                parent_polygonal, element_id, ext_filter, seg_strings, missing)
        end
        return (num_polygonal, element_id)
    end
    # Java `instanceof GeometryCollection` covers the Multi* types too.
    for g in GI.getgeom(geom)
        num_polygonal, element_id = _extract_segment_strings!(rg, is_a, ext_filter, g,
            seg_strings, (num_polygonal, element_id), listed)::Tuple{Int32, Int32}
    end
    return (num_polygonal, element_id)
end

# Extracts the atomic element `geom`, the one after `element_id` elements, and
# returns the count including it (unchanged if `geom` is empty).
function _extract_segment_strings_from_atomic!(rg::RelateGeometry, is_a::Bool, geom,
        parent_polygonal::Int32, element_id::Int32, ext_filter, seg_strings,
        elem_ext = missing)
    GI.isempty(geom) && return element_id
    element_id += Int32(1)
    if ext_filter !== nothing
        if elem_ext === missing
            elem_ext = rk_interaction_bounds(rg.m, geom)
        end
        !Extents.intersects(ext_filter, elem_ext) && return element_id
    end

    trait = GI.trait(geom)
    if trait isa GI.AbstractCurveTrait
        pts = _to_kernel_points(rg.m, geom)
        ss = _rss_create_line(pts, is_a, element_id)
        push!(seg_strings, ss)
    elseif trait isa GI.AbstractPolygonTrait
        #-- the exterior ring's extent is the element extent (for an invalid
        #-- polygon with a hole outside its shell it is a superset, which can
        #-- only under-prune — extracted non-interacting edges are harmless)
        _extract_ring_to_segment_string!(rg, is_a, GI.getexterior(geom), 0, ext_filter,
            parent_polygonal, element_id, seg_strings, elem_ext)
        for (i, hole) in enumerate(GI.gethole(geom))
            _extract_ring_to_segment_string!(rg, is_a, hole, i, ext_filter,
                parent_polygonal, element_id, seg_strings)
        end
    end
    return element_id
end

function _extract_ring_to_segment_string!(rg::RelateGeometry, is_a::Bool, ring, ring_id::Integer,
        ext_filter, parent_polygonal::Int32, element_id::Int32, seg_strings,
        ring_ext = missing)
    GI.isempty(ring) && return nothing
    #-- the shell of the input polygon itself is the one ring that comes with
    #-- its extent, and the one the constructor may have kept the points of
    shell = (ring_id == 0 && ring_ext !== missing) ? rg.shell : nothing
    if ext_filter !== nothing
        if ring_ext === missing
            ring_ext = rk_interaction_bounds(rg.m, ring)
        end
        !Extents.intersects(ext_filter, ring_ext) && return nothing
    end

    #-- orient the points if required
    require_cw = ring_id == 0
    if shell === nothing
        pts = _to_kernel_points(rg.m, ring)
        pts = _orient_ring(rg.m, pts, require_cw, ring_id != 0; exact = rg.exact)
    else
        #-- already converted and oriented: `_orient_ring` on the kept points
        pts = require_cw == shell.interior_on_left ? reverse(shell.pts) : shell.pts
    end
    ss = _rss_create_ring(pts, is_a, element_id, ring_id, parent_polygonal)
    push!(seg_strings, ss)
    return nothing
end

# Port of RelateGeometry.orient (static; moved here from point_locator.jl in
# Task 13 — `AdjacentEdgeLocator._add_ring!` also uses it): coordinate vector
# of `pts` with the ring's denoted region on the requested side (`orient_cw =
# true` ⇒ on the right), reversing a copy only if needed. Which side the
# region lies on in the stored order comes from `_ring_interior_on_left`.
function _orient_ring(m, pts::Vector, orient_cw::Bool, is_hole::Bool; exact)
    is_flipped = orient_cw == _ring_interior_on_left(m, pts, is_hole; exact)
    return is_flipped ? reverse(pts) : pts
end

#=
The one per-ring bit every consumer shares: whether the region the ring
DENOTES — the shell region for a shell or bare ring, the cavity for a hole
— lies on the left of the stored vertex order. On the plane, and on an
unoriented spherical manifold, the denoted region is the enclosed one and
the bit is the ring's winding (`_ring_is_ccw`); `Spherical(; oriented =
true)` overrides this (kernel_spherical.jl) with the declared role — there
the stored winding is authoritative.
=#
_ring_interior_on_left(m, pts::Vector, is_hole::Bool; exact) =
    _ring_is_ccw(m, pts; exact)

#=
The polygon's **material-interior** side of a ring, as opposed to the ring's
denoted region (`_ring_interior_on_left`). For a shell the denoted region *is*
the material interior; for a hole the denoted region is the cavity, so the
material interior is on the opposite side — one flip, defined exactly once so
relate, overlay, and extents agree by construction (OverlayNG design §2.7).
Overlay labeling derives JTS `Edge.depth_delta` from this
(`material_interior_on_left ? -1 : +1`, matching JTS `locationLeft/Right`:
a positive delta means Left = EXTERIOR, Right = INTERIOR). Manifold-generic:
it delegates to the manifold-dispatched `_ring_interior_on_left`.
=#
_ring_material_interior_on_left(m, pts::Vector, is_hole::Bool; exact) =
    is_hole ? !_ring_interior_on_left(m, pts, is_hole; exact) :
               _ring_interior_on_left(m, pts, is_hole; exact)

#=
Port of JTS `Orientation.isCCW(CoordinateSequence)` with the orientation
index routed through the kernel (`rk_orient`): whether the closed `ring`
(repeated end point required) is counterclockwise. Returns `false` for flat
or degenerate rings. The algorithm finds the highest point reached by an
upward segment, then the subsequent downward segment, and decides from the
"cap" they form — using only one exact orientation test, so it is robust
(unlike a floating signed-area sum).
=#
function _ring_is_ccw(m, ring::Vector; exact)
    # number of points without closing endpoint
    npts = length(ring) - 1
    # return default value if ring is flat
    npts < 3 && return false
    pt(i) = ring[i + 1]   # 0-based access, mirroring the Java indexing

    # Find first highest point after a lower point, if one exists
    # (e.g. a rising segment). If one does not exist, i_up_hi remains 0
    # and the ring must be flat.
    up_hi_pt = pt(0)
    prev_y = GI.y(up_hi_pt)
    up_low_pt = up_hi_pt   # only read when i_up_hi != 0, i.e. after assignment
    i_up_hi = 0
    for i in 1:npts
        py = GI.y(pt(i))
        # if segment is upwards and endpoint is higher, record it
        if py > prev_y && py >= GI.y(up_hi_pt)
            up_hi_pt = pt(i)
            i_up_hi = i
            up_low_pt = pt(i - 1)
        end
        prev_y = py
    end
    # check if ring is flat and return default value if so
    i_up_hi == 0 && return false

    # Find the next lower point after the high point (e.g. a falling
    # segment). This must exist since the ring is not flat.
    i_down_low = i_up_hi
    while true
        i_down_low = (i_down_low + 1) % npts
        (i_down_low != i_up_hi && GI.y(pt(i_down_low)) == GI.y(up_hi_pt)) || break
    end

    down_low_pt = pt(i_down_low)
    i_down_hi = i_down_low > 0 ? i_down_low - 1 : npts - 1
    down_hi_pt = pt(i_down_hi)

    if _equals2(up_hi_pt, down_hi_pt)
        # the high point is on a "pointed cap": its orientation decides.
        # Degenerate A-B-A caps (coincident segments / < 3 distinct points)
        # have orientation 0 and return false.
        (_equals2(up_low_pt, up_hi_pt) || _equals2(down_low_pt, up_hi_pt) ||
            _equals2(up_low_pt, down_low_pt)) && return false
        return rk_orient(m, up_low_pt, up_hi_pt, down_low_pt; exact) > 0
    else
        # flat cap - direction of flat top determines orientation
        del_x = GI.x(down_hi_pt) - GI.x(up_hi_pt)
        return del_x < 0
    end
end

#==========================================================================
## RelateSegmentString (port of JTS RelateSegmentString.java)
==========================================================================#

"""
    RelateSegmentString{P}

Models a linear edge of a [`RelateGeometry`](@ref): the coordinate vector of
one line or one polygon ring, tagged with which input geometry it came from
(`is_a`), its dimension, the element/ring ids assigned during extraction,
and (for rings) the parent polygonal geometry.

In JTS this extends `BasicSegmentString`; here the coordinates are stored
directly in `pts`. Segment indices are 1-based: segment `i` runs from
`pts[i]` to `pts[i + 1]` (the Java equivalents are 0-based).

`parent_polygonal` is the index of the ring's polygonal element among those
of its input geometry (`NO_POLYGONAL` if it has none), where JTS holds a
reference to the element. The type depends on the kernel point type `P` alone,
so the edge machinery is compiled once per manifold.
"""
struct RelateSegmentString{P}
    is_a::Bool
    dim::Int8
    id::Int32
    ring_id::Int32
    parent_polygonal::Int32
    pts::Vector{P}
end

# Port of RelateSegmentString.createLine.
_rss_create_line(pts::Vector, is_a::Bool, element_id::Integer) =
    _rss_create(pts, is_a, DIM_L, element_id, -1, NO_POLYGONAL)

# Port of RelateSegmentString.createRing.
_rss_create_ring(pts::Vector, is_a::Bool, element_id::Integer, ring_id::Integer,
        parent_polygonal::Integer) =
    _rss_create(pts, is_a, DIM_A, element_id, ring_id, parent_polygonal)

# Port of RelateSegmentString.createSegmentString.
function _rss_create(pts::Vector, is_a::Bool, dim::Int8, element_id::Integer,
        ring_id::Integer, parent_polygonal::Integer)
    pts = _remove_repeated_points(pts)
    return RelateSegmentString(is_a, dim, Int32(element_id), Int32(ring_id),
        Int32(parent_polygonal), pts)
end

# Port of CoordinateArrays.removeRepeatedPoints (via hasRepeatedPoints):
# drops consecutive coordinates that are exactly equal, returning the input
# vector unchanged (not copied) when there is nothing to remove. Equality is
# kernel-point `==` — all coordinates — NOT the planar `_equals2`: spherical
# kernel points at mirror latitudes on one meridian share x and y and differ
# only in z, and 2D equality deleted such vertices from the ring.
function _remove_repeated_points(pts::Vector)
    any(i -> pts[i] == pts[i + 1], 1:(length(pts) - 1)) || return pts
    out = [pts[1]]
    for i in 2:length(pts)
        pts[i] == last(out) || push!(out, pts[i])
    end
    return out
end

get_polygonal(ss::RelateSegmentString) = ss.parent_polygonal

# Port of BasicSegmentString.isClosed. Kernel-point `==` (all coordinates;
# Java's equals2D is planar-only — see `_remove_repeated_points`).
is_closed(ss::RelateSegmentString) = ss.pts[1] == ss.pts[end]

"""
    create_node_section(ss::RelateSegmentString, seg_index::Integer, node::NodeKey)

The [`NodeSection`](@ref) of this segment string at the node `node`, known
to lie on segment `seg_index`.

Port of RelateSegmentString.createNodeSection, with the symbolic twist
(design D2): the Java method takes the intersection `Coordinate`; here the
node is identified by its [`NodeKey`](@ref). For a vertex node (`SS_TOUCH`
or other vertex incidences) the key carries the exact coordinate and the
incident vertices are found as in Java. A proper-crossing node (`SS_PROPER`)
lies strictly inside the segment, so the incident vertices are the segment
endpoints and the node is never at a vertex.
"""
function create_node_section(ss::RelateSegmentString, seg_index::Integer, node::NodeKey)
    if node.is_crossing
        #-- a proper crossing is interior to its segment
        is_node_at_vertex = false
        prev = ss.pts[seg_index]
        next = ss.pts[seg_index + 1]
    else
        pt = node.pt
        #-- kernel-point equality (all coordinates), here and in the vertex
        #-- walks below: node points and segment vertices are kernel points
        is_node_at_vertex =
            pt == ss.pts[seg_index] || pt == ss.pts[seg_index + 1]
        prev = prev_vertex(ss, seg_index, pt)
        next = next_vertex(ss, seg_index, pt)
    end
    return NodeSection(ss.is_a, ss.dim, ss.id, ss.ring_id, ss.parent_polygonal,
        is_node_at_vertex, prev, node, next)
end

# Port of RelateSegmentString.prevVertex: the vertex before the node lying
# on segment `seg_index`, or `nothing` if none exists.
function prev_vertex(ss::RelateSegmentString, seg_index::Integer, pt)
    seg_start = ss.pts[seg_index]
    seg_start == pt || return seg_start
    #-- pt is at segment start, so get previous vertex
    seg_index > 1 && return ss.pts[seg_index - 1]
    is_closed(ss) && return _prev_in_ring(ss, seg_index)
    return nothing
end

# Port of RelateSegmentString.nextVertex: the vertex after the node lying
# on segment `seg_index`, or `nothing` if none exists.
function next_vertex(ss::RelateSegmentString, seg_index::Integer, pt)
    seg_end = ss.pts[seg_index + 1]
    seg_end == pt || return seg_end
    #-- pt is at seg end, so get next vertex
    seg_index < length(ss.pts) - 1 && return ss.pts[seg_index + 2]
    is_closed(ss) && return _next_in_ring(ss, seg_index + 1)
    #-- segstring is not closed, so there is no next segment
    return nothing
end

# Ports of BasicSegmentString.prevInRing / nextInRing (1-based; the closing
# point duplicates the first, so the wraparound skips it).
function _prev_in_ring(ss::RelateSegmentString, index::Integer)
    prev_index = index - 1
    prev_index < 1 && (prev_index = length(ss.pts) - 1)
    return ss.pts[prev_index]
end

function _next_in_ring(ss::RelateSegmentString, index::Integer)
    next_index = index + 1
    next_index > length(ss.pts) && (next_index = 2)
    return ss.pts[next_index]
end

"""
    is_containing_segment(ss::RelateSegmentString, seg_index::Integer, pt)

Tests if a segment intersection point has that segment as its canonical
containing segment. Segments are half-closed, and contain their start point
but not the endpoint, except for the final segment in a non-closed segment
string, which contains its endpoint as well. This test ensures that vertices
are assigned to a unique segment in a segment string. In particular, this
avoids double-counting intersections which lie exactly at segment endpoints.
"""
function is_containing_segment(ss::RelateSegmentString, seg_index::Integer, pt)
    #-- intersection is at segment start vertex - process it
    pt == ss.pts[seg_index] && return true
    if pt == ss.pts[seg_index + 1]
        is_final_segment = seg_index == length(ss.pts) - 1
        (is_closed(ss) || !is_final_segment) && return false
        #-- for final segment, process intersections with final endpoint
        return true
    end
    #-- intersection is interior - process it
    return true
end
