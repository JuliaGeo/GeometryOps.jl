```@meta
CurrentModule = GeometryOps
```

# Algorithms and manifolds

Every geometry operation has to settle two questions:

- *Where does the geometry live?*  On a flat plane, a sphere, or an ellipsoid?  That's the [`Manifold`](@ref).
- *How should the answer be computed?*  With which method, or which library?  That's the [`Algorithm`](@ref).

Both are ordinary Julia values that you pass as the first argument, and that operations dispatch on:

```julia
area(geom)                                    # let GeometryOps decide
area(Spherical(), geom)                       # choose the manifold
intersects(RelateNG(Spherical()), a, b)       # choose the algorithm, and its manifold
buffer(GEOS(), geom, 10.0)                    # choose an external library
```

These types are defined in GeometryOpsCore, a small package that others can depend on without
loading all of GeometryOps.  They are meant to be shared [across the ecosystem](#Across-the-ecosystem),
so that `Spherical()` means the same thing in every package you hand it to.

This page is about how the system fits together, and how to add to it.  For what each manifold
means for your data, see [Manifolds](../explanations/manifolds.md).

!!! tip "Read the source"
    The best way to understand this system in depth is to read its source code.  It is written as
    literate documentation, and explains the reasoning behind the design next to the code itself:

    - [Manifolds](../source/src/types/manifold.md) and [Algorithms](../source/src/types/algorithm.md)
      define everything on this page.
    - [Operations](../source/src/types/operation.md) sketches where the design is headed.
      This part is not implemented yet.
    - [`GEOS`, `TG` and `PROJ`](../source/types.md) are algorithms that wrap external libraries.
    - [Area](../source/methods/area.md) is an operation with a method for each manifold, and
      shows how `AutoManifold` is resolved.
    - [RelateNG](../source/methods/geom_relations/relateng/relate_ng.md) is a full algorithm that
      carries its manifold along with its other settings.

## How a call is resolved

Each call narrows down to one algorithm on one manifold:

1. **Nothing given.**  The operation applies its default.  [`area`](@ref) uses
   [`AutoManifold`](@ref), which picks a manifold from the CRS of the input.  Most other operations
   default to `Planar()`, so geographic data needs an explicit manifold.
2. **A manifold given.**  The operation picks an algorithm that works on that manifold.
3. **An algorithm given.**  The algorithm carries its manifold with it, so there is nothing left
   to decide.

An algorithm holds everything about how to run, including its parameters and its manifold.  Code
further down only needs to pass the algorithm along, and can ask for `manifold(alg)` when it needs it.

Not every operation supports every manifold.  An operation with no method for a manifold throws an
error, rather than quietly computing on another one.

## Kinds of algorithm

| Supertype | Works on | Examples |
|:--|:--|:--|
| [`SingleManifoldAlgorithm{M}`](@ref SingleManifoldAlgorithm) | only the manifold `M` | [`GEOS`](@ref), [`TG`](@ref) |
| [`ManifoldIndependentAlgorithm{M}`](@ref ManifoldIndependentAlgorithm) | any manifold, stored in the algorithm | |
| [`Algorithm{M}`](@ref Algorithm) | whatever it chooses to support | [`RelateNG`](@ref), [`PROJ`](@ref) |

## Across the ecosystem

Other packages take part in one of three ways.

**Accept a manifold.**  Take a `Manifold` as the first argument, and pass it on to GeometryOps.
For example:

- [Rasters.jl](https://github.com/rafaqz/Rasters.jl) has `cellarea(Planar(), raster)` and
  `cellarea(Spherical(), raster)`.
- [ConservativeRegridding.jl](https://github.com/JuliaGeo/ConservativeRegridding.jl) has
  `Regridder(manifold, dst, src)`, which computes all of its intersections and areas on that manifold.

**Declare a manifold.**  If your type knows where it lives, say so by defining
`GeometryOpsCore.best_manifold(x)`.  Users then don't have to repeat it:

```julia
GeometryOpsCore.best_manifold(grid::MyGrid) = Spherical(; radius = grid.radius)
```

[GridInterface.jl](https://github.com/JuliaGeo/GridInterface.jl) requires this of every grid, and
ConservativeRegridding.jl defines it for Oceananigans, ClimaCore, Healpix and RingGrids grids.
Note that the manifold carries the radius, so it also sets the units of areas and distances.  If two
inputs declare different manifolds, ask the user to choose one instead of guessing.

**Provide an algorithm.**  Define a new `Algorithm` type, and add methods for it to GeometryOps'
functions.  This is how LibGEOS.jl, TGGeometry.jl and Proj.jl are used through `GEOS()`, `TG()` and
`PROJ()`.  The rest of this page shows how.

## Implementing an algorithm

Subtype whichever kind of algorithm fits, then define:

- `GeometryOpsCore.manifold(alg)` - the manifold `alg` works on.  Algorithms on `Planar`
  get this for free.
- `GeometryOpsCore.rebuild(alg, m::Manifold)` - `alg`, but on the manifold `m`.  Throw a
  [`WrongManifoldException`](@ref) if it can't work there.
- `GeometryOpsCore.best_manifold(alg, input)` - the best manifold for `alg` to use on `input`, in the
  absence of any other context.  Unlike the others, this is not stable yet, and may change.

Finally, add a method that takes your algorithm to the operation you are implementing.  Each
operation decides what that method looks like, so read its page under "Source code"
to see what the existing algorithms do.

### On a single manifold

Here is the perimeter of a geometry in the Manhattan distance, which only makes sense on the plane.

```@example algorithms
import GeometryOps as GO, GeometryOpsCore as GOCore
import GeoInterface as GI
using GeometryOps: Planar, Spherical, Manifold

struct Manhattan <: GOCore.SingleManifoldAlgorithm{Planar} end

GOCore.rebuild(alg::Manhattan, ::Planar) = alg
GOCore.rebuild(::Manhattan, m::Manifold) = Manhattan(m) # throws a `WrongManifoldException`

function GO.perimeter(::Manhattan, geom)
    GO.applyreduce(+, GO.TraitTarget{GI.AbstractCurveTrait}(), geom; init = 0.0) do curve
        sum(1:(GI.npoint(curve) - 1)) do i
            p, q = GI.getpoint(curve, i), GI.getpoint(curve, i + 1)
            abs(GI.x(p) - GI.x(q)) + abs(GI.y(p) - GI.y(q))
        end
    end
end

triangle = GI.Polygon([[(0.0, 0.0), (3.0, 0.0), (3.0, 4.0), (0.0, 0.0)]])

GO.perimeter(Manhattan(), triangle)
```

`SingleManifoldAlgorithm` provides constructors that take a manifold, and reject the wrong one:

```@example algorithms
try
    Manhattan(Spherical())
catch err
    showerror(stdout, err)
end
```

### On any manifold

An algorithm that works anywhere has to store its manifold, which it can then dispatch on or
pass along.

```@example algorithms
struct ScaledPerimeter{M <: Manifold} <: GOCore.ManifoldIndependentAlgorithm{M}
    manifold::M
    scale::Float64
end

GOCore.manifold(alg::ScaledPerimeter) = alg.manifold
GOCore.rebuild(alg::ScaledPerimeter, m::Manifold) = ScaledPerimeter(m, alg.scale)

GO.perimeter(alg::ScaledPerimeter, geom) = alg.scale * GO.perimeter(GOCore.manifold(alg), geom)

alg = ScaledPerimeter(Planar(), 0.001)
GO.perimeter(alg, triangle)
```

```@example algorithms
GO.perimeter(GOCore.rebuild(alg, Spherical()), triangle)  # in km, on the sphere
```

## Reference

```@docs; canonical = false
Manifold
AutoManifold
Algorithm
SingleManifoldAlgorithm
ManifoldIndependentAlgorithm
AutoAlgorithm
NoAlgorithm
GeometryOpsCore.manifold
GeometryOpsCore.best_manifold
WrongManifoldException
```
