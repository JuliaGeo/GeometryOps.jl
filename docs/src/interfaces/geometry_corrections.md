```@meta
CurrentModule = GeometryOps
```

# Geometry corrections

A [`GeometryCorrection`](@ref) is a callable struct that repairs one specific problem in a
geometry, like an unclosed ring.  `fix` takes a list of corrections and applies each one
at the right level of whatever you pass it: a geometry, a feature collection, a table, and so on.

## Interface

Subtype `GeometryCorrection`, and define:

- `GeometryOps.application_level(::MyCorrection)` - the GeoInterface trait *type* that the
  correction applies to, such as `GI.PolygonTrait`.
- `(::MyCorrection)(trait, geom)` - return the corrected geometry, or `geom` itself if there
  was nothing to correct.

The level must be a concrete trait type from point up to multipolygon.  `fix` works
from the lowest level to the highest, so a polygon correction sees rings that have already been
corrected.  Among corrections at the same level, the last one in the list runs first.

## Example

This correction removes consecutive repeated points from the rings of a polygon.

```@example corrections
import GeometryOps as GO, GeoInterface as GI

struct RemoveRepeatedPoints <: GO.GeometryCorrection end

GO.application_level(::RemoveRepeatedPoints) = GI.PolygonTrait

function (::RemoveRepeatedPoints)(::GI.PolygonTrait, polygon)
    rings = map(GI.getring(polygon)) do ring
        points = GO.tuples.(GI.getpoint(ring))
        keep = [i == 1 || points[i] != points[i - 1] for i in eachindex(points)]
        GI.LinearRing(points[keep])
    end
    return GI.Polygon(rings)
end

polygon = GI.Polygon([[(0, 0), (1, 0), (1, 0), (1, 1), (0, 0)]])

GO.fix(polygon; corrections = [RemoveRepeatedPoints()])
```

It combines with the corrections that GeometryOps provides:

```@example corrections
unclosed = GI.Polygon([[(0, 0), (1, 0), (1, 0), (1, 1)]])

GO.fix(unclosed; corrections = [RemoveRepeatedPoints(), GO.ClosedRing()])
```

## Reference

```@docs; canonical = false
GeometryCorrection
```

### Available corrections

```@autodocs; canonical = false
Modules = [GeometryOps]
Filter = t -> t isa Type && t <: GeometryOps.GeometryCorrection && t !== GeometryOps.GeometryCorrection
```
