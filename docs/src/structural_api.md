# Structural grid API

For a first grid, follow the [Structural grids](@ref) tutorial.
See [Structural grid examples](@ref) for complete models.

```@docs
GeoEnergyIO.CornerPointGrid
```

```@meta
CurrentModule = GeoEnergyIO.CornerPointGrid
```

## Named horizons and faults

```@docs
Horizon
GridFault
cpgrid_from_horizons(X, Y, horizons::AbstractVector{<:Horizon})
```

## Survey picks and fault traces

```@docs
cpgrid_from_faulted_surfaces
map_fault_traces
fill_fault_blocks
screen_fault_traces
map_grid_structure
restore_erosion
```

## Cross-bedding

```@docs
BedSet
cpgrid_from_beds
```

## Rock types and grid quality

```@docs
map_facies!
check_grid_quality
```
