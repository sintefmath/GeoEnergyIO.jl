# Structural grids

!!! warning "Experimental API"
    Import `GeoEnergyIO.CornerPointGrid` explicitly to use these features.
    The structural grid interfaces may change. The existing matrix-based
    `cpgrid_from_horizons` and `mesh_from_grid_section` interfaces remain
    available through `using GeoEnergyIO`.

```@example structural
using GeoEnergyIO.CornerPointGrid
using Jutul, GLMakie
```

Choose a constructor based on your input data.

| Available data | Constructor | What determines the geometry |
| --- | --- | --- |
| Ordered horizons and fault traces | `cpgrid_from_horizons` | Pillar samples, optional displacement and fitted pillar lines |
| Cell-centred picks on opposite sides of faults | `cpgrid_from_faulted_surfaces` | Separate corner depths within each fault block |
| Repeated inclined beds between bounding surfaces | `cpgrid_from_beds` | Bed spacing, dip, drapes and scour surfaces |

Use one projected coordinate system and consistent length units. On a grid
of `nx × ny` columns, pillar samples have size `(nx+1, ny+1)` and cell-centred
samples have size `(nx, ny)`. A missing pick and a real pinch-out have
different implications for connectivity. Keep those masks separate.

## Compare vertical and dipping faults

Start with three flat horizons and a north–south trace at X = 200 m.
Move the eastern block down by 30 m in both grids. Set `datum=1000` to
hold the fault in the same place at the roof of the western block.
The blue and gold intervals make it easy to follow the offset across the fault.

```@example structural
X, Y = 0:20:400, 0:20:120
beds = [Horizon("Top", 1000), Horizon("Contact", 1050), Horizon("Base", 1100)]
fig = Figure(size = (900, 340))
for (i, dip) in enumerate((90, 55))
    fault = GridFault("Main", [(200, 0), (200, 120)];
        dip, datum = 1000, displacement = 30)
    comparison = cpgrid_from_horizons(X, Y, beds; faults = [fault], layer_width = 4)
    block = mesh_from_grid_section(comparison)
    ax = Axis3(fig[1, i]; title = "Dip = $(dip)°", zreversed = true,
        aspect = (2, 0.6, 1), azimuth = -1.35, elevation = 0.22,
        protrusions = (18, 76, 54, 30), yticks = [0, 120],
        xlabel = "X (m)", ylabel = "Y (m)", zlabel = "Depth (m)")
    plot_cell_data!(ax, block, comparison["LAYERNUM"][block.cell_map];
        colormap = [:steelblue, :goldenrod])
    Jutul.plot_mesh_edges!(ax, block)
end
fig
```

At 55° the fault moves east with depth. To make it dip west without
changing which block moves down, set `dip=-55` and keep `displacement=30`.

## A structural model with erosion, faults and facies

Choose increasing X and Y pillar coordinates in a common projected coordinate
system. Depth increases downward. List the horizons in depositional order,
starting at the top. Each interval can have its own subdivision count.

```@example structural
X, Y = 0:50:2000, 0:50:1200
roof(x,y) = 2000 + 28sin(x/310) + 12cos(y/270)
horizons = [
    Horizon("Roof", roof),
    Horizon("Marker", (x,y) -> roof(x,y) + 40),
    Horizon("Base", 2130)
]
faults = [
    GridFault("Main", [(650,0),(820,650),(930,1200)], dip=[62,68,57], displacement=[30,42,23]),
    GridFault("Relay", [(1150,100),(1530,1100)], dip=-72, displacement=-20,
              branch_from="Transfer"=>:positive),
    GridFault("Transfer", [(0,450),(2000,650)], dip=77, displacement=12)
]
options = (; faults, layer_width = [4, 6], facies = [1, 2],
    erosion = Horizon("Unconformity", 2010))
grid = cpgrid_from_horizons(X, Y, horizons; options...)
mesh = mesh_from_grid_section(grid; repair_zcorn=false)
facies = grid["FACIES"][mesh.cell_map]
fig = Figure(size = (800, 450))
ax = Axis3(fig[1, 1]; zreversed = true, aspect = (2, 1.2, 0.65),
    azimuth = -1.1, elevation = 0.48,
    xlabel = "X (m)", ylabel = "Y (m)", zlabel = "Depth (m)")
plot_cell_data!(ax, mesh, facies; colormap = [:steelblue, :goldenrod])
Jutul.plot_mesh_edges!(ax, mesh)
fig
```

Gold at the top of the grid marks places where erosion has removed the
entire blue interval. Use `mesh.cell_map` to select the facies of the
surviving cells in mesh order.

The generator pinches crossing surfaces from the top down. It then clips each
subdivision at the erosion surface, keeping wedges and deactivating cells
with no remaining thickness. It applies the sum of fault displacements last.
Without a dip, the generator snaps faults to column interfaces. Giving a dip
fits a whole line of pillars to the fault. The generator samples horizons,
erosion and throw on the original X/Y grid, then deforms the pillars. Thus a
depth matrix follows the logical pillars through deformation. It does not
enforce the original survey depths at the displaced world coordinates.
Facies callbacks use the final positions.

For the fitted gridder, set `intersection_tol` in horizontal coordinate
units and `determinant_tol` for the dimensionless strike determinant.
Use `max_iterations` to limit the number of iterations at crossings.

## Checking a generated grid

Check the grid with `repair_zcorn=false` to find overlaps before any
automatic depth repair. Pass the mesh you just built to avoid rebuilding it.

```@example structural
report = check_grid_quality(grid, mesh; thickness_tol = 0.1)
(report.ok, report.volume_range, length(report.thin_cells))
```

Start with `report.bad_cells` if `report.ok` is false. Each entry is a
logical grid index, so you can look up the affected interval even after
inactive cells have been removed.

```@example structural
intervals = unique(grid["LAYERNUM"][report.bad_cells])
(intervals, length(report.bad_boundary_normals), issubset(report.bad_cells, report.thin_cells))
```

Here the check flags a boundary face on a thin remnant of the first
interval. Suppose the model can omit cells with a mean thickness of
10 cm or less. Set `min_thickness` when building the grid, then check
the new mesh. The reporting threshold `thickness_tol` alone leaves
the grid unchanged.

```@example structural
trimmed = cpgrid_from_horizons(X, Y, horizons; options..., min_thickness = 0.1)
checked = check_grid_quality(trimmed; thickness_tol = 0.1)
(checked.ok, length(checked.thin_cells), length(checked.vertical_gaps))
```

Review these warnings even when `report.ok` is true.

- **Thin cells.** Inspect mean thickness against your length units and compare
  pore volume with simulator cutoffs before removing or merging remnants.
- **Vertical gaps.** Check consecutive surviving cells without a shared face.
  An impermeable interbed can justify a gap. A collapsed bed intended to
  transmit flow needs a connection. Check the PINCH settings and the
  downstream simulator's treatment of those connections.
- **Untagged faults.** Verify the trace crosses active cells. A fully exposed
  wall can have boundary tags only. A named tag by itself does not seal a fault.

If construction fails before a mesh exists, inspect the named fault, pillar
or cell reported by the constructor. Check coordinate units, fault ordering,
axis choice and data coverage before relaxing tolerances.

Both horizon and split-surface generators accept `thread_type=:threads`
when you start Julia with multiple threads.
The default is `:serial`. User-supplied depth transforms must be thread-safe
for parallel generation. Coordinate arrays and depth matrices must remain
unchanged during construction.

## Intersecting fault surfaces

For a trace running along Y, positive dip moves the fault east with depth.
For a trace running along X, positive dip moves it north. A negative value
reverses that direction. Use `dip=90` to fit a vertical plane. The trace is
located at `datum`, defaulting to the midpoint of the final depth range.
Dip and throw are independent. Use `mode=:tag` with dip to fit the geometry
without introducing additional throw. Use `mode=:ignore` to disable both.

Each trace must be strictly monotone along its chosen axis. At crossings the
generator solves the two local plane equations simultaneously for the shared
pillar. Straight traces give exact planes. Bends use the local segment at
mid-depth, extended linearly at the ends. A straight COORD pillar approximates
a curved surface when it passes a bend. Choose opposite axes for crossing
faults. Each family must keep its ordering throughout the stack. Explicit
`pillar` indices can control the number of columns between faults.
The generator rejects coincident assignments and folded grids. Only active
corners set the fitting depth range. A finite tip tags every face with a
positive trace overlap, including a face whose centre lies beyond the tip.

A vector of signed dips follows the original trace order. Interpolation is
linear in signed cotangent, the horizontal run per unit depth normal to
strike. Opposite dip directions pass through vertical. This varies dip
along strike. A single straight pillar cannot bend with depth.

The example's relay branches from the transfer fault. Its shift and tags
start on the positive side of the shared pillar and stop at the model edge.
Choose `:negative` for the opposite side. The parent must be through-going.
Multiple branches can have the same parent, with one fitted line per branch.
The underlying pillar alignment continues beyond each branch termination.

For a mapped network with local junctions, use
`cpgrid_from_faulted_surfaces`. It accepts cell-centred roof and floor
depths, named grid edges, and optional local pillar slopes. Adjacent
columns contribute to a common corner only if connected around the pillar
without crossing an edge. This lets separate blocks retain different
depths. For multiple contacts pass `markers=[upper,lower]` with one
cell-centred depth matrix per internal contact and `layers=[4,5,3]` for
the three interval counts. Each marker is averaged on the same side of
each fault as the top and base. Missing, coincident or crossed contacts
deactivate the whole column. `LAYERNUM` identifies the source interval.

## From mapped traces to a grid

Use `map_fault_traces` to convert line segments to column walls. Here a
fault separates two flat blocks at depths of 1000 and 1030 m. A survey
pick is missing immediately west of the fault. Use `fill_fault_blocks`
to estimate it from measurements on the same side.

```@example structural
X, Y = 0:50:300, 0:50:200
traces = Dict("Main" => [((150., 0., 0.2, 0.), (150., 200., 0.2, 0.))],
              "Branch" => [((150., 100.), (300., 150.))])
network = map_fault_traces(X, Y, traces)
picks = [i <= 3 ? 1000.0 : 1030.0 for i in 1:6, j in 1:4]
picks[3, 2] = NaN
top = fill_fault_blocks(picks, trues(6, 4), network.edges)

fig = Figure(size = (840, 300))
for (i, data) in enumerate((picks, top))
    ax = Axis(fig[1, i]; title = ("Survey picks", "Filled roof")[i],
        xlabel = "X (m)", ylabel = "Y (m)", aspect = DataAspect())
    heatmap!(ax, X, Y, data; colormap = :viridis, nan_color = :lightgray)
    for segments in values(traces), (a, b) in segments
        lines!(ax, [a[1], b[1]], [a[2], b[2]]; color = :tomato, linewidth = 3)
    end
end
Colorbar(fig[1, 3]; limits = (1000, 1030), colormap = :viridis, label = "Depth (m)")
fig
```

The grey cell fills to 1000 m. The red branch has no depth offset because
the picks on both sides agree. The last two coordinates of each main
fault vertex specify how far the pillar moves in X and Y per unit depth.
Pass the resulting slopes to the constructor and deactivate the top cell
of one column with a three-dimensional mask.

```@example structural
active = trues(6, 4, 10)
active[2, 2, 1] = false
mapped = cpgrid_from_faulted_surfaces(X, Y, top, top .+ 50, network.edges;
    slopes = network.slopes, layers = 10, active)
mapped_mesh = mesh_from_grid_section(mapped; repair_zcorn = false)
number_of_cells(mapped_mesh)
```

The mask can also be a Boolean matrix to exclude entire columns. A partial
mask preserves the remaining corner depths. Interior gaps can disconnect
layers. Use `fill_fault_blocks` only where missing values represent gaps
in survey coverage. Exclude genuine holes from its validity mask. Blocks
without measurements remain unresolved unless you supply a finite prior.

To reuse an existing grid's structure, call
`m = map_grid_structure(X,Y,source; transform=(x,y)->(x,y), fraction=0.5)`.
Provide a horizontal transform from source COORD units and orientation to
the target axes. The function projects the pillars at the specified
fraction along their lengths and samples the source columns under the new
cell centres. Use `m.edges` and `m.slopes` as above and `active=m.active`
if the layers correspond. Inspect `m.columns` for the source column of each
target sample (zero outside). This transfers the plan-view network.
Fault tags in the output span the full column even if the source tags
were restricted in K. Neither mapping method infers throw from a trace.
The depths on opposite sides determine the throw.

## Screen interpreted faults

Suppose the traces above are candidates and you want to keep only those
with at least 25 m of observed depth contrast. Sample the roof 50 m on
either side of each segment. In this example, only the main fault passes.

```@example structural
depth(x, y) = x < 150 ? 1000.0 : 1030.0
selected, evidence = screen_fault_traces(traces;
    surface = depth, offset = 50, min_contrast = 25, min_support = 0.5)
(evidence["Main"].keep, evidence["Branch"].keep)
```

Inspect `evidence[name].support` for the fraction of each trace's length
that passed. The filter keeps or rejects whole traces to preserve connected
tips. Regional dip can also produce depth contrast. To restrict the test to
areas covered by both surveys, supply `polygon_sets=(top_rings, base_rings)`
and a search `radius`. A segment midpoint must be inside or within that
distance of a polygon in each set.

## Restore a roof before applying erosion

A measured roof may already follow an erosion surface. If you subdivide
the interval between that roof and the base, all the beds will thin
together. Instead, estimate the roof before erosion with `restore_erosion`,
subdivide the original interval and truncate the beds at the measured cut.

Here the preserved interval is 50 m thick at the edges. The same erosion
surface cuts away up to 30 m in the centre. The dashed line shows the
estimated roof and the shaded area shows the rock that remains.

```@example structural
xs, ys = 0:10:600, 0:10:40
centres = 5:10:595
base = fill(1050.0, 60, 4)
unconformity = [980 + 50exp(-((x - 300)/100)^2) for x in centres, j in 1:4]
measured = max.(1000.0, unconformity)
edges = Dict()  # No faults in this section
restored = restore_erosion(measured, base, unconformity, edges; restoration_band = 10)
eroded = cpgrid_from_faulted_surfaces(xs, ys, restored.roof, base, edges;
    layers = 10, erosion = restored.cut)
fig = Figure(size = (800, 320))
ax = Axis(fig[1, 1]; yreversed = true, xlabel = "X (m)", ylabel = "Depth (m)")
band!(ax, centres, restored.cut[:, 1], base[:, 1]; color = :wheat)
lines!(ax, centres, restored.cut[:, 1]; label = "Preserved roof",
    color = :sienna, linewidth = 3)
lines!(ax, centres, restored.roof[:, 1]; label = "Restored roof",
    color = :steelblue, linewidth = 3, linestyle = :dash)
axislegend(ax; position = :cb, orientation = :horizontal)
fig
```

This assumes that thinning within 10 m of the unconformity represents lost
section. The estimate uses thicknesses from the same fault block. Set
`restoration_band=0` to disable extrapolation. The grid retains partial
wedges by default. Use `merge_wedges=true` to combine upper remnants with
the next layer thicker than `thickness_tol` at all four corners. This can
change local connectivity but preserves the cut and base.

## Fault tags and facies

Fault tags leave transmissibility unchanged. Retrieve overlapping faces with
`Jutul.get_mesh_entity_tag(mesh, Jutul.Faces(), :faults, :Main)`. Use
`Jutul.BoundaryFaces()` for the exposed lateral walls created when beds
on opposite sides have no overlap.

To use survey data, replace a function with a depth matrix on the target
pillars or use `Horizon("Roof", xs, ys, depths)` for a separate rectilinear
survey. Supply a finite erosion depth everywhere if erosion is enabled.
For a categorical voxel model, call
`map_facies!(grid, x_edges, y_edges, z_edges, codes)` after generation.
This samples at each active cell's mean corner position. It preserves codes
but does not compute volume fractions.

## Cross-bedded deposits

Build two bed sets that dip in opposite directions. The upper set has
a thin drape at the base of each bed. Give the drapes their own facies
code so you can see where they end against the curved scour surface.

```@example structural
limits = [Horizon("Roof",0), Horizon("Scour",(x,y)->0.4+0.06sin(4x+y)),
          Horizon("Floor",0.9)]
sets = [BedSet(spacing=0.12, dip=15, azimuth=80, drape=0.18, drape_facies=3),
        BedSet(spacing=0.16, dip=20, azimuth=260, facies=2,
               relief=(x,y)->0.05cos(4y-x))]
g = cpgrid_from_beds(0:0.05:2, 0:0.05:1, limits, sets; min_thickness=0.005)
m = mesh_from_grid_section(g; repair_zcorn=false)
fig = Figure(size = (820, 400))
ax = Axis3(fig[1, 1]; zreversed = true, aspect = (2, 1, 0.9),
    azimuth = -1.28, elevation = 0.25,
    xlabel = "X (m)", ylabel = "Y (m)", zlabel = "Depth (m)")
plot_cell_data!(ax, m, g["FACIES"][m.cell_map];
    colormap = [:goldenrod, :steelblue, :maroon])
Jutul.plot_mesh_edges!(ax, m; linewidth = 0.25)
fig
```

The maroon drapes follow the gold beds above the blue set.
Each family is clipped to its bounding surfaces, so individual beds can
terminate against a scour. The optional drape is a fraction of the repeat
distance. The grid retains the set index in `BEDSET` and lithology in
`FACIES`. A PINCH record reconnects contacts across collapsed beds and
allows thin removals up to the specified thickness with a limited total gap.
Check cell volumes and the simulator's pore volume cutoff when using small
length scales.

## Structural grid API

```@docs
GeoEnergyIO.CornerPointGrid
```

```@meta
CurrentModule = GeoEnergyIO.CornerPointGrid
```

```@docs
cpgrid_from_horizons(X, Y, horizons::AbstractVector{<:Horizon})
cpgrid_from_faulted_surfaces
screen_fault_traces
map_fault_traces
map_grid_structure
fill_fault_blocks
restore_erosion
Horizon
GridFault
map_facies!
BedSet
cpgrid_from_beds
check_grid_quality
```
