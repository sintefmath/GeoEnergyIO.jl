# Parsing and processing of corner-point grids

Corner-point meshes are the de-facto standard format for simulation of subsurface flow. These meshes are semi-structured, but can have quite complex structure in practice due to eroded and collapsed cells and the presence of faults. This module includes a processor to convert the input format into a mesh that can be used for simulation. Converting the corner-points into a mesh with a connected topology is non-trivial, but the included algorithm has been verified on a number of real-field assets.

There are two main functions to parse and process corner-point inputs:

```@docs
parse_grdecl_file
mesh_from_grid_section
```

## Example corner point meshes

The module ships with several corner point grids suitable for testing. These include partially collapsed cells, faults and other degenerate cases that the parser should be able to handle. We can make a few plots of such test grids. The first example is a single hexahedral cell:

```@example
using GeoEnergyIO, Jutul, GLMakie
pth = GeoEnergyIO.test_input_file_path("grdecl", "1cell.txt")
grdecl = parse_grdecl_file(pth)
g = mesh_from_grid_section(grdecl)
fig, ax, plt = plot_mesh(g)
Jutul.plot_mesh_edges!(ax, g)
fig
```

To understand a bit more of how this format behaves in practice, we can look at a faulted mesh:

```@example
using GeoEnergyIO, Jutul, GLMakie
pth = GeoEnergyIO.test_input_file_path("grdecl", "raised_col_sloped.txt")
grdecl = parse_grdecl_file(pth)
g = mesh_from_grid_section(grdecl)
fig, ax, plt = plot_mesh(g)
Jutul.plot_mesh_edges!(ax, g)
fig
```

More complicated meshes include multiple faults. One synthetic test model is the `model3` case from [MRST](https://www.mrst.no):

```@example
using GeoEnergyIO, Jutul, GLMakie
pth = GeoEnergyIO.test_input_file_path("grdecl", "model3_5_5_5.txt")
grdecl = parse_grdecl_file(pth)
g = mesh_from_grid_section(grdecl)
ix = collect(1:number_of_cells(g))
fig = Figure()
ax = Axis3(fig[1,1], zreversed = true, azimuth = 2.0)
plot_cell_data!(ax, g, ix, colormap = :seaborn_icefire_gradient)
fig
```

We can also parse a high-resolution version of the same case:

```@example
using GeoEnergyIO, Jutul, GLMakie
pth = GeoEnergyIO.test_input_file_path("grdecl", "model3_20_20_50.txt")
grdecl = parse_grdecl_file(pth)
g = mesh_from_grid_section(grdecl)
ix = collect(1:number_of_cells(g))
fig = Figure()
ax = Axis3(fig[1,1], zreversed = true, azimuth = 2.0)
plot_cell_data!(ax, g, ix, colormap = :seaborn_icefire_gradient)
fig
```

The parser has been tested on many complex models. Here is an example mesh parsed from the [OLYMPUS Optimization Benchmark Challenge](https://doi.org/10.1007/s10596-020-10003-4) where the parsed porosity is plotted together with the wells:

![image](assets/olympus_small.gif)

We can parse this mesh in the same manner as before:

```@example
using GeoEnergyIO, Jutul, GLMakie
pth = GeoEnergyIO.test_input_file_path("OLYMPUS_1", "OLYMPUS_GRID.GRDECL")
grdecl = parse_grdecl_file(pth)
g = mesh_from_grid_section(grdecl)
ix = collect(1:number_of_cells(g))
fig = Figure()
ax = Axis3(fig[1,1], zreversed = true, azimuth = 2.0)
plot_cell_data!(ax, g, ix, colormap = :seaborn_icefire_gradient)
fig
```

## Generation of corner-point meshes

Choose the input representation before choosing a gridder.

| Available data | Constructor | What determines the geometry |
| --- | --- | --- |
| Ordered horizons and fault traces | `cpgrid_from_horizons` | Pillar samples, optional displacement and fitted pillar lines |
| Cell-centred picks on opposite sides of faults | `cpgrid_from_faulted_surfaces` | Separate corner depths within each fault block |
| Repeated inclined beds between bounding surfaces | `cpgrid_from_beds` | Bed spacing, dip, drapes and scour surfaces |

Use one projected coordinate system and consistent length units. On a grid
of `nx × ny` columns, pillar samples have size `(nx+1, ny+1)` and cell-centred
samples have size `(nx, ny)`. A missing pick and a real pinch-out have
different implications for connectivity. Keep those masks separate.

### A structural model with erosion, faults and facies

Choose increasing X and Y pillar coordinates in a common projected coordinate
system. Depth increases downward. List the horizons in depositional order,
starting at the top. Each interval can have its own subdivision count.

```@example structural
using GeoEnergyIO, Jutul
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
grid = cpgrid_from_horizons(X,Y,horizons; faults, layer_width=[4,6],
    erosion=Horizon("Unconformity", 2010), facies=[1,2])
mesh = mesh_from_grid_section(grid; repair_zcorn=false)
facies = grid["FACIES"][mesh.cell_map]
extrema(facies)
```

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

### Checking a generated grid

Check the mesh that will enter the simulation. Disable automatic depth repair
during development so that an overlap cannot be silently changed. Reuse
the mesh and geometry if you have already built them.

```@example structural
geometry = Jutul.tpfv_geometry(mesh)
report = check_grid_quality(grid, mesh; geometry, thickness_tol=0.1)
(report.ok, report.volume_range, length(report.thin_cells))
```

Start with `report.bad_cells`. These are logical `CartesianIndex(i,j,k)`
values, so you can inspect `grid["LAYERNUM"][idx]` and the corresponding
horizons even after inactive cells have been removed. Face indices refer
to the processed mesh. For instance, to find both cells next to an internal
face with a bad right-hand normal:

```@example structural
[(f, Jutul.cell_ijk(mesh,l), Jutul.cell_ijk(mesh,r))
 for f in report.bad_right_normals for (l,r) in (mesh.faces.neighbors[f],)]
```

The report reuses Jutul's volume, face area and normal checks. It also checks
the other side of internal faces and the depth ordering of surviving cells.
A successful check cannot establish that a geological interpretation is
correct. Review the following even when `report.ok` is true.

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
on Jutul versions providing `threaded_loop`. Start Julia with multiple threads.
The default is `:serial`. User-supplied depth transforms must be thread-safe
for parallel generation. Coordinate arrays and depth matrices must remain
unchanged during construction.

### Intersecting fault surfaces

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

### From mapped traces to a grid

At junctions the mapper solves the normal drift constraints in least squares.
The relative singular-value cutoff `slope_rtol` controls when nearly parallel
constraints are treated as dependent. Inspect fitted slopes before applying
`max_drift`, which bounds horizontal displacement in grid spacings.

Use `map_fault_traces` to convert named line segments to column walls.
Segments may branch, terminate or cross. Add two components to each vertex
for lateral drift per unit depth. The example leaves a missing measurement
on the shallow side and masks the uppermost cell of one column.

```julia
X, Y = 0:50:300, 0:50:200
lines = Dict("Main" => [((150.,0.,0.2,0.), (150.,200.,0.2,0.))],
             "Branch" => [((150.,100.), (300.,150.))])
network = map_fault_traces(X, Y, lines)
roof = [i <= 3 ? 1000.0 : 1030.0 for i in 1:6, j in 1:4]
roof[3,2] = NaN
roof = fill_fault_blocks(roof, trues(6,4), network.edges; iterations=8)
active = trues(6,4,10)
active[2,2,1] = false
grid = cpgrid_from_faulted_surfaces(X,Y,roof,roof .+ 50,network.edges;
    slopes=network.slopes, layers=10, active)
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

### Interpreted faults and erosion

Use `screen_fault_traces` before snapping to filter named traces against
polygon rings and a measured depth surface. For example, with two sets
of rings and a callable depth surface:

```julia
selected, report = screen_fault_traces(lines;
    polygon_sets=(top_rings, base_rings), radius=50,
    surface=depth, offset=75, min_contrast=25, min_length=250, min_support=0.5)
network = map_fault_traces(X, Y, selected)
```

A segment midpoint must lie inside or within 50 horizontal units of a
ring in each set. The surface must differ by at least 25 depth units
between samples taken 75 horizontal units to either side of the trace.
These thresholds are illustrative. Regional dip can contribute to
contrast. Inspect `report` for the fraction of each trace that passed.
The filter keeps or rejects whole names to preserve connected tips.

To truncate layers against an unconformity, pass a cell-centred depth
matrix as `erosion` to `cpgrid_from_faulted_surfaces`. If the measured
roof already includes truncation, estimate a depositional roof first:

```julia
roof, cut = restore_erosion(top, base, unconformity, network.edges;
    restoration_band=30)
grid = cpgrid_from_faulted_surfaces(X, Y, roof, base, network.edges;
    slopes=network.slopes, layers=12, erosion=cut, merge_wedges=true)
```

This assumes that thinning within 30 depth units of the unconformity
represents lost section. Thickness is extrapolated within connected
fault blocks. A zero band disables extrapolation. The default retains
partial wedges. Wedge merging never transfers thickness across a masked layer. Set `merge_wedges=true` to combine upper remnants with
the next layer that exceeds `thickness_tol` at all four corners. This
preserves the cut and base but changes local connectivity.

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

### Cross-bedded deposits

```@example structural
limits = [Horizon("Roof",0), Horizon("Scour",(x,y)->0.4+0.06sin(4x+y)),
          Horizon("Floor",0.9)]
sets = [BedSet(spacing=0.12, dip=15, azimuth=80, drape=0.18),
        BedSet(spacing=0.16, dip=20, azimuth=260, facies=2,
               relief=(x,y)->0.05cos(4y-x))]
g = cpgrid_from_beds(0:0.05:2, 0:0.05:1, limits, sets; min_thickness=0.005)
m = mesh_from_grid_section(g; repair_zcorn=false)
extrema(g["BEDSET"][m.cell_map])
```

Each family is clipped to its bounding surfaces, so individual beds can
terminate against a scour. The optional drape is a fraction of the repeat
distance. The grid retains the set index in `BEDSET` and lithology in
`FACIES`. A PINCH record reconnects contacts across collapsed beds and
allows thin removals up to the specified thickness with a limited total gap.
Check cell volumes and the simulator's pore volume cutoff when using small
length scales.

### Example of mesh generation

Let us look at how the corner-point generator can be used in practice. A common concept of horizons, a more or less continious surface where the litography changes significantly. Typically these horizons would come from data, but for the purpose of this example we will generate some noisy surfaces with different averages and trends. One matrix for the top surface, one for the middle and one for the bottom of our domain.

```@example cpgrid_gen
using GeoEnergyIO, Jutul, GLMakie
nx = ny = 25
Lx = 1000.0
Ly = 800.0
xrng = range(0.0, Lx, nx)
yrng = range(0.0, Ly, ny)
depths = [
    5 .*rand(nx, ny),
    5 .*rand(nx, ny) .+ 30.0,
    5 .*rand(nx, ny) .+ 100.0 .- xrng/Lx*40.0
]
fig = Figure()
ax = Axis3(fig[1, 1], zreversed = true)
colors = Makie.wong_colors()
for (c, layer) in enumerate(depths)
    surface!(ax, xrng, yrng, layer, color = fill(colors[c], nx, ny), shading = NoShading)
end
fig

```

We generate a mesh based on these depth matrices for each horizon, creating two layers with three cells each, and turn the keyword `Dict` into a mesh:

```@example cpgrid_gen
grd = cpgrid_from_horizons(xrng, yrng, depths, layer_width = 3)
mesh = mesh_from_grid_section(grd)
fig, ax, plt = plot_cell_data(mesh, grd["LAYERNUM"][mesh.cell_map], colormap = :winter)
Jutul.plot_mesh_edges!(ax, mesh)
fig
```

Let us say that the data was at a different resolution than what we want for our simulation mesh. We can increase or decrease the resolution by a third keyword argument, which will use linear interpolation to add additional points:

```@example cpgrid_gen
grd = cpgrid_from_horizons(xrng, yrng, depths, (100, 100), layer_width = [20, 25])
mesh2 = mesh_from_grid_section(grd)
fig, ax, plt = plot_cell_data(mesh2, grd["LAYERNUM"][mesh2.cell_map], colormap = :winter)
Jutul.plot_mesh_edges!(ax, mesh2)
fig
```

We can also add various transforms to make the model complex. There are two types of supported transforms:

1. Vertical transforms, which can be multiple transforms that change the depths of corner points based on the cell centroid and original corner points. These are typically used to create faults.
2. Pillar transforms, which can alter the top and bottom points of the pillars that define the corner point mesh. A single transform is supported at the time.

We will now do the following:

1. Introduce two faults, one sloping and one with fixed throw.
2. Add a pillar transform that makes the mesh smaller for increasing depth.

```@example cpgrid_gen
fault1 = (x, y, z, x_c, y_c, i, j, k) -> ifelse(x_c/Lx + 0.25*y_c/Ly > 0.5, z + 50.0.*(y/Ly) + 15.0, z)
fault2 = (x, y, z, x_c, y_c, i, j, k) -> ifelse(y_c/Ly > 0.5, z + 25.0, z)
transforms = [fault1, fault2]
xy_transform = (x, y, i, j, zt, zb) -> (x, y, 0.9*x, 0.8*y)
grd = cpgrid_from_horizons(xrng, yrng, depths,
    layer_width = 3,
    transforms = transforms,
    xy_transform = xy_transform
)
mesh3 = mesh_from_grid_section(grd)
fig, ax, plt = plot_cell_data(mesh3, grd["LAYERNUM"][mesh3.cell_map], colormap = :winter)
ax.azimuth[] = 13.327
ax.elevation[] = 0.187
Jutul.plot_mesh_edges!(ax, mesh3)
fig
```

We can also make cells inactive by setting `NaN` values in the depths. Note that as each entry in `depths` corresponds to the intersection between two layers, we set `NaN` in the top and bottom depths to impact the two layers separately. For more fine grained control, the `"ACTNUM"` array is also present and can be altered before `mesh_from_grid_section` is called.

```@example cpgrid_gen
for i in 1:nx
    for j in 1:ny
        center_dist = sqrt((xrng[i] - 500)^2 + (yrng[j] - 400)^2)
        if center_dist > 400
            depths[1][i, j] = NaN
        end
        if center_dist > 500
            depths[3][i, j] = NaN
        end
    end
end
grd = cpgrid_from_horizons(xrng, yrng, depths, layer_width = [20, 25])
mesh4 = mesh_from_grid_section(grd)
fig, ax, plt = plot_cell_data(mesh4, grd["LAYERNUM"][mesh4.cell_map], colormap = :winter)
Jutul.plot_mesh_edges!(ax, mesh4)
fig
```

## Grid generation API

```@docs
cpgrid_from_horizons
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

## Utilities

```@docs
GeoEnergyIO.CornerPointGrid.get_corner_index
GeoEnergyIO.CornerPointGrid.cell_volume
get_data_file_cell_region
number_of_tables
```
