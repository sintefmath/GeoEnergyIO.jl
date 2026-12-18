# Structural grids

Where will sandstone be exposed if erosion cuts into the shale above it?
Build a small corner-point grid, cut away part of the shale and then move
one side of the model along a dipping fault. By the end you'll have a mesh
you can inspect and a rock type for each active cell.

!!! warning "Experimental API"
    The structural grid tools in `GeoEnergyIO.CornerPointGrid` may change.

Run the blocks in order in the same Julia session. The example uses
`GeoEnergyIO` to build the grid, `Jutul` to work with the mesh and
`GLMakie` to draw it. All distances are in metres and depth increases downwards.

```@example tutorial
using GeoEnergyIO.CornerPointGrid
using Jutul, GLMakie
```

## 1. Define the rock layers

Start with 40 m of shale over 60 m of sandstone. A *horizon* is a surface
that marks a boundary between layers. We need three horizons for these two
layers. List them from shallowest to deepest.

```@example tutorial
horizons = [
    Horizon("Top of shale", 1000),
    Horizon("Top of sandstone", 1040),
    Horizon("Base", 1100)
]
nothing # hide
```

Choose a 400 m by 160 m area and space the grid lines 20 m apart.
`X` runs east and `Y` runs north. The coordinates mark the edges of
the columns, so 21 points along X give 20 columns.

```@example tutorial
X = 0:20:400
Y = 0:20:160
nothing # hide
```

## 2. Make a grid and view the mesh

Use `layer_width` to choose how many cells to stack in each rock layer.
Four cells in the shale and six in the sandstone give 10 m thick cells
throughout. Assign a number to each rock type with `facies`. We'll use
1 for shale and 2 for sandstone.

```@example tutorial
grid = cpgrid_from_horizons(X, Y, horizons;
    layer_width = [4, 6],
    facies = [1, 2]
)
mesh = mesh_from_grid_section(grid)
number_of_cells(mesh)
```

You should get 20 × 8 × 10 = 1600 cells. The `grid` stores the description
of the layers. The `mesh` connects the active cells along shared faces.
Use `grid["FACIES"][mesh.cell_map]` to get the rock types
in the same order as the mesh cells.

We'll reuse this plotting function at each step. Look for the **blue shale**
above the **gold sandstone**.

```@example tutorial
function plot_rocks(grid, mesh)
    rock = grid["FACIES"][mesh.cell_map]
    fig = Figure(size = (780, 360))
    ax = Axis3(fig[1, 1]; aspect = (2.5, 1, 0.85),
        xticks = 0:80:400, zticks = [1000, 1040, 1070, 1100, 1130],
        azimuth = -1.25, elevation = 0.36,
        xlabel = "East (m)", ylabel = "North (m)", zlabel = "Depth (m)")
    zlims!(ax, 1135, 995)  # Depth increases downwards
    plot_cell_data!(ax, mesh, rock; colormap = [:steelblue, :goldenrod], colorrange = (1, 2))
    Jutul.plot_mesh_edges!(ax, mesh)
    return fig
end

plot_rocks(grid, mesh)
```

## 3. Cut through the shale

Replace the flat top with a sloping erosion surface. At the western edge
(`x = 0`), the cut reaches a depth of 1060 m. That's 20 m into the
sandstone. For every 4 m east, the cut becomes 1 m shallower.

A horizon can take a function of `(x, y)` in place of a constant depth.
Pass this one as `erosion` so that it cuts across the existing layers.

```@example tutorial
cut = Horizon("Erosion", (x, y) -> 1060 - x/4)
eroded = cpgrid_from_horizons(X, Y, horizons;
    layer_width = [4, 6],
    facies = [1, 2],
    erosion = cut
)
eroded_mesh = mesh_from_grid_section(eroded)
plot_rocks(eroded, eroded_mesh)
```

Follow the gold surface from the west until it meets the blue shale.
At **80 m east**, the cut reaches the top of the sandstone
(`1060 - 80/4 = 1040`). Farther east some shale survives. From 240 m
onward the full 40 m of shale remains.

Check how many cells the cut removed. A cell that loses only part of
its thickness still counts as one cell.

```@example tutorial
number_of_cells(mesh) - number_of_cells(eroded_mesh)
```

## 4. Move the eastern block down

Now add a north–south fault. The two points locate its trace at a depth
of 1000 m (`datum`). The fault dips 60° towards the east. A positive
`displacement` on this north–south trace lowers the eastern block by 30 m.

```@example tutorial
fault = GridFault("East", [(200, 0), (200, 160)];
    datum = 1000,
    dip = 60,
    displacement = 30
)
faulted = cpgrid_from_horizons(X, Y, horizons;
    layer_width = [4, 6],
    facies = [1, 2],
    erosion = cut,
    faults = [fault]
)
faulted_mesh = mesh_from_grid_section(faulted; repair_zcorn = false)
plot_rocks(faulted, faulted_mesh)
```

Trace the blue–gold contact across the fault. It drops from 1040 m to
1070 m. The erosion surface moves with it because this models erosion
followed by faulting.

## 5. Check the result

We turned off automatic depth repair in the last step so we can check
the grid as drawn. Ask for a list of cells with a mean thickness of
1 m or less and check that the mesh includes the fault.

```@example tutorial
report = check_grid_quality(faulted, faulted_mesh; thickness_tol = 1.0)
(; ok = report.ok, thin = length(report.thin_cells), untagged = report.untagged_faults)
```

With the original settings the geometry passes, no cells are flagged
as thin and the fault has tagged faces. If `ok` is false, start with
`report.bad_cells` to locate the affected cells. The thickness threshold
only flags cells for inspection. It leaves them in the mesh.

You can now use `faulted_mesh` and its rock types together. For example,
give the sandstone a porosity of 0.25 and the shale a porosity of 0.05.

```@example tutorial
rock = faulted["FACIES"][faulted_mesh.cell_map]
porosity = fill(0.05, number_of_cells(faulted_mesh))
porosity[rock .== 2] .= 0.25
count(==(0.25), porosity)
```

The 944 sandstone cells now have the higher porosity.

## Try a different fault

Change `dip` to `90` and rerun step 4. The fault becomes
vertical and the contact still drops by 30 m. Then set `displacement`
to `0` to see which feature controls the offset.

The [Structural grid examples](@ref) show how to work with measured depths,
branching faults or cross-bedded deposits. The [Structural grid API](@ref)
lists the available inputs and options.
