# Structural grid examples

Each example runs on its own. If you're building your first grid, start
with the [Structural grids](@ref) tutorial.

```@contents
Pages = ["structural_examples.md"]
Depth = 2:2
```

## Compare fault dips at the same throw

Two faults can produce the same vertical offset while putting the fault
at different locations at depth. To see the difference, hold the trace
fixed at the top of the grid and lower the eastern block by 30 m in both
models. Change only the dip.

```@example dips
using GeoEnergyIO.CornerPointGrid
using Jutul, GLMakie

X, Y = 0:20:400, 0:20:120
beds = [Horizon("Top", 1000), Horizon("Contact", 1050), Horizon("Base", 1100)]
trace = [(200, 0), (200, 120)]

function fault_block(dip)
    fault = GridFault("Main", trace; dip, datum = 1000, displacement = 30)
    grid = cpgrid_from_horizons(X, Y, beds; faults = [fault], layer_width = 4)
    mesh = mesh_from_grid_section(grid)
    return mesh, grid["LAYERNUM"][mesh.cell_map]
end

fig = Figure(size = (900, 340))
for (i, dip) in enumerate((90, 55))
    mesh, layers = fault_block(dip)
    ax = Axis3(fig[1, i]; title = "Dip = $(dip)°", zreversed = true,
        aspect = (2, 0.6, 1), azimuth = -1.35, elevation = 0.22,
        protrusions = (18, 76, 54, 30), yticks = [0, 120],
        xlabel = "X (m)", ylabel = "Y (m)", zlabel = "Depth (m)")
    plot_cell_data!(ax, mesh, layers; colormap = [:steelblue, :goldenrod])
    Jutul.plot_mesh_edges!(ax, mesh)
end
fig
```

Look at the base of the gold layer. The vertical fault meets it at
X = 200 m. The 55° fault meets it farther east. Use `dip = -55` to
make the fault lean west while keeping the eastern block down.

## Build a branching fault network

A fault trace can carry measurements at several stations. Here the
main fault bends, and its throw increases from 30 to 42 m before
decreasing to 23 m. Give `GridFault` one dip and one displacement
per point, in the same order as the trace.

```@example network
using GeoEnergyIO.CornerPointGrid
using Jutul, GLMakie

main = GridFault("Main", [(650, 0), (820, 650), (930, 1200)];
    dip = [62, 68, 57],
    displacement = [30, 42, 23]
)
transfer = GridFault("Transfer", [(0, 450), (2000, 650)];
    dip = 77,
    displacement = 12
)
relay = GridFault("Relay", [(1150, 100), (1530, 1100)];
    dip = -72,
    displacement = -20,
    branch_from = "Transfer" => :positive
)
nothing # hide
```

The transfer fault crosses the whole model from west to east. The relay
starts at the transfer fault and runs north. That's the side selected by
`:positive` here. Change it to `:negative` to put the relay on the south side.

Build two layers with a gently folded top and erode them to a depth
of 2010 m. This example omits remnants with a mean thickness of 10 cm or less.

```@example network
roof(x, y) = 2000 + 28sin(x/310) + 12cos(y/270)
horizons = [
    Horizon("Roof", roof),
    Horizon("Marker", (x, y) -> roof(x, y) + 40),
    Horizon("Base", 2130)
]
grid = cpgrid_from_horizons(0:50:2000, 0:50:1200, horizons;
    faults = [main, transfer, relay],
    layer_width = [4, 6],
    erosion = Horizon("Unconformity", 2010),
    min_thickness = 0.1
)
mesh = mesh_from_grid_section(grid; repair_zcorn = false)
fig = Figure(size = (800, 450))
ax = Axis3(fig[1, 1]; zreversed = true, aspect = (2, 1.2, 0.65),
    azimuth = -1.1, elevation = 0.48,
    xlabel = "X (m)", ylabel = "Y (m)", zlabel = "Depth (m)")
plot_cell_data!(ax, mesh, grid["LAYERNUM"][mesh.cell_map];
    colormap = [:steelblue, :goldenrod])
Jutul.plot_mesh_edges!(ax, mesh)
fig
```

The patch of gold on top shows where erosion removed the entire upper
layer. To find the faces where cells touch across the relay, look up
the name you gave the fault. A tag lets you select these faces. It
doesn't seal the fault.

```@example network
faces = Jutul.get_mesh_entity_tag(mesh, Jutul.Faces(), :faults, :Relay)
length(faces)
```

## Fill a missing depth beside a fault

Suppose you have **one depth per column**. A survey places the top at
1000 m west of a fault and 1030 m east of it. One depth is missing right
next to the fault. Averaging all its neighbours would blur the 30 m step.

Map the trace to the grid first. Then `fill_fault_blocks` can use only
neighbours on the same side. The mask marks the area where the surface
should exist. Here it includes all six by four columns.

```@example picks
using GeoEnergyIO.CornerPointGrid
using Jutul, GLMakie

X, Y = 0:50:300, 0:50:200
traces = Dict("Main" => [((150, 0), (150, 200))])
network = map_fault_traces(X, Y, traces)
picks = [i <= 3 ? 1000.0 : 1030.0 for i in 1:6, j in 1:4]
picks[3, 2] = NaN
top = fill_fault_blocks(picks, trues(6, 4), network.edges)
top[3, 2]
```

The estimated depth is 1000 m. The grey square in the survey now matches
the rest of the western block.

```@example picks
fig = Figure(size = (840, 300))
for (i, data) in enumerate((picks, top))
    ax = Axis(fig[1, i]; title = ("Survey picks", "Filled roof")[i],
        xlabel = "X (m)", ylabel = "Y (m)", aspect = DataAspect())
    heatmap!(ax, X, Y, data; colormap = :viridis, nan_color = :lightgray)
    vlines!(ax, 150; color = :tomato, linewidth = 3)
end
Colorbar(fig[1, 3]; limits = (1000, 1030), colormap = :viridis, label = "Depth (m)")
fig
```

Use the same fault edges when building the grid. The measured depths
already include the offset. Set the base 50 m below the top and divide
the rock into ten layers.

```@example picks
base = top .+ 50
grid = cpgrid_from_faulted_surfaces(X, Y, top, base, network.edges; layers = 10)
mesh = mesh_from_grid_section(grid)
number_of_cells(mesh)
```

## Distinguish thinning from erosion

A survey shows 50 m of rock at the edges of a valley and only 20 m
at its centre. Did each bed grow thinner, or did erosion remove the
upper beds? Both interpretations can match the same top and base.

```@example valley
using GeoEnergyIO.CornerPointGrid
using Jutul, GLMakie

X, Y = 0:10:600, 0:10:40
centres = 5:10:595
base = fill(1050.0, 60, 4)
cut = [980 + 50exp(-((x - 300)/100)^2) for x in centres, j in 1:4]
top = max.(1000.0, cut)
edges = Dict()  # No faults in this section

thinning = cpgrid_from_faulted_surfaces(X, Y, top, base, edges; layers = 10)
nothing # hide
```

For the second interpretation, estimate the original roof from thicknesses
away from the valley. Here we assume that thinning within 10 m of the
erosion surface is due to erosion. Subdivide the restored interval and
apply the cut.

```@example valley
original = restore_erosion(top, base, cut, edges; restoration_band = 10)
erosion = cpgrid_from_faulted_surfaces(X, Y, original.roof, base, edges;
    layers = 10,
    erosion = original.cut
)

fig = Figure(size = (820, 500))
for (i, grid) in enumerate((thinning, erosion))
    mesh = mesh_from_grid_section(grid)
    beds = [Jutul.cell_ijk(mesh, c)[3] for c in 1:number_of_cells(mesh)]
    ax = Axis3(fig[i, 1]; title = ("Thinning", "Erosion")[i],
        aspect = (4, 0.2, 1), azimuth = -π/2, elevation = 0.02,
        protrusions = (30, 85, 54, 34),
        zreversed = true, zlabel = "Depth (m)", zlabeloffset = 62,
        xlabel = "X (m)", xlabeloffset = 32)
    hideydecorations!(ax)
    plot_cell_data!(ax, mesh, beds; colormap = Reverse(:viridis), shading = NoShading)
end
fig
```

Each colour follows one bed. Trace the yellow bed from the left edge
into the valley. In the first model all
ten beds continue through the centre. In the second, the lower beds keep
their thickness and the upper beds end at the cut.

## Model cross-bedding and thin drapes

At outcrop scale, use a `BedSet` for each family of inclined beds.
Here two sets dip in opposite directions and meet at a curved erosion
surface called a scour. The upper beds repeat every 12 cm. A thin
drape occupies the bottom 18% of each repeat.

```@example bedding
using GeoEnergyIO.CornerPointGrid
using Jutul, GLMakie

bounds = [
    Horizon("Roof", 0),
    Horizon("Scour", (x, y) -> 0.4 + 0.06sin(4x + y)),
    Horizon("Floor", 0.9)
]
upper = BedSet(spacing = 0.12, dip = 15, azimuth = 80,
    facies = 1, drape = 0.18, drape_facies = 3)
lower = BedSet(spacing = 0.16, dip = 20, azimuth = 260,
    facies = 2, relief = (x, y) -> 0.05cos(4y - x))
grid = cpgrid_from_beds(0:0.05:2, 0:0.05:1, bounds, [upper, lower];
    min_thickness = 0.005)
mesh = mesh_from_grid_section(grid)

fig = Figure(size = (820, 400))
ax = Axis3(fig[1, 1]; zreversed = true, aspect = (2, 1, 0.9),
    azimuth = -1.28, elevation = 0.25,
    xlabel = "X (m)", ylabel = "Y (m)", zlabel = "Depth (m)")
plot_cell_data!(ax, mesh, grid["FACIES"][mesh.cell_map];
    colormap = [:goldenrod, :steelblue, :maroon])
Jutul.plot_mesh_edges!(ax, mesh; linewidth = 0.25)
fig
```

The maroon drapes end where the gold beds meet the blue set. Try
`drape = 0` to remove them, or reduce `spacing` to fit more beds into
the same interval.
