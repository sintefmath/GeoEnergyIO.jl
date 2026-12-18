"""
    GeoEnergyIO.CornerPointGrid

Import with `using GeoEnergyIO.CornerPointGrid` to generate structural grids.
The structural modelling API is experimental and may change. The existing
`mesh_from_grid_section` and matrix-based `cpgrid_from_horizons` interfaces
remain available directly from `GeoEnergyIO`.
"""
module CornerPointGrid
    import Jutul
    import Jutul: UnstructuredMesh, CartesianMesh
    import Jutul: Cells, Faces, BoundaryFaces
    import Jutul: number_of_cells, number_of_faces, number_of_boundary_faces
    import Jutul: cell_ijk
    import Jutul: set_mesh_entity_tag!, get_mesh_entity_tag
    import Jutul: mesh_entity_has_tag
    import Jutul: LinearInterpolant, get_1d_interpolator
    import Jutul: BilinearInterpolant, get_2d_interpolator
    import Jutul: extract_submesh
    import Jutul: cell_index
    import Jutul: jutul_message
    import StaticArrays: SVector
    import LinearAlgebra: cross, dot, norm, pinv
    import GeoEnergyIO.InputParser: parse_grdecl_file
    export mesh_from_grid_section, cpgrid_from_horizons
    export Horizon, GridFault, BedSet, cpgrid_from_beds, cpgrid_from_faulted_surfaces
    export map_fault_traces, screen_fault_traces, map_grid_structure, fill_fault_blocks
    export restore_erosion, map_facies!, check_grid_quality

    # Default ztol for determining if two z-coordinates are effectively the
    # same in a corner-point pillar.
    const DEFAULT_ZTOL = 0.0

    include("interface.jl")
    include("processing.jl")
    include("processing_utils.jl")
    include("faults.jl")
    include("nnc_and_aquifers.jl")
    include("utils.jl")
    include("pinch.jl")
    include("generation.jl")
    include("structural.jl")
    include("pillars.jl")
    include("split_surfaces.jl")
    include("trace_mapping.jl")
    include("quality.jl")
    include("bedding.jl")
end
