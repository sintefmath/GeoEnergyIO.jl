"""
    check_grid_quality(grid, mesh=mesh_from_grid_section(grid; repair_zcorn=false);
                       geometry=Jutul.tpfv_geometry(mesh), thickness_tol=0, ztol=0)

Inspect a corner-point grid without repairing it. Pass a previously processed
mesh and geometry to check the actual simulation topology without rebuilding.
Requires Jutul.MeshQualityControl and a grid that can be meshed.

The report uses logical Cartesian indices for cells and mesh indices for
faces. `bad_cells` identifies the affected side of a face. In addition
to Jutul's volume, area and normal checks, inspect the right neighbour of
each internal face, negative corner thickness and overlapping active layers.
`ztol` is the allowed vertical overlap or inversion in depth units.

`thin_cells` uses mean corner thickness. `vertical_gaps` lists consecutive
surviving cells in a column without a shared face. These can be deliberate
barriers. `untagged_faults` lists names without internal or boundary faces.
These three advisory fields do not determine `ok`.
"""
function check_grid_quality(grid, mesh=mesh_from_grid_section(grid; repair_zcorn=false);
        geometry=Jutul.tpfv_geometry(mesh), thickness_tol=0, ztol=0)
    check_grid_tolerances(; thickness_tol,ztol)
    isdefined(Jutul,:MeshQualityControl) || throw(ArgumentError("Update Jutul to use MeshQualityControl"))
    qc = Jutul.MeshQualityControl
    geo = geometry
    nx,ny,nz = Int.(Tuple(grid["cartDims"]))
    dims = (nx,ny,nz)
    logical = CartesianIndices(dims)
    length(mesh.cell_map)==length(geo.volumes) && Tuple(mesh.structure)==dims ||
        throw(DimensionMismatch("Mesh and geometry must match the grid"))
    cell(c) = logical[mesh.cell_map[c]]
    bad_volumes = cell.(qc.check_volumes(mesh,geo))
    bad_areas = qc.check_areas(mesh,geo)
    bad_boundary_areas = qc.check_areas(mesh,geo;boundary=true)
    bad_normals = qc.check_normals(mesh,geo)
    bad_boundary_normals = qc.check_normals(mesh,geo;boundary=true)
    # Jutul checks the left centre against the oriented face. Reversing the
    # arguments checks the other half-face without copying or negating normals.
    right = Int[]
    for f in axes(geo.neighbors,2)
        c = geo.neighbors[2,f]
        ok = qc.check_normal(SVector{3}(view(geo.face_centroids,:,f)),
                             SVector{3}(view(geo.cell_centroids,:,c)),
                             SVector{3}(view(geo.normals,:,f)))
        ok || push!(right,f)
    end
    bad_cells = copy(bad_volumes)
    for (side,faces) in ((1,bad_normals),(2,right)), f in union(faces,bad_areas)
        push!(bad_cells,cell(geo.neighbors[side,f]))
    end
    for f in union(bad_boundary_normals,bad_boundary_areas)
        push!(bad_cells,cell(geo.boundary_neighbors[f]))
    end

    z = reshape(grid["ZCORN"],2nx,2ny,2nz)
    thin_cells,inverted_cells,overlaps,vertical_gaps =
        check_columns!(bad_cells,mesh,z,dims,thickness_tol,ztol)
    sort!(unique!(bad_cells))
    untagged_faults = String[]
    for name in keys(get(grid,"FAULTS",Dict()))
        empty_tags = all((Faces(),BoundaryFaces())) do kind
            ids = get_mesh_entity_tag(mesh,kind,:faults,Symbol(name);throw=false)
            ismissing(ids) || isempty(ids)
        end
        empty_tags && push!(untagged_faults,String(name))
    end
    return (; ok=isempty(bad_cells), bad_cells, bad_volumes, bad_areas, bad_boundary_areas,
        bad_normals, bad_right_normals=right, bad_boundary_normals, inverted_cells,
        overlaps, thin_cells, vertical_gaps, untagged_faults=sort!(untagged_faults),
        volume_range=extrema(geo.volumes))
end

function share_face(mesh,c,other)
    return any(mesh.faces.cells_to_faces[c]) do f
        l,r = mesh.faces.neighbors[f]
        l==other || r==other
    end
end

function check_columns!(bad_cells,mesh,z,dims,thickness_tol,ztol)
    nx,ny,nz = dims
    logical = CartesianIndices(dims)
    cell(c) = logical[mesh.cell_map[c]]
    thin_cells = CartesianIndex{3}[]
    inverted_cells = CartesianIndex{3}[]
    overlaps = Tuple{CartesianIndex{3},CartesianIndex{3}}[]
    vertical_gaps = similar(overlaps)
    # Use surviving cells, including any PINCH or MINPV changes.
    indices = zeros(Int,nx,ny,nz)
    indices[mesh.cell_map] .= eachindex(mesh.cell_map)
    for j in 1:ny, i in 1:nx
        above = last_k = 0
        for k in 1:nz
            c = indices[i,j,k]
            c==0 && continue
            dz = 0.0
            inverted = overlap = false
            for b in 2j-1:2j, a in 2i-1:2i
                top = z[a,b,2k-1]
                h = z[a,b,2k]-top
                dz += h
                inverted |= !isfinite(h) || h < -ztol
                overlap |= above>0 && top < z[a,b,2last_k]-ztol
            end
            inverted && push!(inverted_cells,cell(c))
            dz/4 <= thickness_tol && push!(thin_cells,cell(c))
            if above>0
                pair = (cell(above),cell(c))
                if overlap
                    push!(overlaps,pair)
                    append!(bad_cells,pair)
                end
                share_face(mesh,c,above) || push!(vertical_gaps,pair)
            end
            above,last_k = c,k
        end
    end
    append!(bad_cells,inverted_cells)
    return thin_cells,inverted_cells,overlaps,vertical_gaps
end
