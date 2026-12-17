"""
    Horizon(name, surface)
    Horizon(name, X, Y, depths)

Named depth surface. Supply a matrix indexed by pillar (i,j), a constant or
a function of (x,y). Nonfinite samples mark gaps in adjacent intervals.
With independent X,Y axes, sample bilinearly inside the source footprint
and mask pillars outside it.
"""
struct Horizon{T}
    name::String
    surface::T
    Horizon(name, surface::T) where T = new{T}(String(name), surface)
end

function Horizon(name, X, Y, depths::AbstractMatrix)
    check_grid_axes(X,Y)
    surface = get_2d_interpolator(collect(Float64,X), collect(Float64,Y), depths; cap_endpoints=false)
    return Horizon(name, surface)
end

"""
    GridFault(name, trace; displacement=0, mode=:offset, along=:auto, tips=:extend,
              dip=nothing, datum=nothing, pillar=nothing, branch_from=nothing)

Trace of (x,y) points, strictly monotone along one axis. For `along=:y`,
columns east of the trace move by the signed displacement (positive down).
For `:x`, columns north of it move. Supply a scalar or one value per vertex.
The automatic choice prefers the longer monotone axis.

Use `mode=:tag` for already displaced surfaces or `:ignore` to disable.
`tips=:extend` continues the endpoint coordinates and throws to the boundary.
`:taper` reduces displacement linearly to zero at both tips from the midpoint
and limits face tags to the trace span. Without dip, faults snap to column interfaces.

Supply a signed dip in degrees from horizontal to fit a whole pillar line to
the trace at depth `datum` (default mid-depth). Positive dip slopes toward
increasing X for `:y`, increasing Y for `:x`. A fitted vertical fault has
dip 90. Optionally select the interior pillar index (one-based). Intersecting
faults must use opposite axes. The supporting surface extends beyond tapered
tips, even where the throw has vanished.

Use one dip per trace vertex for variation along strike. Horizontal movement
per unit depth is interpolated between stations. To end a splay at a fitted
parent fault, set `branch_from="Main"=>:positive` or `:negative`. Positive
selects the increasing-index side of the parent. The two faults must use
opposite axes. The support pillars continue across the junction, but the
branch throw and tags stop there.
"""
struct GridFault
    name::String
    trace::Vector{NTuple{2,Float64}}
    displacement::Vector{Float64}
    mode::Symbol
    along::Symbol
    tips::Symbol
    dip::Union{Nothing,Float64,Vector{Float64}}
    datum::Union{Nothing,Float64}
    pillar::Union{Nothing,Int}
    branch_from::Union{Nothing,Pair{String,Symbol}}

    function GridFault(name, trace; displacement = 0, mode = :offset, along = :auto,
            tips = :extend, dip = nothing, datum = nothing, pillar = nothing, branch_from = nothing)
        if isnothing(dip)
            isnothing(datum) && isnothing(pillar) && isnothing(branch_from) || throw(ArgumentError("Set dip to fit a pillar line"))
        else
            if dip isa Real
                dip = Float64(dip)
            else
                dip = collect(Float64,dip)
                length(dip) == length(trace) || throw(ArgumentError("Need one dip per trace vertex"))
            end
            all(d -> 0 < abs(d) <= 90, dip) || throw(ArgumentError("Dip magnitude must be in (0,90] degrees"))
            if !isnothing(branch_from)
                branch_from isa Pair && last(branch_from) in (:positive,:negative) ||
                    throw(ArgumentError("Expected parent name => :positive or :negative"))
                branch_from = String(first(branch_from)) => last(branch_from)
            end
            isnothing(datum) || isfinite(datum) || throw(ArgumentError("Invalid fault datum"))
            isnothing(pillar) || pillar isa Integer || throw(ArgumentError("Expected an integer pillar index"))
        end
        mode in (:offset, :tag, :ignore) || throw(ArgumentError("Unknown fault mode $mode"))
        tips in (:extend, :taper) || throw(ArgumentError("Unknown tip treatment $tips"))
        points = NTuple{2,Float64}[Tuple(p) for p in trace]
        n = length(points)
        n >= 2 && all(p -> all(isfinite, p), points) || throw(ArgumentError("Need two or more finite trace points"))
        offsets = displacement isa Real ? fill(Float64(displacement), n) : Float64[displacement...]
        length(offsets) == n && all(isfinite, offsets) || throw(ArgumentError("Need one finite displacement per vertex"))
        function monotone(d)
            steps = diff(getindex.(points, d))
            return all(>(0), steps) || all(<(0), steps)
        end
        if along == :auto
            dx, dy = abs.(points[end] .- points[1])
            along = monotone(1) && (dx >= dy || !monotone(2)) ? :x : :y
        end
        d = along == :x ? 1 : along == :y ? 2 : throw(ArgumentError("Expected :x, :y or :auto"))
        monotone(d) || throw(ArgumentError("Trace must be strictly monotone along $along"))
        if points[1][d] > points[end][d]
            reverse!(points)
            reverse!(offsets)
            dip isa Vector && reverse!(dip)
        end
        new(String(name), points, offsets, mode, along, tips, dip, datum, pillar, branch_from)
    end
end

function sample_horizon(h, X, Y)
    s = h.surface
    if s isa BilinearInterpolant
        inside(x,y) = first(s.X) <= x <= last(s.X) && first(s.Y) <= y <= last(s.Y)
        return [inside(x,y) ? s(x,y) : NaN for x in X, y in Y]
    end
    if s isa AbstractMatrix
        size(s) == (length(X), length(Y)) || throw(DimensionMismatch("Wrong pillar dimensions for $(h.name)"))
        return s
    end
    return [s isa Real ? s : s(x,y) for x in X, y in Y]
end

# Build once per fault per grid. A GUI may have edited trace values since
# the last build. Only the supporting plane extrapolates the end strikes.
function fault_profile(f)
    d = f.along == :x ? 1 : 2
    axis = getindex.(f.trace,d)
    across = getindex.(f.trace,3-d)
    position = get_1d_interpolator(axis,across; cap_endpoints=false, constant_dx=false)
    displacement = get_1d_interpolator(axis,f.displacement; constant_dx=false)
    dip = something(f.dip,90.0)
    slopes = dip isa Real ? fill(cotd(dip),length(axis)) : cotd.(dip)
    slope = get_1d_interpolator(axis,slopes; constant_dx=false)
    strike = diff(across)./diff(axis)
    return (; f,d,axis,position,displacement,slope,strike)
end

function fault_throw(profile,t)
    dz = profile.displacement(t)
    profile.f.tips == :extend && return dz
    lo,hi = first(profile.axis),last(profile.axis)
    return dz*max(0,2min(t-lo,hi-t)/(hi-lo))
end

function check_grid_tolerances(; kw...)
    for (name,value) in kw
        isfinite(value) && value >= 0 || throw(ArgumentError("$name must be finite and nonnegative"))
    end
end

# Classify at column centers but evaluate throw at pillars, keeping the
# geometry conforming between adjacent columns on the same fault block.
function apply_fault!(shift, specs, profile, X, Y, nz, fitted, span)
    (; f,d,axis,position) = profile
    nx, ny = length(X)-1, length(Y)-1
    side = falses(nx, ny)
    for j in 1:ny, i in 1:nx
        c = ((X[i]+X[i+1])/2, (Y[j]+Y[j+1])/2)
        side[i,j] = isnothing(fitted) ? c[3-d] > position(clamp(c[d],first(axis),last(axis))) : (i,j)[3-d] >= fitted
        in_span = (i,j)[d] in span
        if in_span && side[i,j] && f.mode == :offset
            for b in 0:1, a in 0:1
                t = d == 1 ? X[i+a] : Y[j+b]
                shift[2i-1+a,2j-1+b] += fault_throw(profile,t)
            end
        end
        in_span || continue
        for (di,dj,dir) in ((1,0,"X"), (0,1,"Y"))
            i > di && j > dj && side[i,j] != side[i-di,j-dj] || continue
            t = (di,dj)[d] == 1 ? (X[i],Y[j])[d] : c[d]
            f.tips == :taper && !(first(axis) <= t <= last(axis)) && continue
            push!(specs, ((i-di):(i-di), (j-dj):(j-dj), 1:nz, dir))
        end
    end
end

"""
    cpgrid_from_horizons(X, Y, horizons::AbstractVector{<:Horizon};
        layer_width=1, faults=[], erosion=nothing, min_thickness=0, facies=nothing,
        intersection_tol=1e-8, determinant_tol=1e-10, max_iterations=24)

Sample named surfaces in depositional order from shallow to deep. Subdivide,
truncate from above at the optional erosion Horizon, then sum fault offsets.
Cells with mean corner thickness at or below `min_thickness` are masked
without moving neighbouring beds. The returned grid includes HORIZONS,
FAULTS and optionally FACIES. Fitted pillars use an absolute XY convergence
threshold `intersection_tol`, dimensionless minimum strike determinant
`determinant_tol` and an iteration limit `max_iterations`.
"""
function cpgrid_from_horizons(X, Y, horizons::AbstractVector{<:Horizon};
        layer_width = 1, faults = GridFault[], erosion = nothing, min_thickness = 0, facies = nothing,
        intersection_tol=1e-8, determinant_tol=1e-10, max_iterations::Int=24)
    check_grid_tolerances(; min_thickness,intersection_tol,determinant_tol)
    max_iterations > 0 || throw(ArgumentError("max_iterations must be positive"))
    names = [h.name for h in horizons]
    allunique(names) || throw(ArgumentError("Duplicate horizon name"))
    allunique([f.name for f in faults]) || throw(ArgumentError("Duplicate fault name"))
    depths = [sample_horizon(h, X, Y) for h in horizons]
    grid = cpgrid_from_horizons(X, Y, depths; layer_width)
    grid["HORIZONS"] = names
    nx, ny, nz = grid["cartDims"]
    shift = zeros(2nx,2ny)
    tags = Dict{String,Vector{Tuple{UnitRange{Int},UnitRange{Int},UnitRange{Int},String}}}()
    fitted = fault_pillar_indices(faults, X, Y)
    profiles = [fault_profile(f) for f in faults if f.mode != :ignore]
    for profile in profiles
        f = profile.f
        span = fault_span(f, faults, fitted, nx, ny)
        apply_fault!(shift, get!(valtype(tags), tags, f.name), profile, X, Y, nz, get(fitted,f.name,nothing), span)
    end
    all(isfinite, shift) || throw(ArgumentError("Nonfinite cumulative fault displacement"))
    grid["FAULTS"] = tags
    cut = erosion === nothing ? fill(-Inf,nx+1,ny+1) : sample_horizon(erosion, X, Y)
    erosion === nothing || all(isfinite, cut) || throw(ArgumentError("Erosion surface must be finite"))
    z = reshape(grid["ZCORN"], 2nx,2ny,2nz)
    active = grid["ACTNUM"]
    coord = reshape(grid["COORD"], 6,nx+1,ny+1)
    for j in 1:ny, i in 1:nx
        for b in 0:1, a in 0:1
            u, v = 2i-1+a, 2j-1+b
            for k in 1:2nz
                z[u,v,k] = max(z[u,v,k], cut[i+a,j+b]) + shift[u,v]
            end
            # Enclose both sides of every fault on each vertical pillar.
            coord[3,i+a,j+b] = min(coord[3,i+a,j+b], z[u,v,1])
            coord[6,i+a,j+b] = max(coord[6,i+a,j+b], z[u,v,end])
        end
        for k in 1:nz
            thickness = sum(z[u,v,2k] - z[u,v,2k-1] for u in 2i-1:2i, v in 2j-1:2j)/4
            active[i,j,k] &= thickness > min_thickness
        end
    end
    if !isempty(fitted)
        fit_fault_pillars!(coord, X, Y, profiles, fitted, extrema(z);
            intersection_tol,determinant_tol,max_iterations)
        grid["FAULT_PILLARS"] = fitted
    end
    isnothing(facies) || map_facies!(grid, facies)
    return grid
end

"""
    map_facies!(grid, source)
    map_facies!(grid, x_edges, y_edges, z_edges, codes; outside=nothing)

Assign positive integer codes from a logical IJK array, one code per
depositional interval, or a callback `(x,y,z,layer,i,j,k) -> code` evaluated
at the mean of the eight corners. Inactive cells receive zero.
Returns the grid. Use `grid["FACIES"][mesh.cell_map]` for mesh ordering.

For a separate rectilinear volume, pass voxel edges in increasing order.
The containing voxel supplies the code, with ties going to the higher index
and the final edge included. Outside centers require an explicit fallback code.
"""
function map_facies!(grid, source)
    dims = grid["cartDims"]
    layers = grid["LAYERNUM"]
    if source isa AbstractVector
        length(source) == maximum(layers) || throw(DimensionMismatch("Need one code per interval"))
    elseif source isa AbstractArray
        size(source) == dims || throw(DimensionMismatch("Expected facies dimensions $dims"))
    end
    codes = zeros(Int, dims)
    for c in CartesianIndices(codes)
        grid["ACTNUM"][c] || continue
        layer = layers[c]
        if source isa AbstractVector
            code = source[layer]
        elseif source isa AbstractArray
            code = source[c]
        else
            center = sum(cell_corners(grid, Tuple(c)))/8
            code = source(center..., layer, Tuple(c)...)
        end
        code isa Integer && code > 0 || throw(ArgumentError("Invalid facies code $code at $c"))
        codes[c] = code
    end
    grid["FACIES"] = codes
    return grid
end

function map_facies!(grid, X, Y, Z, codes::AbstractArray{<:Integer,3}; outside=nothing)
    check_grid_axes(X,Y,Z)
    size(codes) == (length(X)-1,length(Y)-1,length(Z)-1) ||
        throw(DimensionMismatch("Expected one more edge than voxels along each axis"))
    function voxel(axis, x)
        first(axis) <= x <= last(axis) || return 0
        return min(searchsortedlast(axis, x), length(axis)-1)
    end
    function lookup(x,y,z,layer,i,j,k)
        idx = (voxel(X,x), voxel(Y,y), voxel(Z,z))
        if 0 in idx
            isnothing(outside) && throw(ArgumentError("Cell ($i,$j,$k) outside facies volume"))
            return outside
        end
        return codes[idx...]
    end
    return map_facies!(grid, lookup)
end
