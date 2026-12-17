# Distance test against a closed ring. The last point need not repeat the first.
function in_fault_corridor(x,y,ring,radius)
    inside = false
    a = last(ring)
    for b in ring
        dx,dy = b[1]-a[1],b[2]-a[2]
        u,v = x-a[1],y-a[2]
        if (a[2]>y) != (b[2]>y) && u < dx*v/dy
            inside = !inside
        end
        if !iszero(dx) || !iszero(dy)
            t = clamp((u*dx+v*dy)/(dx*dx+dy*dy),0,1)
            (u-t*dx)^2+(v-t*dy)^2 <= radius^2 && return true
        end
        a = b
    end
    return inside
end

"""
    screen_fault_traces(segments; polygon_sets=(), radius=0, surface=nothing,
        offset=0, min_contrast=0, min_length=0, min_support=0.5)

Select whole named traces before snapping. Supply the segment dictionary
accepted by `map_fault_traces`. A segment midpoint must fall inside or
within `radius` of a polygon in **each** set (e.g. top and base rings).
Optionally require a depth contrast across the segment normal. The callable
`surface(x,y)` should return NaN outside coverage. Sample at ±offset from
the midpoint. Contrast includes regional dip and is not a throw estimate.
Return `selected` and a per-name `report` with total length and fraction
of length supported. Retain tips of accepted traces to avoid broken walls.
"""
function screen_fault_traces(segments; polygon_sets=(), radius=0, surface=nothing,
        offset=0, min_contrast=0, min_length=0, min_support=0.5)
    all(x -> isfinite(x) && x>=0,(radius,offset,min_contrast,min_length)) &&
        0 <= min_support <= 1 || throw(ArgumentError("Invalid trace thresholds"))
    min_contrast>0 && (isnothing(surface) || offset==0) &&
        throw(ArgumentError("Depth contrast needs a surface and positive offset"))
    for rings in polygon_sets, ring in rings
        length(ring)>=3 && all(p -> isfinite(p[1]) && isfinite(p[2]),ring) ||
            throw(ArgumentError("Expected finite polygon coordinates"))
    end
    selected = empty(segments)
    report = Dict{String,NamedTuple}()
    for (name,lines) in segments
        total = supported = 0.0
        for (p,q) in lines
            dx,dy = q[1]-p[1],q[2]-p[2]
            len = hypot(dx,dy)
            isfinite(len) || throw(ArgumentError("Invalid segment on $name"))
            iszero(len) && continue
            total += len
            x,y = p[1]+dx/2,p[2]+dy/2
            all(rings -> any(r -> in_fault_corridor(x,y,r,radius),rings),polygon_sets) || continue
            if min_contrast>0
                u,v = -offset*dy/len,offset*dx/len
                delta = surface(x+u,y+v)-surface(x-u,y-v)
                isfinite(delta) && abs(delta)>=min_contrast || continue
            end
            supported += len
        end
        support = iszero(total) ? 0.0 : supported/total
        keep = total>0 && total>=min_length && support>=min_support
        report[String(name)] = (;length=total,support,keep)
        keep && (selected[name] = lines)
    end
    return (;selected,report)
end

"""
    map_fault_traces(X, Y, segments; max_link=Inf, slope_rtol=1e-6)

Snap named line segments to connected column walls on possibly nonuniform
pillar axes. Supply a dictionary of name => collection of (p,q) pairs.
Vertices are (x,y) or (x,y,dx_dz,dy_dz). Use `zip(points, Iterators.drop(points,1))`
for a polyline. Separate segments allow branches and disconnected patches.
Skip links longer than max_link in horizontal units. Return named `edges`
and pillar `slopes` for `cpgrid_from_faulted_surfaces`. Only the component
normal to the trace is constrained. At junctions solve the normal constraints
in least squares, discarding singular values below `slope_rtol` times the largest.
"""
function map_fault_traces(X,Y,segments; max_link=Inf, slope_rtol=1e-6)
    check_grid_axes(X,Y)
    max_link >= 0 || throw(ArgumentError("Expected a nonnegative link distance"))
    0 <= slope_rtol < 1 || throw(ArgumentError("Expected slope_rtol in [0,1)"))
    cx,cy = cell_midpoints(X),cell_midpoints(Y)
    edges = Dict{String,Vector{Tuple{Int,Int,Symbol}}}()
    drift = Dict{Tuple{Int,Int},Vector{NTuple{3,Float64}}}()
    for (name,lines) in segments
        walls = Tuple{Int,Int,Symbol}[]
        for (p,q) in lines
            length(p)==length(q) && length(p) in (2,4) && all(isfinite,p) && all(isfinite,q) ||
                throw(ArgumentError("Invalid segment on $name"))
            x,y = p
            dx,dy = q[1]-x,q[2]-y
            len = hypot(dx,dy)
            0 < len <= max_link || continue
            normal = (-dy/len,dx/len)
            # Cross links between neighbouring cell centres. A half-open
            # convention makes shared vertices independent of line direction.
            for (a,b,da,db,A,B,dir) in ((x,y,dx,dy,cx,cy,:x),(y,x,dy,dx,cy,cx,:y))
                iszero(db) && continue
                lo,hi = minmax(b,dir==:x ? q[2] : q[1])
                for j in searchsortedfirst(B,lo):searchsortedfirst(B,hi)-1
                    w = (B[j]-b)/db
                    # At a centre hit, break ties as if the trace moved
                    # infinitesimally west, then south. This keeps diagonals
                    # connected instead of producing disconnected L shapes.
                    hit = a+w*da
                    i = dir==:y && da*db>0 ? searchsortedlast(A,hit) : searchsortedfirst(A,hit)-1
                    1 <= i < length(A) || continue
                    push!(walls,dir==:x ? (i,j,:x) : (j,i,:y))
                    length(p)==2 && continue
                    slope = sum(normal[k]*((1-w)*p[k+2]+w*q[k+2]) for k in 1:2)
                    for l in j:j+1
                        idx = dir==:x ? (i+1,l) : (l,i+1)
                        push!(get!(valtype(drift),drift,idx),(normal...,slope))
                    end
                end
            end
        end
        isempty(walls) || (edges[String(name)] = unique!(walls))
    end
    slopes = Dict(idx => solve_drift(rows,slope_rtol) for (idx,rows) in drift)
    return (;edges,slopes)
end

function solve_drift(rows,rtol)
    # Minimum-norm solution leaves unconstrained along-strike motion at zero.
    x,y,_ = first(rows)
    if all(r -> r[1]==x && r[2]==y, rows)
        return (x,y) .* (sum(last,rows)/length(rows))
    end
    A = [row[k] for row in rows, k in 1:2]
    dx,dy = pinv(A;rtol)*last.(rows)
    return (dx,dy)
end

cell_midpoints(axis) = [(axis[i]+axis[i+1])/2 for i in 1:length(axis)-1]

"""
    map_grid_structure(X, Y, grid; transform=tuple, fraction=0.5)

Project a source corner-point grid onto new pillar axes. Sample each source
pillar at a common fraction from its first to last COORD endpoint. Supply
`transform(x,y)` to express those coordinates in the target horizontal frame.
Each target cell centre takes its source column from the projected footprint
(two triangles per column, first active match on ties). Return `columns`
(linear source column indices, zero outside), `active` (source K mask),
and named `edges` and `slopes` mapped from lateral FAULTS. Tags are projected
in plan view across all layers. No horizon depths are transferred.
"""
function map_grid_structure(X,Y,grid; transform=tuple, fraction=0.5)
    check_grid_axes(X,Y)
    0 <= fraction <= 1 || throw(ArgumentError("Expected fraction in [0,1]"))
    nx,ny,nz = grid["cartDims"]
    coord = reshape(grid["COORD"],6,nx+1,ny+1)
    active = reshape(grid_activity(grid),nx*ny,nz)
    points = map(CartesianIndices((nx+1,ny+1))) do idx
        x,y,z,u,v,w = view(coord,:,idx)
        a,b = transform(x,y)
        c,d = transform(u,v)
        scale = z==w ? 0.0 : 1/(w-z)
        (a+fraction*(c-a),b+fraction*(d-b),(c-a)*scale,(d-b)*scale)
    end
    cx,cy = cell_midpoints(X),cell_midpoints(Y)
    columns = zeros(Int,length(cx),length(cy))
    span(axis,a,b,c) = searchsortedfirst(axis,min(a,b,c)):searchsortedlast(axis,max(a,b,c))
    function cover!(a,b,c,col)
        cross2(p,q,r,s) = p*s-q*r
        u,v = b[1]-a[1],b[2]-a[2]
        r,s = c[1]-a[1],c[2]-a[2]
        det = cross2(u,v,r,s)
        iszero(det) && return
        for j in span(cy,a[2],b[2],c[2]), i in span(cx,a[1],b[1],c[1])
            columns[i,j]==0 || continue
            x,y = cx[i]-a[1],cy[j]-a[2]
            l,m = cross2(x,y,r,s)/det,cross2(u,v,x,y)/det
            min(l,m,1-l-m) >= 0 && (columns[i,j] = col)
        end
    end
    for j in 1:ny, i in 1:nx
        col = i+nx*(j-1)
        any(view(active,col,:)) || continue
        a,b,c,d = points[i,j],points[i+1,j],points[i,j+1],points[i+1,j+1]
        cover!(a,b,d,col)
        cover!(a,d,c,col)
    end
    mask = falses(length(cx),length(cy),nz)
    for idx in CartesianIndices(columns)
        col = columns[idx]
        col==0 || (mask[idx,:] .= view(active,col,:))
    end
    segments = Dict{String,Vector{Tuple{NTuple{4,Float64},NTuple{4,Float64}}}}()
    for (name,specs) in get(grid,"FAULTS",Dict())
        lines = get!(valtype(segments),segments,String(name))
        for (I,J,K,dir) in specs, i in I, j in J
            any(view(active,i+nx*(j-1),K)) || continue
            axis,inc = fault_direction(dir)
            if axis==1
                u = i+(inc>0)
                push!(lines,(points[u,j],points[u,j+1]))
            elseif axis==2
                v = j+(inc>0)
                push!(lines,(points[i,v],points[i+1,v]))
            end
        end
        unique!(lines)
    end
    mapped = map_fault_traces(X,Y,segments)
    return (;columns,active=mask,mapped...)
end

"""
    fill_fault_blocks(picks, valid, edges; iterations=40, prior=NaN, prior_weight=0.0)

Fill missing (nonfinite) cell-centred measurements by averaging orthogonal
neighbours without crossing mapped walls or inactive columns. Each iteration
can reach one more cell. Finite measurements are fixed. Unreached blocks
stay NaN unless a finite background prior is supplied. Its weight is relative
to a single neighbour. Returns a new depth or property matrix.
"""
function fill_fault_blocks(picks::AbstractMatrix, valid::AbstractMatrix{Bool}, edges;
        iterations=40, prior=NaN, prior_weight=0.0)
    size(picks)==size(valid) || throw(DimensionMismatch("Expected one mask value per pick"))
    iterations isa Integer && iterations>=0 && isfinite(prior_weight) && prior_weight>=0 ||
        throw(ArgumentError("Invalid iteration count or prior weight"))
    isnan(prior) && iszero(prior_weight) || isfinite(prior) ||
        throw(ArgumentError("Supply a finite prior when using a prior weight"))
    accepted = valid .& isfinite.(picks)
    current = ifelse.(valid,ifelse.(accepted,Float64.(picks),Float64(prior)),NaN)
    next = similar(current)
    blocked = Set(edge for lines in values(edges) for edge in lines)
    links = [Int[] for _ in eachindex(valid)]
    idx = LinearIndices(valid)
    for p in CartesianIndices(valid)
        valid[p] || continue
        i,j = Tuple(p)
        for (dir,u,v) in ((:x,i+1,j),(:y,i,j+1))
            checkbounds(Bool,valid,u,v) && valid[u,v] || continue
            (i,j,dir) in blocked && continue
            a,b = idx[p],idx[u,v]
            push!(links[a],b)
            push!(links[b],a)
        end
    end
    for _ in 1:iterations
        for i in eachindex(current)
            if accepted[i] || isempty(links[i])
                next[i] = current[i]
            else
                total = iszero(prior_weight) ? 0.0 : prior_weight*prior
                weight = Float64(prior_weight)
                for k in links[i]
                    isfinite(current[k]) || continue
                    total += current[k]
                    weight += 1
                end
                next[i] = weight > 0 ? total/weight : NaN
            end
        end
        current,next = next,current
    end
    return current
end
