"""
    restore_erosion(top, base, unconformity, edges; restoration_band=0, iterations=40)

Estimate a depositional roof and erosion cut from preserved cell-centred
depths. A zero band only truncates where the unconformity is deeper than
the top. A positive band extrapolates thickness into the near-contact
zone from outside the band via `fill_fault_blocks`, tapering restoration
to zero at the outer edge. This is a modelling assumption. Missing
unconformity picks leave the roof unchanged. Pass `roof` as the top and
`erosion=cut` to `cpgrid_from_faulted_surfaces`.
"""
function restore_erosion(top,base,bcu,edges; restoration_band=0,iterations=40)
    size(top)==size(base)==size(bcu) || throw(DimensionMismatch("Expected matching depth matrices"))
    isfinite(restoration_band) && restoration_band>=0 || throw(ArgumentError("Invalid restoration band"))
    valid = isfinite.(base.-top) .& (base .> top)
    roof = Float64.(top)
    cut = Float64.(top)
    thin = valid .& isfinite.(bcu) .& (top.-bcu .< restoration_band)
    trend = fill_fault_blocks(ifelse.(thin .| .!isfinite.(bcu),NaN,base.-top),valid,edges;iterations)
    for i in findall(thin)
        cut[i] = max(top[i],bcu[i])
        if restoration_band>0 && isfinite(trend[i])
            weight = clamp(1-(top[i]-bcu[i])/restoration_band,0,1)
            roof[i] -= weight*max(0,trend[i]-(base[i]-top[i]))
        end
    end
    return (;roof,cut)
end

"""
    cpgrid_from_faulted_surfaces(X, Y, top, base, edges; layers=1,
        markers=[], slopes=Dict(), max_drift=0.2, active=nothing, erosion=nothing,
        merge_wedges=false, thickness_tol=0.0, thread_type=:serial)

Build a split top/base grid from cell-centred depth matrices and mapped
fault segments. Each named list in `edges` contains (i,j,:x) or (i,j,:y)
for the positive I or J wall of a column. At a pillar only adjacent columns
connected without crossing a fault contribute to the same corner depth.
Nonfinite or nonpositive intervals are masked. Throw comes from the data.

Optional `slopes[(i,j)] = (dx_dz,dy_dz)` specifies lateral motion of a
pillar with depth. Bound the motion from its mid-depth in units of the
shortest grid spacing with `max_drift`. A zero limit makes pillars vertical.

Pass intermediate cell-centred depth matrices in `markers`, shallowest
first. Set `layers` to a positive count per interval or a vector of counts.
All contacts use the same fault-separated corner averages. A missing or
crossed contact masks its entire column. LAYERNUM records interval numbers.
An optional Boolean `active` mask can exclude columns (nx,ny) or individual
layers (nx,ny,nz). Fully masked columns never contribute to corner depths.
Partial masks deactivate cells without moving contacts or closing gaps.

Supply a finite cell-centred depth matrix `erosion` to truncate the
depositional layers from above. The cut is averaged within each pillar
block, clipped to the interval, and applied to every contact. Fully
removed cells collapse and become inactive. Partial wedges retain volume.
Set `merge_wedges=true` to combine thin upper remnants with the first
layer thicker than `thickness_tol` at all four corners (or the last layer).
This preserves the cut and base, but can change local layer connectivity.
"""
function cpgrid_from_faulted_surfaces(X,Y,top,base,edges;
        layers=1, markers=(), slopes=Dict(), max_drift=0.2, active=nothing, erosion=nothing,
        merge_wedges=false, thickness_tol=0.0, thread_type=:serial)
    check_grid_axes(X,Y)
    nx,ny = length(X)-1,length(Y)-1
    contacts = [top,markers...,base]
    all(s -> size(s)==(nx,ny),contacts) || throw(DimensionMismatch("Expected cell-centred depth matrices"))
    widths = layers isa Integer ? fill(layers,length(contacts)-1) : collect(layers)
    length(widths)==length(contacts)-1 && all(n -> n isa Integer && n>0,widths) ||
        throw(ArgumentError("Supply a positive layer count for each interval"))
    nz = sum(widths)
    units = zeros(Int,nx,ny,nz)
    offsets = cumsum([0; widths])
    0 <= max_drift < 0.25 || throw(ArgumentError("Use a drift limit in [0,0.25)"))
    valid = isfinite.(top)
    if !isnothing(active)
        active isa AbstractArray{Bool} || throw(ArgumentError("Expected a Boolean activity mask"))
        size(active) in ((nx,ny),(nx,ny,nz)) || throw(DimensionMismatch("Expected column or cell mask"))
        valid .&= ndims(active)==2 ? active : dropdims(any(active;dims=3);dims=3)
    end
    for l in eachindex(widths)
        valid .&= isfinite.(contacts[l+1]) .& (contacts[l+1] .> contacts[l])
        units[:,:,offsets[l]+1:offsets[l+1]] .= l
    end
    if !isnothing(erosion)
        isfinite(thickness_tol) && thickness_tol>=0 || throw(ArgumentError("Invalid thickness tolerance"))
        size(erosion)==(nx,ny) || throw(DimensionMismatch("Expected one erosion depth per column"))
        all(isfinite,erosion[valid]) || throw(ArgumentError("Missing erosion depth inside grid"))
    end
    blocked = Set{Tuple{Int,Int,Symbol}}()
    tags = Dict{String,Vector{Tuple{UnitRange{Int},UnitRange{Int},UnitRange{Int},String}}}()
    for (name,segments) in edges
        for (i,j,d) in unique(segments)
            d in (:x,:y) || throw(ArgumentError("Expected :x or :y"))
            u,v = i+(d==:x),j+(d==:y)
            1 <= i <= u <= nx && 1 <= j <= v <= ny || throw(ArgumentError("Fault $name outside grid"))
            valid[i,j] && valid[u,v] || continue
            push!(blocked,(i,j,d))
            push!(get!(valtype(tags),tags,String(name)),(i:i,j:j,1:nz,d==:x ? "X" : "Y"))
        end
    end
    coord = zeros(6,nx+1,ny+1)
    z = zeros(2nx,2ny,2nz)
    limit = max_drift*min(minimum(diff(X)),minimum(diff(Y)))
    grid_rows(ny+1,thread_type) do j
        for i in 1:nx+1
            # Flood just the fan of up to four cells touching this pillar.
            fan = [(u,v) for u in max(1,i-1):min(i,nx) for v in max(1,j-1):min(j,ny) if valid[u,v]]
            lo,hi = Inf,-Inf
            while !isempty(fan)
                block = [pop!(fan)]
                for (u,v) in block
                    for k in reverse(eachindex(fan))
                        a,b = fan[k]
                        abs(u-a)+abs(v-b) == 1 || continue
                        (min(a,u),min(b,v),a==u ? :y : :x) in blocked && continue
                        push!(block,popat!(fan,k))
                    end
                end
                depths = [sum(s[u,v] for (u,v) in block)/length(block) for s in contacts]
                cut = isnothing(erosion) ? first(depths) :
                    clamp(sum(erosion[u,v] for (u,v) in block)/length(block),first(depths),last(depths))
                lo,hi = min(cut,lo),max(last(depths),hi)
                for l in eachindex(widths)
                    # Write each shared contact from a single value to avoid
                    # artificial gaps caused by rounding at layer boundaries.
                    levels = range(depths[l],depths[l+1];length=widths[l]+1)
                    for (u,v) in block, k in 1:widths[l]
                        a,b,c = i+u-1,j+v-1,2*(offsets[l]+k)
                        z[a,b,c-1] = max(cut,levels[k])
                        z[a,b,c] = max(cut,levels[k+1])
                    end
                end
            end
            isfinite(lo) || (lo = hi = 0.0)
            sx,sy = get(slopes,(i,j),(0.0,0.0))
            isfinite(sx) && isfinite(sy) || throw(ArgumentError("Invalid slope at ($i,$j)"))
            slope = hypot(sx,sy)
            scale = iszero(slope) ? 0.0 : min((hi-lo)/2,limit/slope)
            dx,dy = scale*sx,scale*sy
            coord[:,i,j] .= (X[i]-dx,Y[j]-dy,lo,X[i]+dx,Y[j]+dy,hi)
        end
    end
    actnum = repeat(valid,1,1,nz)
    isnothing(active) || (actnum .&= active)
    if !isnothing(erosion)
        for j in 1:ny, i in 1:nx
            valid[i,j] || continue
            I,J = 2i-1:2i,2j-1:2j
            for k in 1:nz
                # Never transfer thickness through an inactive layer.
                if merge_wedges && k<nz && actnum[i,j,k] && actnum[i,j,k+1] &&
                        any(z[a,b,2k]-z[a,b,2k-1]<=thickness_tol for a in I,b in J)
                    for a in I, b in J
                        z[a,b,2k] = z[a,b,2k+1] = z[a,b,2k-1]
                    end
                end
                any(z[a,b,2k]>z[a,b,2k-1] for a in I,b in J) && break
                actnum[i,j,k] = false
            end
        end
    end
    return Dict{String,Any}("cartDims"=>(nx,ny,nz), "COORD"=>vec(coord),
        "ZCORN"=>vec(z), "FAULTS"=>tags,"ACTNUM"=>actnum,
        "LAYERNUM"=>units)
end
