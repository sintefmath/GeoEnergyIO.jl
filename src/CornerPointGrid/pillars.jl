# Each fitted trace owns one continuous I or J interface. This avoids
# tagging the artificial risers of a stair-stepped approximation.
function fault_pillar_indices(faults, X, Y)
    fitted = Dict{String,Int}()
    used = Set{Tuple{Symbol,Int}}()
    for f in faults
        (isnothing(f.dip) || f.mode == :ignore) && continue
        d = f.along == :y ? 1 : 2
        axis = (X,Y)[d]
        length(axis) >= 3 || throw(ArgumentError("No interior pillars for $(f.name)"))
        p = f.pillar
        if isnothing(p)
            center = sum(pt[d] for pt in f.trace)/length(f.trace)
            p = clamp(argmin(abs.(axis .- center)), 2, length(axis)-1)
        end
        1 < p < length(axis) || throw(ArgumentError("$(f.name) needs an interior pillar"))
        key = (f.along,p)
        key in used && throw(ArgumentError("$(f.name) shares a pillar line. Choose a different pillar index or refine the grid."))
        push!(used,key)
        fitted[f.name] = p
    end
    return fitted
end

function fault_span(f, faults, fitted, nx, ny)
    n = f.along == :x ? nx : ny
    isnothing(f.branch_from) && return 1:n
    name,side = f.branch_from
    haskey(fitted,name) || throw(ArgumentError("Missing fitted parent $name for $(f.name)"))
    parent = only(filter(p -> p.name == name, faults))
    parent.along != f.along || throw(ArgumentError("Branches must run across their parent axis"))
    isnothing(parent.branch_from) || throw(ArgumentError("A branch needs a through-going parent"))
    junction = fitted[name]
    return side == :positive ? (junction:n) : (1:junction-1)
end

# Linearize the local fault plane at an along-strike station. For a straight
# trace, x = a*y + b + c*z, where c accounts for oblique strike. The same
# construction with x and y exchanged represents a J interface.
function fault_plane(profile,t,mid)
    # At a knot use the outgoing segment for the strike derivative.
    k = clamp(searchsortedlast(profile.axis,t),1,length(profile.strike))
    a = profile.strike[k]
    c = profile.slope(t)*hypot(1.0,a)
    b = profile.position(t) - a*t + c*(mid-something(profile.f.datum,mid))
    return SVector(a,b,c)
end

function pillar_anchors(axis, profiles, fitted, along)
    pins = Dict(fitted[p.f.name] => p for p in profiles if
        p.f.along == along && haskey(fitted,p.f.name))
    indices = sort!([1; collect(keys(pins)); length(axis)])
    return map(eachindex(axis)) do i
        n = min(searchsortedlast(indices,i),length(indices)-1)
        l,r = indices[n],indices[n+1]
        w = (axis[i]-axis[l])/(axis[r]-axis[l])
        (left=get(pins,l,nothing), right=get(pins,r,nothing), x0=axis[l], x1=axis[r], w=w)
    end
end

function pillar_plane(pin,t,mid)
    l = isnothing(pin.left) ? SVector(0.0,Float64(pin.x0),0.0) : fault_plane(pin.left,t,mid)
    r = isnothing(pin.right) ? SVector(0.0,Float64(pin.x1),0.0) : fault_plane(pin.right,t,mid)
    return (1-pin.w)*l + pin.w*r
end

function pillar_intersection(px,py,x,y,mid; intersection_tol,determinant_tol,max_iterations)
    # Solve both the position and velocity of the shared pillar. Re-evaluate
    # piecewise-linear segments when an intersection moves across a knot.
    for _ in 1:max_iterations
        ax,bx,cx = pillar_plane(px,y,mid)
        ay,by,cy = pillar_plane(py,x,mid)
        det = 1-ax*ay
        det > determinant_tol || throw(ArgumentError("Incompatible strikes at ($x,$y). Check fault axes and trace ordering."))
        u,v = (bx+ax*by)/det, (by+ay*bx)/det
        if max(abs(u-x),abs(v-y)) <= intersection_tol
            return u,v,(cx+ax*cy)/det,(cy+ay*cx)/det
        end
        x,y = u,v
    end
    throw(ArgumentError("Ambiguous fault intersection near ($x,$y). Simplify the trace around the crossing."))
end

function fit_fault_pillars!(coord, X, Y, profiles, fitted, limits; kw...)
    top,base = limits
    top < base || throw(ArgumentError("Fitted faults require a nonempty depth range"))
    mid = (top+base)/2
    px = pillar_anchors(X,profiles,fitted,:y)
    py = pillar_anchors(Y,profiles,fitted,:x)
    for j in eachindex(Y), i in eachindex(X)
        x,y,dx,dy = pillar_intersection(px[i],py[j],X[i],Y[j],mid; kw...)
        coord[:,i,j] .= (x+dx*(top-mid), y+dy*(top-mid), top,
                        x+dx*(base-mid), y+dy*(base-mid), base)
    end
    check_pillar_order(coord)
end

# The signed area at each corner of a horizontal slice is quadratic in
# depth. Check its interior minimum too, since two good end planes alone
# do not exclude crossed pillars in between.
function check_pillar_order(coord)
    point(i,j,k) = SVector(coord[k+1,i,j],coord[k+2,i,j])
    det2(u,v) = u[1]*v[2]-u[2]*v[1]
    for j in 1:size(coord,3)-1, i in 1:size(coord,2)-1, a in 0:1, b in 0:1
        u = point(i+1,j+b,0)-point(i,j+b,0)
        v = point(i+a,j+1,0)-point(i+a,j,0)
        du = point(i+1,j+b,3)-point(i,j+b,3)-u
        dv = point(i+a,j+1,3)-point(i+a,j,3)-v
        A = det2(du,dv)
        B = det2(u,dv)+det2(du,v)
        area = min(det2(u,v),det2(u+du,v+dv))
        if A > 0 && -2A < B < 0
            area = min(area,det2(u,v)-B^2/(4A))
        end
        isfinite(area) && area > 0 && min(u[1],u[1]+du[1],v[2],v[2]+dv[2]) > 0 ||
            throw(ArgumentError("Folded pillar grid at ($i,$j). Increase fault spacing or dip, or reduce the depth span."))
    end
end
