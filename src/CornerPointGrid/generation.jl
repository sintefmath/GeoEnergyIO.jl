"""
    cpgrid_from_horizons(X, Y, depths)
    cpgrid_from_horizons(X, Y, depths, (100, 100))
    cpgrid_from_horizons(X, Y, depths, sz = missing;
        layer_width = 1,
        transforms = (),
        thread_type = :serial,
        xy_transform = (x, y, i, j, z_t, z_b) -> (x, y, x, y)
    )

Create a CornerPointGrid from a set of horizons. The horizons are given as a set
of 2D arrays, where each array represents the depth of a horizon at each point
in the grid. The horizons must be the same size and will be used to create the
top and bottom of each cell in the grid. At least two horizons must be provided,
one for the top and one for the bottom of the grid, and additional horizons can
be provided. Depth increases downwards. At intersections earlier horizons take
precedence. Fully collapsed cells are inactive.

The grid will be created with the given `X` and `Y` coordinates which are
vectors/ranges of equal length to the number of rows and columns in the depths
arrays. The `sz` argument can be used to resample the grid to a different size
in the I/J directions. If `sz` is not provided, the grid will have the same size
as the horizons.

# Keyword arguments

- `layer_width`: Number of cells inside each layer. Can be a single integer or
  an array of integers with the same length as the number of horizons/depths
  minus one. Default is 1, i.e. that each layer has one cell in the vertical
  direction.
- `thread_type`: Process rows sequentially (`:serial`, the default) or in parallel
  (`:threads`). Parallel execution requires thread-safe transforms.
- `transforms`: A function or an array of functions that can be used to modify
  the depth of each cell. The function(s) should take the following arguments:
  `x`, `y`, `z`, `x_c`, `y_c`, `i`, `j`, `k`, where `x`, `y` and `z` are the
  coordinates of the point to be modified, `x_c` and `y_c` are the coordinates
  of the cell center that the point belongs to, `i` and `j` are the indices of
  the cell in the I/J directions, and `k` is the index of the cell in the K
  direction. The function(s) should return the new depth of the point.
- `xy_transform`: A function that can be used to modify the X and Y coordinates
  of each pillar. The function should take the following arguments: `x`, `y`,
  `i`, `j`, `z_t`, `z_b`, where `x` and `y` are the original X and Y coordinates
  of the line, `i` and `j` are the indices of the line in the I/J directions,
  and `z_t` and `z_b` are the top and bottom depths of the line. The function
  should return the new X and Y coordinates of the line.
"""
function cpgrid_from_horizons(X, Y, depths, sz = missing;
        layer_width = 1,
        transforms = (),
        thread_type = :serial,
        xy_transform = (x, y, i, j, z_t, z_b) -> (x, y, x, y)
    )
    if transforms isa Function
        transforms = (transforms,)
    end
    num_layers = length(depths)-1
    num_layers >= 1 || throw(ArgumentError("Provide at least two horizons"))
    if layer_width isa Integer
        nz_layer = fill(layer_width, num_layers)
    else
        length(layer_width) == num_layers || throw(ArgumentError("nz must have length $(length(depths)-1)"))
        nz_layer = layer_width
    end
    all(n -> n isa Integer && n > 0, nz_layer) || throw(ArgumentError("Layer widths must be positive integers"))
    nz = sum(nz_layer) + 1
    X = collect(Float64, X)
    Y = collect(Float64, Y)
    nx = length(X)
    ny = length(Y)

    check_grid_axes(X, Y)
    for (i, d) in enumerate(depths)
        size(d) == (nx, ny) || throw(ArgumentError("depths must have size ($nx, $ny), was $(size(d)) for depth #$i"))
    end
    if !ismissing(sz)
        length(sz) == 2 || throw(ArgumentError("sz must have length 2"))
        nx, ny = sz
        nx::Int
        ny::Int
        min(nx, ny) >= 2 || throw(ArgumentError("Need at least two pillars per axis"))
        X_new = range(first(X), last(X), length = nx)
        Y_new = range(first(Y), last(Y), length = ny)
        depths_new = [sample_survey(get_2d_interpolator(X,Y,d; cap_endpoints=false), X_new,Y_new) for d in depths]
        X = X_new
        Y = Y_new
        depths = depths_new
    end

    # Carry pinch-outs through the entire stack without modifying caller data.
    depths = [Matrix{Float64}(d) for d in depths]
    valid = [isfinite.(d) for d in depths]
    for p in eachindex(first(depths))
        # Fill gaps only for consistent inactive geometry. Keep the original
        # masks so both intervals bordering a missing pick stay inactive.
        first_valid = findfirst(d -> isfinite(d[p]), depths)
        previous = isnothing(first_valid) ? 0.0 : depths[first_valid][p]
        for d in depths
            if isfinite(d[p])
                previous = max(previous, d[p])
            end
            d[p] = previous
        end
    end
    coord = zeros(6, nx*ny)
    for i in 1:nx
        for j in 1:ny
            I = i + (j-1)*nx
            x_t = X[i]
            y_t = Y[j]
            z_t = depths[1][i, j]
            z_b = depths[end][i, j]
            x_t, y_t, x_b, y_b = xy_transform(x_t, y_t, i, j, z_t, z_b)
            all(isfinite, (x_t, y_t, x_b, y_b)) || throw(ArgumentError("Invalid pillar ($i, $j)"))
            coord[1, I] = x_t
            coord[2, I] = y_t
            coord[3, I] = z_t
            coord[4, I] = x_b
            coord[5, I] = y_b
            coord[6, I] = z_b
        end
    end
    zcorn = zeros((nx-1)*(ny-1)*(nz-1)*8)
    D = (nx-1, ny-1, nz-1)

    k_offset = 0
    actnum = fill(true, nx-1, ny-1, nz-1)
    layer_index = zeros(Int, nx-1, ny-1, nz-1)
    for layerNo in 1:num_layers
        top = depths[layerNo]
        bottom = depths[layerNo+1]
        num_vertical_cells_in_layer = nz_layer[layerNo]
        @. layer_index[:, :, (k_offset+1):(k_offset+num_vertical_cells_in_layer)] = layerNo
        mask = valid[layerNo] .& valid[layerNo+1]
        cpgrid_from_horizons_add_layer!(zcorn, actnum, X, Y, top, bottom, mask, D, k_offset, num_vertical_cells_in_layer, transforms, thread_type)
        k_offset += num_vertical_cells_in_layer
    end
    return Dict(
        "COORD" => vec(coord),
        "ZCORN" => zcorn,
        "LAYERNUM" => layer_index,
        "cartDims" => D,
        "ACTNUM" => actnum
    )
end

function check_grid_axes(axes...)
    for axis in axes
        length(axis) >= 2 && all(isfinite, axis) && all(>(0), diff(axis)) ||
            throw(ArgumentError("Each axis needs at least two strictly increasing finite coordinates"))
    end
end

# Avoid 0*NaN from adjacent missing picks on exact survey lines and nodes.
function sample_survey(s::BilinearInterpolant, X, Y)
    X == s.X && Y == s.Y && return s.F
    function sample(x,y)
        first(s.X) <= x <= last(s.X) && first(s.Y) <= y <= last(s.Y) || return NaN
        v = s(x,y)
        isfinite(v) && return v
        i,j = searchsortedfirst(s.X,x),searchsortedfirst(s.Y,y)
        if s.X[i] == x
            s.Y[j] == y && return s.F[i,j]
            return get_1d_interpolator(s.Y,view(s.F,i,:); cap_endpoints=false)(y)
        elseif s.Y[j] == y
            return get_1d_interpolator(s.X,view(s.F,:,j); cap_endpoints=false)(x)
        end
        return NaN
    end
    return [sample(x,y) for x in X, y in Y]
end

function grid_rows(f,n,thread_type)
    # Older Jutul releases support only serial construction here.
    thread_type === :serial && return foreach(f,1:n)
    isdefined(Jutul,:threaded_loop) || throw(ArgumentError("Threading requires Jutul.threaded_loop"))
    return Jutul.threaded_loop(f,n,thread_type)
end

function cpgrid_from_horizons_add_layer!(zcorn, actnum, X, Y, top, bottom, mask, D,
        k_offset, width, transforms, thread_type)
    z = reshape(zcorn,2D[1],2D[2],2D[3])
    grid_rows(D[2],thread_type) do j
        y_cell = (Y[j]+Y[j+1])/2
        for r in 1:width, i in 1:D[1]
            k = k_offset+r
            x_cell = (X[i]+X[i+1])/2
            valid, thick = true, false
            for b in 0:1, a in 0:1
                u,v = i+a,j+b
                t,d = top[u,v],bottom[u,v]
                dz = (d-t)/width
                lo = t+(r-1)*dz
                hi = r==width ? d : t+r*dz
                for transform in transforms
                    lo = transform(X[u],Y[v],lo,x_cell,y_cell,i,j,k)
                    hi = transform(X[u],Y[v],hi,x_cell,y_cell,i,j,k)
                end
                p,q = 2i-1+a,2j-1+b
                isfinite(lo) && isfinite(hi) && lo<=hi ||
                    throw(ArgumentError("Invalid transformed depths at cell ($i, $j, $k)"))
                if !isempty(transforms) && k>1 && lo < z[p,q,2k-2]
                    throw(ArgumentError("Overlapping transformed layers at cell ($i, $j, $k)"))
                end
                valid &= mask[u,v]
                thick |= hi>lo
                z[p,q,2k-1],z[p,q,2k] = lo,hi
            end
            actnum[i,j,k] = valid && thick
        end
    end
end
