"""
    BedSet(; spacing, dip, azimuth, facies=1, drape=0, drape_facies=4, relief=0)

A family of foresets between two bounding horizons. Spacing is the vertical
repeat distance. Dip is in degrees below horizontal and azimuth is clockwise
from north (+Y). Optional drapes occupy the deepest fraction `drape` of each
repeat. Supply a depth perturbation `relief(x,y)` for curved foresets.
"""
struct BedSet{T}
    spacing::Float64
    dip::Float64
    azimuth::Float64
    facies::Int
    drape::Float64
    drape_facies::Int
    relief::T
    function BedSet(; spacing, dip, azimuth, facies=1, drape=0, drape_facies=4, relief=0)
        isfinite(spacing) && spacing > 0 || throw(ArgumentError("Spacing must be finite and positive"))
        0 <= dip < 90 && isfinite(azimuth) || throw(ArgumentError("Invalid foreset orientation"))
        0 <= drape < 1 || throw(ArgumentError("Drape must be a fraction in [0,1)"))
        facies > 0 && drape_facies > 0 || throw(ArgumentError("Facies codes must be positive"))
        new{typeof(relief)}(spacing,dip,azimuth,facies,drape,drape_facies,relief)
    end
end

"""
    cpgrid_from_beds(X, Y, bounds, sets; max_layers=1000, min_thickness=0,
        max_gap=max(1e-8,2min_thickness), kw...)

Clip dipping laminae to successive named bounding surfaces. Each interval
takes one `BedSet`. Zero-thickness intervals are inactive and PINCH connects
touching active beds. `max_gap` sets the maximum total PINCH gap in length units. Pass structural options such as `faults` and `erosion`
through to `cpgrid_from_horizons`. Use length units consistent with the
coordinates. The logical K count grows with relief divided by spacing.
"""
function cpgrid_from_beds(X,Y,bounds,sets; max_layers=1000, min_thickness=0,
        max_gap=max(1e-8,2min_thickness), kw...)
    check_grid_tolerances(; max_gap)
    length(bounds) == length(sets)+1 && !isempty(sets) ||
        throw(ArgumentError("Supply one bed set per bounding interval"))
    check_grid_axes(X,Y)
    top = sample_horizon(first(bounds),X,Y)
    surfaces = Horizon[Horizon(first(bounds).name,top)]
    codes = Int[]
    units = Int[]
    for (n,s) in enumerate(sets)
        bottom = max.(top,sample_horizon(bounds[n+1],X,Y))
        relief = sample_horizon(Horizon("relief",s.relief),X,Y)
        plane = [tand(s.dip)*((x-first(X))*sind(s.azimuth) +
            (y-first(Y))*cosd(s.azimuth)) for x in X, y in Y] .+ relief
        all(isfinite,top) && all(isfinite,bottom) && all(isfinite,plane) ||
            throw(ArgumentError("Bed sets need finite depths"))
        lo = minimum(top .- plane)
        hi = maximum(bottom .- plane)
        repeats = max(1,ceil(Int,(hi-lo)/s.spacing))
        repeats*(s.drape > 0 ? 2 : 1) + length(codes) <= max_layers ||
            throw(ArgumentError("Excessive logical layer count. Increase spacing or max_layers."))
        for r in 1:repeats
            if s.drape > 0
                contact = clamp.(plane .+ (lo+(r-s.drape)*s.spacing),top,bottom)
                push!(surfaces,Horizon("Set $n drape $r",contact))
                push!(codes,s.facies)
                push!(units,n)
            end
            if r == repeats
                push!(surfaces,Horizon(bounds[n+1].name,bottom))
            else
                contact = clamp.(plane .+ (lo+r*s.spacing),top,bottom)
                push!(surfaces,Horizon("Set $n bed $r",contact))
            end
            push!(codes,s.drape > 0 ? s.drape_facies : s.facies)
            push!(units,n)
        end
        top = bottom
    end
    grid = cpgrid_from_horizons(X,Y,surfaces; facies=codes, min_thickness, kw...)
    grid["BEDSET"] = units[grid["LAYERNUM"]]
    grid["PINCH"] = Any[Float64(min_thickness),"NOGAP",Float64(max_gap),"TOPBOT","TOP"]
    return grid
end
