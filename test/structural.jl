using GeoEnergyIO, Jutul, Test
using GeoEnergyIO.CornerPointGrid

@testset "Corner-point grid exports" begin
    for name in (:mesh_from_grid_section, :cpgrid_from_horizons)
        @test name in names(GeoEnergyIO)
        @test getfield(GeoEnergyIO, name) === getfield(GeoEnergyIO.CornerPointGrid, name)
    end
    for name in (:Horizon, :GridFault, :BedSet, :cpgrid_from_beds, :cpgrid_from_faulted_surfaces,
                 :map_fault_traces, :screen_fault_traces, :map_grid_structure, :fill_fault_blocks,
                 :restore_erosion, :map_facies!, :check_grid_quality)
        @test name in names(GeoEnergyIO.CornerPointGrid)
        @test name ∉ names(GeoEnergyIO)
    end
end

@testset "Nonuniform fault stations" begin
    xy = 0:10:100
    beds = [Horizon("Top",100), Horizon("Base",130)]
    for tips in (:extend,:taper)
        f = GridFault("F",[(40,80),(40,30),(40,10)]; displacement=[12,7,3],tips)
        g = cpgrid_from_horizons(xy,xy,beds; faults=[f])
        top = reshape(g["ZCORN"],20,20,2)[end,[1,5,7,11,17,20],1]
        expected = tips == :extend ? [3,5,7,9,12,12] : [0,5*2/7,7*4/7,9*6/7,0,0]
        @test top ≈ 100 .+ expected
    end
end

@testset "Structural grid generation" begin
    xy = 0:4
    stack = [Horizon("Top", 100), Horizon("Bed", (x,y) -> 110.0), Horizon("Base", fill(130,5,5))]
    faults = [
        GridFault("A", [(2,4),(2,0)], displacement = [6,2]),
        GridFault("B", [(0,2),(4,2)], displacement = -3),
        GridFault("C", [(1,0),(1,4)], mode = :tag, displacement = 100),
        GridFault("D", [(3,0),(3,4)], mode = :ignore)
    ]
    g = cpgrid_from_horizons(xy, xy, stack; faults, layer_width = [2,1],
        erosion = Horizon("Cut", (x,y) -> 107 - x), facies = [4,7])
    @test g["cartDims"] == (4,4,3)
    @test g["HORIZONS"] == ["Top","Bed","Base"]
    @test count(g["ACTNUM"]) == 40
    @test g["FACIES"][1,1,:] == [0,4,7]
    z = reshape(g["ZCORN"], 8,8,6)
    @test z[1,1,:] == [107,107,107,110,110,130]
    @test z[5,1,end] == 132
    @test z[5,8,end] == 133
    @test z[4,1,end] == 130
    @test all(diff(z, dims=3) .>= 0)
    @test !haskey(g["FAULTS"], "D")
    m = mesh_from_grid_section(g; repair_zcorn = false)
    @test number_of_cells(m) == count(g["ACTNUM"])
    for name in (:A,:B,:C)
        @test !isempty(Jutul.get_mesh_entity_tag(m, Jutul.Faces(), :faults, name))
    end
    map_facies!(g, (x,y,z,l,i,j,k) -> x > 2 && z > 110 ? 3 : 1)
    @test g["FACIES"][3,1,3] == 3
    @test g["FACIES"][2,1,3] == 1
    map_facies!(g, fill(8,4,4,3))
    @test all(==(8), g["FACIES"][m.cell_map])
    @test_throws DimensionMismatch map_facies!(g, [1])
    @test_throws ArgumentError map_facies!(g, [1,0])
    @test_throws ArgumentError GridFault("F", [(1,1),(1,1)])
    @test_throws ArgumentError cpgrid_from_horizons(xy, xy, stack; layer_width = 0)
    @test_throws ArgumentError cpgrid_from_horizons(xy, xy, [stack[1]])
    @test_throws ArgumentError cpgrid_from_horizons(xy, xy, stack; faults = [faults[1],faults[1]])
    f = GridFault("Finite", [(2,1),(2,3)], displacement=8, tips=:taper)
    t = cpgrid_from_horizons(xy, xy, stack; faults=[f])
    @test reshape(t["ZCORN"],8,8,4)[5,:,1] == [100,100,100,108,108,100,100,100]
    @test length(t["FAULTS"]["Finite"]) == 2
    depths = [fill(z,2,2) for z in (100,90,95,120)]
    p = cpgrid_from_horizons(0:1, 0:1, depths)
    @test vec(p["ACTNUM"]) == [false,false,true]
    @test depths[2][1] == 90
    @test minimum(p["ZCORN"]) == 100

    roof = Horizon("Survey", [0,2], [0,2], [10 14; 12 16])
    q = cpgrid_from_horizons(0:3, 0:2, [roof, Horizon("Datum",20)])
    @test count(q["ACTNUM"]) == 4
    @test reshape(q["ZCORN"],6,4,2)[2,2,1] == 13
    voxels = reshape([3,7],2,1,1)
    map_facies!(q, [0,1,2], [0,2], [0,20], voxels)
    @test q["FACIES"][:,1,1] == [3,7,0]
    @test_throws ArgumentError map_facies!(q, [0,1,2], [0,2], [0,10], voxels)
    map_facies!(q, [0,1,2], [0,2], [0,10], voxels; outside=6)
    @test q["FACIES"][:,1,1] == [6,6,0]
    gaps = [fill(z,2,2) for z in (-5.0,NaN,NaN,1.0,2.0)]
    q = cpgrid_from_horizons(0:1, 0:1, gaps)
    @test vec(q["ACTNUM"]) == [false,false,false,true]
    @test all(diff(reshape(q["ZCORN"],4,:),dims=2) .>= 0)
    thin = cpgrid_from_horizons(xy, xy, stack; erosion=Horizon("Cut",109.75), min_thickness=0.5)
    @test count(thin["ACTNUM"]) == 16
    @test_throws ArgumentError cpgrid_from_horizons(xy, xy, stack; min_thickness=-1)
end
