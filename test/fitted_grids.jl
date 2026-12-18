using GeoEnergyIO, Test, Jutul
using GeoEnergyIO.CornerPointGrid
# Exercise the GRDECL reader and mesh processor together on generated grids.
function roundtrip_grid(path, grid)
    open(path, "w") do io
        println(io, "SPECGRID\n", join(grid["cartDims"], " "), " 1 F /")
        for key in ("COORD", "ZCORN", "ACTNUM", "PINCH")
            haskey(grid,key) || continue
            println(io, key)
            vals = key == "ACTNUM" ? Int.(grid[key]) : grid[key]
            for row in Iterators.partition(vec(vals), 8)
                println(io, join(row, " "))
            end
            println(io, "/")
        end
        println(io, "FAULTS")
        for (name, specs) in grid["FAULTS"], (i,j,k,d) in specs
            bounds = (first(i),last(i),first(j),last(j),first(k),last(k))
            println(io, "'$name' ", join(bounds," "), " '$d' /")
        end
        println(io, "/")
    end
    parsed = parse_grdecl_file(path)
    for key in ("COORD", "ZCORN", "ACTNUM")
        @test vec(parsed[key]) == vec(grid[key])
    end
    return parsed
end

@testset "Trace mapping, blocked fill and activity" begin
    X,Y = [0.,1.,3.,6.],0.:1.:2.
    line = ((1.,0.,0.2,0.3),(1.,2.,0.2,0.3))
    seg = Dict("A"=>[line,reverse(line)])
    m = map_fault_traces(X,Y,seg)
    @test m.edges["A"] == [(1,1,:x),(1,2,:x)]
    @test m.slopes[2,2] == (0.2,0.)
    @test isempty(map_fault_traces(X,Y,seg;max_link=1).edges)
    diag = ((0.,0.),(3.,3.))
    for d in (diag,reverse(diag))
        @test Set(map_fault_traces(0:3,0:3,Dict("D"=>[d])).edges["D"]) ==
            Set([(1,1,:y),(1,2,:x),(2,2,:y),(2,3,:x)])
    end
    z = fill(NaN,3,2)
    z[1,1] = 1.
    f = fill_fault_blocks(z,trues(3,2),m.edges)
    @test f[1,2] == 1 && all(isnan,f[2:3,:])
    @test isnan(z[1,2])
    z[3,2] = 10.
    @test fill_fault_blocks(z,trues(3,2),m.edges) == [1 1;10 10;10 10]
    @test_throws ArgumentError fill_fault_blocks(z,trues(3,2),m.edges;prior_weight=1)
    a = trues(3,2,2)
    a[2,1,1] = false
    a[3,2,:] .= false
    top = fill(100.,3,2)
    g = cpgrid_from_faulted_surfaces(X,Y,top,top.+10,m.edges;active=a,layers=2)
    @test g["ACTNUM"] == a
    @test number_of_cells(mesh_from_grid_section(g;repair_zcorn=false)) == 9
    g["FAULTS"]["A"] = [(2:2,1:2,1:2,"X-")]
    r = map_grid_structure(X,Y,g;transform=(x,y)->(x,2-y))
    @test r.columns == [4 1;5 2;0 3]
    @test r.active == reverse(a,dims=2)
    @test Set(r.edges["A"]) == Set(m.edges["A"])
    @test_throws ArgumentError map_grid_structure(X,Y,g;fraction=2)
    @test_throws DimensionMismatch cpgrid_from_faulted_surfaces(X,Y,top,top.+10,m.edges;active=a)
    g = cpgrid_from_faulted_surfaces(X,Y,top,top.+10,m.edges;active=a[:,:,1])
    @test g["ACTNUM"][:,:,1] == a[:,:,1]
end

@testset "Evidence for mapped traces and erosional truncation" begin
    ring = [(0.,0.),(2.,0.),(2.,2.),(0.,2.)]
    a = ((1.,0.),(1.,2.))
    b = ((3.,0.),(3.,2.))
    lines = Dict("A"=>[a],"B"=>[b],"C"=>[a,b])
    selected,report = screen_fault_traces(lines;polygon_sets=([ring],[ring]),
        surface=(x,y)->x<1 ? 100 : 110, offset=0.5, min_contrast=5, min_support=0.6)
    @test selected == Dict("A"=>[a])
    @test report["C"].support == 0.5
    @test screen_fault_traces(lines;polygon_sets=([ring],),radius=1).selected == lines
    @test isempty(screen_fault_traces(lines;min_length=5).selected)
    @test_throws ArgumentError screen_fault_traces(lines;min_contrast=1)
    @test_throws ArgumentError screen_fault_traces(lines;min_support=-1)
    top = reshape([100.,110.,110.],3,1)
    base = fill(120.,3,1)
    unconformity = reshape([60.,110.,112.],3,1)
    walls = Dict("A"=>[(2,1,:x)])
    roof,cut = restore_erosion(top,base,unconformity,walls;restoration_band=10)
    @test vec(roof) == [100.,100.,110.]
    @test vec(cut) == [100.,110.,112.]
    @test restore_erosion(top,base,unconformity,walls).roof == top
    @test_throws ArgumentError restore_erosion(top,base,unconformity,walls;restoration_band=-1)
    function eroded(z;kw...)
        cpgrid_from_faulted_surfaces(0:3,0:1,fill(100.,3,1),base,Dict();
            layers=4,erosion=reshape(z,3,1),kw...)
    end
    for merge_wedges in (false,true)
        grid = eroded([100.,110.,120.];merge_wedges)
        mesh = mesh_from_grid_section(grid;repair_zcorn=false)
        @test sum(tpfv_geometry(mesh).volumes) ≈ 30.
        @test count(grid["ACTNUM"]) == (merge_wedges ? 5 : 8)
        @test all(tpfv_geometry(mesh).volumes .> 0)
    end
    @test !any(eroded(fill(130.,3))["ACTNUM"])
    @test_throws ArgumentError eroded([100.,NaN,110.])
    @test_throws ArgumentError eroded(fill(100.,3);thickness_tol=-1)
end

@testset "Fitted fault networks" begin
    xy = 0:20:200
    beds = [Horizon("Cap",100),Horizon("Base",140)]
    f = GridFault("Main", [(70,0),(110,200)]; dip=60, datum=120, displacement=5, pillar=5)
    g = GridFault("Cross", [(0,120),(200,100)]; dip=-70, datum=120, displacement=-3, pillar=7)
    h = GridFault("East", [(150,200),(160,0)]; dip=-80, datum=120, mode=:tag)
    build(faults) = cpgrid_from_horizons(xy,xy,beds; faults,layer_width=4,facies=[2])
    @test_throws ArgumentError cpgrid_from_horizons(xy,xy,beds; intersection_tol=-1)
    @test_throws ArgumentError cpgrid_from_horizons(xy,xy,beds; faults=[f],determinant_tol=1)
    @test_throws ArgumentError cpgrid_from_horizons(xy,xy,beds; max_iterations=0)
    grid = build([f,g,h])
    @test grid["COORD"] ≈ build([h,g,f])["COORD"]
    @test grid["ZCORN"] == build([g,h,f])["ZCORN"]
    coord = reshape(grid["COORD"],6,11,11)
    @test grid["FAULT_PILLARS"]["Main"] == 5
    for j in 1:11, p in (0,3)
        x,y,z = coord[p+1:p+3,5,j]
        @test x ≈ 70+0.2y + hypot(1,0.2)*cotd(60)*(z-120)
    end
    for i in 1:11, p in (0,3)
        x,y,z = coord[p+1:p+3,i,7]
        @test y ≈ 120-0.1x - hypot(1,0.1)*cotd(70)*(z-120)
    end
    @test reshape(grid["ZCORN"],20,20,8)[8:9,12:13,1] == [100 97;105 102]
    mktempdir() do dir
        parsed = roundtrip_grid(joinpath(dir,"network.grdecl"),grid)
        m = mesh_from_grid_section(parsed;repair_zcorn=false)
        @test number_of_cells(m) == 400
        geo = Jutul.tpfv_geometry(m)
        @test minimum(geo.volumes) > 0
        for boundary in (true,false)
            @test isempty(Jutul.MeshQualityControl.check_normals(m,geo;boundary))
        end
        for name in (:Main,:Cross,:East)
            @test !isempty(Jutul.get_mesh_entity_tag(m,Jutul.Faces(),:faults,name))
        end
    end
    @test_throws ArgumentError GridFault("F",[(40,0),(40,200)];dip=0)
    @test_throws ArgumentError build([GridFault("F",[(40,0),(40,200)];dip=10)])
    @test_throws ArgumentError build([f,GridFault("F",[(80,0),(80,200)];dip=80,pillar=5)])
    @test_throws ArgumentError build([GridFault("F",[(40,0),(40,200)];dip=60,pillar=1)])
    separated = build([GridFault("Large",[(80,0),(80,200)];dip=80,displacement=60)])
    m = mesh_from_grid_section(separated;repair_zcorn=false)
    @test isempty(Jutul.get_mesh_entity_tag(m,Jutul.Faces(),:faults,:Large))
    walls = Jutul.get_mesh_entity_tag(m,Jutul.BoundaryFaces(),:faults,:Large)
    @test length(walls) == 80
    @test all(f -> Jutul.cell_ijk(m,m.boundary_faces.neighbors[f])[1] in (4,5),walls)
end

@testset "Splay junction and variable dip" begin
    xy = 0:10:100
    beds = [Horizon("Top",100),Horizon("Base",120)]
    parent = GridFault("Main",[(0,50),(100,50)];dip=-75, displacement=2)
    branch = GridFault("Splay",[(40,100),(40,50),(40,0)];dip=[80,65,50],
        displacement=4,branch_from="Main"=>:positive)
    make(fs) = cpgrid_from_horizons(xy,xy,beds;faults=fs)
    g = make([branch,parent])
    @test g["COORD"] ≈ make([parent,branch])["COORD"]
    @test length(g["FAULTS"]["Splay"]) == 5
    @test all(s -> only(s[2]) >= 6,g["FAULTS"]["Splay"])
    @test reshape(g["ZCORN"],20,20,2)[8:9,10:11,1] == [100 102;100 106]
    c = reshape(g["COORD"],6,11,11)
    for (j,d) in ((1,50),(6,65),(11,80))
        @test (c[4,5,j]-c[1,5,j])/(c[6,5,j]-c[3,5,j]) ≈ cotd(d)
    end
    @test c[5,5,6]-c[2,5,6] ≈ -26cotd(75)
    @test number_of_cells(mesh_from_grid_section(g;repair_zcorn=false)) == 100
    @test_throws ArgumentError make([branch])
    @test_throws ArgumentError make([branch,GridFault("Main",[(70,0),(70,100)];dip=70)])
    @test_throws ArgumentError GridFault("F",[(0,1),(2,1)];dip=[40])
    @test_throws ArgumentError GridFault("F",[(0,1),(2,1)];dip=[70,0])
end

@testset "Split survey surfaces" begin
    xy = 0:10:20
    roof = [100.0 100; 115 115]
    edges = Dict("Wall"=>[(1,1,:x),(1,2,:x)])
    g = cpgrid_from_faulted_surfaces(xy,xy,roof,roof.+20,edges;
        slopes=Dict((2,2)=>(0.05,0.0)),layers=2)
    z = reshape(g["ZCORN"],4,4,4)
    @test z[2,2,:] == [100,110,110,120]
    @test z[3,2,:] == [115,125,125,135]
    @test reshape(g["COORD"],6,3,3)[4,2,2] ≈ 10.875
    m = mesh_from_grid_section(g;repair_zcorn=false)
    @test number_of_cells(m) == 8
    @test !isempty(Jutul.get_mesh_entity_tag(m,Jutul.Faces(),:faults,:Wall))
    marker = [104.0 106; 126 128]
    multi = cpgrid_from_faulted_surfaces(xy,xy,roof,roof.+20,edges;
        markers=[marker],layers=[1,2])
    z3 = reshape(multi["ZCORN"],4,4,6)
    @test z3[2,2,:] == [100,105,105,112.5,112.5,120]
    @test z3[3,2,:] == [115,127,127,131,131,135]
    @test multi["LAYERNUM"][1,1,:] == [1,2,2]
    @test all(rec -> rec[3]==1:3,multi["FAULTS"]["Wall"])
    mesh = mesh_from_grid_section(multi;repair_zcorn=false)
    @test number_of_cells(mesh)==12
    @test sum(tpfv_geometry(mesh).volumes) ≈ 8000
    @test_throws ArgumentError cpgrid_from_faulted_surfaces(xy,xy,roof,roof.+20,edges;markers=[marker],layers=[1])
    @test_throws DimensionMismatch cpgrid_from_faulted_surfaces(xy,xy,roof,roof.+20,edges;markers=[zeros(2,1)])
    marker[1,1]=NaN
    marker[2,2]=145
    masked = cpgrid_from_faulted_surfaces(xy,xy,roof,roof.+20,edges;markers=[marker],layers=2)
    @test count(masked["ACTNUM"])==8
    @test all(isfinite,masked["ZCORN"])
    @test_throws ArgumentError cpgrid_from_faulted_surfaces(xy,xy,roof,roof.+20,Dict("F"=>[(2,1,:x)]))
    roof[1,1] = NaN
    h = cpgrid_from_faulted_surfaces(xy,xy,roof,roof.+20,edges)
    @test count(h["ACTNUM"]) == 3
    @test all(isfinite,h["ZCORN"])
end

@testset "Truncated foresets and drapes" begin
    x,y = 0:0.1:1,0:0.1:0.4
    bounds = [Horizon("Top",0),Horizon("Scour",(x,y)->0.3+0.05x),Horizon("Base",0.6)]
    sets = [BedSet(spacing=0.12,dip=20,azimuth=90,drape=0.2),
        BedSet(spacing=0.14,dip=18,azimuth=270,facies=2)]
    g = cpgrid_from_beds(x,y,bounds,sets)
    @test cpgrid_from_beds(x,y,bounds,sets; max_gap=0.02)["PINCH"][3] == 0.02
    @test_throws ArgumentError cpgrid_from_beds(x,y,bounds,sets; max_gap=-0.1)
    @test Set(g["FACIES"]) == Set([0,1,2,4])
    @test extrema(g["BEDSET"]) == (1,2)
    @test all(diff(reshape(g["ZCORN"],80,:),dims=2) .>= 0)
    @test_throws ArgumentError cpgrid_from_beds(x,y,bounds,sets;max_layers=2)
    @test_throws ArgumentError BedSet(spacing=0,dip=30,azimuth=40)
    @test_throws ArgumentError BedSet(spacing=1,dip=30,azimuth=40,drape=1)
    mktempdir() do dir
        p = roundtrip_grid(joinpath(dir,"beds.grdecl"),g)
        @test p["PINCH"] == g["PINCH"]
        m = mesh_from_grid_section(p;repair_zcorn=false)
        geo = Jutul.tpfv_geometry(m)
        @test number_of_cells(m) == count(g["ACTNUM"])
        @test sum(geo.volumes) ≈ 0.24
        @test minimum(geo.volumes) > 0
        @test minimum(geo.areas) > 0
        @test minimum(geo.boundary_areas) > 0
        # Every adjacent pair of surviving layers in a column must touch.
        pairs = Set(minmax(m.cell_map[a],m.cell_map[b]) for (a,b) in m.faces.neighbors)
        for i in 1:40
            cells = filter(c -> g["ACTNUM"][c], i:40:length(g["ACTNUM"]))
            @test all(pair -> pair in pairs,zip(cells,cells[2:end]))
        end
    end
end
