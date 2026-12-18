using GeoEnergyIO, Test, Jutul
using GeoEnergyIO.CornerPointGrid

@testset "Structural grid edge cases" begin
    x = 0:4
    hs = [Horizon("top",100), Horizon("base",120)]
    @testset "Tapered contacts retain tags" begin
        f = GridFault("F",[(2,.75),(2,3.25)]; displacement=10,tips=:taper)
        g = cpgrid_from_horizons(x,x,hs;faults=[f])
        z = reshape(g["ZCORN"],8,8,2)
        @test z[5,:,1]-z[4,:,1] ≈ [0,2,2,10,10,2,2,0]
        m = mesh_from_grid_section(g;repair_zcorn=false)
        tags = Jutul.get_mesh_entity_tag(m,Jutul.Faces(),:faults,:F)
        @test length(tags)==4
    end
    @testset "Survey sampling" begin
        a = fill(100.,5,5)
        a[4,4] = NaN
        direct = cpgrid_from_horizons(x,x,[Horizon("a",a),hs[2]])
        sampled = cpgrid_from_horizons(x,x,[Horizon("a",x,x,a),hs[2]])
        @test direct["ACTNUM"] == sampled["ACTNUM"]
        # Only the samples on the line at x=3 are missing.
        a[4,:] .= NaN
        @test count(cpgrid_from_horizons(x,0:0.5:4,[Horizon("a",x,x,a),hs[2]])["ACTNUM"]) == 16
        axis = 0:50:500
        fault = GridFault("F",[(250.,0.),(250.,500.)];dip=65)
        t,b = fill(3000.,11,11),fill(3100.,11,11)
        t[1,:] .= NaN
        build() = cpgrid_from_horizons(axis,axis,[Horizon("T",t),Horizon("B",b)];faults=[fault])
        @test count(build()["ACTNUM"])==90
        b[1,:] .= NaN
        @test count(build()["ACTNUM"])==90
    end
    @testset "Retain support when merging layers" begin
        function volume(mask,merge)
            g = cpgrid_from_faulted_surfaces(0:1,0:1,fill(0.,1,1),fill(10.,1,1),Dict();
                layers=2,erosion=fill(4.9,1,1),merge_wedges=merge,thickness_tol=.2,active=reshape(mask,1,1,2))
            return sum(GeoEnergyIO.CornerPointGrid.cell_volume(GeoEnergyIO.CornerPointGrid.cell_corners(g,k)) for k in 1:2 if g["ACTNUM"][k];init=0.)
        end
        for mask in ([false,true],[true,false])
            @test volume(mask,true) ≈ volume(mask,false)
        end
    end
    @testset "Mapping a deck" begin
        g = cpgrid_from_horizons(x,x,hs;faults=[GridFault("F",[(2,0),(2,4)])])
        expected = map_grid_structure(x,x,g).edges
        g["FAULTS"]["F"] = [(2:2,1:4,1:1,"I")]
        @test map_grid_structure(x,x,g).edges==expected
        g["FAULTS"]["F"] = [(1:4,3:3,1:1,"J-")]
        @test map_grid_structure(x,x,g).edges["F"] == [(i,2,:y) for i in 1:4]
        delete!(g,"LAYERNUM")
        @test all(==(1),map_facies!(g,ones(Int,4,4,1))["FACIES"])
        delete!(g,"ACTNUM")
        @test all(map_grid_structure(x,x,g).active)
    end
    @testset "Independent normal constraints at a crossing" begin
        a = ((2.,0.,.4,0.),(2.,4.,.4,0.))
        b = ((0.,2.,0.,.4),(4.,2.,0.,.4))
        s = map_fault_traces(x,x,Dict("a"=>[a],"b"=>[b])).slopes
        @test collect(s[3,3]) ≈ [.4,.4]
        @test_throws ArgumentError map_fault_traces(x,x,Dict();slope_rtol=-1)
    end
end

@testset "Corner-point diagnostics" begin
    xy = 0:2
    grid = cpgrid_from_horizons(xy,xy,[Horizon("t",10.),Horizon("b",16.)];layer_width=3)
    grid["ACTNUM"][1,1,2] = false
    grid["FAULTS"]["empty"] = Tuple{UnitRange{Int},UnitRange{Int},UnitRange{Int},String}[]
    mesh = mesh_from_grid_section(grid;repair_zcorn=false)
    geo = tpfv_geometry(mesh)
    report = check_grid_quality(grid,mesh;geometry=geo,thickness_tol=2)
    @test report.ok
    @test report.untagged_faults == ["empty"]
    @test length(report.thin_cells) == 11
    @test report.vertical_gaps == [(CartesianIndex(1,1,1),CartesianIndex(1,1,3))]
    @test isempty(report.overlaps)
    @test all(v -> isapprox(v,2),report.volume_range)
    @test_throws ArgumentError check_grid_quality(grid,mesh;thickness_tol=-1)
    # A face beyond the right centre passes a left-only orientation check.
    f = 1
    l,r = geo.neighbors[:,f]
    geo.face_centroids[:,f] .= geo.cell_centroids[:,r] .+ geo.normals[:,f]
    geo.boundary_areas[1] = 0
    geo.volumes[1] = NaN
    bad = check_grid_quality(grid,mesh;geometry=geo)
    @test !bad.ok && f in bad.bad_right_normals && !(f in bad.bad_normals)
    @test bad.bad_boundary_areas == [1]
    @test bad.bad_volumes == [CartesianIndex(1,1,1)]
    @test CartesianIndex(Jutul.cell_ijk(mesh,r)) in bad.bad_cells
    z = reshape(grid["ZCORN"],4,4,6)
    z[4,4,3] = 11
    z[4,4,4] = 10
    invalid = check_grid_quality(grid,mesh)
    @test !invalid.ok
    @test invalid.inverted_cells == [CartesianIndex(2,2,2)]
    @test invalid.overlaps == [(CartesianIndex(2,2,1),CartesianIndex(2,2,2))]
end

@testset "Threaded generation" begin
    x,y = 0:30,0:20
    t = [100.0+i+j for i in x,j in y]
    hs = [Horizon("A",t),Horizon("B",t.+10)]
    a = t[1:end-1,1:end-1]
    network = Dict("F"=>[(12,j,:x) for j in y[2:end]])
    build(tt) = cpgrid_from_horizons(x,y,hs;layer_width=5,thread_type=tt)
    split_grid(tt) = cpgrid_from_faulted_surfaces(x,y,a,a.+20,network;
        markers=[a.+12],layers=[4,2],thread_type=tt,erosion=a.+4)
    if isdefined(Jutul,:threaded_loop)
        @test build(:serial)==build(:threads)
        @test split_grid(:serial)==split_grid(:threads)
    end
    overlap = (x,y,z,c,d,i,j,k)->z-9*(k-1)
    @test_throws ArgumentError cpgrid_from_horizons(x,y,[t,t.+20];layer_width=2,transforms=overlap)
end
