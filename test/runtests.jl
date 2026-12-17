using GeoEnergyIO
using Test

@testset "InputParser method ambiguities" begin
    @test isempty(Test.detect_ambiguities(GeoEnergyIO.InputParser))
end

include("pinch_keyword.jl")
include("tuning.jl")
include("corner_geometry.jl")
include("structural.jl")
include("fitted_grids.jl")
include("grid_quality.jl")
include("parser_records.jl")
include("injection_units.jl")
include("analytical_aquifers.jl")
include("group_controls.jl")
include("compositional_keywords.jl")

include("thermal.jl")
include("wsegvalv.jl")

import GeoEnergyIO: test_input_file_path
import Jutul: number_of_cells, number_of_boundary_faces, number_of_faces, convert_from_si
import Jutul.MeshQualityControl: check_normals, si_unit
@testset "GeoEnergyIO.jl" begin
    import GeoEnergyIO.InputParser: clean_include_path, parse_defaulted_line
    import GeoEnergyIO.InputParser: parse_defaulted_group_well

    function test_normals(g)
        ok_bnd = check_normals(g, print = false, boundary = true)
        @test length(ok_bnd) == 0
        ok_int = check_normals(g, print = false, boundary = false)
        @test length(ok_int) == 0
    end

    @testset "InputParser" begin
        @test clean_include_path("", " MYFILE") == "MYFILE"
        @test clean_include_path("/some/path", " MYFILE") == joinpath("/some/path", "MYFILE")
        @test clean_include_path("/some/path", " 'MYFILE'") == joinpath("/some/path", "MYFILE")
        @test clean_include_path("/some/path", " ./MYFILE") == joinpath("/some/path", "MYFILE")
        @test clean_include_path("/some/path", " './MYFILE'") == joinpath("/some/path", "MYFILE")
        @test clean_include_path("/some/path", " 'file.txt' /  (Some comment)") == joinpath("/some/path", "file.txt")
        @test clean_include_path("/some/path", " 'file.txt'/(Some comment)") == joinpath("/some/path", "file.txt")

        @test parse_defaulted_line("3.0 2* 7", [1.0, 2, 3, 4]) == [3.0, 2, 3, 7]
        @test parse_defaulted_line("2.0", [1.0, 2, 3, 4]) == [2.0, 2, 3, 4]
        @test parse_defaulted_line("5 *", [1, 2]) == [5, 2]
        @test parse_defaulted_line("5  2*", [1, 2, 3]) == [5, 2, 3]
        @test parse_defaulted_line("5, 2", [1, 2]) == [5, 2]
        @test parse_defaulted_line("5   HEI", [1, "Hallo"]) == [5, "HEI"]
        @test parse_defaulted_line("2*", [1, "Hallo"]) == [1, "Hallo"]

        @testset "well_parsing" begin
            wells = Dict("WELLA" => 3, "WELLB" => 4)
            d = ["WELLNAME", 1]
            f = IOBuffer("WELLA 5 /\n");
            @test only(parse_defaulted_group_well(f, d, wells)) == ["WELLA", 5]
            f = IOBuffer("WELLB /\n");
            @test only(parse_defaulted_group_well(f, d, wells)) == ["WELLB", 1]
            f = IOBuffer("WELL* 10 /\n")
            parsed = parse_defaulted_group_well(f, d, wells)
            @test length(parsed) == 2
            @test parsed[1] == ["WELLA", 10]
            @test parsed[2] == ["WELLB", 10]
            f = IOBuffer("'4WELL_A' 10 /\n")
            parsed = parse_defaulted_group_well(f, d, wells)
            @test only(parsed) == ["4WELL_A", 10]
        end
    end
    @testset "SPE1" begin
        spe1_pth = test_input_file_path("SPE1", "SPE1.DATA")
        spe1 = parse_data_file(spe1_pth)
        @testset "RUNSPEC" begin
            rs = spe1["RUNSPEC"]
            @test haskey(rs, "DISGAS")
            @test !haskey(rs, "VAPOIL")
            @test haskey(rs, "OIL")
            @test haskey(rs, "WATER")
            @test haskey(rs, "GAS")
        end
        @test spe1["PROPS"]["PVTW"][1] ≈ [2.7700032163168546e7, 1.038, 4.670215154912738e-10, 0.00031800000000000003, 0.0]
        g = mesh_from_grid_section(spe1)
        @test number_of_cells(g) == 300
        @test number_of_faces(g) == 740
        @test number_of_boundary_faces(g) == 320
        test_normals(g)
    end
    @testset "SPE9" begin
        spe9_pth = test_input_file_path("SPE9", "SPE9.DATA")
        spe9 = parse_data_file(spe9_pth)
        @testset "RUNSPEC" begin
            rs = spe9["RUNSPEC"]
            @test haskey(rs, "DISGAS")
            @test !haskey(rs, "VAPOIL")
            @test haskey(rs, "OIL")
            @test haskey(rs, "WATER")
            @test haskey(rs, "GAS")
            @test rs["TITLE"] == "SPE 9"
            @test rs["DIMENS"] == [24, 25, 15]
        end
        g = mesh_from_grid_section(spe9)
        @test number_of_cells(g) == 9000
        @test number_of_faces(g) == 25665
        @test number_of_boundary_faces(g) == 2670
        test_normals(g)
    end
    @testset "Basic GRDECL parsing" begin
        pth = test_input_file_path("grdecl", "1cell.txt")
        grdecl = parse_grdecl_file(pth)
        @test grdecl["SPECGRID"] == [1, 1, 1, 1, "F"]
        @test grdecl["cartDims"] == (1, 1, 1)
        @test grdecl["ZCORN"] == [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]
        @test sum(grdecl["COORD"]) == 12.0
        @test only(grdecl["ACTNUM"]) == true
    end

    grdecl_cases = [
        (name="1_1_node_pinch.txt", nf=2, nc=3, bnf=14)
        (name="2_1_node_pinch.txt", nf=2, nc=3, bnf=13)
        (name="3_1_node_pinch.txt", nf=2, nc=3, bnf=12)
        (name="model3_5_5_5.txt", nf=189, nc=70, bnf=131)
        (name="1_2_node_pinch.txt", nf=2, nc=3, bnf=14)
        (name="2_2_node_pinch.txt", nf=2, nc=3, bnf=13)
        (name="3_2_node_pinch.txt", nf=2, nc=3, bnf=12)
        (name="model3_abc.txt", nf=15, nc=10, bnf=38)
        (name="1_3_node_pinch.txt", nf=2, nc=3, bnf=14)
        (name="2_3_node_pinch.txt", nf=2, nc=3, bnf=14)
        (name="3_3_node_pinch.txt", nf=2, nc=3, bnf=12)
        (name="pinched_layers_5_5_5.txt", nf=134, nc=64, bnf=128)
        (name="1_4_node_pinch.txt", nf=2, nc=3, bnf=14)
        (name="2_4_node_pinch.txt", nf=2, nc=3, bnf=14)
        (name="3_4_node_pinch.txt", nf=2, nc=3, bnf=12)
        (name="raised_col_sloped.txt", nf=5, nc=4, bnf=18)
        (name="1cell.txt", nf=0, nc=1, bnf=6)
        (name="2_5_node_pinch.txt", nf=2, nc=3, bnf=13)
        (name="4_1_node_pinch.txt", nf=1, nc=2, bnf=10)
        (name="raised_col.txt", nf=5, nc=4, bnf=17)
        (name="1col.txt", nf=2, nc=3, bnf=14)
        (name="2_6_node_pinch.txt", nf=2, nc=3, bnf=13)
        (name="sloped.txt", nf=14, nc=8, bnf=28)
        (name="2col.txt", nf=7, nc=6, bnf=22)
        # Excludes 26 internal and 75 boundary overlaps reduced to lines.
        (name="model3_20_20_50.txt", nf=43065, nc=14675, bnf=4889)
    ]
    for (name, nf_ref, nc_ref, nbf_ref) in grdecl_cases
        @testset "$name" begin
            pth = test_input_file_path("grdecl", name)
            grdecl = parse_grdecl_file(pth)
            if name in ("4_1_node_pinch.txt", "model3_20_20_50.txt")
                # These reference counts include PINCH connections.
                grdecl["PINCH"] = [0.001, "GAP", Inf, "TOPBOT", "TOP"]
            end
            g = mesh_from_grid_section(grdecl)
            nc = number_of_cells(g)
            nf = number_of_faces(g)
            nbf = number_of_boundary_faces(g)
            @test nc == nc_ref
            @test nbf == nbf_ref
            @test nf == nf_ref
            for faces in (g.faces, g.boundary_faces)
                @test all(1:length(faces.neighbors)) do f
                    ns = faces.faces_to_nodes[f]
                    length(ns) >= 3 && allunique(ns)
                end
            end
        end
    end

    @testset "face orientation" begin
        name = "model3_5_5_5.txt"
        pth = test_input_file_path("grdecl", name)
        grdecl = parse_grdecl_file(pth)
        g = mesh_from_grid_section(grdecl)
        test_normals(g)
    end

    import GeoEnergyIO.CornerPointGrid: determine_cell_overlap_inside_line
    @testset "corner point pillar point overlap" begin
        for start in -10:25
            for increment in 1:25
                top = start
                mid = start + increment
                bottom = mid + increment
                far = bottom + increment
                # A_CONTAINS_B and B_CONTAINS_A
                # A B
                # | |   |
                # | | = |
                # | |   |
                @test determine_cell_overlap_inside_line(top, bottom, top, bottom) == (GeoEnergyIO.CornerPointGrid.AB_RANGES_MATCH, top:bottom, top:bottom, top:bottom)
                # AB_OVERLAP_A_FIRST and AB_OVERLAP_B_FIRST
                # A B
                #   |   x
                # | | = |
                # | |   x
                @test determine_cell_overlap_inside_line(mid, bottom, top, mid) == (GeoEnergyIO.CornerPointGrid.AB_OVERLAP_B_FIRST, mid:mid, mid:bottom, top:mid)
                # Reversed case.
                @test determine_cell_overlap_inside_line(top, mid, mid, bottom) == (GeoEnergyIO.CornerPointGrid.AB_OVERLAP_A_FIRST, mid:mid, top:mid, mid:bottom)
                # TOP_MATCHES_A_LONG and TOP_MATCHES_B_LONG
                # A B
                # | |   |
                # | | = |
                # |     x
                @test determine_cell_overlap_inside_line(top, bottom, top, mid) == (GeoEnergyIO.CornerPointGrid.TOP_MATCHES_A_LONG, top:mid, top:bottom, top:mid)
                # Reversed case.
                @test determine_cell_overlap_inside_line(top, mid, top, bottom) == (GeoEnergyIO.CornerPointGrid.TOP_MATCHES_B_LONG, top:mid, top:mid, top:bottom)
                # BOTTOM_MATCHES_A_LONG and BOTTOM_MATCHES_B_LONG
                # A B
                # | x   x
                # | | = |
                # | |   |
                @test determine_cell_overlap_inside_line(top, bottom, mid, bottom) == (GeoEnergyIO.CornerPointGrid.BOTTOM_MATCHES_A_LONG, mid:bottom, top:bottom, mid:bottom)
                # Reversed case.
                @test determine_cell_overlap_inside_line(mid, bottom, top, bottom) == (GeoEnergyIO.CornerPointGrid.BOTTOM_MATCHES_B_LONG, mid:bottom, mid:bottom, top:bottom)
                # DISTINCT_A_ABOVE and DISTINCT_B_ABOVE
                # A B
                # |     x
                # |     x
                #   | = x
                #   |   x
                @test determine_cell_overlap_inside_line(top, mid, bottom, far) == (GeoEnergyIO.CornerPointGrid.DISTINCT_A_ABOVE, 0:-1, top:mid, bottom:far)
                # Reversed case.
                @test determine_cell_overlap_inside_line(bottom, far, top, mid) == (GeoEnergyIO.CornerPointGrid.DISTINCT_B_ABOVE, 0:-1, bottom:far, top:mid)
            end
        end
    end
    @testset "defaults_for_unit" begin
        import GeoEnergyIO.InputParser: defaults_for_unit
        ft = convert_from_si(1.0, :feet)
        @test defaults_for_unit(:si, (:length, :volume), si = [1.0, 2.0]) ≈ [1.0, 2.0]
        @test defaults_for_unit(:field, (:length, :volume), si = [1.0, 2.0]) ≈ [ft, 2.0*ft^3]
        @test defaults_for_unit(:field, (:length, :volume), si = [1.0, 2.0], field = [200.0, 500.0]) ≈ [200.0, 500.0]
    end

    @testset "find_next_gap" begin
        for (interval, start, ref) in [
                ([1, 2, 3, 0, 0, 1], 1, (3, 5, false)),
                ([0, 0, 1, 2, 3, 0, 0, 1], 1, (5, 7, false)),
                ([0, 0, 1, 2, 3, 0, 0, 1], 4, (5, 7, false)),
                ([1, 0, 0], 1,  (3, 3, true)),
            ]
            v = GeoEnergyIO.CornerPointGrid.find_next_gap(interval, start)
            @test v == ref
            interval = interval[(ref[1]+1):ref[2]]
            @test all(iszero, interval)
        end
        ##
        @test GeoEnergyIO.CornerPointGrid.find_next_gap([1, 2, 3, 0, 0, 1], 1) == (3, 5, false)
        @test GeoEnergyIO.CornerPointGrid.find_next_gap([0, 0, 1, 2, 3, 0, 0, 1], 1) == (5, 7, false)
        @test GeoEnergyIO.CornerPointGrid.find_next_gap([0, 0, 1, 2, 3, 0, 0, 1], 4) == (5, 7, false)
        @test GeoEnergyIO.CornerPointGrid.find_next_gap([1, 0, 0], 1) == (3, 3, true)
    end

    @testset "corner point crossing nodes" begin
        import GeoEnergyIO.CornerPointGrid: find_crossing_node

        # Two bounded segments cross inside both segment extents.
        pt = find_crossing_node(
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.5, -1.0, 0.0],
            [0.5, 1.0, 0.0],
        )
        @test pt ≈ [0.5, 0.0, 0.0]

        # Tiny floating-point overshoot at an endpoint is accepted and snapped.
        pt = find_crossing_node(
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [-1e-12, -1.0, 0.0],
            [-1e-12, 1.0, 0.0],
        )
        @test pt ≈ [0.0, 0.0, 0.0]

        # Nearly parallel CPG face edges from a folded/pinched grid do not cross
        # within their segment extents. The old infinite-line formula produced
        # a node at z≈2.2e7 for this case.
        pt = find_crossing_node(
            [517.2413793103449, 827.5862068965517, 832.5650700477282],
            [517.2413793103449, 775.8620689655172, 843.7944466341665],
            [517.2413793103449, 827.5862068965517, 833.565070047728],
            [517.2413793103449, 775.8620689655172, 844.7944461223784],
        )
        @test pt === nothing
    end

    @testset "cpgrid_generation" begin
        nx = 10
        ny = 5
        l1 = 3
        l2 = 2
        xrng = range(0.0, 1.0, nx)
        yrng = range(0.0, 1.0, ny)
        depths = [
            zeros(nx, ny),
            zeros(nx, ny) .+ 5.0,
            zeros(nx, ny) .+ 10.0
        ]
        # Check base case
        gs = cpgrid_from_horizons(xrng, yrng, depths, layer_width = [l1, l2])
        m = mesh_from_grid_section(gs)
        @test number_of_cells(m) == (nx-1)*(ny-1)*(l1 + l2)
        # Check interpolation to finer mesh
        Nx = 30
        Ny = 40
        gs = cpgrid_from_horizons(xrng, yrng, depths, (Nx, Ny), layer_width = [l1, l2])
        m = mesh_from_grid_section(gs)
        @test number_of_cells(m) == (Nx-1)*(Ny-1)*(l1 + l2)
        # Check NaN in single layer
        depths[1][1, 1] = NaN
        gs = cpgrid_from_horizons(xrng, yrng, depths, layer_width = [l1, l2])
        m = mesh_from_grid_section(gs)
        @test number_of_cells(m) == (nx-1)*(ny-1)*(l1 + l2) - l1
        # Check NaN in multiple layers
        depths[2][1, 1] = NaN
        depths[3][1, 1] = NaN
        gs = cpgrid_from_horizons(xrng, yrng, depths, layer_width = [l1, l2])
        m = mesh_from_grid_section(gs)
        @test number_of_cells(m) == (nx-1)*(ny-1)*(l1 + l2) - l1 - l2
        check_normals(m)
    end
    @testset "cpgrid_diagonal_fault_crossing" begin
        # Diagonal fault with ZCORN throw creates parallel pillar segments
        # in find_crossing_node (issue #47). Previously crashed with error().
        nx = 21
        ny = 21
        xrng = range(0.0, 200.0, nx)
        yrng = range(0.0, 200.0, ny)
        depths = [fill(2000.0, nx, ny), fill(2025.0, nx, ny), fill(2050.0, nx, ny)]
        function diagonal_fault(x, y, z, x_c, y_c, i, j, k)
            on_hanging_wall = (x_c - 100.0) + (y_c - 100.0) > 0
            return on_hanging_wall ? z - 10.0 : z
        end
        gs = cpgrid_from_horizons(xrng, yrng, depths; transforms = [diagonal_fault])
        m = mesh_from_grid_section(gs)
        @test number_of_cells(m) == (nx - 1) * (ny - 1) * 2
        check_normals(m)
    end
    @testset "cpgrid crossing at a shared node" begin
        import GeoEnergyIO.CornerPointGrid: handle_crossing_node!
        # Two lines sharing their end node 3: they meet at that node, and no
        # new node is added. With these nearly parallel lines at UTM-size
        # coordinates the computed crossing misses node 3 by more than the
        # endpoint tolerance.
        p3 = [454527.562, 7.3193955e6, 2809.27]
        line_a = (points = ([454499.656, 7.3194625e6, 2758.564], p3), index = (1, 3))
        line_b = (points = ([454499.656, 7.3194625e6, 2758.570], p3), index = (2, 3))
        nodes = Vector{Vector{Float64}}()
        lookup = Dict()
        @test handle_crossing_node!(lookup, nodes, line_a, line_b) == 3
        @test isempty(nodes) && isempty(lookup)

        # Two columns whose thin layers (a few cm at one pillar) pinch out to a
        # single node at the other, on tilted pillars at UTM-size coordinates.
        # The layers' edges all meet at that node; previously each crossing
        # added a near-duplicate of it (with warnings), distorting the faces.
        function pinch_grid(tilt)
            dz = [0.006, 0.024, 0.01, 0.016, 0.064, 0.065]
            nx, ny, nz = 1, 2, length(dz) + 1
            coord = Float64[]
            for j in 0:ny, i in 0:nx
                x, y = 454499.656 + 28.0 * i, 7.3194625e6 - 67.0 * i + 70.0 * (j - 1)
                append!(coord, [x, y, 2700.0, x + tilt[1], y + tilt[2], 2900.0])
            end
            # layer interfaces on the first and the second pillar of each row
            d1 = 2758.564 .+ [0.0; cumsum(dz); 50.0]
            d2 = [fill(2809.27, nz); 2816.625]
            zcorn = [(ii == 0 ? d1 : d2)[k + t]
                     for k in 1:nz for t in 0:1 for j in 1:ny for jj in 0:1 for ii in 0:1]
            return Dict{String, Any}("cartDims" => [nx, ny, nz], "COORD" => coord,
                                     "ZCORN" => zcorn, "ACTNUM" => fill(true, nx, ny, nz))
        end
        function near_duplicate_nodes(m)
            p = sort(m.node_points)
            return count(i -> maximum(abs, p[i] - p[i - 1]) < 1e-6, 2:length(p))
        end
        m = @test_logs mesh_from_grid_section(pinch_grid((-7.3, 3.0)))
        vertical = mesh_from_grid_section(pinch_grid((0.0, 0.0)))
        @test number_of_cells(m) == 14
        @test near_duplicate_nodes(m) == 0
        @test length(m.node_points) == length(vertical.node_points)
    end

    @testset "cpgrid extra nodes on horizontal edges in order" begin
        import Jutul: tpfv_geometry, cell_ijk
        import LinearAlgebra: cross, norm
        # Two columns of planar layers tilted oppositely across the row (4 m
        # from front to back), with 1 m layers: each layer's edges at the shared
        # pillars cross several of the other column's, so the top and bottom
        # faces get several extra nodes per edge. They must run in order along
        # the edge, else the face outline doubles back and its area is wrong.
        nx, ny, nz = 2, 1, 6
        off = (((0.0, 4.0), (0.0, 4.0)), ((4.0, 0.0), (4.0, 0.0)))
        coord = Float64[]
        for j in 0:ny, i in 0:nx
            append!(coord, [100.0 * i, 100.0 * j, 0.0, 100.0 * i, 100.0 * j, 2000.0])
        end
        zcorn = [1000.0 + (k - 1 + t) + off[i][ii + 1][jj + 1]
                 for k in 1:nz for t in 0:1 for jj in 0:1 for i in 1:nx for ii in 0:1]
        g = Dict{String, Any}("cartDims" => [nx, ny, nz], "COORD" => coord,
                              "ZCORN" => zcorn, "ACTNUM" => fill(true, nx, ny, nz))
        m = mesh_from_grid_section(g)
        geo = tpfv_geometry(m)
        pts = m.node_points
        # A face's vector area: an outline doubling back along an edge cancels
        # out of it, but not out of the face's computed area
        function vector_area(nodes)
            p = pts[nodes]
            s = sum(cross(p[k], p[mod1(k + 1, length(p))]) for k in eachindex(p))
            return norm(s) / 2
        end
        horizontal = [f for (f, (l, r)) in enumerate(m.faces.neighbors)
                      if cell_ijk(m, l)[1:2] == cell_ijk(m, r)[1:2]]
        @test any(length(m.faces.faces_to_nodes[f]) >= 6 for f in horizontal)
        @test all(isapprox(geo.areas[f], vector_area(collect(m.faces.faces_to_nodes[f]));
                           rtol = 1e-6) for f in horizontal)
    end

    import Jutul: tpfv_geometry, get_mesh_entity_tag, BoundaryFaces
    @testset "boundary face directions next to inactive cells" begin
        # Every lateral boundary face must be tagged with the side of its cell
        # it lies on, also where the cell faces an inactive cell of an active
        # neighbouring column.
        function directions_consistent(m)
            geo = tpfv_geometry(m)
            ok = true
            for (dir, ax, sgn) in ((:left, 1, -1), (:right, 1, 1), (:lower, 2, -1), (:upper, 2, 1))
                faces = get_mesh_entity_tag(m, BoundaryFaces(), :direction, dir, throw = false)
                ismissing(faces) && continue
                for f in faces
                    c = m.boundary_faces.neighbors[f]
                    d = geo.boundary_centroids[ax, f] - geo.cell_centroids[ax, c]
                    ok = ok && sgn*d > 0
                end
            end
            return ok
        end
        # Cartesian 2x2x2 grid of unit cells, cell (1, 1, 1) inactive
        nx, ny, nz = 2, 2, 2
        coord = Float64[]
        for j in 0:ny, i in 0:nx
            append!(coord, [i, j, 0.0, i, j, 2.0])
        end
        zcorn = Float64[k - 1 + t for i in 1:2nx, j in 1:2ny, t in 0:1, k in 1:nz]
        actnum = trues(nx, ny, nz)
        actnum[1, 1, 1] = false
        grid = Dict("cartDims" => (nx, ny, nz), "COORD" => coord, "ZCORN" => vec(zcorn), "ACTNUM" => actnum)
        m = mesh_from_grid_section(grid)
        @test number_of_cells(m) == 7
        @test directions_consistent(m)
        check_normals(m)
        # Faulted grid with inactive cells inside active columns
        xrng = range(0.0, 200.0, 11)
        yrng = range(0.0, 200.0, 11)
        depths = [fill(2000.0, 11, 11), fill(2025.0, 11, 11), fill(2050.0, 11, 11)]
        fault(x, y, z, x_c, y_c, i, j, k) = x_c > 100.0 ? z - 10.0 : z
        gs = cpgrid_from_horizons(xrng, yrng, depths; transforms = [fault])
        act = reshape(Bool.(gs["ACTNUM"]), gs["cartDims"]...)
        act[3:2:9, 2:3:9, 1] .= false
        act[4:3:10, 3:2:9, 2] .= false
        gs["ACTNUM"] = act
        m = mesh_from_grid_section(gs)
        @test directions_consistent(m)
        check_normals(m)
    end
    @testset "convert_between_unit_systems" begin
        # 1 darcy should end up as 1000 mD in field units
        darcy = si_unit(:darcy)
        @test convert_between_unit_systems(1darcy, :permeability, from = :si, to = :field) ≈ 1000.0
        @test convert_between_unit_systems([1darcy, 0.001darcy], :permeability, from = :si, to = :field) ≈ [1000.0, 1.0]
        @test convert_between_unit_systems(1darcy, "permeability", from = "si", to = "field") ≈ 1000.0
        @test convert_between_unit_systems(273.15, "absolute_temperature", from = "si", to = "lab") ≈ 273.15
        @test convert_between_unit_systems(273.15, :absolute_temperature, from = :si, to = :field) ≈ 491.67
        @test convert_between_unit_systems(1e5, "pressure", from = "si", to = "metric") ≈ 1.0
    end
end

include("ixparser.jl")
include("standardio.jl")
