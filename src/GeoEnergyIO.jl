module GeoEnergyIO
    using Artifacts
    using LazyArtifacts
    export parse_data_file
    export parse_grdecl_file
    export mesh_from_grid_section, check_grid_quality
    export cpgrid_from_horizons, Horizon, GridFault, map_facies!
    export BedSet, cpgrid_from_beds
    export cpgrid_from_faulted_surfaces, map_fault_traces, screen_fault_traces, map_grid_structure, fill_fault_blocks, restore_erosion
    export get_data_file_cell_region
    export number_of_tables
    export convert_between_unit_systems

    include("types.jl")

    include("InputParser/InputParser.jl")
    import .InputParser: parse_data_file, parse_grdecl_file, get_data_file_cell_region, number_of_tables, DeckUnitSystem, deck_unit, convert_between_unit_systems

    include("CornerPointGrid/CornerPointGrid.jl")
    import .CornerPointGrid: mesh_from_grid_section, check_grid_quality
    import .CornerPointGrid: cpgrid_from_horizons, Horizon, GridFault, map_facies!
    import .CornerPointGrid: BedSet, cpgrid_from_beds
    import .CornerPointGrid: cpgrid_from_faulted_surfaces, map_fault_traces, screen_fault_traces, map_grid_structure, fill_fault_blocks, restore_erosion

    include("RESQML/RESQML.jl")
    include("IXParser/IXParser.jl")

    include("StandardIO/StandardIO.jl")
    using .StandardIO: BinaryKeyword, KeywordFile, read_binary, write_binary, keyword_values
    using .StandardIO: write_init, write_restart, write_summary
    export StandardIO, BinaryKeyword, KeywordFile, read_binary, write_binary, keyword_values
    export write_init, write_restart, write_egrid, write_summary

    export read_restart, read_init, read_egrid, read_summary
    include("ext.jl")

    function test_input_file_path(dataset::AbstractString, filename = missing)
        pth = @artifact_str(dataset)
        if !ismissing(filename)
            pth = joinpath(pth, filename)
        end
        return pth
    end

    using PrecompileTools
    @compile_workload begin
        try
            redirect_stdio(stdout = devnull, stderr = devnull) do
                spe1_pth = test_input_file_path("SPE1", "SPE1.DATA")
                spe1 = parse_data_file(spe1_pth)
                mesh_from_grid_section(spe1)
                spe9_pth = test_input_file_path("SPE9", "SPE9.DATA")
                spe9 = parse_data_file(spe9_pth)
                mesh_from_grid_section(spe9)
                pth = test_input_file_path("grdecl", "raised_col_sloped.txt")
                grdecl = parse_grdecl_file(pth)
                mesh_from_grid_section(grdecl)
            end
        catch e
            @warn "Precompilation failed with exception $e"
        end
        nothing
    end
end
