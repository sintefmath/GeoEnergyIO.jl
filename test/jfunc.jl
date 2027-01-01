using Test, GeoEnergyIO

@testset "JFUNC" begin
    function parse_jfunc(record; units = "METRIC")
        deck = """
            RUNSPEC
            $units
            DIMENS
              1 1 1 /
            OIL
            WATER
            GAS
            GRID
            $(isnothing(record) ? "" : "JFUNC\n  $record /")
            PROPS
            SWOF
              0.2 0.0 1.0 4.0
              1.0 1.0 0.0 0.0 /
            SGOF
              0.0 0.0 1.0 0.0
              0.8 1.0 0.0 2.0 /
            SCHEDULE
            TSTEP
              1 /
            END
            """
        return mktempdir() do dir
            path = joinpath(dir, "JFUNC.DATA")
            write(path, deck)
            parse_data_file(path; silent = true)
        end
    end
    pc(data, k) = only(data["PROPS"][k])[:, 4]
    bar = 1e5
    psi = 6894.757293168

    data = parse_jfunc(nothing)
    @test !haskey(data["GRID"], "JFUNC")
    @test pc(data, "SWOF") ≈ [4.0, 0.0].*bar
    @test pc(data, "SGOF") ≈ [0.0, 2.0].*bar

    # J-function values have no unit, whatever the unit system is
    for units in ("METRIC", "FIELD")
        data = parse_jfunc("BOTH 30 20", units = units)
        phases, st_ow, st_og, alpha, beta, direction = data["GRID"]["JFUNC"]
        @test phases == "BOTH"
        @test st_ow ≈ 0.030
        @test st_og ≈ 0.020
        @test alpha == beta == 0.5
        @test direction == "XY"
        @test pc(data, "SWOF") ≈ [4.0, 0.0]
        @test pc(data, "SGOF") ≈ [0.0, 2.0]
    end

    # Only the selected tables are J-functions
    data = parse_jfunc("WATER 30 1* 0.4 0.6 Z")
    @test data["GRID"]["JFUNC"][4:6] == [0.4, 0.6, "Z"]
    @test pc(data, "SWOF") ≈ [4.0, 0.0]
    @test pc(data, "SGOF") ≈ [0.0, 2.0].*bar
    data = parse_jfunc("GAS 1* 20", units = "FIELD")
    @test pc(data, "SWOF") ≈ [4.0, 0.0].*psi
    @test pc(data, "SGOF") ≈ [0.0, 2.0]

    @test_throws ArgumentError parse_jfunc("BOTH 30")
    @test_throws ArgumentError parse_jfunc("WATER")
    @test_throws ArgumentError parse_jfunc("OIL 30 20")
    @test_throws ArgumentError parse_jfunc("WATER 30 1* 1* 1* XZ")
end
