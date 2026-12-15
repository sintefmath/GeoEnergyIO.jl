using GeoEnergyIO, Test

@testset "Analytical aquifer deck keywords" begin
    mktempdir() do dir
        path = joinpath(dir, "AQUIFERS.DATA")
        write(joinpath(dir, "connections.inc"), """
            AQUANCON
              7 1 1 1 1 1 1 'I-' 25 /
              8 1 1 1 1 1 1 'J-' /
            /
            ENDINC
            This text is outside the include.
            """)
        write(path, """
            RUNSPEC
            FIELD
            AQUDIMS
              1 1 3 36 3 /
            GRID
            INCLUDE
              'connections.inc' /
            PROPS
            AQUTAB
              0.01 0.112
              0.05 0.229 /
            SOLUTION
            AQUCT
              7 1000 1* 100 0.2 1e-5 50 10 180 1 2 /
            /
            AQUFETP
              8 1000 2500 1e6 2e-5 100 /
            AQUFLUX
              9 2 /
            /
            DEBUG
              12 /
            SCHEDULE
            AQUFLUX
              9 3 /
            /
            TSTEP
              1 /
            END
            """)
        data = parse_data_file(path; silent = true)
        solution = data["SOLUTION"]
        ft = 0.3048
        psi = 6894.757293168
        stb = 0.158987294928
        day = 86400
        ct = only(solution["AQUCT"])
        @test ct[1] === 7
        @test ct[2] ≈ 1000*ft
        @test isnan(ct[3])
        @test ct[6] ≈ 1e-5/psi
        @test ct[11] === 2
        @test only(data["PROPS"]["AQUTAB"]) == [0.01 0.112; 0.05 0.229]
        fet = only(solution["AQUFETP"])
        @test fet[3] ≈ 2500*psi
        @test fet[4] ≈ 1e6*stb
        @test fet[6] ≈ 100*stb/(psi*day)
        @test only(solution["AQUFLUX"])[2] ≈ 2*stb/(day*ft^2)
        @test data["GRID"]["AQUANCON"][1][9] ≈ 25*ft^2
        @test data["GRID"]["AQUANCON"][2][8] == "J-"
        @test only(first(data["SCHEDULE"]["STEPS"])["AQUFLUX"])[2] ≈ 3*stb/(day*ft^2)
    end
end
