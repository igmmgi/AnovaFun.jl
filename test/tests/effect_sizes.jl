@testset "Effect sizes" begin
    @testset "Eta squared (:es)" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_between_2.csv"), DataFrame)
        result = anova(data, :dv, :subject; between = [:BF1], effect_size = :es)

        @test result isa AnovaResult
        @test "η²" in names(result.table)
        # Eta squared should be between 0 and 1
        eta2_values = result.table[!, "η²"]
        @test all(0.0 .<= eta2_values .<= 1.0)
        @test all(.!isnan.(eta2_values))
    end

    @testset "Omega squared (:os)" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_between_2.csv"), DataFrame)
        result = anova(data, :dv, :subject; between = [:BF1], effect_size = :os)

        @test result isa AnovaResult
        @test "ω²" in names(result.table)
        # Omega squared should be between 0 and 1 (clamped to 0 if negative)
        omega2_values = result.table[!, "ω²"]
        @test all(0.0 .<= omega2_values .<= 1.0)
        @test all(.!isnan.(omega2_values))
    end

    @testset "Eta squared within-subjects" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_within_3.csv"), DataFrame)
        result = anova(data, :dv, :subject; within = [:WF1], effect_size = :es)

        @test result isa AnovaResult
        @test "η²" in names(result.table)
        eta2_values = result.table[!, "η²"]
        @test all(0.0 .<= eta2_values .<= 1.0)
        @test all(.!isnan.(eta2_values))
    end

    @testset "Omega squared within-subjects" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_within_3.csv"), DataFrame)
        result = anova(data, :dv, :subject; within = [:WF1], effect_size = :os)

        @test result isa AnovaResult
        @test "ω²" in names(result.table)
        omega2_values = result.table[!, "ω²"]
        @test all(0.0 .<= omega2_values .<= 1.0)
        @test all(.!isnan.(omega2_values))
    end

    @testset "Eta squared mixed design" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_mixed_WB_2x2.csv"), DataFrame)
        result =
            anova(data, :dv, :subject; within = [:WF1], between = [:BF1], effect_size = :es)

        @test result isa AnovaResult
        @test "η²" in names(result.table)
        eta2_values = result.table[!, "η²"]
        @test all(0.0 .<= eta2_values .<= 1.0)
        @test all(.!isnan.(eta2_values))
    end

    @testset "Omega squared mixed design" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_mixed_WB_2x2.csv"), DataFrame)
        result =
            anova(data, :dv, :subject; within = [:WF1], between = [:BF1], effect_size = :os)

        @test result isa AnovaResult
        @test "ω²" in names(result.table)
        omega2_values = result.table[!, "ω²"]
        @test all(0.0 .<= omega2_values .<= 1.0)
        @test all(.!isnan.(omega2_values))
    end

    @testset "Eta squared 2x2 between" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_between_2x2.csv"), DataFrame)
        result = anova(data, :dv, :subject; between = [:BF1, :BF2], effect_size = :es)

        @test result isa AnovaResult
        @test "η²" in names(result.table)
        # Should have eta squared for all effects
        effects_with_eta2 = filter(row -> row.Effect != "Intercept", result.table)
        @test all(.!isnan.(effects_with_eta2[!, "η²"]))
    end

    @testset "Omega squared 2x2 between" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_between_2x2.csv"), DataFrame)
        result = anova(data, :dv, :subject; between = [:BF1, :BF2], effect_size = :os)

        @test result isa AnovaResult
        @test "ω²" in names(result.table)
        # Should have omega squared for all effects
        effects_with_omega2 = filter(row -> row.Effect != "Intercept", result.table)
        @test all(.!isnan.(effects_with_omega2[!, "ω²"]))
    end

    @testset "Within×within interaction multivariate path" begin
        # Test the path where there are no between factors in a within×within interaction
        # This triggers the else branch in _compute_within_within_error_multivariate
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_within_2x2.csv"), DataFrame)
        result = anova(data, :dv, :subject; within = [:WF1, :WF2])

        @test result isa AnovaResult
        # Should have WF1 × WF2 interaction
        interaction_row = filter(row -> row.Effect == "WF1 × WF2", result.table)
        @test nrow(interaction_row) == 1
        @test interaction_row[1, :F] >= 0
        @test interaction_row[1, :p] >= 0
    end

    @testset "Empty between factors error calculation" begin
        # Test the path where between is empty in _compute_between_error_ss
        # This happens in within-subjects designs
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_within_3.csv"), DataFrame)
        result = anova(data, :dv, :subject; within = [:WF1])

        @test result isa AnovaResult
        # Should have valid results
        @test nrow(result.table) > 0
        @test all(.!isnan.(result.table.F))
    end

    @testset "Generalized eta squared (:ges) matches R afex across all designs" begin
        # 1. Unbalanced Between 2x3 (in pure between designs, ges == pes)
        db = CSV.read(joinpath(TEST_DATA_DIR, "data_between_unbalanced_2x3.csv"), DataFrame)
        rb = anova(db, :dv, :id; between = [:B1, :B2], effect_size = :ges)
        @test "η²G" in names(rb.table)
        @test rb.table[rb.table.Effect .== "B1", :η²G][1] ≈ 0.06189144 rtol = 1e-5
        @test rb.table[rb.table.Effect .== "B2", :η²G][1] ≈ 0.07124288 rtol = 1e-5
        @test rb.table[rb.table.Effect .== "B1 × B2", :η²G][1] ≈ 0.02426532 rtol = 1e-5

        # 2. Within 2x2x2
        dw = CSV.read(joinpath(TEST_DATA_DIR, "data_within_2x2x2.csv"), DataFrame)
        rw = anova(dw, :dv, :subject; within = [:WF1, :WF2, :WF3], effect_size = :ges)
        @test rw.table[rw.table.Effect .== "WF1", :η²G][1] ≈ 0.000150413 rtol = 1e-4
        @test rw.table[rw.table.Effect .== "WF2", :η²G][1] ≈ 0.008766216 rtol = 1e-5
        @test rw.table[rw.table.Effect .== "WF1 × WF2 × WF3", :η²G][1] ≈ 0.000093302 rtol = 1e-4

        # 3. Mixed WB 2x2
        dm1 = CSV.read(joinpath(TEST_DATA_DIR, "data_mixed_WB_2x2.csv"), DataFrame)
        rm1 = anova(dm1, :dv, :subject; between = [:BF1], within = [:WF1], effect_size = :ges)
        @test rm1.table[rm1.table.Effect .== "BF1", :η²G][1] ≈ 0.002859080 rtol = 1e-5
        @test rm1.table[rm1.table.Effect .== "WF1", :η²G][1] ≈ 0.003188889 rtol = 1e-5
        @test rm1.table[rm1.table.Effect .== "BF1 × WF1", :η²G][1] ≈ 0.000033092 rtol = 1e-4

        # 4. Unbalanced Mixed BBWWW (2x2 B x 2x3x2 W)
        dm2 = CSV.read(
            joinpath(TEST_DATA_DIR, "data_mixed_unbalanced_BBWWW_2x2_2x3x2.csv"),
            DataFrame,
        )
        rm2 = anova(
            dm2,
            :dv,
            :id;
            between = [:B1, :B2],
            within = [:W1, :W2, :W3],
            effect_size = :ges,
        )
        @test rm2.table[rm2.table.Effect .== "B1", :η²G][1] ≈ 0.16358050 rtol = 1e-5
        @test rm2.table[rm2.table.Effect .== "W1", :η²G][1] ≈ 0.03670440 rtol = 1e-5
        @test rm2.table[rm2.table.Effect .== "B1 × W2", :η²G][1] ≈ 0.02738096 rtol = 1e-5
        @test rm2.table[rm2.table.Effect .== "W1 × W2 × W3", :η²G][1] ≈ 0.00133765 rtol = 1e-5
    end

    @testset "Multiple effect sizes (vector and :all)" begin
        dw = CSV.read(joinpath(TEST_DATA_DIR, "data_within_2x2x2.csv"), DataFrame)
        r_pes = anova(dw, :dv, :subject; within = [:WF1, :WF2, :WF3], effect_size = :pes)
        r_ges = anova(dw, :dv, :subject; within = [:WF1, :WF2, :WF3], effect_size = :ges)
        r_both = anova(dw, :dv, :subject; within = [:WF1, :WF2, :WF3], effect_size = [:pes, :ges])

        @test "η²ₚ" in names(r_both.table)
        @test "η²G" in names(r_both.table)
        @test r_both.table.η²ₚ ≈ r_pes.table.η²ₚ
        @test r_both.table.η²G ≈ r_ges.table.η²G

        r_all = anova(dw, :dv, :subject; within = [:WF1, :WF2], effect_size = :all)
        for col in ("η²ₚ", "η²G", "η²", "ω²")
            @test col in names(r_all.table)
        end

        r_empty = anova(dw, :dv, :subject; within = [:WF1], effect_size = Symbol[])
        for col in ("η²ₚ", "η²G", "η²", "ω²")
            @test !(col in names(r_empty.table))
        end

        @test_throws ArgumentError anova(dw, :dv, :subject; within = [:WF1], effect_size = [:none, :pes])
        @test_throws ArgumentError anova(dw, :dv, :subject; within = [:WF1], effect_size = [:pes, :bogus])
    end
end
