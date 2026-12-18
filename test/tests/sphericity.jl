@testset "Sphericity tests" begin
    @testset "Within-subjects 3 levels sphericity" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_within_3.csv"), DataFrame)
        result = anova(data, :dv, :subject; within = [:WF1])

        # Test sphericity check
        sphericity_result = sphericity_check(result)

        @test sphericity_result isa DataFrame
        @test "Effect" in names(sphericity_result)
        @test "W" in names(sphericity_result)
        @test "p" in names(sphericity_result)
        @test "WF1" in sphericity_result.Effect
        @test all(0.0 .<= sphericity_result.W .<= 1.0)
        @test all(0.0 .<= sphericity_result.p .<= 1.0)
    end

    @testset "Within-subjects 2x2 sphericity" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_within_2x2.csv"), DataFrame)
        result = anova(data, :dv, :subject; within = [:WF1, :WF2])

        sphericity_result = sphericity_check(result)

        @test sphericity_result isa DataFrame
        # Should have sphericity tests for WF1, WF2, and WF1 × WF2
        # Note: WF1 and WF2 have 2 levels each, so they return W=1.0, p=1.0 (sphericity automatically satisfied)
        # WF1 × WF2 (4 cells) should have a meaningful test
        @test nrow(sphericity_result) >= 1
        # Filter out NaN values (shouldn't occur, but be safe)
        valid_rows = .!isnan.(sphericity_result.W) .& .!isnan.(sphericity_result.p)
        if any(valid_rows)
            @test all(0.0 .<= sphericity_result.W[valid_rows] .<= 1.0)
            @test all(0.0 .<= sphericity_result.p[valid_rows] .<= 1.0)
        end
    end

    @testset "Sphericity error cases" begin
        # Test that between-subjects only design throws error
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_between_2.csv"), DataFrame)
        result = anova(data, :dv, :subject; between = [:BF1])

        @test_throws ArgumentError sphericity_check(result)
    end

    @testset "Sphericity with 2 levels (should return W=1.0, p=1.0)" begin
        # Sphericity test with 2 levels returns W=1.0, p=1.0 (sphericity automatically satisfied)
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_within_2.csv"), DataFrame)
        result = anova(data, :dv, :subject; within = [:WF1])

        # Should return results with W=1.0, p=1.0 for 2-level factors
        sphericity_result = sphericity_check(result)
        @test sphericity_result isa DataFrame
        @test nrow(sphericity_result) > 0  # Should have at least one effect
        # For 2-level factors, sphericity is automatically satisfied
        # Use approximate equality for floating point comparison
        @test all(isapprox.(sphericity_result.W, 1.0, atol = 1e-10))
        @test all(isapprox.(sphericity_result.p, 1.0, atol = 1e-10))
    end

    @testset "Sphericity correction GG" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_within_3.csv"), DataFrame)
        result_gg = anova(data, :dv, :subject; within = [:WF1], correction = :GG)

        @test result_gg isa AnovaResult
        @test "ε" in names(result_gg.table)
        # Check that epsilon values are present for within-subjects effects
        within_rows = filter(row -> row.Effect != "Intercept", result_gg.table)
        if nrow(within_rows) > 0
            # Epsilon should be present (not NaN) and between 0 and 1
            epsilons = within_rows.ε
            @test all(.!isnan.(epsilons))
            @test all(0.0 .<= epsilons .<= 1.0)
        end
    end

    @testset "Sphericity correction HF" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_within_3.csv"), DataFrame)
        result_hf = anova(data, :dv, :subject; within = [:WF1], correction = :HF)

        @test result_hf isa AnovaResult
        @test "ε" in names(result_hf.table)
        # Check that epsilon values are present for within-subjects effects
        within_rows = filter(row -> row.Effect != "Intercept", result_hf.table)
        if nrow(within_rows) > 0
            # Epsilon should be present (not NaN) and between 0 and 1
            epsilons = within_rows.ε
            @test all(.!isnan.(epsilons))
            @test all(0.0 .<= epsilons .<= 1.0)
        end
    end

    @testset "Sphericity correction 2x2x2" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_within_2x2x2.csv"), DataFrame)
        result = anova(data, :dv, :subject; within = [:WF1, :WF2, :WF3], correction = :GG)

        @test result isa AnovaResult
        @test "ε" in names(result.table)
        # Some effects might have epsilon = 1.0 (2-level factors)
        within_rows = filter(row -> row.Effect != "Intercept", result.table)
        if nrow(within_rows) > 0
            epsilons = within_rows.ε
            @test all(.!isnan.(epsilons))
            @test all(0.0 .<= epsilons .<= 1.0)
        end
    end

    @testset "Sphericity correction mixed design" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_mixed_WB_2x2.csv"), DataFrame)
        result =
            anova(data, :dv, :subject; within = [:WF1], between = [:BF1], correction = :HF)

        @test result isa AnovaResult
        @test "ε" in names(result.table)
        # Within-subjects effects should have epsilon
        # Filter out Intercept and between-subjects effects
        within_rows = filter(
            row ->
                row.Effect != "Intercept" &&
                    row.Effect != "BF1" &&
                    !occursin("BF1", string(row.Effect)),
            result.table,
        )
        if nrow(within_rows) > 0
            epsilons = within_rows.ε
            @test all(.!isnan.(epsilons))
            @test all(0.0 .<= epsilons .<= 1.0)
        end
    end

    @testset "_is_within_effect_in_table edge cases" begin
        # Test with Intercept
        @test !AnovaFun._is_within_effect_in_table("Intercept", [:WF1])

        # Test with empty within_factors
        @test !AnovaFun._is_within_effect_in_table("WF1", Symbol[])

        # Test with within-subjects effect
        @test AnovaFun._is_within_effect_in_table("WF1", [:WF1])

        # Test with interaction
        @test AnovaFun._is_within_effect_in_table("WF1 × WF2", [:WF1, :WF2])

        # Test with mixed (should return false)
        @test !AnovaFun._is_within_effect_in_table("BF1 × WF1", [:WF1])
    end

    @testset "Exact R afex sphericity match: asymmetric Within 2x3" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_within_2x3.csv"), DataFrame)
        r0 = anova(data, :dv, :subject; within = [:WF1, :WF2])
        rgg = anova(data, :dv, :subject; within = [:WF1, :WF2], correction = :GG)
        rhf = anova(data, :dv, :subject; within = [:WF1, :WF2], correction = :HF)
        m = sphericity_check(r0)

        # R afex::aov_ez("subject", "dv", d, within = c("WF1", "WF2"), type = 3)
        wf2_m = filter(r -> r.Effect == "WF2", m)[1, :]
        int_m = filter(r -> r.Effect == "WF1 × WF2", m)[1, :]
        @test isapprox(wf2_m.W, 0.955903, rtol = 1e-4)
        @test isapprox(wf2_m.p, 0.109717, rtol = 1e-4)
        @test isapprox(int_m.W, 0.956704, rtol = 1e-4)
        @test isapprox(int_m.p, 0.114312, rtol = 1e-4)

        wf2_gg = filter(r -> r.Effect == "WF2", rgg.table)[1, :]
        int_gg = filter(r -> r.Effect == "WF1 × WF2", rgg.table)[1, :]
        @test isapprox(wf2_gg.ε, 0.9577653, rtol = 1e-5)
        @test isapprox(wf2_gg.p, 0.3730458, rtol = 1e-5)
        @test isapprox(int_gg.ε, 0.9585003, rtol = 1e-5)
        @test isapprox(int_gg.p, 0.7868473, rtol = 1e-5)

        wf2_hf = filter(r -> r.Effect == "WF2", rhf.table)[1, :]
        int_hf = filter(r -> r.Effect == "WF1 × WF2", rhf.table)[1, :]
        @test isapprox(wf2_hf.ε, 0.9762275, rtol = 1e-5)
        @test isapprox(wf2_hf.p, 0.3743343, rtol = 1e-5)
        @test isapprox(int_hf.ε, 0.9769994, rtol = 1e-5)
        @test isapprox(int_hf.p, 0.7910400, rtol = 1e-5)
    end

    @testset "Exact R afex sphericity match: unbalanced Mixed 2x2 B x 2x3x2 W" begin
        data = CSV.read(
            joinpath(TEST_DATA_DIR, "data_mixed_unbalanced_BBWWW_2x2_2x3x2.csv"),
            DataFrame,
        )
        r0 = anova(data, :dv, :id; between = [:B1, :B2], within = [:W1, :W2, :W3])
        rgg = anova(data, :dv, :id; between = [:B1, :B2], within = [:W1, :W2, :W3], correction = :GG)
        rhf = anova(data, :dv, :id; between = [:B1, :B2], within = [:W1, :W2, :W3], correction = :HF)
        m = sphericity_check(r0)

        # Verify between-residualized SSPE, Kronecker order, and B × W correction
        for (eff, W_exp, pW_exp, gg_exp, pGG_exp, hf_exp, pHF_exp) in [
            ("W2",             0.03524046628, 5.658044213e-24, 0.5089681372, 0.6100959068,  0.5098144012, 0.6104791314),
            ("B1 × W2",        0.03524046628, 5.658044213e-24, 0.5089681372, 0.06985757505, 0.5098144012, 0.06978183269),
            ("W1 × W2",        0.9765951824,  0.6845942396,    0.9771304402, 8.339300552e-8, 1.0,         6.137426901e-8),
            ("B1 × W1 × W2",   0.9765951824,  0.6845942396,    0.9771304402, 0.2119317569,   1.0,         0.2113470921),
            ("W2 × W3",        0.8089160281,  0.03360895831,   0.8395713683, 0.5315881374,  0.8794595336, 0.5390353321),
            ("B1 × W2 × W3",   0.8089160281,  0.03360895831,   0.8395713683, 0.2582459333,  0.8794595336, 0.2584824118),
            ("W1 × W2 × W3",   0.9462629553,  0.4132276902,    0.9490033638, 0.00271990579,  1.0,         0.00225678623),
        ]
            rm = filter(r -> r.Effect == eff, m)[1, :]
            @test isapprox(rm.W, W_exp, rtol = 1e-6)
            @test isapprox(rm.p, pW_exp, rtol = 1e-5, atol = 1e-12)

            rg = filter(r -> r.Effect == eff, rgg.table)[1, :]
            @test isapprox(rg.ε, gg_exp, rtol = 1e-6)
            @test isapprox(rg.p, pGG_exp, rtol = 1e-6)

            rh = filter(r -> r.Effect == eff, rhf.table)[1, :]
            @test isapprox(rh.ε, hf_exp, rtol = 1e-6)
            @test isapprox(rh.p, pHF_exp, rtol = 1e-6)
        end

        # Pure between effects should keep ε = NaN
        @test isnan(filter(r -> r.Effect == "B1", rgg.table)[1, :ε])
        @test isnan(filter(r -> r.Effect == "B1 × B2", rgg.table)[1, :ε])
    end

    @testset "Exact R afex sphericity match: unbalanced Mixed 2 B x 3x3 W (df_w = 4, w2 != 0)" begin
        data = CSV.read(
            joinpath(TEST_DATA_DIR, "data_mixed_unbalanced_BWW_2_3x3.csv"),
            DataFrame,
        )
        r0 = anova(data, :dv, :id; between = [:B1], within = [:W1, :W2])
        rgg = anova(data, :dv, :id; between = [:B1], within = [:W1, :W2], correction = :GG)
        rhf = anova(data, :dv, :id; between = [:B1], within = [:W1, :W2], correction = :HF)
        m = sphericity_check(r0)

        for (eff, W_exp, pW_exp, gg_exp, pGG_exp, hf_exp, pHF_exp) in [
            ("W1",           0.03035379587, 6.639419222e-16, 0.5077053929, 0.3431198474, 0.508868035,  0.3433150549),
            ("B1 × W1",      0.03035379587, 6.639419222e-16, 0.5077053929, 0.2649857638, 0.508868035,  0.2650685546),
            ("W2",           0.1021052079,  1.231626255e-10, 0.5268995964, 0.3965107034, 0.531017973,  0.3974137548),
            ("W1 × W2",      0.5847170527,  0.3193938705,    0.776395341,  0.6478602937, 0.9265848665, 0.6778333987),
            ("B1 × W1 × W2", 0.5847170527,  0.3193938705,    0.776395341,  0.3276528839, 0.9265848665, 0.32871542),
        ]
            rm = filter(r -> r.Effect == eff, m)[1, :]
            @test isapprox(rm.W, W_exp, rtol = 1e-6)
            @test isapprox(rm.p, pW_exp, rtol = 1e-5, atol = 1e-12)

            rg = filter(r -> r.Effect == eff, rgg.table)[1, :]
            @test isapprox(rg.ε, gg_exp, rtol = 1e-6)
            @test isapprox(rg.p, pGG_exp, rtol = 1e-6)

            rh = filter(r -> r.Effect == eff, rhf.table)[1, :]
            @test isapprox(rh.ε, hf_exp, rtol = 1e-6)
            @test isapprox(rh.p, pHF_exp, rtol = 1e-6)
        end
    end
end
