@testset "Mixed designs" begin
    @testset "Mixed WB 2x2" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_mixed_WB_2x2.csv"), DataFrame)
        result = anova(data, :dv, :subject; within = [:WF1], between = [:BF1])
        emmeans_result = emmeans(result)
        pairwise_result = pairwise(emmeans_result, adjust = :bonferroni)

        expected = Dict(
            "Intercept" => Dict(
                :DFn => 1,
                :DFd => 98,
                :SSn => 0.0003246079,
                :SSd => 114.9733,
                :F => 0.0002766867,
                :p => 0.9867625,
            ),
            "BF1" => Dict(
                :DFn => 1,
                :DFd => 98,
                :SSn => 0.6958567069,
                :SSd => 114.9733,
                :F => 0.5931287906,
                :p => 0.4430643,
            ),
            "WF1" => Dict(
                :DFn => 1,
                :DFd => 98,
                :SSn => 0.7763841670,
                :SSd => 127.7157,
                :F => 0.5957422358,
                :p => 0.4420644,
            ),
            "BF1 × WF1" => Dict(
                :DFn => 1,
                :DFd => 98,
                :SSn => 0.0080313979,
                :SSd => 127.7157,
                :F => 0.0061627261,
                :p => 0.9375880,
            ),
        )
        check_anova_result(
            result,
            expected,
            emmeans_result,
            pairwise_result;
            print_tables = true,
        )
    end

    @testset "Mixed WB 3x2" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_mixed_WB_3x2.csv"), DataFrame)
        result = anova(data, :dv, :subject; within = [:WF1], between = [:BF1])
        emmeans_result = emmeans(result)

        expected = Dict(
            "Intercept" => Dict(
                :DFn => 1,
                :DFd => 98,
                :SSn => 3.1841937,
                :SSd => 97.70191,
                :F => 3.1939088,
                :p => 0.07700462,
            ),
            "BF1" => Dict(
                :DFn => 1,
                :DFd => 98,
                :SSn => 1.7866190,
                :SSd => 97.70191,
                :F => 1.7920701,
                :p => 0.18377139,
            ),
            "WF1" => Dict(
                :DFn => 2,
                :DFd => 196,
                :SSn => 0.3924324,
                :SSd => 219.48967,
                :F => 0.1752172,
                :p => 0.83940600,
            ),
            "BF1 × WF1" => Dict(
                :DFn => 2,
                :DFd => 196,
                :SSn => 2.0724035,
                :SSd => 219.48967,
                :F => 0.9253080,
                :p => 0.39813389,
            ),
        )
        check_anova_result(result, expected, emmeans_result; print_tables = true)
    end

    @testset "Mixed WWB 2x2x3" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_mixed_WWB_2x2x3.csv"), DataFrame)
        result = anova(data, :dv, :subject; within = [:WF1, :WF2], between = [:BF1])
        emmeans_result = emmeans(result)

        expected = Dict(
            "Intercept" => Dict(
                :DFn => 1,
                :DFd => 98,
                :SSn => 0.004638188,
                :SSd => 104.00940,
                :F => 0.004370206,
                :p => 0.94742689,
            ),
            "BF1" => Dict(
                :DFn => 1,
                :DFd => 98,
                :SSn => 0.753498057,
                :SSd => 104.00940,
                :F => 0.709962877,
                :p => 0.40150784,
            ),
            "WF1" => Dict(
                :DFn => 1,
                :DFd => 98,
                :SSn => 1.717935604,
                :SSd => 89.47482,
                :F => 1.881620884,
                :p => 0.17328232,
            ),
            "WF2" => Dict(
                :DFn => 1,
                :DFd => 98,
                :SSn => 0.812787934,
                :SSd => 109.43652,
                :F => 0.727848580,
                :p => 0.39566182,
            ),
            "BF1 × WF1" => Dict(
                :DFn => 1,
                :DFd => 98,
                :SSn => 1.170552862,
                :SSd => 89.47482,
                :F => 1.282083395,
                :p => 0.26027488,
            ),
            "BF1 × WF2" => Dict(
                :DFn => 1,
                :DFd => 98,
                :SSn => 0.356567612,
                :SSd => 109.43652,
                :F => 0.319304974,
                :p => 0.57331694,
            ),
            "WF1 × WF2" => Dict(
                :DFn => 1,
                :DFd => 98,
                :SSn => 6.606470076,
                :SSd => 99.01734,
                :F => 6.538592631,
                :p => 0.01208969,
            ),
            "BF1 × WF1 × WF2" => Dict(
                :DFn => 1,
                :DFd => 98,
                :SSn => 2.252414719,
                :SSd => 99.01734,
                :F => 2.229272534,
                :p => 0.13863017,
            ),
        )
        check_anova_result(result, expected, emmeans_result; print_tables = true)
    end

    @testset "Mixed WB 2x2: Main effects with R values" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_mixed_WB_2x2.csv"), DataFrame)
        result = anova(data, :dv, :subject, within = [:WF1], between = [:BF1])
        em = emmeans(result)

        # BF1 main effect: R values from emmeans(res_mixed_WB_2x2_afex, ~ BF1)
        bf1 = filter(row -> row.Effect == "BF1", em.means)
        @test nrow(bf1) == 2

        # G1_L1: R values: emmean=-0.05771147, SE=0.1083142, df=98, CI=[-0.2726575, 0.1572345]
        g1_l1 = filter(row -> row.Level == "G1_L1", bf1)[1, :]
        @test isapprox(g1_l1.Mean, -0.05771147, rtol = RTOL_EMMEANS)
        @test isapprox(g1_l1.SE, 0.1083142, rtol = RTOL_EMMEANS)
        @test isapprox(g1_l1.Lower, -0.2726575, rtol = RTOL_EMMEANS)
        @test isapprox(g1_l1.Upper, 0.1572345, rtol = RTOL_EMMEANS)

        # G1_L2: R values: emmean=0.06025944, SE=0.1083142, df=98, CI=[-0.1546866, 0.2752054]
        g1_l2 = filter(row -> row.Level == "G1_L2", bf1)[1, :]
        @test isapprox(g1_l2.Mean, 0.06025944, rtol = RTOL_EMMEANS)
        @test isapprox(g1_l2.SE, 0.1083142, rtol = RTOL_EMMEANS)
        @test isapprox(g1_l2.Lower, -0.1546866, rtol = RTOL_EMMEANS)
        @test isapprox(g1_l2.Upper, 0.2752054, rtol = RTOL_EMMEANS)

        # WF1 main effect: R values from emmeans(res_mixed_WB_2x2_afex, ~ WF1)
        wf1 = filter(row -> row.Effect == "WF1", em.means)
        @test nrow(wf1) == 2
    end

    @testset "Unbalanced Mixed 2x2 B x 2x3x2 W (3+ within, asymmetric levels, Type III vs R afex)" begin
        data = CSV.read(
            joinpath(TEST_DATA_DIR, "data_mixed_unbalanced_BBWWW_2x2_2x3x2.csv"),
            DataFrame,
        )
        result = anova(data, :dv, :id; between = [:B1, :B2], within = [:W1, :W2, :W3])

        # All 32 factorial effects verified against R afex::aov_ez(..., type = 3)
        expected = Dict(
            "Intercept"              => Dict(:DFn => 1, :DFd => 33, :SSn => 1104556.51,     :SSd => 29409.88597, :F => 1239.391573,   :p => 9.41904513e-28),
            "B1"                     => Dict(:DFn => 1, :DFd => 33, :SSn => 8127.487896,    :SSd => 29409.88597, :F => 9.119623955,   :p => 0.004852470417),
            "B2"                     => Dict(:DFn => 1, :DFd => 33, :SSn => 34.99744566,    :SSd => 29409.88597, :F => 0.03926964246, :p => 0.8441311653),
            "B1 × B2"                => Dict(:DFn => 1, :DFd => 33, :SSn => 892.6337492,    :SSd => 29409.88597, :F => 1.001599046,   :p => 0.3242062988),
            "W1"                     => Dict(:DFn => 1, :DFd => 33, :SSn => 1583.461622,    :SSd => 82.85523842, :F => 630.6690381,   :p => 4.396436478e-23),
            "B1 × W1"                => Dict(:DFn => 1, :DFd => 33, :SSn => 73.44433593,    :SSd => 82.85523842, :F => 29.25177855,   :p => 5.524593742e-06),
            "B2 × W1"                => Dict(:DFn => 1, :DFd => 33, :SSn => 25.56566623,    :SSd => 82.85523842, :F => 10.1824218,    :p => 0.003105992341),
            "B1 × B2 × W1"           => Dict(:DFn => 1, :DFd => 33, :SSn => 0.05964550521,  :SSd => 82.85523842, :F => 0.02375591103, :p => 0.8784463645),
            "W2"                     => Dict(:DFn => 2, :DFd => 66, :SSn => 90.93111585,    :SSd => 11064.08281, :F => 0.2712133373,  :p => 0.7632994115),
            "B1 × W2"                => Dict(:DFn => 2, :DFd => 66, :SSn => 1169.916422,    :SSd => 11064.08281, :F => 3.489420911,   :p => 0.03626185092),
            "B2 × W2"                => Dict(:DFn => 2, :DFd => 66, :SSn => 12.30501126,    :SSd => 11064.08281, :F => 0.03670122309, :p => 0.9639837615),
            "B1 × B2 × W2"           => Dict(:DFn => 2, :DFd => 66, :SSn => 749.0129889,    :SSd => 11064.08281, :F => 2.234024189,   :p => 0.1151345921),
            "W3"                     => Dict(:DFn => 1, :DFd => 33, :SSn => 96.56140755,    :SSd => 90.91938243, :F => 35.04782329,   :p => 1.220370923e-06),
            "B1 × W3"                => Dict(:DFn => 1, :DFd => 33, :SSn => 55.27562806,    :SSd => 90.91938243, :F => 20.06278175,   :p => 8.482175959e-05),
            "B2 × W3"                => Dict(:DFn => 1, :DFd => 33, :SSn => 6.314495696,    :SSd => 90.91938243, :F => 2.291902479,   :p => 0.1395702951),
            "B1 × B2 × W3"           => Dict(:DFn => 1, :DFd => 33, :SSn => 0.3340971105,   :SSd => 90.91938243, :F => 0.1212635233,  :p => 0.729879864),
            "W1 × W2"                => Dict(:DFn => 2, :DFd => 66, :SSn => 126.5419762,    :SSd => 193.4775837, :F => 21.5833025,    :p => 6.137426901e-08),
            "B1 × W1 × W2"           => Dict(:DFn => 2, :DFd => 66, :SSn => 9.330524156,    :SSd => 193.4775837, :F => 1.591436544,   :p => 0.2113470921),
            "B2 × W1 × W2"           => Dict(:DFn => 2, :DFd => 66, :SSn => 1.840606115,    :SSd => 193.4775837, :F => 0.3139381867,  :p => 0.7316490648),
            "B1 × B2 × W1 × W2"      => Dict(:DFn => 2, :DFd => 66, :SSn => 14.80414787,    :SSd => 193.4775837, :F => 2.525030912,   :p => 0.08776526886),
            "W1 × W3"                => Dict(:DFn => 1, :DFd => 33, :SSn => 142.2822568,    :SSd => 133.0162288, :F => 35.29880915,   :p => 1.146658837e-06),
            "B1 × W1 × W3"           => Dict(:DFn => 1, :DFd => 33, :SSn => 61.45231422,    :SSd => 133.0162288, :F => 15.24570639,   :p => 0.0004407661367),
            "B2 × W1 × W3"           => Dict(:DFn => 1, :DFd => 33, :SSn => 0.9328203786,   :SSd => 133.0162288, :F => 0.2314234343,  :p => 0.6336448154),
            "B1 × B2 × W1 × W3"      => Dict(:DFn => 1, :DFd => 33, :SSn => 0.9613494913,   :SSd => 133.0162288, :F => 0.2385012227,  :p => 0.6285203072),
            "W2 × W3"                => Dict(:DFn => 2, :DFd => 66, :SSn => 5.477376197,    :SSd => 308.7551575, :F => 0.5854263811,  :p => 0.5597336682),
            "B1 × W2 × W3"           => Dict(:DFn => 2, :DFd => 66, :SSn => 12.91847144,    :SSd => 308.7551575, :F => 1.380736636,   :p => 0.2585587003),
            "B2 × W2 × W3"           => Dict(:DFn => 2, :DFd => 66, :SSn => 11.42630342,    :SSd => 308.7551575, :F => 1.221252516,   :p => 0.3014361165),
            "B1 × B2 × W2 × W3"      => Dict(:DFn => 2, :DFd => 66, :SSn => 20.46947425,    :SSd => 308.7551575, :F => 2.1877939,     :p => 0.1202327304),
            "W1 × W2 × W3"           => Dict(:DFn => 2, :DFd => 66, :SSn => 55.66384569,    :SSd => 274.4621617, :F => 6.692751001,   :p => 0.002256786231),
            "B1 × W1 × W2 × W3"      => Dict(:DFn => 2, :DFd => 66, :SSn => 15.28302684,    :SSd => 274.4621617, :F => 1.83755707,    :p => 0.1672577081),
            "B2 × W1 × W2 × W3"      => Dict(:DFn => 2, :DFd => 66, :SSn => 5.726161819,    :SSd => 274.4621617, :F => 0.6884859422,  :p => 0.5059070691),
            "B1 × B2 × W1 × W2 × W3" => Dict(:DFn => 2, :DFd => 66, :SSn => 1.425635113,    :SSd => 274.4621617, :F => 0.1714114559,  :p => 0.8428487031),
        )
        @test nrow(result.table) == 32
        @test all(result.table.SSn .>= 0.0)
        @test all(result.table.SSd .> 0.0)
        for (eff, exp_d) in expected
            r = filter(row -> row.Effect == eff, result.table)[1, :]
            @test r.DFn == exp_d[:DFn]
            @test r.DFd == exp_d[:DFd]
            @test isapprox(r.SSn, exp_d[:SSn], rtol = 1e-6)
            @test isapprox(r.SSd, exp_d[:SSd], rtol = 1e-6)
            @test isapprox(r.F, exp_d[:F], rtol = 1e-6)
            @test isapprox(r.p, exp_d[:p], rtol = 1e-6, atol = 1e-12)
        end
    end

    @testset "Unbalanced Mixed 2 B x 3x3 W (Type III vs R afex)" begin
        data = CSV.read(
            joinpath(TEST_DATA_DIR, "data_mixed_unbalanced_BWW_2_3x3.csv"),
            DataFrame,
        )
        result = anova(data, :dv, :id; between = [:B1], within = [:W1, :W2])

        expected = Dict(
            "Intercept"    => Dict(:DFn => 1, :DFd => 21, :SSn => 95028.54742,    :SSd => 17775.20655, :F => 112.2687093,   :p => 6.967618551e-10),
            "B1"           => Dict(:DFn => 1, :DFd => 21, :SSn => 347.5962905,    :SSd => 17775.20655, :F => 0.4106575122,  :p => 0.5285677947),
            "W1"           => Dict(:DFn => 2, :DFd => 42, :SSn => 188.7085751,    :SSd => 4189.123971, :F => 0.9459925525,  :p => 0.3964107399),
            "B1 × W1"      => Dict(:DFn => 2, :DFd => 42, :SSn => 262.277104,     :SSd => 4189.123971, :F => 1.31479021,    :p => 0.2793548507),
            "W2"           => Dict(:DFn => 2, :DFd => 42, :SSn => 32.62063817,    :SSd => 890.7253495, :F => 0.7690736565,  :p => 0.4698576089),
            "B1 × W2"      => Dict(:DFn => 2, :DFd => 42, :SSn => 0.004333694099, :SSd => 890.7253495, :F => 0.00010217243, :p => 0.999897833),
            "W1 × W2"      => Dict(:DFn => 4, :DFd => 84, :SSn => 2.10371294,     :SSd => 78.59658721, :F => 0.5620851147,  :p => 0.6908037548),
            "B1 × W1 × W2" => Dict(:DFn => 4, :DFd => 84, :SSn => 4.388826382,    :SSd => 78.59658721, :F => 1.172638117,   :p => 0.3287791551),
        )
        for (eff, exp_d) in expected
            r = filter(row -> row.Effect == eff, result.table)[1, :]
            @test r.DFn == exp_d[:DFn]
            @test r.DFd == exp_d[:DFd]
            @test isapprox(r.SSn, exp_d[:SSn], rtol = 1e-6)
            @test isapprox(r.SSd, exp_d[:SSd], rtol = 1e-6)
            @test isapprox(r.F, exp_d[:F], rtol = 1e-6)
            @test isapprox(r.p, exp_d[:p], rtol = 1e-6, atol = 1e-12)
        end
    end
end
