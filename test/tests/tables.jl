@testset "Table formatting" begin
    @testset "anova_table formatting" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_between_2.csv"), DataFrame)
        result = anova(data, :dv, :subject; between = [:BF1])

        # Test different backends
        io = IOBuffer()
        anova_table(result; backend = :text, io = io)
        output = String(take!(io))
        @test occursin("ANOVA Table", output)
        @test occursin("BF1", output)

        io = IOBuffer()
        anova_table(result; backend = :markdown, io = io)
        output = String(take!(io))
        @test !isempty(output)

        io = IOBuffer()
        anova_table(result; backend = :latex, io = io)
        output = String(take!(io))
        @test !isempty(output)
    end

    @testset "anova_table options" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_between_2.csv"), DataFrame)
        result = anova(data, :dv, :subject; between = [:BF1])

        # Test include_intercept (only if intercept exists in table)
        has_intercept = "Intercept" in result.table.Effect
        if has_intercept
            io = IOBuffer()
            anova_table(result; include_intercept = true, io = io)
            output1 = String(take!(io))

            io = IOBuffer()
            anova_table(result; include_intercept = false, io = io)
            output2 = String(take!(io))
            @test length(output1) > length(output2)
        end

        # Test include_ss
        io = IOBuffer()
        anova_table(result; include_ss = true, io = io)
        output1 = String(take!(io))

        io = IOBuffer()
        anova_table(result; include_ss = false, io = io)
        output2 = String(take!(io))
        @test length(output1) != length(output2)

        # Test custom title
        io = IOBuffer()
        anova_table(result; title = "Custom Title", io = io)
        output = String(take!(io))
        @test occursin("Custom Title", output)
    end

    @testset "anova_table error cases" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_between_2.csv"), DataFrame)
        result = anova(data, :dv, :subject; between = [:BF1])

        @test_throws ArgumentError anova_table(result; backend = :invalid)
    end

    @testset "emmeans_table formatting" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_between_2.csv"), DataFrame)
        result = anova(data, :dv, :subject; between = [:BF1])
        em = emmeans(result)

        # Test different backends
        io = IOBuffer()
        emmeans_table(em; backend = :text, io = io)
        output = String(take!(io))
        @test occursin("Estimated Marginal Means", output)

        io = IOBuffer()
        emmeans_table(em; backend = :markdown, io = io)
        output = String(take!(io))
        @test !isempty(output)

        io = IOBuffer()
        emmeans_table(em; backend = :latex, io = io)
        output = String(take!(io))
        @test !isempty(output)
    end

    @testset "emmeans_table custom title" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_between_2.csv"), DataFrame)
        result = anova(data, :dv, :subject; between = [:BF1])
        em = emmeans(result)

        io = IOBuffer()
        emmeans_table(em; title = "Custom EMM Title", io = io)
        output = String(take!(io))
        @test occursin("Custom EMM Title", output)
    end

    @testset "emmeans_table error cases" begin
        data = CSV.read(joinpath(TEST_DATA_DIR, "data_between_2.csv"), DataFrame)
        result = anova(data, :dv, :subject; between = [:BF1])
        em = emmeans(result)

        @test_throws ArgumentError emmeans_table(em; backend = :invalid)
    end

    @testset "GG DF rounding in anova_table and no internal error col in emmeans_table" begin
        dm = CSV.read(
            joinpath(TEST_DATA_DIR, "data_mixed_unbalanced_BBWWW_2x2_2x3x2.csv"),
            DataFrame,
        )
        rm = anova(
            dm,
            :dv,
            :id;
            between = [:B1, :B2],
            within = [:W1, :W2, :W3],
            correction = :GG,
            effect_size = :ges,
        )
        io = IOBuffer()
        anova_table(rm; io = io)
        aov_out = String(take!(io))
        @test occursin("η²G", aov_out)
        # Corrected DF for W2 is ~1.02 (not 15-decimal float)
        @test occursin("1.02", aov_out)
        @test !occursin("1.01793", aov_out)

        em = emmeans(rm; by = [:B1, :W1])
        io2 = IOBuffer()
        emmeans_table(em; io = io2)
        em_out = String(take!(io2))
        @test !occursin("error", em_out)
    end
end
