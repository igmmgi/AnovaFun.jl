# Shared two/one-tailed p-value computation for t-tests
function _ttest_pvalue(t::Real, df::Real, tail::Symbol)
    dist = TDist(df)
    if tail == :both
        return 2 * (1 - cdf(dist, abs(t)))
    elseif tail == :left
        return cdf(dist, t)
    elseif tail == :right
        return 1 - cdf(dist, t)
    else
        error("tail must be :both, :left, or :right, got :$tail")
    end
end

"""
    paired_ttest(x::AbstractVector, y::AbstractVector; tail::Symbol = :both)

Compute paired t-test with degrees of freedom, t-statistic, p-value, and Cohen's `dz`.
`tail` may be `:both` (default), `:left` (A < B), or `:right` (A > B).
"""
function paired_ttest(x::AbstractVector, y::AbstractVector; tail::Symbol = :both)
    length(x) == length(y) || error("Paired t-test requires equal sample sizes")

    n = length(x)
    n < 2 && return (df = NaN, t = NaN, p = NaN, dz = NaN)

    df = n - 1
    diff = x .- y
    mean_diff = mean(diff)
    std_diff = std(diff; corrected = true)

    t = if std_diff == 0.0
        mean_diff == 0.0 ? NaN : Inf * sign(mean_diff)
    else
        mean_diff / (std_diff / sqrt(n))
    end

    (isnan(t) || isinf(t)) && return (df = df, t = t, p = NaN, dz = NaN)

    dz = abs(mean_diff / std_diff)
    p = _ttest_pvalue(t, df, tail)
    return (df = df, t = t, p = p, dz = dz)
end

"""
    independent_ttest(x::AbstractVector, y::AbstractVector; tail::Symbol = :both, var_equal::Bool = true)

Compute an independent-samples t-test returning `(df, t, p, d)`.
Set `var_equal = false` for Welch's t-test (matching R's `t.test(..., var.equal = FALSE)`).
"""
function independent_ttest(
    x::AbstractVector,
    y::AbstractVector;
    tail::Symbol = :both,
    var_equal::Bool = true,
)
    n_A, n_B = length(x), length(y)
    (n_A < 2 || n_B < 2) &&
        error("Independent t-test requires at least 2 observations per group")

    mean_x, mean_y = mean(x), mean(y)
    var_x = var(x; corrected = true)
    var_y = var(y; corrected = true)

    if var_equal
        df = n_A + n_B - 2
        pooled_var = ((n_A - 1) * var_x + (n_B - 1) * var_y) / df
        se_sq = pooled_var * (1 / n_A + 1 / n_B)
        denom_sd = sqrt(pooled_var)
    else
        vx = var_x / n_A
        vy = var_y / n_B
        se_sq = vx + vy
        df = se_sq > 0.0 ? se_sq^2 / (vx^2 / (n_A - 1) + vy^2 / (n_B - 1)) : Float64(n_A + n_B - 2)
        denom_sd = sqrt((var_x + var_y) / 2)
    end

    t = if se_sq == 0.0
        mean_x == mean_y ? NaN : Inf * sign(mean_x - mean_y)
    else
        (mean_x - mean_y) / sqrt(se_sq)
    end

    (isnan(t) || isinf(t)) && return (df = df, t = t, p = NaN, d = NaN)

    d = denom_sd == 0.0 ? NaN : abs((mean_x - mean_y) / denom_sd)
    p = _ttest_pvalue(t, df, tail)
    return (df = df, t = t, p = p, d = d)
end

"""
    paired_ttest(df::AbstractDataFrame, col::Symbol; by::Symbol, id = nothing, levels = nothing, tail::Symbol = :both)

Convenience method for paired t-test from a DataFrame.
Pass `id = :subject` to aggregate and align pairs by participant ID before testing.
"""
function paired_ttest(
    df::AbstractDataFrame,
    col::Symbol;
    by::Symbol,
    id::Union{Symbol,Nothing} = nothing,
    levels = nothing,
    tail::Symbol = :both,
)
    groups = isnothing(levels) ? sort(unique(df[!, by])) : levels
    length(groups) == 2 || error(
        "Expected 2 groups in column :$by, got $(length(groups)). Use `levels` to specify which pair to compare.",
    )

    if !isnothing(id)
        sub = filter(row -> row[by] == groups[1] || row[by] == groups[2], df)
        agg = combine(groupby(sub, [id, by]), col => mean => col)
        g1 = sort(filter(row -> row[by] == groups[1], agg), id)
        g2 = sort(filter(row -> row[by] == groups[2], agg), id)
        if g1[!, id] != g2[!, id]
            throw(
                ArgumentError(
                    "Subjects in column :$id are not matched across both levels of :$by ($(groups[1]) vs $(groups[2])).",
                ),
            )
        end
        return paired_ttest(g1[!, col], g2[!, col]; tail = tail)
    end

    x = df[df[!, by] .== groups[1], col]
    y = df[df[!, by] .== groups[2], col]
    return paired_ttest(x, y; tail = tail)
end

"""
    independent_ttest(df::AbstractDataFrame, col::Symbol; by::Symbol, levels = nothing, tail::Symbol = :both, var_equal::Bool = true)

Convenience method for independent-samples t-test from a DataFrame.
"""
function independent_ttest(
    df::AbstractDataFrame,
    col::Symbol;
    by::Symbol,
    levels = nothing,
    tail::Symbol = :both,
    var_equal::Bool = true,
)
    groups = isnothing(levels) ? sort(unique(df[!, by])) : levels
    length(groups) == 2 || error(
        "Expected 2 groups in column :$by, got $(length(groups)). Use `levels` to specify which pair to compare.",
    )
    x = df[df[!, by] .== groups[1], col]
    y = df[df[!, by] .== groups[2], col]
    return independent_ttest(x, y; tail = tail, var_equal = var_equal)
end
