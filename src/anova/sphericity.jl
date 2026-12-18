"""
    sphericity_check(result::AnovaResult)

Mauchly's test for sphericity for within-subjects designs with factor with more than two levels.

Tests whether the assumption of sphericity holds in repeated measures ANOVA. Sphericity
requires that the variances of the differences between all pairs of within-subject conditions
are equal.

# Arguments
- `result::AnovaResult`: ANOVA result object 

# Returns
A `DataFrame` with columns:
- `Effect`: Name of the within-subjects effect
- `W`: Mauchly's W statistic
- `p`: p-value

# Examples
```julia
result = anova(data, :dv, :subject, within=[:time])
sphericity_check(result)
```
"""
function sphericity_check(result::AnovaResult)

    wf = within_factors(result)
    bf = between_factors(result)
    isempty(wf) && throw(
        ArgumentError("Sphericity test requires at least one within-subjects factor."),
    )

    # Compute Mauchly's test for every effect involving at least one within-subjects factor
    # (matching R car::Anova / afex, where B × W shares the W error stratum).
    results = DataFrame(Effect = String[], W = Float64[], p = Float64[])

    for row in eachrow(result.table)
        wf_sub = _effect_within_factors(row.Effect, wf)
        isempty(wf_sub) && continue
        W, p = _mauchly_test(
            result.data,
            result.dv,
            result.id,
            wf_sub;
            between_factors = bf,
            all_within_factors = wf,
        )
        push!(results, (Effect = row.Effect, W = W, p = p))
    end

    return results
end


"""
    sphericity_correction(result::AnovaResult; type::Symbol=:GG)

Apply sphericity correction to an existing ANOVA result.

This function applies Greenhouse-Geisser or Huynh-Feldt correction to within-subjects effects
in an ANOVA result. This is useful if you want to apply a different correction method than
was used initially, or if you want to apply correction to a result that was computed without it.

# Arguments
- `result::AnovaResult`: ANOVA result object to apply correction to
- `type::Symbol`: Correction type. Options: `:GG` (Greenhouse-Geisser, default) or `:HF` (Huynh-Feldt)

# Returns
A new `AnovaResult` object with sphericity correction applied. The correction modifies:
- `ε` (epsilon) column: Added or updated with correction factor
- `DFn` and `DFd`: Adjusted by epsilon (may become non-integer)
- `p`: Recalculated using corrected degrees of freedom
- `MSE`: Recalculated based on corrected `DFd`

# Examples
```julia
# Run ANOVA without correction
result = anova(data, :dv, :subject, within=[:time], correction=:none)
result_gg = sphericity_correction(result, type=:GG) # Greenhouse-Geisser correction
result_hf = sphericity_correction(result, type=:HF) # Huynh-Feldt correction
```

# Note
This function requires at least one within-subjects factor. For between-subjects designs,
this function will return the result unchanged.
"""
function sphericity_correction(result::AnovaResult; type::Symbol = :GG)
    type ∉ [:GG, :HF] && throw(ArgumentError("type must be :GG or :HF"))

    within_factors = result.design.within_factors
    isempty(within_factors) && return result

    corrected_table = copy(result.table)
    _sphericity_correction!(
        corrected_table,
        result.data,
        result.dv,
        result.id,
        within_factors,
        type,
        result.design.between_factors,
    )

    return AnovaResult(
        result.data,
        result.dv,
        result.id,
        corrected_table,
        result.design,
        result.model,
    )
end


function _mauchly_test(
    data::DataFrame,
    dv::Symbol,
    id::Symbol,
    factors::Vector{Symbol};
    between_factors::Vector{Symbol} = Symbol[],
    all_within_factors::Vector{Symbol} = factors,
)
    components = _get_sphericity_components(
        data,
        dv,
        id,
        factors;
        between_factors = between_factors,
        all_within_factors = all_within_factors,
    )
    isnothing(components) && return PERFECT_SPHERICITY_W, PERFECT_SPHERICITY_P

    u_matrix, n_contrasts, df, n_conditions = components

    # Sphericity test requires at least 2 degrees of freedom (n_contrasts >= 2)
    # For n_contrasts = 1 (2 levels), sphericity is automatically satisfied
    if n_contrasts < MIN_DF_FOR_SPHERICITY
        return PERFECT_SPHERICITY_W, PERFECT_SPHERICITY_P  # Sphericity automatically satisfied (W=1.0, p=1.0)
    end

    # Bartlett-corrected chi-square approximation (matches R stats:::mauchly.test.SSD)
    det_u = det(u_matrix)
    trace_u = tr(u_matrix)
    logW = log(det_u) - n_contrasts * log(trace_u / n_contrasts)
    W = exp(logW)

    rho = 1.0 - (2 * n_contrasts^2 + n_contrasts + 2) / (6 * n_contrasts * df)
    w2 =
        (n_contrasts + 2) *
        (n_contrasts - 1) *
        (n_contrasts - 2) *
        (2 * n_contrasts^3 + 6 * n_contrasts^2 + 3 * n_conditions + 2) /
        (288 * (df * n_contrasts * rho)^2)

    z = -df * rho * logW
    f = n_contrasts * (n_contrasts + 1) / 2 - 1
    f <= 0 && return PERFECT_SPHERICITY_W, PERFECT_SPHERICITY_P

    Pr1 = 1.0 - cdf(Chisq(f), z)
    Pr2 = 1.0 - cdf(Chisq(f + 4), z)
    p_value = clamp(Pr1 + w2 * (Pr2 - Pr1), 0.0, 1.0)

    return W, p_value
end


function _get_sphericity_components(
    data::DataFrame,
    dv::Symbol,
    id::Symbol,
    factors::Vector{Symbol};
    between_factors::Vector{Symbol} = Symbol[],
    all_within_factors::Vector{Symbol} = factors,
)
    isempty(factors) && return nothing
    within_levels = _factor_levels(all_within_factors, data)
    df_w = prod(within_levels[f] - 1 for f in factors; init = 1)

    # Sphericity test requires at least 2 degrees of freedom (df_w >= 2).
    # For df_w = 1 (e.g., 2-level factor or 2×2 interaction), sphericity holds automatically.
    df_w < MIN_DF_FOR_SPHERICITY && return nothing

    # Build full subject × within-condition matrix Y (N × K) and between-subjects design matrix X
    Y = _subject_condition_matrix(data, dv, id, all_within_factors; aggregate = true)
    if isempty(between_factors)
        X = ones(Float64, size(Y, 1), 1)
    else
        subject_df = combine(groupby(data, vcat([id], between_factors)), dv => mean => dv)
        sort!(subject_df, id)
        X, _ = _between_design_matrix(subject_df, between_factors)
    end
    mlm = _fit_mlm_type3(X, Y)

    # Project residual matrix E onto exact orthonormal within-subjects contrast subspace P (K × df_w)
    P = _within_projection_matrix(all_within_factors, factors, within_levels)
    EP = mlm.E * P
    u_matrix = EP' * EP

    n_contrasts = size(P, 2)
    n_conditions = size(P, 1)
    df = mlm.df_error

    return u_matrix, n_contrasts, df, n_conditions
end

function _effect_within_factors(
    effect_name::String,
    within_factors::Vector{Symbol},
)::Vector{Symbol}
    effect_name == "Intercept" && return Symbol[]
    isempty(within_factors) && return Symbol[]
    return [f for f in _parse_effect_name(effect_name) if f in within_factors]
end

function _is_within_effect_in_table(effect_name::String, within_factors::Vector{Symbol})

    effect_name == "Intercept" && return false # skip intercept

    # Parse effect name to get factors
    effect_factors = _parse_effect_name(effect_name)

    # Check if all factors in the effect are within-subjects factors
    return !isempty(effect_factors) && all(f in within_factors for f in effect_factors)
end

function _compute_epsilon(
    u_matrix::Matrix{Float64},
    n_contrasts::Int,
    df::Int,
    type::Symbol,
)

    # calculate GG epsilon as needed for both
    trace_u = tr(u_matrix)
    sum_squared_elements = sum(u_matrix .* u_matrix')
    gg_epsilon = trace_u^2 / (n_contrasts * sum_squared_elements)

    type == :GG && return gg_epsilon

    # else must be HF
    n_subjects = df + 1
    numerator = n_subjects * n_contrasts * gg_epsilon - 2
    denominator = n_contrasts * (n_subjects - 1 - n_contrasts * gg_epsilon)
    hf_epsilon = numerator / denominator
    return min(1.0, hf_epsilon)  # Cap at 1.0
end

function _sphericity_correction!(
    table::DataFrame,
    data::DataFrame,
    dv::Symbol,
    id::Symbol,
    within_factors::Vector{Symbol},
    type::Symbol,
    between_factors::Vector{Symbol} = Symbol[],
)
    type ∉ [:GG, :HF] && throw(ArgumentError("type must be :GG or :HF"))

    # Initialize epsilon column
    table[!, :ε] = fill(NaN, nrow(table))

    # Set values for Intercept (no correction needed, if present)
    intercept_idx = findfirst(table.Effect .== "Intercept")
    !isnothing(intercept_idx) && (table[intercept_idx, :ε] = 1.0)

    # Convert DFn and DFd to Float64 to allow corrected (non-integer) values
    eltype(table.DFn) <: Integer && (table[!, :DFn] = Float64.(table.DFn))
    eltype(table.DFd) <: Integer && (table[!, :DFd] = Float64.(table.DFd))

    # Apply corrections to every effect involving at least one within-subjects factor
    # (pure within effects AND mixed B × W interactions, matching R car::Anova / afex).
    for idx = 1:nrow(table)
        effect_name = table[idx, :Effect]
        wf_sub = _effect_within_factors(effect_name, within_factors)
        isempty(wf_sub) && continue

        components = _get_sphericity_components(
            data,
            dv,
            id,
            wf_sub;
            between_factors = between_factors,
            all_within_factors = within_factors,
        )

        if isnothing(components)
            table[idx, :ε] = 1.0  # df_w = 1, sphericity holds automatically
            continue
        end

        u_matrix, n_contrasts, df, _ = components
        epsilon = _compute_epsilon(u_matrix, n_contrasts, df, type)

        # Apply corrections
        F = table[idx, :F]
        df1 = table[idx, :DFn]
        df2 = table[idx, :DFd]

        table[idx, :ε] = epsilon
        table[idx, :p] = 1.0 - cdf(FDist(df1 * epsilon, df2 * epsilon), F)
        table[idx, :DFn] = df1 * epsilon
        table[idx, :DFd] = df2 * epsilon
        table[idx, :MSE] = table[idx, :SSd] / table[idx, :DFd]
    end

    return table
end
