"""
    emmeans(result::AnovaResult; by=nothing, group=nothing, level=0.95, adjust=:none)

Compute estimated marginal means from an ANOVA result.
This method uses the data stored in the result object.

# Arguments
- `result::AnovaResult`: An `AnovaResult` object from `anova()`
- `by::Union{Symbol, Vector{Symbol}, Nothing}`: Effect(s) to compute marginal means for. 
  - `nothing` (default): Compute marginal means for all effects (all factors and their interactions)
  - `Symbol`: Compute marginal means for a single factor (e.g., `:time`)
  - `Vector{Symbol}`: Compute marginal means for an interaction (e.g., `[:time, :condition]`)
- `group::Union{Symbol, Vector{Symbol}, Nothing}`: Factor(s) to group results by for display. 
  - `nothing` (default): Show all results in a single table
  - `Symbol` or `Vector{Symbol}`: Group results by these factors (must be a subset of `by` factors)
  - When `group` is specified, results are displayed in separate sections for each group combination
- `level::Float64`: Confidence level for confidence intervals (default: 0.95 for 95% CI)
- `adjust::Symbol`: Method for confidence interval adjustment. Options: `:none` (default), `:bonferroni`, or `:sidak`

# Returns
An `EmmeansResult` object containing:
- `means::DataFrame`: Marginal means table with columns Effect, Level, N, Mean, SD, SE, Lower, Upper
- `anova::AnovaResult`: The original ANOVA result object
- `level::Float64`: Confidence level used for intervals
- `group::Union{Vector{Symbol}, Nothing}`: Grouping factors (if specified)

Note: The original data can be accessed via `result.anova.data`.

# Examples
```julia
result = anova(data, :dv, :id, within=[:time])
em = emmeans(result)                               # all effects
em = emmeans(result, by=:time)                     # single factor
em = emmeans(result, by=[:time, :condition])       # interaction
em = emmeans(result, by=[:time, :condition], group=:condition)  # grouped by condition
em = emmeans(result, by=:time, adjust=:bonferroni) # with correction
```
"""
function emmeans(
    result::AnovaResult;
    by::Union{Symbol,Vector{Symbol},Nothing} = nothing,
    group::Union{Symbol,Vector{Symbol},Nothing} = nothing,
    level::Float64 = 0.95,
    adjust::Symbol = :none,
)

    # Normalize by parameter (convert single Symbol to Vector)
    by = by isa Symbol ? [by] : by

    # validation
    adjustments = [:none, :bonferroni, :sidak]
    adjust ∉ adjustments &&
        throw(ArgumentError("adjust must be one of: $(join(adjustments, ", "))"))

    # factors
    all_factors_list = vcat(result.design.within_factors, result.design.between_factors)
    if !isnothing(by)
        for factor in by
            factor ∉ all_factors_list && throw(
                ArgumentError(
                    "Factor $factor not found in design. Available factors: $(join(all_factors_list, ", "))",
                ),
            )
        end
        # requested order
        requested_set = Set(by)
        remaining_factors = [f for f in all_factors_list if f ∉ requested_set]
        all_factors_list = vcat(by, remaining_factors)
    end

    # Normalize group parameter (convert single Symbol to Vector)
    group_normalized = if isnothing(group)
        nothing
    elseif group isa Symbol
        [group]
    else
        group
    end

    # Validate group parameter
    if !isnothing(group_normalized)
        if isnothing(by)
            throw(ArgumentError("group parameter requires by to be specified"))
        end
        group_set = Set(group_normalized)
        by_set = Set(by)
        if !issubset(group_set, by_set)
            throw(
                ArgumentError(
                    "group factors must be a subset of by factors. by: $(by), group: $(group_normalized)",
                ),
            )
        end
    end

    # Fit unified multivariate linear model (matches R's afex + emmeans multivariate model)
    mlm_model = _build_emmeans_mlm(result)

    # DataFrame for marginal means 
    means_data = DataFrame(
        Effect = String[],
        Level = String[],
        N = Int[],
        Mean = Float64[],
        SD = Float64[],
        SE = Float64[],
        Lower = Float64[],
        Upper = Float64[],
        error = Float64[],
    )

    # Only include grand mean if by is nothing (computing all effects)
    if isnothing(by)
        mean_row = _grand_mean(result, mlm_model, level)
        push!(means_data, mean_row)
    end

    # Marginal means: process only requested effect if by is specified, otherwise all effects
    effects_to_process = if isnothing(by)
        effect_list = Vector{Symbol}[]
        for n_factors = 1:length(all_factors_list)
            append!(effect_list, _combinations(all_factors_list, n_factors))
        end
        effect_list
    else # Process only requested effect(s) 
        [by]
    end

    all_factors_ordered = all_factors(result.design)
    for effect_factors in effects_to_process
        # Determine effect name: use user's order if by is specified, otherwise use design's order
        effect_name = if !isnothing(by)
            join(string.(by), " × ")
        else
            _effect_name(effect_factors, all_factors_ordered)
        end

        # Compute marginal means for each level combination
        grouped = groupby(result.data, effect_factors)
        n_levels = length(grouped)  # Number of levels for this effect

        # Determine factor order for Level string - must match Effect name order
        factor_order_for_level = if !isnothing(by)
            by  # User specified order
        else
            # Use same order as effect_name: all_factors_ordered order
            [f for f in all_factors_ordered if f in effect_factors]
        end

        # Sort groups by factor level order to match user-specified order
        # Get unique levels for each factor in order of first appearance
        level_orders = Dict{Symbol,Vector{Any}}()
        for factor in effect_factors
            unique_levels = unique(result.data[!, factor])
            level_orders[factor] = unique_levels
        end

        # Sort groups based on level order (lexicographic order across factors)
        sorted_groups = collect(grouped)
        if length(effect_factors) == 1
            # Single factor: sort by level order
            factor = effect_factors[1]
            level_order = level_orders[factor]
            sort!(sorted_groups, by = g -> findfirst(==(g[1, factor]), level_order))
        else
            # Multiple factors: sort lexicographically by factor order
            sort!(
                sorted_groups,
                by = g -> [findfirst(==(g[1, f]), level_orders[f]) for f in effect_factors],
            )
        end

        for group in sorted_groups
            level_parts = [string(group[1, f]) for f in factor_order_for_level]
            level_str = join(level_parts, ", ")

            # Aggregate to subject level for descriptive N and SD
            id_means = _aggregate_to_id_means(
                group,
                effect_factors,
                result.design,
                result.id,
                result.dv,
            )
            n_id = nrow(id_means)
            cell_sd = n_id > 1 ? std(id_means[!, result.dv]) : 0.0

            # Compute exact unweighted EMM, MLM SE, and integer residual df
            level_map =
                Dict{Symbol,String}(f => string(group[1, f]) for f in effect_factors)
            cell_mean, se = _mlm_emm_mean_se(mlm_model, level_map)
            df_error = mlm_model.df_err
            margin = _adjust_ci(se, df_error, adjust, n_levels, 1 - level)

            push!(
                means_data,
                (
                    Effect = effect_name,
                    Level = level_str,
                    N = n_id,
                    Mean = cell_mean,
                    SD = cell_sd,
                    SE = se,
                    Lower = cell_mean - margin,
                    Upper = cell_mean + margin,
                    error = se,
                ),
            )
        end
    end

    return EmmeansResult(means_data, result, level, group_normalized)
end

# ============================================================================
# Unified MLM Engine for Estimated Marginal Means & Pairwise Contrasts
# ============================================================================
# Fits the subject-level multivariate linear model Y = X * B + E (Type III / contr.sum
# between-subjects design matrix X and full within-subjects response matrix Y) and
# computes exact unweighted EMMs, SEs, and contrast SEs matching R's afex + emmeans
# (model = "multivariate") for all balanced and unbalanced designs, independent of
# any sphericity correction applied to the ANOVA table.
# ============================================================================

function _build_emmeans_mlm(result::AnovaResult)
    data = result.data
    dv = result.dv
    id = result.id
    between_factors = result.design.between_factors
    within_factors = result.design.within_factors

    # Build 1-row-per-subject DataFrame and response matrix Y (N × K)
    if isempty(within_factors)
        # Pure between-subjects: `data` already has 1 row per observation (supports reused ids across groups)
        subject_df = sort(data, id)
        Y = reshape(Float64.(subject_df[!, dv]), nrow(subject_df), 1)
    else
        ids = sort(unique(data[!, id]))
        subject_df = if isempty(between_factors)
            DataFrame(id => ids)
        else
            df_s = combine(groupby(data, id), [b => first => b for b in between_factors]...)
            sort!(df_s, id)
        end
        Y = _subject_condition_matrix(data, dv, id, within_factors; aggregate = true)
    end

    # Between-subjects contr.sum design matrix X (N × p_B)
    X, _ = _between_design_matrix(subject_df, between_factors)

    mlm = _fit_mlm_type3(X, Y)
    df_err = mlm.df_error
    Σ_E = (mlm.E' * mlm.E) / df_err

    # Precompute between-factor cell grid and corresponding design-matrix rows
    if isempty(between_factors)
        X_grid = ones(Float64, 1, 1)
        b_grid_strs = [Dict{Symbol,String}()]
    else
        b_level_lists = [sort(unique(subject_df[!, b])) for b in between_factors]
        b_combos = vec(collect(Iterators.product(b_level_lists...)))
        b_grid_df = DataFrame()
        for (j, b) in enumerate(between_factors)
            b_grid_df[!, b] = [c[j] for c in b_combos]
        end
        X_grid, _ = _between_design_matrix(b_grid_df, between_factors)
        b_grid_strs = [
            Dict{Symbol,String}(
                between_factors[j] => string(c[j]) for j in eachindex(between_factors)
            ) for c in b_combos
        ]
    end

    # Precompute within-factor cell grid matching _subject_condition_matrix column order
    # (lexicographical / row-major: last within factor varies fastest)
    w_grid_strs = if isempty(within_factors)
        [Dict{Symbol,String}()]
    else
        w_level_lists = [sort(unique(data[!, f])) for f in within_factors]
        [
            let combo = reverse(rev_combo)
                Dict{Symbol,String}(
                    within_factors[j] => string(combo[j]) for j in eachindex(within_factors)
                )
            end for rev_combo in Iterators.product(reverse(w_level_lists)...)
        ]
    end

    return (
        B_hat = mlm.B_hat,
        XtX_inv = mlm.XtX_inv,
        Σ_E = Σ_E,
        df_err = df_err,
        between_factors = between_factors,
        within_factors = within_factors,
        X_grid = X_grid,
        b_grid_strs = b_grid_strs,
        w_grid_strs = w_grid_strs,
        K = size(Y, 2),
    )
end

function _mlm_emm_weights(mlm_model, level_map::Dict{Symbol,String})
    # Between-subjects weight vector v (unweighted average over matching between cells)
    b_constraints = [
        (b, level_map[b]) for b in mlm_model.between_factors if haskey(level_map, b)
    ]
    b_rows = [
        r for (r, cell) in enumerate(mlm_model.b_grid_strs) if
        all(cell[b] == val for (b, val) in b_constraints)
    ]
    isempty(b_rows) && throw(
        ArgumentError("No between-subjects cells match level specification: $level_map"),
    )
    v = vec(mean(@view(mlm_model.X_grid[b_rows, :]); dims = 1))

    # Within-subjects weight vector w (unweighted average over matching within cells)
    w_constraints = [
        (f, level_map[f]) for f in mlm_model.within_factors if haskey(level_map, f)
    ]
    w_cols = [
        c for (c, cell) in enumerate(mlm_model.w_grid_strs) if
        all(cell[f] == val for (f, val) in w_constraints)
    ]
    isempty(w_cols) && throw(
        ArgumentError("No within-subjects cells match level specification: $level_map"),
    )
    w = zeros(Float64, mlm_model.K)
    w[w_cols] .= 1.0 / length(w_cols)

    return v, w
end

function _mlm_emm_mean_se(mlm_model, level_map::Dict{Symbol,String})
    v, w = _mlm_emm_weights(mlm_model, level_map)
    est = dot(v, mlm_model.B_hat * w)
    var_est = max(0.0, dot(v, mlm_model.XtX_inv * v) * dot(w, mlm_model.Σ_E * w))
    return est, sqrt(var_est)
end

function _mlm_contrast_se_df(
    mlm_model,
    level_i_map::Dict{Symbol,String},
    level_j_map::Dict{Symbol,String},
)
    v_i, w_i = _mlm_emm_weights(mlm_model, level_i_map)
    v_j, w_j = _mlm_emm_weights(mlm_model, level_j_map)

    XtX_vi = mlm_model.XtX_inv * v_i
    XtX_vj = mlm_model.XtX_inv * v_j
    Σ_wi = mlm_model.Σ_E * w_i
    Σ_wj = mlm_model.Σ_E * w_j

    var_diff = max(
        0.0,
        dot(v_i, XtX_vi) * dot(w_i, Σ_wi) +
        dot(v_j, XtX_vj) * dot(w_j, Σ_wj) -
        2.0 * dot(v_i, XtX_vj) * dot(w_i, Σ_wj),
    )
    return sqrt(var_diff), mlm_model.df_err
end

function _grand_mean(result::AnovaResult, mlm_model, level::Float64)
    grand_mean, grand_se = _mlm_emm_mean_se(mlm_model, Dict{Symbol,String}())
    df_grand = mlm_model.df_err
    n_id = result.design.n_id

    subj_means = if isempty(result.design.within_factors)
        result.data
    else
        combine(groupby(result.data, result.id), result.dv => mean => result.dv)
    end
    grand_sd = nrow(subj_means) > 1 ? std(subj_means[!, result.dv]) : 0.0

    # Grand mean has only 1 level, so no adjustment needed
    t_crit_grand = quantile(TDist(df_grand), (1 + level) / 2)
    margin_grand = t_crit_grand * grand_se

    return (
        Effect = "Grand Mean",
        Level = "Overall",
        N = n_id,
        Mean = grand_mean,
        SD = grand_sd,
        SE = grand_se,
        Lower = grand_mean - margin_grand,
        Upper = grand_mean + margin_grand,
        error = grand_se,
    )
end


function _aggregate_to_id_means(
    group::AbstractDataFrame,
    effect_factors::Vector{Symbol},
    design::DesignInfo,
    id::Symbol,
    dv::Symbol,
)
    all_within_in_effect =
        isempty(design.within_factors) ||
        all(f -> f in effect_factors, design.within_factors)
    all_within_in_effect && return group

    group_by_cols = unique(vcat([id], design.between_factors))
    return combine(groupby(group, group_by_cols), dv => mean => dv)
end
