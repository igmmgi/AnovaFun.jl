"""
    pairwise(emmeans_result::EmmeansResult; simple=nothing, adjust=:none)

Compute pairwise comparisons from an emmeans result.
Matches R's `pairs()` function from the emmeans package.

# Arguments
- `emmeans_result::EmmeansResult`: `EmmeansResult` object from `emmeans()`
- `simple::Union{Symbol, Nothing}`: Simple contrasts specification (default: `nothing`):
  - `nothing`: All pairwise comparisons across all cell means (like R's `pairs(em)`)
  - `:each`: Simple contrasts for each factor within levels of other factors
  - `:FactorName`: Simple contrasts for specified factor within levels of other factors
- `adjust::Symbol`: Method for p-value and confidence interval adjustment. Options: `:none` (default), `:bonferroni`, `:holm`, or `:sidak`

# Returns
A `PairwiseResult` object containing:
- `table::DataFrame`: Pairwise comparison results with columns:
  - `Context`: Conditioning context (e.g., "CurrentCongruency = Congruent") for simple contrasts
  - `Effect`: Name of the effect being compared  
  - `Contrast`: Description of the comparison (e.g., "Level1 - Level2")
  - `Estimate`: Mean difference
  - `SE`: Standard error of the difference
  - `df`: Degrees of freedom
  - `t`: t-statistic
  - `p`: Unadjusted p-value
  - `p_adj`: Adjusted p-value (if adjustment method specified)
  - `Lower`: Lower bound of confidence interval
  - `Upper`: Upper bound of confidence interval

The confidence level is taken from `emmeans_result.level`.

# Examples
```julia
result = anova(data, :dv, :id, within=[:A, :B])
em = emmeans(result, by=[:A, :B])

# All pairwise comparisons across all cell means
pw = pairwise(em)

# Simple contrasts for factor A within levels of B
pw = pairwise(em, simple=:A)

# Simple contrasts for each factor
pw = pairwise(em, simple=:each)

# With p-value correction
pw = pairwise(em, adjust=:bonferroni)
```
"""
function pairwise(
    em::EmmeansResult;
    simple::Union{Symbol,Nothing} = nothing,
    adjust::Symbol = :none,
)
    table = _pairs(em.means, em.anova, simple, adjust, em.level)
    return PairwiseResult(table)
end

# Compute pairwise comparisons from emmeans result
function _pairs(
    means::DataFrame,
    anova::AnovaResult,
    simple::Union{Symbol,Nothing},
    adjust::Symbol,
    level::Float64,
)

    adjustments = [:none, :bonferroni, :holm, :sidak]
    adjust ∉ adjustments &&
        throw(ArgumentError("adjust must be one of: $(join(adjustments, ", "))"))

    results = DataFrame(
        Context = String[],
        Effect = String[],
        Contrast = String[],
        Estimate = Float64[],
        SE = Float64[],
        df = Int[],
        t = Float64[],
        p = Float64[],
        p_adj = Float64[],
        Lower = Float64[],
        Upper = Float64[],
    )

    mlm_model = _build_emmeans_mlm(anova)

    if isnothing(simple) # Mode 1: All pairwise comparisons across all cell means
        _process_all_pairwise!(results, means, mlm_model, adjust, level)
    elseif simple == :each # Mode 2: Simple contrasts for each factor
        _process_simple_each!(results, means, mlm_model, adjust, level)
    else # Mode 3: Simple contrasts for specific factor
        _process_simple_factor!(results, means, mlm_model, simple, adjust, level)
    end

    return results
end

function _adjust_pvalues(p_values::Vector{Float64}, method::Symbol, n_comparisons::Int)
    method == :none && return copy(p_values)
    method == :bonferroni && return min.(p_values .* n_comparisons, 1.0)
    method == :sidak && return min.(1.0 .- (1.0 .- p_values) .^ n_comparisons, 1.0)
    if method == :holm
        m = length(p_values)
        order = sortperm(p_values)
        adj = Vector{Float64}(undef, m)
        running_max = 0.0
        for (rank, idx) in enumerate(order)
            running_max = max(running_max, min(1.0, p_values[idx] * (m - rank + 1)))
            adj[idx] = running_max
        end
        return adj
    end
end

# Get the highest-order effect (the one with most factors, typically the interaction)
function _get_highest_order_effect(means::DataFrame)::String
    unique_effects = filter(e -> e != "Grand Mean", unique(means.Effect))
    isempty(unique_effects) && return ""

    # Count factors in each effect (by counting " × ")
    factor_counts = [(e, count("×", e) + 1) for e in unique_effects]
    sort!(factor_counts, by = x -> x[2], rev = true)
    return factor_counts[1][1]
end

# Mode 1: All pairwise comparisons across all cell means
function _process_all_pairwise!(
    results::DataFrame,
    means::DataFrame,
    mlm_model,
    adjust::Symbol,
    level::Float64,
)
    effect = _get_highest_order_effect(means)
    isempty(effect) && return

    effect_data = filter(row -> row.Effect == effect, means)
    nrow(effect_data) < 2 && return

    comparisons = _generate_pairwise_comparisons(effect_data, effect, mlm_model)
    _add_comparison_results!(results, comparisons, "", effect, adjust, level)
end

# Mode 2: Simple contrasts for each factor
function _process_simple_each!(
    results::DataFrame,
    means::DataFrame,
    mlm_model,
    adjust::Symbol,
    level::Float64,
)
    effect = _get_highest_order_effect(means)
    isempty(effect) && return

    effect_factors = _parse_effect_name(effect)
    length(effect_factors) < 1 && return

    # For each factor, compute simple contrasts
    for simple_factor in effect_factors
        _process_simple_factor!(results, means, mlm_model, simple_factor, adjust, level)
    end
end

# Mode 3: Simple contrasts for specific factor within levels of other factors
function _process_simple_factor!(
    results::DataFrame,
    means::DataFrame,
    mlm_model,
    simple_factor::Symbol,
    adjust::Symbol,
    level::Float64,
)
    effect = _get_highest_order_effect(means)
    isempty(effect) && return

    effect_factors = _parse_effect_name(effect)

    # Validate that simple_factor is in the effect
    if simple_factor ∉ effect_factors
        available = join(string.(effect_factors), ", ")
        throw(
            ArgumentError(
                "Factor '$simple_factor' not found in effect. Available: $available",
            ),
        )
    end

    # If only one factor, no conditioning needed
    if length(effect_factors) == 1
        _process_all_pairwise!(results, means, mlm_model, adjust, level)
        return
    end

    effect_data = filter(row -> row.Effect == effect, means)
    conditioning_factors = filter(f -> f != simple_factor, effect_factors)

    # Get unique levels of conditioning factors
    conditioning_levels = _get_conditioning_levels(effect_data, conditioning_factors)

    for cond_level in conditioning_levels
        # Filter data to this conditioning level
        filtered_data =
            _filter_by_conditioning(effect_data, conditioning_factors, cond_level)
        nrow(filtered_data) < 2 && continue

        # Create context string (e.g., "CurrentCongruency = Congruent")
        context = _format_context(conditioning_factors, cond_level)

        # Generate comparisons for this subset
        # Use the full effect name for proper SE calculation (level names are in interaction format)
        comparisons = _generate_pairwise_comparisons(filtered_data, effect, mlm_model)
        _add_comparison_results!(
            results,
            comparisons,
            context,
            string(simple_factor),
            adjust,
            level,
        )
    end
end

# Get unique combinations of conditioning factor levels
function _get_conditioning_levels(
    effect_data::DataFrame,
    conditioning_factors::Vector{Symbol},
)
    levels_list = Vector{Vector{String}}()

    for row in eachrow(effect_data)
        level_parts = strip.(split(row.Level, ","))
        effect_factors = _parse_effect_name(row.Effect)

        # Extract values for conditioning factors only
        cond_values = String[]
        for (i, factor) in enumerate(effect_factors)
            if factor in conditioning_factors
                push!(cond_values, level_parts[i])
            end
        end

        if cond_values ∉ levels_list
            push!(levels_list, cond_values)
        end
    end

    return levels_list
end

# Filter effect data by conditioning level
function _filter_by_conditioning(
    effect_data::DataFrame,
    conditioning_factors::Vector{Symbol},
    cond_level::Vector{String},
)
    return filter(effect_data) do row
        level_parts = strip.(split(row.Level, ","))
        effect_factors = _parse_effect_name(row.Effect)

        cond_idx = 1
        for (i, factor) in enumerate(effect_factors)
            if factor in conditioning_factors
                if level_parts[i] != cond_level[cond_idx]
                    return false
                end
                cond_idx += 1
            end
        end
        return true
    end
end

# Format context string for simple contrasts
function _format_context(
    conditioning_factors::Vector{Symbol},
    cond_level::Vector{String},
)::String
    parts =
        [string(f) * " = " * cond_level[i] for (i, f) in enumerate(conditioning_factors)]
    return join(parts, ", ")
end

function _generate_pairwise_comparisons(
    effect_data::DataFrame,
    effect::String,
    mlm_model,
)
    comparisons = []
    n_levels = nrow(effect_data)

    for i = 1:n_levels
        for j = (i+1):n_levels
            comp = _single_comparison(effect_data[i, :], effect_data[j, :], effect, mlm_model)
            push!(comparisons, comp)
        end
    end

    return comparisons
end

function _add_comparison_results!(
    results::DataFrame,
    comparisons::Vector,
    context::String,
    effect_name::String,
    adjust::Symbol,
    level::Float64,
)
    isempty(comparisons) && return

    alpha = 1 - level
    n_comparisons = length(comparisons)
    p_values = [c.p for c in comparisons]
    p_adjusted = _adjust_pvalues(p_values, adjust, n_comparisons)

    for (i, comp) in enumerate(comparisons)
        margin = _adjust_ci(comp.se, comp.df, adjust, n_comparisons, alpha)
        push!(
            results,
            (
                Context = context,
                Effect = effect_name,
                Contrast = comp.contrast,
                Estimate = comp.estimate,
                SE = comp.se,
                df = comp.df,
                t = comp.t,
                p = comp.p,
                p_adj = p_adjusted[i],
                Lower = comp.estimate - margin,
                Upper = comp.estimate + margin,
            ),
        )
    end
end

function _single_comparison(level_i, level_j, effect::String, mlm_model)
    level_i_map = _parse_level_name(String(level_i.Level), effect)
    level_j_map = _parse_level_name(String(level_j.Level), effect)

    (isnothing(level_i_map) || isnothing(level_j_map)) && throw(
        ArgumentError(
            "Could not parse level labels '$(level_i.Level)' / '$(level_j.Level)' for effect '$effect'.",
        ),
    )

    estimate = level_i.Mean - level_j.Mean
    se_diff, df_for_comparison = _mlm_contrast_se_df(mlm_model, level_i_map, level_j_map)

    t_stat = if se_diff > 0.0
        estimate / se_diff
    else
        estimate == 0.0 ? 0.0 : sign(estimate) * Inf
    end
    p = if se_diff > 0.0
        2 * cdf(TDist(df_for_comparison), -abs(t_stat))
    else
        estimate == 0.0 ? 1.0 : 0.0
    end
    contrast = "$(level_i.Level) - $(level_j.Level)"

    return (
        effect = effect,
        contrast = contrast,
        estimate = estimate,
        se = se_diff,
        df = df_for_comparison,
        t = t_stat,
        p = p,
    )
end

# Helper function to parse level name and extract factor values
# For simple effects: "F1_L1" -> Dict(:WF1 => "F1_L1")
# For interactions: "F1_L1, G1_L1" -> Dict(:WF1 => "F1_L1", :BF1 => "G1_L1")
function _parse_level_name(level_name::String, effect::String)
    # Parse effect to get factor names
    factor_names = Symbol.(strip.(split(effect, " × ")))

    # Parse level name into parts
    level_parts = strip.(split(level_name, ","))

    # Must have same number of parts as factors
    if length(level_parts) != length(factor_names)
        return nothing
    end

    # Build dictionary mapping factors to their level values
    factor_to_level = Dict{Symbol,String}()
    for (factor, level_value) in zip(factor_names, level_parts)
        factor_to_level[factor] = level_value
    end

    return factor_to_level
end
