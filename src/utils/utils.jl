"""
    aggregate(data, dv, id, within, between)

Aggregate data to cell means per subject and condition combination.
This collapses the data to one value per subject × condition for ANOVA calculations.

# Arguments
- `data::AbstractDataFrame`: Input data
- `dv::Symbol`: Dependent variable name
- `id::Symbol`: Subject identifier name
- `within::Union{AbstractVector{Symbol}, Nothing}`: Within-subjects factors
- `between::Union{AbstractVector{Symbol}, Nothing}`: Between-subjects factors

# Returns
- `DataFrame`: Aggregated data with one row per subject × condition combination
"""
function aggregate(
    data::AbstractDataFrame,
    dv::Symbol,
    id::Symbol,
    within::Union{AbstractVector{Symbol},Nothing},
    between::Union{AbstractVector{Symbol},Nothing},
)::DataFrame
    # group by id + between/within factors, and compute dv mean, to give 1 value per id × condition combination
    group_vars = vcat([id], something(between, Symbol[]), something(within, Symbol[]))
    return combine(groupby(data, group_vars), dv => mean => dv)
end

# helpers for effect names + effect name parsing
# Create effect name using a reference order (for maintaining user's factor order)
# If reference_order is empty or not provided, falls back to sorted order
function _effect_name(
    effect_factors::Vector{Symbol},
    reference_order::Vector{Symbol} = Symbol[],
)::String
    length(effect_factors) == 1 && return string(first(effect_factors))

    # If no reference order provided, use sorted order (default behavior)
    if isempty(reference_order)
        return join(string.(sort(effect_factors)), " × ")
    end

    # Use the order from reference_order, but only include factors that are in effect_factors
    ordered_factors = [f for f in reference_order if f in effect_factors]
    # If some factors aren't in reference_order, add them at the end (sorted)
    missing_factors = [f for f in effect_factors if f ∉ reference_order]
    if !isempty(missing_factors)
        ordered_factors = vcat(ordered_factors, sort(missing_factors))
    end
    return join(string.(ordered_factors), " × ")
end

_parse_effect_name(e::String)::Vector{Symbol} = Symbol.(strip.(split(e, " × ")))

# generate all combinations of k elements from a list
function _combinations(arr::AbstractVector{T}, k::Int) where {T}
    k == 0 && return [T[]]
    k > length(arr) && return Vector{T}[]

    result = Vector{T}[]
    for i = 1:(length(arr)-k+1)
        for combo in _combinations(arr[(i+1):end], k - 1)
            push!(result, vcat([arr[i]], combo))
        end
    end
    return result
end

# adjust interval margins
function _adjust_ci(se::Float64, df::Int, method::Symbol, n::Int, alpha::Float64)
    if method == :none
        t_crit = quantile(TDist(df), 1 - alpha / 2)
        return t_crit * se
    elseif method == :bonferroni || method == :holm
        # Matches R's emmeans: Holm p-values pair with Bonferroni simultaneous CIs
        t_crit = quantile(TDist(df), 1 - (alpha / (2 * n)))
        return t_crit * se
    elseif method == :sidak
        adjusted_alpha = 1 - (1 - alpha)^(1 / n)
        t_crit = quantile(TDist(df), 1 - adjusted_alpha / 2)
        return t_crit * se
    end
end

# Helper: Get ANOVA table row info for an effect (DFn, DFd, MSE)
# Works with both AnovaResult objects and ANOVA table DataFrames
function _get_anova_row_info(source::Union{AnovaResult,DataFrame}, effect_name::String)
    # Extract the ANOVA table
    table = source isa AnovaResult ? source.table : source

    effect_row = findfirst(row -> row.Effect == effect_name, eachrow(table))
    isnothing(effect_row) && return nothing

    dfn = table[effect_row, :DFn]
    dfd = table[effect_row, :DFd]
    mse = table[effect_row, :MSE]

    return (dfn = dfn, dfd = dfd, mse = mse)
end

# Build a subject×condition matrix for multivariate ANOVA computations
function _subject_condition_matrix(
    data::AbstractDataFrame,
    dv::Symbol,
    id::Symbol,
    effect_factors::Vector{Symbol};
    aggregate::Bool = true,
)
    # Get unique subjects and condition levels
    ids = sort(unique(data[!, id]))
    condition_levels = [sort(unique(data[!, f])) for f in effect_factors]
    n_id = length(ids)
    n_conditions = prod(length(levels) for levels in condition_levels)

    # Initialize matrix
    Y = zeros(Float64, n_id, n_conditions)

    # Build index maps (lexicographical / row-major order: last factor varies fastest,
    # matching kron(M_1, M_2, ..., M_m) in multivariate contrast projections)
    id_map = Dict{eltype(ids),Int}(id_val => idx for (idx, id_val) in enumerate(ids))
    cond_map = Dict{Tuple,Int}()
    cond_labels = Vector{String}(undef, n_conditions)
    sizehint!(cond_map, n_conditions)
    for (idx, rev_combo) in enumerate(Iterators.product(reverse(condition_levels)...))
        combo = reverse(rev_combo)
        cond_map[combo] = idx
        cond_labels[idx] =
            join(["$(effect_factors[k])=$(combo[k])" for k in eachindex(effect_factors)], ", ")
    end

    if aggregate
        data_sums = zeros(Float64, n_id, n_conditions)
        data_counts = zeros(Int, n_id, n_conditions)

        id_col = data[!, id]
        dv_col = data[!, dv]
        factor_cols = [data[!, f] for f in effect_factors]

        for i = 1:nrow(data)
            id_idx = id_map[id_col[i]]
            cond_key = Tuple(factor_cols[j][i] for j = 1:length(effect_factors))
            cond_idx = cond_map[cond_key]
            data_sums[id_idx, cond_idx] += dv_col[i]
            data_counts[id_idx, cond_idx] += 1
        end

        for i = 1:n_id, j = 1:n_conditions
            count = data_counts[i, j]
            count == 0 && throw(
                ArgumentError(
                    "Missing data for subject $(ids[i]) in condition ($(cond_labels[j]))",
                ),
            )
            Y[i, j] = data_sums[i, j] / count
        end
    else
        # Direct assignment (assumes one value per cell, used in multivariate error SS)
        for row in eachrow(data)
            id_idx = id_map[row[id]]
            cond_key = Tuple(row[f] for f in effect_factors)
            cond_idx = get(cond_map, cond_key, nothing)
            if !isnothing(cond_idx)
                Y[id_idx, cond_idx] = row[dv]
            end
        end
    end

    return Y
end

"""
    errorbar_limits!(result, errorbars)

Add error bar distances from mean to the EmmeansResult (mutating).

Adds an `error` column to `result.means` with the symmetrical distance from the mean 
(error bars extend Mean ± error).

# Arguments
- `result::EmmeansResult`: The emmeans result (will be mutated)
- `errorbars::Symbol`: Error bar type (`:none`, `:SE`, `:CI`, `:withinSE`, `:withinCI`)

# Returns
- `nothing` (mutates `result.means` in place)
"""
function errorbar_limits!(result::EmmeansResult, errorbars::Symbol)
    means_df = result.means

    allowed_errorbars = [:none, :SD, :SE, :CI, :withinSE, :withinCI]
    errorbars ∉ allowed_errorbars &&
        throw(ArgumentError("errorbars must be one of: $(allowed_errorbars)"))

    # For :SD, use the SD column
    if errorbars == :SD
        hasproperty(means_df, :SD) || throw(
            ArgumentError(
                "SD column not found in emmeans result. Make sure you're using a recent version of AnovaFun.",
            ),
        )
        means_df[!, :error] = means_df.SD
        # For :SE, use the SE column
    elseif errorbars == :SE
        hasproperty(means_df, :SE) ||
            throw(ArgumentError("SE column not found in emmeans result."))
        means_df[!, :error] = means_df.SE
        # For :CI, compute error from Lower/Upper: (Upper - Lower) / 2
    elseif errorbars == :CI
        means_df[!, :error] = (means_df.Upper .- means_df.Lower) ./ 2
        # For within-participant error bars, need raw data
    elseif errorbars ∈ [:withinSE, :withinCI]
        error_values = _within_errors(
            means_df,
            result.anova.data,
            result.anova.dv,
            result.anova.id,
            result.level,
            errorbars == :withinCI,  # whether to compute CI (true) or just SE (false)
            result.anova.design.within_factors,
        )
        if !isnothing(error_values)
            means_df[!, :error] = error_values
        end
    end

    return nothing
end

# Helper: Match factor order by finding a row in se_df that matches level_parts
# Returns the factor order as a Vector{Symbol} matching the order of level_parts
function _match_factor_order(
    level_parts::Vector{String},
    se_df::DataFrame,
    effect_factors::Vector{Symbol},
)::Vector{Symbol}
    # Default to original factor order if no match found
    factor_order = effect_factors

    for se_row in eachrow(se_df)
        se_values = [string(se_row[f]) for f in effect_factors]
        if Set(se_values) == Set(level_parts)
            # Map level_parts positions to effect_factors by matching values
            factor_order = Vector{Symbol}(undef, length(level_parts))
            used = Set{Int}()
            for (i, level_val) in enumerate(level_parts)
                for (j, factor) in enumerate(effect_factors)
                    if j ∉ used && string(se_row[factor]) == level_val
                        factor_order[i] = factor
                        push!(used, j)
                        break
                    end
                end
            end
            break
        end
    end

    return factor_order
end

# Helper: Determine factor order from means_df Level strings and se_df
function _determine_factor_order_from_se_df(
    effect_means::DataFrame,
    se_df::DataFrame,
    effect_factors::Vector{Symbol},
)::Vector{Symbol}
    isempty(effect_means) && return effect_factors

    first_level = effect_means[1, :Level]
    level_parts = String.(strip.(split(first_level, ", ")))
    return _match_factor_order(level_parts, se_df, effect_factors)
end

# Helper: Create error lookup dictionary mapping level strings to error values
function _create_error_lookup_dict(
    se_df::DataFrame,
    factor_order::Vector{Symbol},
)::Dict{String,Float64}
    error_lookup = Dict{String,Float64}()
    for row in eachrow(se_df)
        level_str = join([string(row[f]) for f in factor_order], ", ")
        error_lookup[level_str] = row.computed_error
    end
    return error_lookup
end

# Helper: Update means_df error column for a specific effect
function _update_means_df_error_column!(
    means_df::DataFrame,
    effect_name::String,
    error_lookup::Dict{String,Float64},
)
    for i = 1:nrow(means_df)
        if means_df[i, :Effect] == effect_name && haskey(error_lookup, means_df[i, :Level])
            means_df[i, :error] = error_lookup[means_df[i, :Level]]
        end
    end
end

# Compute within-participant error bars and return vector of error values
# Uses Cousineau-Morey (2014) method, collapsing unplotted within-subjects factors
# to subject-level means and normalizing within each between-subjects stratum.
function _within_errors(
    means_df::DataFrame,
    raw_data::DataFrame,
    dv::Symbol,
    id_col::Symbol,
    confidence_level::Float64,
    compute_ci::Bool = true,
    within_factors::Vector{Symbol} = Symbol[],
)

    all_ids = unique(raw_data[!, id_col])
    n_id = length(all_ids)
    if n_id < 2 || isempty(within_factors)
        @minimal_warning "Can't compute within-participant errors: need at least 2 ids (subjects) and within-subjects factors"
        return nothing
    end

    alpha = 1 - confidence_level

    # Compute Cousineau-Morey SE/CI separately for each effect in means_df
    for effect_name in unique(means_df.Effect)
        effect_name == "Grand Mean" && continue

        effect_factors = _parse_effect_name(effect_name)
        effect_within_factors = [f for f in effect_factors if f in within_factors]
        isempty(effect_within_factors) && continue
        effect_between_factors = [f for f in effect_factors if f ∉ within_factors]

        # Collapse any unplotted within-subjects factors to 1 score per subject × effect_within
        agg_cols = unique(vcat([id_col], effect_between_factors, effect_within_factors))
        eff_data = combine(groupby(raw_data, agg_cols), dv => mean => dv)

        # Normalize within each between-subjects stratum (or all subjects if none)
        strata =
            isempty(effect_between_factors) ? [eff_data] :
            collect(groupby(eff_data, effect_between_factors))
        se_frames = DataFrame[]

        for stratum in strata
            stratum_df = DataFrame(stratum)

            # Step 1: Individual means per subject and stratum grand mean
            id_means_df = combine(groupby(stratum_df, id_col), dv => mean => :subj_mean)
            grand_mean_stratum = mean(id_means_df.subj_mean)
            norm_df = leftjoin(stratum_df, id_means_df, on = id_col)

            # Step 2: Normalize data (Cousineau & O'Brien 2014, Equation 2)
            norm_df[!, :new_dv] =
                norm_df[!, dv] .- norm_df.subj_mean .+ grand_mean_stratum

            # Step 3: Condition means of normalized scores within this stratum
            y_bar_df =
                combine(groupby(norm_df, effect_within_factors), :new_dv => mean => :y_bar)
            norm_df = leftjoin(norm_df, y_bar_df, on = effect_within_factors)

            # Step 4: Apply Morey correction (Cousineau & O'Brien 2014, Equation 4)
            J = nrow(y_bar_df)
            morey_correction = J > 1 ? sqrt(J / (J - 1)) : 1.0
            norm_df[!, :corrected_dv] =
                morey_correction .* (norm_df.new_dv .- norm_df.y_bar) .+ norm_df.y_bar

            # Step 5: Compute SE/CI per cell (1 score per subject)
            stratum_se = combine(groupby(norm_df, effect_factors)) do group
                corrected_values = group[!, :corrected_dv]
                n_subj = length(corrected_values)
                cell_se = n_subj > 1 ? std(corrected_values) / sqrt(n_subj) : 0.0

                if compute_ci
                    df_for_ci = n_subj - 1
                    t_critical =
                        df_for_ci > 0 ? quantile(TDist(df_for_ci), 1 - alpha / 2) : 1.0
                    (computed_error = cell_se * t_critical,)
                else
                    (computed_error = cell_se,)
                end
            end
            push!(se_frames, stratum_se)
        end

        isempty(se_frames) && continue
        se_df = vcat(se_frames...)

        # Determine factor order from means_df Level strings
        effect_means = filter(r -> r.Effect == effect_name, means_df)
        isempty(effect_means) && continue

        factor_order =
            _determine_factor_order_from_se_df(effect_means, se_df, effect_factors)
        error_lookup = _create_error_lookup_dict(se_df, factor_order)
        _update_means_df_error_column!(means_df, effect_name, error_lookup)
    end

    return means_df.error
end
