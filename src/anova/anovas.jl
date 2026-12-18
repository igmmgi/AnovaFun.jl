"""
    anova(data, dv, id; within=nothing, between=nothing, correction=:none, effect_size=:pes)

Perform ANOVA on factorial designs including repeated measures (within-subjects), between-subjects, and mixed designs.

# Arguments
- `data::AbstractDataFrame`: DataFrame containing the data in long format (one row per observation)
- `dv::Symbol`: Symbol naming the dependent variable column
- `id::Symbol`: Symbol naming the subject/participant identifier column
- `within::Union{AbstractVector{Symbol}, Nothing}`: Vector of Symbols naming within-subjects (repeated measures) factors (default: `nothing`)
- `between::Union{AbstractVector{Symbol}, Nothing}`: Vector of Symbols naming between-subjects factors (default: `nothing`)
- `correction::Symbol`: Sphericity correction type for within-subjects effects. Options: `:none` (default), `:GG` (Greenhouse-Geisser), or `:HF` (Huynh-Feldt). When not `:none`, adds `ε` (epsilon) column and adjusts degrees of freedom and p-values in the ANOVA table.
- `effect_size::Union{Symbol, AbstractVector{Symbol}}`: Effect size(s) to include. Options: `:none`, `:all`, `:es` (η²), `:pes` (η²ₚ, default), `:ges` (η²G), `:os` (ω²), or a vector such as `[:pes, :ges]`

# Returns
An `AnovaResult` object containing:
- `table::DataFrame`: ANOVA table with columns: Effect, DFn, DFd, SSn, SSd, MSE, F, p, sig, and optionally ε (epsilon), η²ₚ, η²G, η², ω²
- `design::DesignInfo`: Design metadata (type: `:between`, `:within`, or `:mixed`, factors, number of subjects)
- `model`: Fitted linear model (GLM.TableRegressionModel) for diagnostics (residuals, fitted values, coefficients, etc.)
- `data::DataFrame`: Original data used for analysis
- `dv::Symbol`: Dependent variable name
- `id::Symbol`: Subject identifier name

# Examples
```julia
# Between-subjects ANOVA
result = anova(data, :dv, :id, between=[:group])

# Within-subjects (repeated measures) ANOVA
result = anova(data, :dv, :id, within=[:time])

# With Greenhouse-Geisser correction for sphericity
result = anova(data, :dv, :id, within=[:time], correction=:GG)

# Mixed design
result = anova(data, :dv, :id, between=[:group], within=[:time])

# With omega squared effect size
result = anova(data, :dv, :id, within=[:time], effect_size=:os)
```

# Notes
- Data must be in long format with one row per observation
- At least one factor (within or between) must be specified
- For within-subjects designs, sphericity correction is recommended when factors have more than 2 levels
"""
function anova(
    data::AbstractDataFrame,
    dv::Symbol,
    id::Symbol;
    within::Union{AbstractVector{Symbol},Nothing} = nothing,
    between::Union{AbstractVector{Symbol},Nothing} = nothing,
    correction::Symbol = :none,
    effect_size::Union{Symbol,AbstractVector{Symbol}} = :pes,
)

    validate_anova_inputs(data, dv, id, within, between, correction, effect_size)

    # data needs to be aggregated for ANOVA
    data = aggregate(data, dv, id, within, between)

    # do the anova thing!
    result = _anova(data, dv, id, within, between, effect_size, correction)

    return result

end

function _anova(data, dv, id, within, between, effect_size, correction)
    # ANOVA type (handle both nothing and empty vectors)
    if isnothing(within) || (within isa AbstractVector && isempty(within))
        return _anova_between(data, dv, id, between, effect_size)
    elseif isnothing(between) || (between isa AbstractVector && isempty(between))
        return _anova_within(data, dv, id, within, effect_size, correction)
    else # Mixed design
        return _anova_mixed(data, dv, id, within, between, effect_size, correction)
    end
end


function _factor_subsets(factors::Vector{Symbol}; include_empty::Bool = false)
    subsets = Vector{Vector{Symbol}}()
    start_order = include_empty ? 0 : 1
    for n_factors = start_order:length(factors)
        append!(subsets, _combinations(factors, n_factors))
    end
    return subsets
end

# Type III Multivariate Linear Model (MLM) core shared by between, within, and mixed ANOVA
# (matches R's afex::aov_ez / car::Anova(..., type = 3)).

function _contrast_matrix(n_levels::Int)
    contrast_matrix = zeros(n_levels, n_levels - 1)
    for i = 1:(n_levels-1)
        contrast_matrix[i, i] = 1.0
        contrast_matrix[n_levels, i] = -1.0
    end
    return contrast_matrix
end

# Orthonormal basis for the (n_levels - 1)-dimensional zero-sum contrast subspace
function _orthonormal_contrast(n_levels::Int)::Matrix{Float64}
    return Matrix(qr(_contrast_matrix(n_levels)).Q)[:, 1:(n_levels-1)]
end

# Orthonormal projection matrix P (K × df_W) for a within-subjects effect subset.
# Columns are mutually orthonormal (P' * P = I), ordered to match _subject_condition_matrix
# (last within-factor varies fastest).
function _within_projection_matrix(
    within_factors::Vector{Symbol},
    within_subset::Vector{Symbol},
    within_levels::Dict{Symbol,Int},
)::Matrix{Float64}
    isempty(within_factors) && return ones(1, 1)
    mats = Matrix{Float64}[
        let k = within_levels[f]
            f in within_subset ? _orthonormal_contrast(k) : fill(1.0 / sqrt(k), k, 1)
        end for f in within_factors
    ]
    return reduce(kron, mats)
end

# Build full-factorial Type III (contr.sum) between-subjects design matrix X (N × p_B)
# for a 1-row-per-subject DataFrame sorted by subject id, along with column ranges for
# each between-subjects subset (including Symbol[] for Intercept).
function _between_design_matrix(
    subject_df::AbstractDataFrame,
    between_factors::Vector{Symbol},
)
    n_subj = nrow(subject_df)
    term_cols = Dict{Vector{Symbol},UnitRange{Int}}()
    term_cols[Symbol[]] = 1:1

    if isempty(between_factors)
        return ones(Float64, n_subj, 1), term_cols
    end

    # Precompute contr.sum indicator block per factor
    factor_blocks = Dict{Symbol,Matrix{Float64}}()
    for b in between_factors
        lvls = sort(unique(subject_df[!, b]))
        lvl_map = Dict(v => i for (i, v) in enumerate(lvls))
        C_b = _contrast_matrix(length(lvls))
        M_b = Matrix{Float64}(undef, n_subj, size(C_b, 2))
        col_vals = subject_df[!, b]
        for i = 1:n_subj
            @views M_b[i, :] .= C_b[lvl_map[col_vals[i]], :]
        end
        factor_blocks[b] = M_b
    end

    blocks = Matrix{Float64}[ones(Float64, n_subj, 1)]
    col_cursor = 2
    for b_sub in _factor_subsets(between_factors)
        if length(b_sub) == 1
            blk = factor_blocks[b_sub[1]]
        else
            sub_mats = [factor_blocks[b] for b in b_sub]
            df_b = prod(size(m, 2) for m in sub_mats)
            blk = Matrix{Float64}(undef, n_subj, df_b)
            for i = 1:n_subj
                row_vec = reduce(kron, [vec(@view m[i, :]) for m in sub_mats])
                @views blk[i, :] .= row_vec
            end
        end
        push!(blocks, blk)
        df_b = size(blk, 2)
        term_cols[b_sub] = col_cursor:(col_cursor+df_b-1)
        col_cursor += df_b
    end

    X = hcat(blocks...)
    return X, term_cols
end

# Fit multivariate linear model Y = X * B + E using QR decomposition and compute
# (X' * X)^(-1) for exact Type III hypothesis SSP matrices (matches R car::Anova / afex).
function _fit_mlm_type3(X::Matrix{Float64}, Y::Matrix{Float64})
    n_subj, p_b = size(X)
    df_error = n_subj - p_b
    df_error <= 0 && throw(
        ArgumentError(
            "Not enough observations to estimate between-subject error variance.",
        ),
    )
    F_qr = qr(X)
    R_mat = UpperTriangular(F_qr.R)
    min_diag = minimum(abs.(diag(R_mat)))
    min_diag <= 1e-10 * max(1.0, opnorm(X, Inf)) && throw(
        ArgumentError(
            "Between-subjects design matrix is rank-deficient (e.g., empty cell(s)); cannot compute Type III ANOVA.",
        ),
    )
    B_hat = F_qr \ Y
    E = Y - X * B_hat
    R_inv = inv(R_mat)
    XtX_inv = R_inv * R_inv'
    return (; B_hat, E, XtX_inv, df_error)
end

# Exact Type III effect SS for between term `term_idx` projected onto orthonormal `P`.
function _type3_effect_ss(
    B_hat::Matrix{Float64},
    XtX_inv::Matrix{Float64},
    term_idx::UnitRange{Int},
    P::Matrix{Float64},
)::Float64
    V = @views B_hat[term_idx, :] * P
    C = Symmetric(@view XtX_inv[term_idx, term_idx])
    return max(0.0, tr(V' * (C \ V)))
end

# Exact error SS for within-subjects projection `P` (tr(P' * E' * E * P) = ||E * P||_F^2).
_type3_error_ss(E::Matrix{Float64}, P::Matrix{Float64})::Float64 = sum(abs2, E * P)


function _univariate_model(data::DataFrame, dv::Symbol, design::DesignInfo)
    factors = vcat(design.between_factors, design.within_factors)
    isempty(factors) && throw(ArgumentError("Cannot fit model with no factors"))

    # Build formula: dv ~ f1 * f2 * f3 ...
    # In StatsModels, * expands to main effects + interactions (like R)
    formula_terms = Term.(factors)
    rhs = length(formula_terms) == 1 ? formula_terms[1] : reduce(*, formula_terms)
    formula = Term(dv) ~ rhs

    # Use sum contrasts to match R's afex package 
    contrasts_dict = Dict(
        f => StatsModels.EffectsCoding(base = sort(unique(data[!, f]))[end]) for
        f in factors
    )

    return lm(formula, data; contrasts = contrasts_dict)
end


function _push_result!(results, effect_name, df_n, df_d, ss_n, ss_d)
    mse = ss_d / df_d
    F = (ss_n / df_n) / mse
    p = 1.0 - cdf(FDist(df_n, df_d), F)
    push!(
        results,
        (;
            Effect = effect_name,
            DFn = df_n,
            DFd = df_d,
            SSn = ss_n,
            SSd = ss_d,
            MSE = mse,
            F = F,
            p = p,
        ),
    )
end

_factor_levels(factors, data) = Dict(f => length(unique(data[!, f])) for f in factors)


function _significance!(results::DataFrame)
    results[!, :sig] = map(results.p) do p
        if p < P_VALUE_THRESHOLD_001
            "***"
        elseif p < P_VALUE_THRESHOLD_01
            "**"
        elseif p < P_VALUE_THRESHOLD_05
            "*"
        else
            "n.s."
        end
    end
    return results
end

function _normalize_effect_sizes(effect_size::Symbol)::Vector{Symbol}
    effect_size == :none && return Symbol[]
    effect_size == :all && return [:pes, :ges, :es, :os]
    return [effect_size]
end

function _normalize_effect_sizes(effect_sizes::AbstractVector{Symbol})::Vector{Symbol}
    out = Symbol[]
    for es in effect_sizes
        for expanded in _normalize_effect_sizes(es)
            expanded in out || push!(out, expanded)
        end
    end
    return out
end

function _effect_sizes!(
    results::DataFrame,
    data::DataFrame,
    dv::Symbol,
    design_info::DesignInfo,
    effect_size::Union{Symbol,AbstractVector{Symbol}},
)
    es_list = _normalize_effect_sizes(effect_size)
    isempty(es_list) && return results

    ss_total = if (:es in es_list || :os in es_list)
        grand_mean = mean(data[!, dv])
        sum((data[!, dv] .- grand_mean) .^ 2)
    else
        0.0
    end

    for es in es_list
        if es == :pes
            # Partial eta squared (η²ₚ): SS_effect / (SS_effect + SS_error)
            results[!, :η²ₚ] = results.SSn ./ (results.SSn .+ results.SSd)
        elseif es == :ges
            # Generalized eta squared (η²G; Bakeman 2005 / Olejnik & Algina 2003, matching R afex)
            # Denominator uses the sum of all unique error strata across the design.
            ss_err_total = if design_info.type == :between
                isempty(results) ? 0.0 : first(results.SSd)
            else
                bf_set = Set(design_info.between_factors)
                sum(
                    row.SSd for row in eachrow(results) if
                    row.Effect == "Intercept" ||
                    all(f -> f ∉ bf_set, _parse_effect_name(row.Effect));
                    init = 0.0,
                )
            end
            results[!, :η²G] = results.SSn ./ (results.SSn .+ ss_err_total)
        elseif es == :es
            results[!, :η²] = results.SSn ./ ss_total
        elseif es == :os
            ms_error = results.SSd ./ results.DFd
            omega_squared =
                (results.SSn .- results.DFn .* ms_error) ./ (ss_total .+ ms_error)
            results[!, :ω²] = max.(0.0, omega_squared)
        end
    end
    return results
end

function _finalize_results!(
    results::DataFrame,
    data::DataFrame,
    dv::Symbol,
    design_info::DesignInfo,
    effect_size::Union{Symbol,AbstractVector{Symbol}},
    correction::Symbol,
    within_factors::Vector{Symbol} = Symbol[],
    id::Symbol = :id,
)
    correction != :none && _sphericity_correction!(
        results,
        data,
        dv,
        id,
        within_factors,
        correction,
        design_info.between_factors,
    )
    _effect_sizes!(results, data, dv, design_info, effect_size)
    _significance!(results)

    # Sort rows according to factor order
    all_factors_ordered = all_factors(design_info)
    if !isempty(all_factors_ordered)
        function sort_key(effect_name::String)
            effect_name == "Intercept" && return (0, Int[])
            effect_factors = _parse_effect_name(effect_name)
            order_indices = [findfirst(==(f), all_factors_ordered) for f in effect_factors]
            return (length(effect_factors), order_indices)
        end
        sort!(results, :Effect, by = sort_key)
    end

    # Reorder columns
    base_cols = [:Effect, :DFn, :DFd, :SSn, :SSd, :MSE, :F, :p, :sig]
    optional_cols = [:ε, :η²ₚ, :η²G, :η², :ω²]
    cols_to_select =
        vcat(base_cols, [col for col in optional_cols if col in propertynames(results)])
    select!(results, cols_to_select)
end
