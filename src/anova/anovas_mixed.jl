# Mixed Design ANOVA
# Exact Type III Multivariate Linear Model (MLM) formulation matching R's afex::aov_ez
# and car::Anova(..., type = 3) for arbitrary numbers of between-subjects and within-subjects
# factors (balanced or unbalanced group sizes, arbitrary numbers of factor levels):
#
#   1. Construct subject × within-condition response matrix Y (N × K) with rows sorted by id
#      and columns in Kronecker-consistent (lexicographical) order.
#   2. Construct full-factorial sum-to-zero (contr.sum) between-subjects design matrix X (N × p_B).
#   3. Fit multivariate OLS Y = X * B + E via QR decomposition (df_error_between = N - p_B).
#   4. For each within-subjects subset W_sub (including ∅ for Intercept & pure between effects),
#      build the exact orthonormal projection matrix P(W_sub) (K × df_W; P'P = I).
#   5. For every (B_sub, W_sub) combination:
#        SSn = tr( (B_hat[cols(B_sub), :] * P)' * (XtX_inv[cols(B_sub), cols(B_sub)] \ (B_hat[cols(B_sub), :] * P)) )
#        SSd = ||E * P||_F^2
#        DFn = df_B * df_W,   DFd = df_error_between * df_W.
function _anova_mixed(data, dv, id, within, between, effect_size, correction)

    results = DataFrame(
        Effect = String[],
        DFn = Int[],
        DFd = Int[],
        SSn = Float64[],
        SSd = Float64[],
        MSE = Float64[],
        F = Float64[],
        p = Float64[],
    )

    within_factors = Vector{Symbol}(within)
    between_factors = Vector{Symbol}(between)
    within_levels = _factor_levels(within_factors, data)

    # Subject-level metadata (one row per subject, sorted by id to match Y row order)
    subject_df = combine(groupby(data, vcat([id], between_factors)), dv => mean => dv)
    sort!(subject_df, id)
    n_id = nrow(subject_df)

    design_info = DesignInfo(:mixed, between_factors, within_factors, n_id)
    all_factors_ordered = all_factors(design_info)

    # Build design matrix X (N × p_B) and response matrix Y (N × K), then fit MLM
    X, term_cols = _between_design_matrix(subject_df, between_factors)
    Y = _subject_condition_matrix(data, dv, id, within_factors; aggregate = true)
    mlm = _fit_mlm_type3(X, Y)

    # Precompute orthonormal projections and error SS per within-subjects stratum
    between_subsets = _factor_subsets(between_factors; include_empty = true)
    within_subsets = _factor_subsets(within_factors; include_empty = true)

    P_map = Dict{Vector{Symbol},Matrix{Float64}}()
    SSd_map = Dict{Vector{Symbol},Float64}()
    for w_sub in within_subsets
        P = _within_projection_matrix(within_factors, w_sub, within_levels)
        P_map[w_sub] = P
        SSd_map[w_sub] = _type3_error_ss(mlm.E, P)
    end

    # Evaluate every factorial effect (Intercept, pure between, pure within, mixed interactions)
    for b_sub in between_subsets
        b_idx = term_cols[b_sub]
        df_b = length(b_idx)
        for w_sub in within_subsets
            P = P_map[w_sub]
            df_w = size(P, 2)
            df_w == 0 && continue

            effect_name = if isempty(b_sub) && isempty(w_sub)
                "Intercept"
            else
                _effect_name(vcat(b_sub, w_sub), all_factors_ordered)
            end

            ss_n = _type3_effect_ss(mlm.B_hat, mlm.XtX_inv, b_idx, P)
            ss_d = SSd_map[w_sub]
            df_n = df_b * df_w
            df_d = mlm.df_error * df_w

            _push_result!(results, effect_name, df_n, df_d, ss_n, ss_d)
        end
    end

    _finalize_results!(
        results,
        data,
        dv,
        design_info,
        effect_size,
        correction,
        within_factors,
        id,
    )

    return AnovaResult(
        data,
        dv,
        id,
        results,
        design_info,
        _univariate_model(data, dv, design_info),
    )

end
