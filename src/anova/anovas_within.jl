# Within-subjects (Repeated Measures) ANOVA via the exact Type III MLM engine
# (matches R's afex::aov_ez / car::Anova for arbitrary numbers of within factors).
function _anova_within(data, dv, id, within, effect_size, correction)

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
    within_levels = _factor_levels(within_factors, data)
    Y = _subject_condition_matrix(data, dv, id, within_factors; aggregate = true)
    n_id = size(Y, 1)

    design_info = DesignInfo(:within, Symbol[], within_factors, n_id)
    all_factors_ordered = all_factors(design_info)

    X = ones(Float64, n_id, 1)
    mlm = _fit_mlm_type3(X, Y)
    b_idx = 1:1

    for w_sub in _factor_subsets(within_factors; include_empty = true)
        P = _within_projection_matrix(within_factors, w_sub, within_levels)
        df_w = size(P, 2)
        df_w == 0 && continue

        effect_name =
            isempty(w_sub) ? "Intercept" : _effect_name(w_sub, all_factors_ordered)
        ss_n = _type3_effect_ss(mlm.B_hat, mlm.XtX_inv, b_idx, P)
        ss_d = _type3_error_ss(mlm.E, P)
        _push_result!(results, effect_name, df_w, mlm.df_error * df_w, ss_n, ss_d)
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
