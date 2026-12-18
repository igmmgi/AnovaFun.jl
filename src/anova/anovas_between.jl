# Between-subjects ANOVA (exact Type III sum of squares with sum-to-zero contrasts,
# matching R's afex::aov_ez / car::Anova(..., type = 3) for both balanced and unbalanced designs).
function _anova_between(data, dv, id, between, effect_size)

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

    subject_df = sort(data, id)
    n_id = nrow(subject_df)
    design_info = DesignInfo(:between, between, Symbol[], n_id)
    all_factors_ordered = all_factors(design_info)

    X, term_cols = _between_design_matrix(subject_df, between)
    Y = reshape(Float64.(subject_df[!, dv]), n_id, 1)
    mlm = _fit_mlm_type3(X, Y)
    P = ones(Float64, 1, 1)
    ss_error_between = _type3_error_ss(mlm.E, P)

    for n_factors = 1:length(between)
        for effect_factors in _combinations(between, n_factors)
            idx = term_cols[effect_factors]
            df_effect = length(idx)
            ss_effect = _type3_effect_ss(mlm.B_hat, mlm.XtX_inv, idx, P)
            _push_result!(
                results,
                _effect_name(effect_factors, all_factors_ordered),
                df_effect,
                mlm.df_error,
                ss_effect,
                ss_error_between,
            )
        end
    end

    _finalize_results!(results, data, dv, design_info, effect_size, :none)

    return AnovaResult(
        data,
        dv,
        id,
        results,
        design_info,
        _univariate_model(data, dv, design_info),
    )
end
