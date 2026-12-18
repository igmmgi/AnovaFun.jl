"""
Post-processing functions for plot_anova.

This file contains functions to apply final touches to plots after all panels are drawn.
"""

"""
    _apply_global_ylimits!(grid, plot_data, facet_spec, plot_type, errorbars, individual_data, config)

Apply global y-axis limits to all panels in the grid.
"""
function _apply_global_ylimits!(
    grid::FacetGrid,
    plot_data,
    facet_spec::FacetSpec,
    plot_type::Symbol,
    errorbars::Symbol,
    individual_data::Symbol,
    config::PlotConfig,
)
    global_ylim = something(
        config.axis.ylim,
        _calculate_global_ylimits(
            plot_data,
            facet_spec,
            plot_type,
            errorbars,
            individual_data,
            config,
        ),
    )
    !isnothing(global_ylim) && ylims!.(grid.axes, Ref(global_ylim))
end

"""
    _apply_layout_adjustments!(grid, facet_spec)

Apply final layout adjustments to ensure equal column/row sizes.
"""
function _apply_layout_adjustments!(grid::FacetGrid, facet_spec::FacetSpec)
    n_cols = length(facet_spec.col_levels)
    n_rows = length(facet_spec.row_levels)
    n_cols > 1 && colsize!.(Ref(grid.layout), 1:n_cols, Ref(Relative(1.0 / n_cols)))
    n_rows > 1 && rowsize!.(Ref(grid.layout), 1:n_rows, Ref(Relative(1.0 / n_rows)))
end

"""
    _add_legends_to_grid!(grid, y_unique, y_factors, y_faceting, config)

Add legends to the appropriate axes in the grid based on `legend_when_faceting` and `y_faceting`.
- If `y_faceting && !config.legend.when_faceting`: omits the redundant legend (facet titles label y-levels).
- If `config.legend.when_faceting`: adds legend to all panels.
- Otherwise: adds a single legend on the first panel (`grid.axes[1, 1]`).
"""
function _add_legends_to_grid!(
    grid::FacetGrid,
    y_unique,
    y_factors,
    y_faceting::Bool,
    config::PlotConfig,
)
    if _should_hide_y_in_legend(y_faceting, config)
        return nothing
    elseif config.legend.when_faceting # legend on each facet
        _add_legend.(grid.axes, Ref(y_unique), Ref(y_factors), Ref(config))
    else # single legend on first facet
        _add_legend(grid.axes[1, 1], y_unique, y_factors, config)
    end
end
