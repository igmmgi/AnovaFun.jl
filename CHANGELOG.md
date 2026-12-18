# Changelog

Format based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/);
versioning follows [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.7.0] - 2026-12-18

### Added

- `anova(..., effect_size = [:pes, :ges])` and `effect_size = :all` for computing multiple effect sizes in a single pass.
- `violin_show_mean`, `violin_show_line`, and `violin_strokecolor = :match` options in `plot_anova` / `plot_anova!` to overlay dodged group means, connecting lines, and error bars (including `:withinSE`/`:withinCI`) onto `:violin` plots.

### Fixed

- `legend_labels` now applies cleanly to distribution plots (`:violin`, `:boxplot`).

## [0.6.0] - 2026-12-18

### Fixed

- Unified between-, within-, and mixed-design ANOVA, sphericity corrections, `emmeans`, and `pairwise` onto a Type III MLM engine matching R (`afex` / `emmeans`), fixing unbalanced designs, mixed-design pairwise SEs, sphericity for `Between × Within` effects, and `:GG`/`:HF` crashes in `emmeans`/`pairwise`/`plot_anova`.
- Fixed participant-level data aggregation, Cousineau–Morey `:withinSE`/`:withinCI` on collapsed and mixed designs, and `:raincloud` multi-group dodging in `plot_anova`.
- Fixed trial-level within-balance warnings, `ε = 1.00` reporting in `sphericity()`/`fstat()`, DF rounding in `anova_table()`, and removed the internal `error` column from `emmeans_table()`.

### Added

- Generalized eta-squared (`effect_size = :ges`, `:η²G`).
- Holm adjustment (`adjust = :holm`) in `pairwise()`.
- Welch's t-test (`var_equal = false`) in `independent_ttest`, `id` alignment in `paired_ttest`, and `tstat(::PairwiseResult, ...)`.

### Changed

- `legend_when_faceting` now defaults to `false` (single legend on faceted plots).

## [0.5.0] - 2026-10-15

### Changed

- **Breaking:** CairoMakie is no longer a dependency. Load a Makie backend yourself (`using CairoMakie` or `using GLMakie`) to display or save plots.
- Faster package load, as CairoMakie is no longer loaded with AnovaFun.
- Updated `show` methods for result types.
- Widened `CSV` compat to `0.10, 1.1`.

### Added

- README note on loading a Makie backend.
- This changelog.

## [0.3.0] - 2026-03-12

- Fixed a bug in `fstat`.
- Refactored plotting code and settings.

## [0.2.0] - 2026-03-10

- Added `DataFrame` methods for the t-test functions.

Earlier and intermediate releases: see the [git history](https://github.com/igmmgi/AnovaFun.jl/commits/main).
