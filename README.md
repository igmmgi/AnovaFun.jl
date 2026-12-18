# AnovaFun.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://igmmgi.github.io/AnovaFun.jl/)
[![Build Status](https://github.com/igmmgi/AnovaFun.jl/workflows/Documentation/badge.svg)](https://github.com/igmmgi/AnovaFun.jl/actions)
[![CI](https://github.com/igmmgi/AnovaFun.jl/workflows/Tests/badge.svg)](https://github.com/igmmgi/AnovaFun.jl/actions)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.18139228.svg)](https://doi.org/10.5281/zenodo.18139228)

A Julia package for analysis of factorial experiments, including repeated measures (within-subjects), between-subjects, and mixed designs, inspired by the R packages afex, ez and emmeans.

**Note**: This package implements a subset of features from the above packages, focused on common ANOVA analyses. It has been tested, albeit not exhaustively, against R's aov, ezANOVA, afex, emmeans, and JASP's ANOVA interface.

## Features

- **Between-subjects ANOVA** - Exact Type III ANOVA for balanced and unbalanced designs
- **Within-subjects (Repeated Measures) ANOVA** - Exact Type III repeated-measures ANOVA
- **Mixed-design ANOVA** - Arbitrary numbers of between- and within-subjects factors (balanced or unbalanced)
- **Estimated Marginal Means (`emmeans`)** - Unweighted EMMs and confidence intervals matching R's `afex` + `emmeans`
- **Pairwise Comparisons (`pairwise`)** - Post-hoc contrasts with `:none`, `:bonferroni`, `:holm`, and `:sidak` adjustments
- **Sphericity Tests & Corrections** - Mauchly's test plus Greenhouse-Geisser (`:GG`) and Huynh-Feldt (`:HF`) corrections for within and mixed designs
- **Effect Sizes** - Partial η²ₚ (`:pes`), generalized η²G (`:ges`), η² (`:es`), and ω² (`:os`)
- **t-tests** - Paired (with optional participant `id` alignment) and independent (Student and Welch) t-tests
- **Power Analysis** - Simulation-based power analysis and sample size estimation
- **Plots** - Interactive plots via GLMakie or publication-quality outputs via CairoMakie for ANOVA/emmeans results
- **APA Output** - Publication-ready tables (`PrettyTables`) and inline APA formatters (`fstat`, `tstat`, `m_ci`) to LaTeX, Markdown, or plain text

## Installation

```julia
# From the Julia General Registry
using Pkg
Pkg.add("AnovaFun")

# Or directly from GitHub
Pkg.add(url="https://github.com/igmmgi/AnovaFun.jl")
```

### Plotting backend

AnovaFun builds its plots with [Makie](https://docs.makie.org) but does **not** load a backend itself. To display or save plots, install and load a Makie backend before plotting:

```julia
using CairoMakie   # static, publication-quality output (PNG/SVG/PDF)
# or
using GLMakie      # interactive windows 
```

Without a backend loaded, `plot_anova` will still return a `Figure`, but it cannot be displayed or saved.

## Quick Reference

### Basic ANOVA Syntax

```julia
# Between-subjects ANOVA
result = anova(data, :dv, :subject, between = [:factor1, :factor2])

# Within-subjects ANOVA
result = anova(data, :dv, :subject, within = [:factor1, :factor2])

# Mixed-design ANOVA
result = anova(data, :dv, :subject, between = [:between_factor], within = [:within_factor])
```

### Common Plot Options

```julia
# Basic line plot
plot_anova(result, x_grouping = :factor1, y_grouping = :factor2)

# With faceting
plot_anova(result, x_grouping = :factor1, y_grouping = :factor2, facet_cols = :factor3)

# Plot types: :line, :bar, :violin, :boxplot, :raincloud, and custom raincloud types
# Themes changes available via Makie themes

```

## Complete Example

### 2 x 2 Within-Subjects Congruency Sequence Effect (CSE)

#### Step 1: Load and Preview Data

```julia
using AnovaFun, DataFrames, CSV

# Load the bundled example dataset
data = CSV.read(AnovaFun.ExampleData, DataFrame)

# Or load your own dataset (long format)
# data = CSV.read("path/to/data.csv", DataFrame)

# Preview the first few rows
first(data, 10)
```

| Subject | PreviousCongruency | CurrentCongruency | RT     |
| ------- | ------------------ | ----------------- | ------ |
| 1       | Congruent          | Congruent         | 523.9  |
| 1       | Congruent          | Incongruent       | 576.62 |
| 1       | Incongruent        | Congruent         | 545.2  |
| 1       | Incongruent        | Incongruent       | 567.1  |
| 2       | Congruent          | Congruent         | 537.54 |
| 2       | Congruent          | Incongruent       | 609.34 |
| 2       | Incongruent        | Congruent         | 519.78 |
| 2       | Incongruent        | Incongruent       | 548.78 |

**Dataset Summary:**

- **N = 30 subjects** (each completing all conditions)
- **Design**: 2×2 within-subjects (PreviousCongruency × CurrentCongruency)
- **Dependent Variable**: Reaction time (RT)
- **Total observations**: 120 (30 subjects × 4 conditions)

#### Step 2: Run the ANOVA

```julia
# Run 2×2 within-subjects ANOVA
result = anova(data, :RT, :Subject, within = [:PreviousCongruency, :CurrentCongruency])
```

#### Step 3: View ANOVA Results

```julia
result # default show method
result.table # for full ANOVA table
```

| Effect                                 | DFn | DFd | F      | p      | sig¹   | η²ₚ   |
| -------------------------------------- | --- | --- | ------ | ------ | ------ | ----- |
| PreviousCongruency                     | 1   | 29  | 0.04   | 0.838  | n.s.   | 0.001 |
| CurrentCongruency                      | 1   | 29  | 103.34 | < .001 | \*\*\* | 0.781 |
| PreviousCongruency × CurrentCongruency | 1   | 29  | 17.68  | < .001 | \*\*\* | 0.379 |

¹: \* = p < .05, **= p < .01, \*** = p < .001, n.s. = not significant

#### Step 4: Estimated Marginal Means

```julia
# Calculate estimated marginal means for all effects
result_emm = emmeans(result)
```

| Effect                                 | Level                    | N   | Mean   | SD    | SE   | Lower  | Upper  |
| -------------------------------------- | ------------------------ | --- | ------ | ----- | ---- | ------ | ------ |
| Grand Mean                             | Overall                  | 30  | 551.33 | 10.46 | 1.91 | 547.42 | 555.24 |
| PreviousCongruency                     | Congruent                | 30  | 550.94 | 14.17 | 2.59 | 545.65 | 556.23 |
| PreviousCongruency                     | Incongruent              | 30  | 551.72 | 15.21 | 2.78 | 546.04 | 557.40 |
| CurrentCongruency                      | Congruent                | 30  | 532.85 | 11.61 | 2.12 | 528.51 | 537.18 |
| CurrentCongruency                      | Incongruent              | 30  | 569.82 | 16.81 | 3.07 | 563.54 | 576.09 |
| PreviousCongruency × CurrentCongruency | Congruent, Congruent     | 30  | 524.08 | 17.48 | 3.19 | 517.56 | 530.61 |
| PreviousCongruency × CurrentCongruency | Congruent, Incongruent   | 30  | 577.80 | 22.60 | 4.13 | 569.36 | 586.24 |
| PreviousCongruency × CurrentCongruency | Incongruent, Congruent   | 30  | 541.61 | 20.05 | 3.66 | 534.12 | 549.09 |
| PreviousCongruency × CurrentCongruency | Incongruent, Incongruent | 30  | 561.83 | 22.77 | 4.16 | 553.33 | 570.34 |

### Step 5: Create Plots

```julia
# Line plot showing the interaction
plot_anova(result,
           x_grouping = :CurrentCongruency,
           y_grouping = :PreviousCongruency,
           plot_type = :line)

# Bar plot with error bars
plot_anova(result,
           x_grouping = :CurrentCongruency,
           y_grouping = :PreviousCongruency,
           plot_type = :bar)

# Raincloud plot showing data distributions
plot_anova(result,
           x_grouping = :CurrentCongruency,
           y_grouping = :PreviousCongruency,
           plot_type = :raincloud)

```

### Plot Examples

#### Line Plot

```julia
# Basic line plot
plot_anova(result,
           x_grouping = :CurrentCongruency,
           y_grouping = :PreviousCongruency,
           plot_type = :line)
```

<img src="docs/src/assets/examples/line_example.png" width="500">

#### Bar Plot

```julia
# Bar plot with error bars
plot_anova(result,
           x_grouping = :CurrentCongruency,
           y_grouping = :PreviousCongruency,
           plot_type = :bar)
```

<img src="docs/src/assets/examples/bar_example.png" width="500">

#### Raincloud Plot

```julia
# Raincloud plot with distributions and points
plot_anova(result,
           x_grouping = :CurrentCongruency,
           y_grouping = :PreviousCongruency,
           plot_type = :raincloud)
```

<img src="docs/src/assets/examples/raincloud_example.png" width="500">

#### Box Plot

```julia
# Box plot showing distributions
plot_anova(result,
           x_grouping = :CurrentCongruency,
           y_grouping = :PreviousCongruency,
           plot_type = :boxplot)
```

<img src="docs/src/assets/examples/boxplot_example.png" width="500">

#### Violin Plot

```julia
# Violin plot with density estimates
plot_anova(result,
           x_grouping = :CurrentCongruency,
           y_grouping = :PreviousCongruency,
           plot_type = :violin)
```

<img src="docs/src/assets/examples/violin_example.png" width="500">

#### Custom Raincloud Plot with Connected Individual Points

```julia
# Custom raincloud with connected individual points
plot_anova(result,
           x_grouping = :CurrentCongruency,
           y_grouping = :PreviousCongruency,
           plot_type = :raincloud_custom_2x2,
           individual_data = :connected_points)
```

<img src="docs/src/assets/examples/raincloud_2x2_connected.png" width="500">

#### Custom Raincloud Plot

```julia
# Additional custom raincloud configuration
plot_anova(result,
           x_grouping = :CurrentCongruency,
           y_grouping = :PreviousCongruency,
           plot_type = :raincloud_custom)
```

<img src="docs/src/assets/examples/raincloud_custom_example.png" width="500">

#### Custom Theme Examples

##### Basic Custom Themes

```julia
# Custom theme with teal/coral colors
custom_theme = Theme(
    palette = (color = [:teal, :coral],)
)

fig = plot_anova(result,
    x_grouping = :CurrentCongruency,
    y_grouping = :PreviousCongruency,
    plot_type = :raincloud_custom_2x2,
    theme = custom_theme
)
```

<img src="docs/src/assets/examples/raincloud_2x2_theme.png" width="500">

```julia
# Using Makie's built-in ggplot2 theme
fig = plot_anova(result,
    x_grouping = :PreviousCongruency,
    y_grouping = :CurrentCongruency,
    plot_type = :line,
    theme = theme_ggplot2()
)
```

<img src="docs/src/assets/examples/line_ggplot2_theme.png" width="500">

```julia
custom_theme = Theme(
    palette = (color = [:black, :grey],),
    Axis = (
        xlabelsize = 24,
        ylabelsize = 24,
        xticklabelsize = 20,
        yticklabelsize = 20,
        titlesize = 28
    ),
    Legend = (
        labelsize = 18,
        titlesize = 20
    )
)

fig = plot_anova(result,
    x_grouping = :PreviousCongruency,
    y_grouping = :CurrentCongruency,
    plot_type = :bar,
    theme = custom_theme,
    axis_title = "Congruency Sequence Effect",
    axis_xlabel = "Previous Trial",
    axis_ylabel = "Mean RT [ms]",
    legend_title = "Current Trial",
    legend_framevisible = false,
    legend_order = [:Incongruent, :Congruent]
)
```

<img src="docs/src/assets/examples/bar_custom_theme.png" width="500">

## Citation

If you use AnovaFun.jl in your research, please cite it:

```bibtex
@software{mackenzie2026anovafun,
  author    = {Mackenzie, Ian G. and Sonntag, Samuel and Dudschig, Carolin},
  title     = {{AnovaFun.jl}},
  year      = {2026},
  url       = {https://github.com/igmmgi/AnovaFun.jl},
  doi       = {10.5281/zenodo.18139228}
}
```

## License

MIT License
