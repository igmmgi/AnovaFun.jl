# AnovaFun.jl

```@docs
AnovaFun
```

A Julia package for analysis of factorial experiments, including repeated measures (within-subjects), between-subjects, and mixed designs, inspired by the R packages afex, ez and emmeans.

## Overview

AnovaFun.jl provides comprehensive ANOVA functionality for factorial experimental designs. The package implements traditional ANOVA methods with support for within-subjects (repeated measures), between-subjects, and mixed designs.

**Note**: This package implements a subset of features from R packages afex, ez, and emmeans, focusing on common ANOVA analyses. It has been tested against R's aov, ezANOVA, afex, emmeans, and JASP's ANOVA interface.

## Features

- **Between-subjects ANOVA** - Exact Type III ANOVA for balanced and unbalanced designs
- **Within-subjects (Repeated Measures) ANOVA** - Exact Type III repeated-measures ANOVA
- **Mixed-design ANOVA** - Arbitrary numbers of between- and within-subjects factors (balanced or unbalanced)
- **Estimated Marginal Means (`emmeans`)** - Unweighted EMMs and confidence intervals matching R's `afex` + `emmeans`
- **Pairwise Comparisons (`pairwise`)** - Post-hoc contrasts with `:none`, `:bonferroni`, `:holm`, and `:sidak` adjustments
- **Sphericity Tests & Corrections** - Mauchly's test plus Greenhouse-Geisser (`:GG`) and Huynh-Feldt (`:HF`) corrections for within and mixed designs
- **Effect Sizes** - Partial $\eta_p^2$ (`:pes`), generalized $\eta_G^2$ (`:ges`), $\eta^2$ (`:es`), and $\omega^2$ (`:os`)
- **t-tests** - Paired (with optional participant `id` alignment) and independent (Student and Welch) t-tests
- **Power Analysis** - Simulation-based power analysis and sample size estimation
- **Plots** - Publication-quality and interactive plots via Makie (`CairoMakie` / `GLMakie`)
- **APA Output** - Publication-ready tables (`PrettyTables`) and inline APA formatters (`fstat`, `tstat`, `m_ci`)

## Quick Start

```julia
using AnovaFun

# Load your data (long format, one row per observation)
# data = CSV.read("your_data.csv", DataFrame)

# Between-subjects ANOVA
result = anova(data, :dv, :subject, between = [:group])

# Within-subjects ANOVA
result = anova(data, :dv, :subject, within = [:time])

# Mixed design
result = anova(data, :dv, :subject, between = [:group], within = [:time])

# View results
result.table  # ANOVA table

# Estimated marginal means
em = emmeans(result)

# Interactive plots
plot_anova(em, x_grouping = :time, y_grouping = :group)
```

## Installation

```julia
# From the Julia General Registry
using Pkg
Pkg.add("AnovaFun")

# Or directly from GitHub
Pkg.add(url="https://github.com/igmmgi/AnovaFun.jl")
```


## Documentation

- [API Reference](@ref)

