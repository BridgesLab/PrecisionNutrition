---
title: "Directed Acyclic Graphs for Bidirectional MR: Calcium ↔ Cholesterol"
author: "Dave Bridges"
date: today
editor: source
format:
  html:
    toc: true
    toc-location: right
    keep-md: true
    code-fold: true
    code-summary: "Show the code"
    fig-path: "figures/"
theme: journal
execute:
  echo: true
  warning: false
---


::: {.cell}

:::


## Purpose

These DAGs illustrate the two competing causal hypotheses for the
cholesterol–calcium association tested in the bidirectional MR analysis.
Both include an unmeasured confounding node (U) to show why observational
associations alone cannot settle the direction, and to make the IV
assumptions explicit.

**IV assumptions** (required for valid MR):

1. **Relevance** — the instrument associates with the exposure (Z → X).
2. **Independence** — the instrument is independent of all confounders
   (no Z ← U path).
3. **Exclusion restriction** — the instrument affects the outcome only
   through the exposure (no Z → Y direct path).

---

## Hypothesis 1: Cholesterol → Calcium (supported)

Genetic variants that instrument *cholesterol* (e.g. cis-HMGCR SNPs)
are used as instruments. If the causal arrow runs Chol → Ca, these
instruments should predict calcium in proportion to their cholesterol
effect.


::: {.cell}

```{.r .cell-code}
dag_chol_ca <- dagify(
  Calcium     ~ Cholesterol + U,
  Cholesterol ~ IV          + U,
  exposure = "Cholesterol",
  outcome  = "Calcium",
  latent   = "U",
  labels   = c(
    IV          = "Cholesterol\nInstruments\n(e.g. HMGCR SNPs)",
    Cholesterol = "Serum\nCholesterol",
    Calcium     = "Serum\nCalcium",
    U           = "Unmeasured\nConfounders"
  ),
  coords = list(
    x = c(IV = 0,   Cholesterol = 1.5, Calcium = 3,   U = 1.5),
    y = c(IV = 1,   Cholesterol = 1,   Calcium = 1,   U = 0)
  )
)

tidy_dag1 <- tidy_dagitty(dag_chol_ca)
tidy_dag1$data <- tidy_dag1$data |>
  mutate(node_type = case_when(
    name == "IV"          ~ "Instrument",
    name == "Cholesterol" ~ "Exposure",
    name == "Calcium"     ~ "Outcome",
    name == "U"           ~ "Latent",
    TRUE                  ~ "Instrument"
  ))

draw_dag(
  tidy_dag1,
  "Hypothesis 1: Cholesterol → Calcium",
  "IV assumptions: relevance ✓  |  independence ✓  |  exclusion restriction ✓"
)
```

::: {.cell-output-display}
![DAG for Cholesterol → Calcium MR. IV = genome-wide cholesterol instruments (e.g. HMGCR cis-SNPs). U = unmeasured confounders (diet, lifestyle, shared metabolic factors). Dashed arrows from U indicate unobserved confounding. Absence of a direct IV → Calcium arrow encodes the exclusion restriction.](bidirectional_mr_dags_files/figure-html/dag-chol-ca-1.png){width=672}
:::
:::


---

## Hypothesis 2: Calcium → Cholesterol (null in human MR)

Genetic variants that instrument *calcium* are used as instruments.
If the causal arrow runs Ca → Chol, these instruments should predict
cholesterol. In the human bidirectional MR this direction was not
supported (β ≈ 0.03, p = 0.39).


::: {.cell}

```{.r .cell-code}
dag_ca_chol <- dagify(
  Cholesterol ~ Calcium + U,
  Calcium     ~ IV      + U,
  exposure = "Calcium",
  outcome  = "Cholesterol",
  latent   = "U",
  labels   = c(
    IV          = "Calcium\nInstruments\n(277 SNPs)",
    Calcium     = "Serum\nCalcium",
    Cholesterol = "Serum\nCholesterol",
    U           = "Unmeasured\nConfounders"
  ),
  coords = list(
    x = c(IV = 0, Calcium = 1.5, Cholesterol = 3, U = 1.5),
    y = c(IV = 1, Calcium = 1,   Cholesterol = 1, U = 0)
  )
)

tidy_dag2 <- tidy_dagitty(dag_ca_chol)
tidy_dag2$data <- tidy_dag2$data |>
  mutate(node_type = case_when(
    name == "IV"          ~ "Instrument",
    name == "Calcium"     ~ "Exposure",
    name == "Cholesterol" ~ "Outcome",
    name == "U"           ~ "Latent",
    TRUE                  ~ "Instrument"
  ))

draw_dag(
  tidy_dag2,
  "Hypothesis 2: Calcium → Cholesterol",
  "Human MR result: β = 0.032, p = 0.39  —  NOT supported"
)
```

::: {.cell-output-display}
![DAG for Calcium → Cholesterol MR. IV = genome-wide serum calcium instruments (277 SNPs, R² = 0.064, F = 95). U = unmeasured confounders. Human MR result: β = 0.032, p = 0.39 — consistent with no causal effect of calcium on cholesterol.](bidirectional_mr_dags_files/figure-html/dag-ca-chol-1.png){width=672}
:::
:::


---

## Side-by-side comparison


::: {.cell}

```{.r .cell-code}
p1 <- draw_dag(
  tidy_dag1,
  "Hypothesis 1: Cholesterol → Calcium",
  "β = 0.065 (IVW), p = 5.8×10⁻⁴  ✓  Supported"
)

p2 <- draw_dag(
  tidy_dag2,
  "Hypothesis 2: Calcium → Cholesterol",
  "β = 0.032 (IVW), p = 0.39  ✗  Not supported"
)

p1 + p2
```

::: {.cell-output-display}
![Both hypotheses side by side. Left: Cholesterol → Calcium (supported; β = 0.065, p = 5.8×10⁻⁴ for total cholesterol). Right: Calcium → Cholesterol (null; β = 0.032, p = 0.39). Colour scheme: yellow = instrument, dark blue = exposure, steel blue = outcome, grey = unmeasured confounder. Dashed arrows = unmeasured confounding.](bidirectional_mr_dags_files/figure-html/dag-combined-1.png){width=1248}
:::
:::


---

## Session info


::: {.cell}

```{.r .cell-code}
sessionInfo()
```

::: {.cell-output .cell-output-stdout}

```
R version 4.6.2 (2026-10-29)
Platform: aarch64-apple-darwin23
Running under: macOS Golden Gate 27.2

Matrix products: default
BLAS:   /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRblas.0.dylib 
LAPACK: /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1

locale:
[1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8

time zone: America/Detroit
tzcode source: internal

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
 [1] patchwork_1.3.2 ggrepel_0.9.8   ggdag_0.2.13    dagitty_0.3-4  
 [5] lubridate_1.9.5 forcats_1.0.1   stringr_1.6.0   dplyr_1.2.1    
 [9] purrr_1.2.2     readr_2.2.0     tidyr_1.3.2     tibble_3.3.1   
[13] ggplot2_4.0.3   tidyverse_2.0.0

loaded via a namespace (and not attached):
 [1] viridis_0.6.5      generics_0.1.4     stringi_1.8.9      hms_1.1.4         
 [5] digest_0.6.39      magrittr_2.0.5     evaluate_1.0.5     grid_4.6.2        
 [9] timechange_0.4.0   RColorBrewer_1.1-3 fastmap_1.2.0      jsonlite_2.0.0    
[13] gridExtra_2.3.1    viridisLite_0.4.3  scales_1.4.0       tweenr_2.0.3      
[17] cli_3.6.6          graphlayouts_1.2.4 rlang_1.3.0        polyclip_1.10-7   
[21] tidygraph_1.3.1    cachem_1.1.0       withr_3.0.3        yaml_2.3.12       
[25] otel_0.2.0         tools_4.6.2        tzdb_0.5.0         memoise_2.0.1     
[29] boot_1.3-32        curl_7.1.0         vctrs_0.7.3        R6_2.6.1          
[33] lifecycle_1.0.5    V8_8.2.0           htmlwidgets_1.6.4  MASS_7.3-66       
[37] ggraph_2.2.2       pkgconfig_2.0.3    pillar_1.11.1      gtable_0.3.6      
[41] glue_1.8.1         Rcpp_1.1.1-1.1     ggforce_0.5.0      xfun_0.59         
[45] tidyselect_1.2.1   rstudioapi_0.19.0  knitr_1.51         farver_2.1.2      
[49] htmltools_0.5.9    igraph_2.3.3       labeling_0.4.3     rmarkdown_2.31    
[53] compiler_4.6.2     S7_0.2.2          
```


:::
:::

