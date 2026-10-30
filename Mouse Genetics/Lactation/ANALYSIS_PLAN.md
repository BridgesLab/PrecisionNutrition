# Mammary *Lipg* / *Mfsd2a* expression and milk DHA: analysis plan

*Status: design agreed; collecting data (October 2026).*

## Question

Does mammary expression of the LPC-DHA uptake pathway predict milk DHA, across
mouse models and human lactation?

## Hypothesis

DHA is made **peripherally**, mainly in the liver, not in the mammary gland. It
reaches the gland on circulating phospholipid. There, **LIPG** (endothelial
lipase) releases **LPC-DHA**, and **MFSD2A** imports it. Imported LPC-DHA is
re-esterified into PC. So milk DHA should depend on two things: how much DHA is
circulating, and how much uptake capacity the gland has.

Mammary DHA synthesis (*Fads*/*Elovl*) is **out of scope**, because other data
from the lab point to peripheral synthesis.

## Studies

RNA and milk lipids come from the **same individuals** in every study, so all
analyses use individual-level data.

| Study | Species | RNA | Lipid method | Total fat | DHA | *Mfsd2a* | n |
|---|---|---|---|---|---|---|---|
| TSC | mouse | bulk tissue | GC-MS | ↑ | **↑** | no change | 3–4/group |
| OXTR | mouse | snRNA → pseudobulk | lipidomics | ↓ | ↓ | no change | 4/group |
| ATGL | mouse | **not sequenced** | lipidomics | ↓ | to sum | — | 3–4/group |
| HFD | mouse | bulk tissue | GC-MS | ↓ | ↓ | TBD | 3–4/group |
| WFD | mouse | **not sequenced** | GC-MS | ? | ↓ | — | 3–4/group |
| Body fat | mouse | bulk tissue | GC-MS | TBD | TBD | TBD | 3–4/group |
| GDM | human | milk-shed MECs | lipidomics + **plasma FA** | no change | ↓ | ↓ | ~20 vs 20 |
| Elevated BMI | human | milk-shed MECs? | GC-MS | no change | ↓ | TBD | ? |
| Elevated glucose | human | milk-shed MECs? | GC-MS | no change | ↓ | TBD | ? |

**The contrasts help each other:**
- TSC is the only model where DHA goes up.
- GDM, BMI and glucose lower DHA with **no change in total fat**.
- OXTR, ATGL and HFD lower both total fat and DHA.

That spread is what lets "DHA-specific" genes be separated from "milk-fat output"
genes.

## Genes

| Role | Mouse | Human | Why |
|---|---|---|---|
| Primary | *Lipg* | *LIPG* | Makes LPC-DHA from circulating phospholipid |
| Primary | *Mfsd2a* | *MFSD2A* | Imports LPC-DHA |
| Positive control | *Btn1a1* | *BTN1A1* | Should track total milk fat, **not** DHA |

Holm correction across the two primary genes, within each arm.

**What the OXTR snRNA shows about these genes:**
- ***Mfsd2a* is luminal-epithelial.** It is in ~20% of MEC nuclei and absent
  from the endothelium. That makes epithelial pseudobulk the right measure, and
  it matches the human milk-shed MECs.
- ***Lipg* is sparse in nuclei.** It is in ~2% of epithelial nuclei, and the
  endothelium is under-sampled (81 nuclei in total). Summed per animal it has
  7–41 counts, which is borderline but usable. Bulk tissue RNA is the better
  *Lipg* readout.
- **Neither gene changes in the OXTR KO.** Epithelial *Mfsd2a* is +0.03,
  p = 0.38. OXTR therefore looks like a **supply-side** DHA loss, a useful
  contrast with GDM.

## Outcomes

| Tier | Outcome | Studies |
|---|---|---|
| Primary | log milk DHA, mol% of total FA | all with RNA |
| Secondary | log PC-DHA | lipidomics studies with RNA: OXTR, GDM (ATGL if sequenced) |
| Exploratory | PC-DHA ÷ total DHA (share of DHA in the phospholipid pool) | same |
| Exploratory | transfer efficiency, milk DHA vs plasma DHA | GDM |
| Specificity | AA, EPA, LA, oleate, palmitate | all |

**Specificity prediction.** MFSD2A prefers long-chain PUFA LPCs, so slopes should
rank DHA ≈ EPA > AA ≫ LA/oleate.

**Platforms.** GC-MS gives total DHA. Lipidomics gives PC-DHA plus total DHA
summed across species. Expression is z-scored within each study, so slopes mean
"SD change in DHA per SD of expression". Platform is tested as a moderator.

## Analysis: two arms

The mouse studies are too small (6–8 animals) for a slope each, and the human
study is the only one with plasma. So the analysis runs as two arms, and the main
claim is that both species agree.

### Arm 1: Human GDM (n ≈ 40)

1. **Descriptive: compare plasma and milk DHA, GDM vs control.**
   - Plasma unchanged but milk ↓ means a **transfer defect** at the gland,
     which supports the uptake hypothesis.
   - Both ↓ means a supply problem.
2. **Association:** `log(milk DHA) ~ z(gene) + log(plasma DHA) + GDM`. Also
   report the milk ÷ plasma ratio version.
3. **The same model for PC-DHA.**
4. **Attenuation (secondary):** does gene expression account for part of the
   GDM effect on milk DHA, given plasma DHA? Bootstrap CI; this is not a formal
   mediation claim.

Power: n = 40 with 2–3 covariates gives ~80% power to detect a partial r ≈ 0.44.

### Arm 2: Mouse, pooled (~30–40 animals across ~5 studies)

One model across all mice:

- **Frequentist:** `lmer(log(DHA%) ~ z(gene) + study + (0 + z(gene) | study))`.
  If the random slope is singular, fall back to a common slope with study
  intercepts.
- **Bayesian:** the same model in brms, with a weakly informative prior on the
  slope SD.
- **No total-fat covariate:** DHA as % of total FA already adjusts for total fat.
- **Group handling:** the primary model is not adjusted for perturbation group;
  the evidence is that the gene and DHA move together across *different*
  perturbations. Adjusting for group within each study is a sensitivity analysis.
- **Measures:** epithelial pseudobulk for snRNA. For bulk tissue, adjust for the
  epithelial fraction, deconvolved from the snRNA reference.

Power: ~80% for a pooled r ≈ 0.5.

### Combining the arms

The two slopes are shown side by side on the standardized scale. They are not
pooled into a single random-effects estimate, because there are only two sources.
Optionally, a brms model with a species-level random slope gives a combined
estimate that reflects the heterogeneity.

### Exploratory: joint pathway model

`log(DHA) ~ z(Lipg) + z(Mfsd2a) + z(Lipg):z(Mfsd2a) + …`

- Independent main effects suggest two contributing steps.
- A positive interaction suggests a substrate–transporter pair that limits each
  other.
- If one gene absorbs the other, they are probably co-regulated markers.

This is underpowered and pooled only.

## Robustness

- Leave one study out, with TSC first because it is the only DHA-up model.
- Species-specific estimates.
- Influence diagnostics within the small mouse studies.
- *Btn1a1* should track total fat, not DHA%.

## Data needed

Run `data_check.qmd` for the current status. Outstanding items:

- **GDM:** milk-cell counts; lipid table with plasma DHA; plasma–milk collection
  timing; BMI, glucose and parity.
- **OXTR:** per-animal milk lipidomics, plus a key from snRNA IDs to lipid IDs.
- **TSC, HFD, body fat:** raw bulk counts and per-animal lipids.
- **ATGL, WFD:** sequence the stored tissues. ATGL would add a third PC-DHA
  study.

## Open questions

1. Are *LIPG* and *MFSD2A* detected in the GDM milk-cell RNA?
2. Is *Lipg* detected in the bulk mouse data? This decides whether it stays a
   primary gene.
3. Are the elevated-BMI and elevated-glucose groups part of the GDM cohort? If
   so, they become continuous covariates in Arm 1, not separate studies.
4. Do the lipidomics panels include PE-DHA or TG-DHA species?

## Possible extensions

- A DHA- or fish-oil-supplemented lean mouse with tissue RNA. This would be a
  second DHA-up contrast without metabolic disease.
- Causal tests: mammary *Mfsd2a* loss or gain of function, or a labelled LPC-DHA
  tracer.
