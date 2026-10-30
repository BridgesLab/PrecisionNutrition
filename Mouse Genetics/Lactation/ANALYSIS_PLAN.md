# Mammary *Lipg* / *Mfsd2a* expression and milk DHA: analysis plan

*Status (30 Oct 2026): TSC is ready for analysis; OXTR is waiting on milk lipids. See [Data status](#data-status).*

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
| TSC | mouse | bulk tissue (GSE175620) | GC-MS | ↑ | **↑** | no change | 10 paired (5 KO, 5 WT) |
| OXTR | mouse | snRNA → pseudobulk (GSE289680) | lipidomics | ↓ | ↓ | no change | 4/group |
| ATGL | mouse | **not sequenced** | lipidomics | ↓ | to sum | — | 3–4/group |
| HFD | mouse | bulk tissue (GSE176118; HFD × metformin) | GC-MS | ↓ | ↓ | TBD | 4/group, 4 groups |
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
| Secondary | log absolute milk DHA, adjusted for total fat | all with RNA |
| Secondary | log PC-DHA | lipidomics studies with RNA: OXTR, GDM (ATGL if sequenced) |
| Secondary | log LPC-DHA (the MFSD2A substrate) | OXTR (and other lipidomics panels that include it) |
| Exploratory | PC-DHA ÷ total DHA (share of DHA in the phospholipid pool) | same |
| Exploratory | transfer efficiency, milk DHA vs plasma DHA | GDM |
| Specificity | AA, EPA, LA, oleate, palmitate | all |

**Specificity prediction.** MFSD2A prefers long-chain PUFA LPCs, so slopes should
rank DHA ≈ EPA > AA ≫ LA/oleate.

**Why mol% is primary (decided 30 Oct 2026).** Several models change total milk
fat directly: OXTR and ATGL through adipocyte lipolysis. In OXTR, DHA mol% goes
up in the KO (8.2 vs 5.1) while absolute DHA goes down, because total TG falls
about 3-fold. Mol% asks whether DHA is enriched relative to other fatty acids,
which is the uptake question, and is not confounded by total fat output.
Absolute DHA adjusted for total fat is reported as a secondary outcome.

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
- OXTR mouse 546: **excluded from the primary analysis**, matching the
  published analysis (outlier). Including it is a sensitivity analysis.
- Species-specific estimates.
- Influence diagnostics within the small mouse studies.
- *Btn1a1* should track total fat, not DHA%.

## Data status

Mouse data are built from public sources by `get_geo_data.qmd`; `data_check.qmd`
reports readiness.

### TSC: ready for analysis
- **RNA:** GSE175620. Bulk mammary gland, PND16.5, 11 dams (6 KO, 5 WT). Salmon
  transcripts were summed to genes with Ensembl GRCm38.101, the release the index
  was built from.
- **Key:** the GEO submission sheet in BridgesLab/TissueSpecificTscKnockouts maps
  each library to a mouse ID (`metadata/TSC_id_key.csv`).
- **Milk lipids:** GC-MS FAME from the same repo (commit `8a19ec8`), with no
  cleaning steps. Includes DHA mol%, the specificity FAs and total FA (nmol).
- **Total fat:** creamatocrit from batch 2 of the milk-fat file, which is the
  same dams. The published milk-fat figure used batch 1, which is different dams.
- **Pairing:** 10 dams (5 KO, 5 WT). Dam `7981` has RNA but no lipids.
- **Checks:** all pass.
  - Milk DHA is 0.49–0.97 mol%; the KO mean is 0.74 vs 0.52 in WT.
  - *Lipg* has 74–252 counts and *Mfsd2a* 485–1,818 counts per sample.

### OXTR: RNA ready, waiting on milk lipids
- **RNA:** GSE289680, one 10x run of 8 hashtag-multiplexed dams (4 flox,
  4 adipocyte *Oxtr* KO).
  - GEO has no per-nucleus animal or cell-type labels, so these come from
    `metadata/OXTR_cell_annotations.csv.gz`, exported from the published Seurat
    object.
  - Epithelial pseudobulk is built from the GEO matrix.
- **Raw vs ambient-corrected counts:** GEO has raw Cell Ranger counts, while the
  Seurat object was ambient-corrected. Milk-protein genes are therefore higher
  from GEO. *Lipg* and *Mfsd2a* agree to within one count per dam.
- **Checks:** all RNA checks pass.
  - *Mfsd2a* has 176–482 counts per dam.
  - *Lipg* has 7–41 counts per dam, with 7 of 8 dams at ≥ 10.
- **Needed:** per-dam milk lipidomics (total DHA, PC-DHA, the specificity FAs and
  total fat), keyed to `Mm_mammary_WT_01` … `Mm_mammary_Oxtr-KO_04` or to an
  ID key.

### Other studies
- **HFD × metformin:** RNA is built (GSE176118, 16 samples). Needs milk lipids
  and a key from libraries (`1422-HS-n`) to mouse IDs.
- **Body fat:** confirm whether this is the GSE176118 mice, with maternal body
  fat as a covariate.
- **GDM:** GEO accession for the milk-cell RNA; lipid and plasma tables kept
  outside git.
- **ATGL, WFD:** not sequenced. ATGL would add a third PC-DHA study. Checking
  whether RNAseq or qPCR (*Lipg*, *Mfsd2a*, *Btn1a1* plus reference genes) is
  feasible. qPCR would enter as ΔCt, z-scored within study like the other
  platforms; `data_check.qmd` would need a qPCR input type.

## Open questions

1. Are *LIPG* and *MFSD2A* detected in the GDM milk-cell RNA?
2. ~~Is *Lipg* detected in the bulk mouse data?~~ Yes: in TSC and HFD bulk
   tissue it has 21–259 counts per sample, so it stays a primary gene.
3. Are the elevated-BMI and elevated-glucose groups part of the GDM cohort? If
   so, they become continuous covariates in Arm 1, not separate studies.
4. Do the lipidomics panels include PE-DHA or TG-DHA species?

## Possible extensions

- A DHA- or fish-oil-supplemented lean mouse with tissue RNA. This would be a
  second DHA-up contrast without metabolic disease.
- Causal tests: mammary *Mfsd2a* loss or gain of function, or a labelled LPC-DHA
  tracer.
