# Mammary *Lipg* / *Mfsd2a* expression and milk DHA: analysis plan

*Status (24 Nov 2026): TSC and HFD are ready for individual-level analysis (HFD thinly paired); OXTR is ready as a group-level contrast. A first mouse-only look is in `explore_dha_associations.qmd`; see [Interim findings](#interim-findings-mouse-24-nov-2026). IMAGE-GDM is still needed.*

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

In most studies RNA and milk lipids come from the **same individuals**, so those
studies enter as individual-level data. **OXTR is the exception:** the sequenced
dams are not the dams whose milk was profiled, so OXTR contributes only a
group-level contrast (see [Contrast-level analysis](#contrast-level-analysis-all-studies)).

| Study | Species | RNA | Lipid method | Total fat | DHA | *Mfsd2a* | n |
|---|---|---|---|---|---|---|---|
| TSC | mouse | bulk tissue (GSE175620) | GC-MS | ↑ | **↑** | no change | 10 paired (5 KO, 5 WT) |
| OXTR | mouse | snRNA → pseudobulk (GSE289680) | lipidomics | ↓ | mol% **↑**, absolute ↓ | no change | **not paired**: RNA 4 + 4; milk 5 KO + 6 flox (546 excluded) |
| ATGL | mouse | **validation** (qPCR later) | lipidomics | ↓ | to sum | — | 3–4/group |
| HFD | mouse | bulk tissue (GSE176118; HFD × metformin) | GC-MS | no change | ↓ (HFD), ≈ (metformin) | no change | RNA 4/group; 10 paired for DHA (NCD 4, NCD+Met 1, HFD 1, HFD+Met 4) |
| WFD | mouse | **validation** (qPCR later) | GC-MS | ? | ↓ | — | 3–4/group |
| Body fat | mouse | bulk tissue | GC-MS | TBD | TBD | TBD | 3–4/group |
| IMAGE-GDM | human | milk-shed MECs | lipidomics + **plasma FA** | no change | ↓ with GDM, BMI and glucose | ↓ | ~20 GDM vs 20 control |

**The contrasts help each other:**
- TSC raises DHA mol% with no change in *Mfsd2a*.
- OXTR raises DHA mol% while total fat falls, with no change in *Mfsd2a*.
- In IMAGE-GDM, GDM, BMI and glucose lower DHA with **no change in total fat**.
- HFD lowers DHA mol% about 2.7-fold without lowering total FA; metformin has
  no effect on DHA under either diet. ATGL (held out for validation) lowers
  both total fat and DHA.

That spread is what lets "DHA-specific" genes be separated from "milk-fat output"
genes.

## Genes

| Role | Mouse | Human | Why |
|---|---|---|---|
| Primary | *Lipg* | *LIPG* | Makes LPC-DHA from circulating phospholipid |
| Primary | *Mfsd2a* | *MFSD2A* | Imports LPC-DHA |
| Positive control | *Btn1a1* | *BTN1A1* | Should track total milk fat, **not** DHA |
| Exploratory | *Slc27a4* | *SLC27A4* | FATP4, long-chain FA uptake; weak dam-level PUFA association in mouse |
| Exploratory | *Pla2g4a* | *PLA2G4A* | cPLA2α; tracks DHA across models at group level, not between dams |
| Exploratory | *Limd1* | *LIMD1* | Strongest dam-level DHA association in mouse; wrong direction in OXTR |
| Exploratory | *Acsl4* | *ACSL4* | PUFA-preferring acyl-CoA synthetase (AA, DHA → phospholipid); best lipid-handling candidate in OXTR; tracks DHA in TSC, OXTR and HFD |

Holm correction across the two primary genes, within each arm. The exploratory
genes were nominated from the mouse data (see [Interim findings](#interim-findings-mouse-24-nov-2026))
and are tested, not re-discovered, in IMAGE-GDM and the validation cohort.

**What the OXTR snRNA shows about these genes:**
- ***Mfsd2a* is luminal-epithelial.** It is in ~20% of MEC nuclei and absent
  from the endothelium. That makes epithelial pseudobulk the right measure, and
  it matches the human milk-shed MECs.
- ***Lipg* is sparse in nuclei.** It is in ~2% of epithelial nuclei, and the
  endothelium is under-sampled (81 nuclei in total). Summed per animal it has
  7–41 counts, which is borderline but usable. Bulk tissue RNA is the better
  *Lipg* readout.
- **Neither gene changes significantly in the OXTR KO.** In epithelial
  pseudobulk (log2 CPM, Welch t), *Mfsd2a* is +0.33 (p = 0.24) and *Lipg* +0.06
  (p = 0.91). *Btn1a1* is −0.71 (p = 0.08), in line with lower milk fat. DHA
  mol% rises 1.66-fold (p = 0.01). So OXTR is a DHA-enrichment contrast that
  the uptake genes do not obviously explain: a useful test of specificity, and a
  possible point against the hypothesis.

## Outcomes

| Tier | Outcome | Studies |
|---|---|---|
| Primary | log milk DHA, mol% of total FA | all with RNA |
| Secondary | log absolute milk DHA, adjusted for total fat | all with RNA |
| Secondary | log PC-DHA | lipidomics studies with RNA: OXTR, IMAGE-GDM |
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

## Analysis: two individual-level arms plus a contrast-level analysis

The mouse studies are too small (6–8 animals) for a slope each, and the human
study is the only one with plasma. So the individual-level analysis runs as two
arms, and the main claim is that both species agree. A contrast-level analysis
then uses every study, including those without paired animals.

### Arm 1: Human, IMAGE-GDM (n ≈ 40)

IMAGE-GDM is one cohort with milk-cell RNA, milk lipidomics and plasma fatty
acids from people with and without GDM. BMI and glucose are measured in the
same participants, so they are covariates within this arm, not separate
studies.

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
5. **BMI and glucose (secondary):** replace GDM with continuous BMI or glucose
   (e.g. fasting or OGTT 2-h glucose) in models 2 and 4. Because GDM, BMI and
   glucose are correlated, report them as alternative exposures, not in one
   model.

Power: n = 40 with 2–3 covariates gives ~80% power to detect a partial r ≈ 0.44.

### Arm 2: Mouse, pooled (~25–35 paired animals)

Studies with paired animals only (TSC, HFD, body fat). OXTR is **not** in this
model, and ATGL/WFD are held out for validation. One model
across all mice:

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
- **Normalisation (decided 24 Nov 2026):** composition-robust size factors
  (median-of-ratios, or TMM), never total counts. Milk-protein transcripts are
  ~60% of bulk mammary libraries and their share differs between groups; with
  total-count CPM this shifted every other gene by about ±0.15–0.18 log2 in a
  direction that happened to match DHA (TSC KO up, HFD down), producing
  spurious, one-sided genome-wide associations.

Power: ~80% for a pooled r ≈ 0.5.

### Contrast-level analysis (all studies)

Each perturbation contributes one contrast: the gene's log fold change (with
its SE) and the log ratio of DHA mol% (with its SE), each estimated within the
study. This is the only way OXTR enters.

- **Contrasts:** TSC KO vs WT; OXTR KO vs flox; HFD vs NCD and metformin vs
  control (main effects of the 2 × 2); GDM vs
  control in IMAGE-GDM.
- **Model:** a meta-regression of the DHA log ratio on the gene log fold change,
  weighted by inverse variance, with measurement error in both axes handled in
  brms (`me()` or latent true values) or as a Deming-type sensitivity analysis:

  ```r
  brm(dha_lr | se(dha_se) ~ me(gene_lfc, gene_se), data = contrasts)
  ```

- **Caveats:**
  - About 6–8 points, so this is supporting evidence, not the primary test.
  - It is ecological. A between-contrast slope need not equal the within-animal
    slope, so it is reported beside Arms 1 and 2, not pooled with them.
  - Contrasts from the same study (the HFD 2 × 2) share controls; use a study
    random intercept or keep only one contrast per study as a sensitivity
    analysis.
- **What to expect:** TSC and OXTR both raise DHA mol% without a clear
  *Mfsd2a* change, so the contrast-level slope may be flat. If so, that points
  to supply-side DHA changes in the mouse models, which itself argues for the
  plasma-adjusted human arm as the cleaner test of uptake.

### Cross-model concordance screen (discovery)

The most general hypothesis is that a DHA-relevant gene moves **with milk DHA
in every model that changes it**. Genome-wide, per study (all RNA samples):

- limma-voom contrasts: TSC KO vs WT, OXTR KO vs flox (epithelial
  pseudobulk), HFD vs NCD. Each moderated t → z, signed by the direction of the
  DHA change (+, +, −), combined by Stouffer's method; BH FDR.
- Genes that agree in two models and diverge in one are labelled by the outlier
  ("all but HFD", etc.), since which model breaks may be informative.
- Metformin contrasts (DHA unchanged) serve as a negative control.
- Then checked at the dam level within groups (TSC + HFD) and against a *Wap*
  composition flag. This shares samples with the group-level stage, so it is
  a different question, not independent confirmation.
- Ecological and exploratory: it nominates genes for IMAGE-GDM and qPCR.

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

## Validation cohort: ATGL and WFD (decided 30 Oct 2026)

ATGL and WFD have milk lipids but no RNA. They are **held out** of discovery
and used afterwards to test its findings by qPCR on stored mammary tissue.

- **What is tested:** only genes that come out of discovery (at most *Lipg*,
  *Mfsd2a*, *Btn1a1*, plus anything from the exploratory analyses), with
  reference genes chosen to be stable across the discovery RNAseq.
- **Pre-specified before running qPCR:** for each gene, the expected direction
  in each model and the expected DHA mol% slope from the discovery estimate.
  Write these down in this plan and commit them before the qPCR is run.
- **Analysis:** ΔCt, z-scored within study, entered as in Arm 2 if the
  tissue and milk come from the same dams, otherwise as group contrasts. The
  test is whether the validation slope is in the predicted direction and
  inside the discovery prediction interval.
- **Why these two:** ATGL changes total fat (like OXTR), and WFD lowers DHA by
  diet (supply), so together they test whether a discovery association is
  uptake-specific.
- `data_check.qmd` will need a qPCR input type when the data arrive.

## Robustness

- Leave one study out, with TSC first because it is the only DHA-up model.
- OXTR mouse 546: **excluded from the primary analysis**, matching the
  published analysis (outlier). Including it is a sensitivity analysis of the
  OXTR contrast.
- OXTR snRNA vs whole-tissue pseudobulk for the OXTR contrast.
- Species-specific estimates.
- Influence diagnostics within the small mouse studies.
- *Btn1a1* should track total fat, not DHA%.

## Interim findings (mouse, 24 Nov 2026)

From `explore_dha_associations.qmd` (TSC + HFD paired dams, OXTR at group
level; median-of-ratios normalisation). Exploratory; bulk tissue not yet
adjusted for epithelial fraction.

**Milk DHA**
- DHA mol% log ratio: TSC KO +0.33 (p = 0.05), OXTR KO +0.51 (p = 0.01),
  HFD −1.00 (p = 0.0003, with milk batch as a covariate), metformin ≈ 0 under
  either diet.

**Primary genes: no support yet**
- *Mfsd2a*: null at the dam level (within-group r ≈ 0.04–0.10) and in every
  group contrast; no consistent direction across models.
- *Lipg*: null (within-group r ≈ 0.25, p = 0.19).
- *Btn1a1* (positive control) does not track total fat as expected in bulk
  tissue; likely confounded by composition.

**Cross-model concordance screen**
- Of ~8,300 genes expressed in all three models, 4 agree in all three at
  FDR < 0.05: *Ptgs1* (COX-1), *Man2b1* and *Faah* against DHA, *Pon3* with DHA.
  None holds at the dam level; *Ptgs1* and *Man2b1* track *Wap* (composition);
  *Faah* also moves with metformin.
- No uptake or transport gene passes.

**Exploratory candidates**
- *Pla2g4a*: tracks DHA at group level (TSC +0.73, p = 0.002; HFD −0.70;
  OXTR +0.27) but not between dams within group (r ≈ −0.13). Partly
  stromal/immune in snRNA. Too lowly expressed in HFD to pass screen filters.
- *Slc27a4* (FATP4): within-group dam-level r = 0.47 (p = 0.048), tracking
  long-chain PUFA generally (LA 0.59, DHA 0.48) and against palmitate; no
  group-level signal. Epithelial-enriched (9% of MEC nuclei). Its earlier,
  stronger support was the normalisation artefact.
- *Limd1*: strongest dam-level gene (within-group t ≈ 4.8) but opposite
  direction in OXTR.
- *Acsl4* (added 24 Nov 2026): the best lipid-handling candidate when OXTR
  is analysed alone. No OXTR epithelial gene reaches FDR < 0.1 (4 vs 4
  dams); among lipid-handling genes *Acsl4* is up 0.51 log2 (p = 0.04),
  most frequent in luminal epithelium (38% of nuclei), and ACSL4's
  preferred substrates AA and DHA are the fatty acids enriched in KO milk
  (EPA, also a substrate, falls). It goes with DHA in all three models
  (signed z: TSC +1.7, OXTR +2.1, HFD +2.3; Stouffer 3.5), the only
  acyl-CoA synthetase or FA uptake gene to do so. **Against it:** metformin
  on NCD lowers *Acsl4* ~2.8-fold with no change in DHA (negative control
  fails), and within groups the dam-level trend is negative (r = −0.43,
  p = 0.07). Metformin changes no milk fatty acid significantly (AA −0.32,
  p = 0.12 on NCD; others ≤ ±0.46, p ≥ 0.12), so metformin likely acts on
  *Acsl4* through a separate route (e.g. AMPK), and/or ACSL4 mRNA is not
  rate-limiting for milk PUFA in this range; NCD + metformin has only 2–3
  milk dams. Chosen partly on biology, so not selection-corrected. Worth
  testing at the protein level (ACSL4 western/IHC in OXTR or TSC tissue)
  and in IMAGE-GDM / qPCR.
- The same OXTR comparison detects the expected drop in milk-fat synthesis
  genes in epithelium (*Pnpla3*, *Agpat1*, *Plin2*, *Btn1a1*; p ≤ 0.03),
  so it can see lipid-program changes; FA transporters (*Slc27a4*,
  *Cd36*, *Lpl*, *Lipg*, *Mfsd2a*) do not change, and *Slc27a3* (FATP3)
  falls (−0.76, p = 0.008).

**OXTR lipid classes (group level)**
- KO milk keeps the same absolute phospholipid DHA (PC-DHA ×1.0, PE-DHA ×1.5,
  LPE-DHA ×1.4) while total PC/PE/LPE fall 2–4×, so DHA's share of each class
  rises 3–5× (p ≤ 0.005). TG-DHA falls (×0.5) with total TG.
- Only 20–22-carbon PUFA rise (DHA +0.73, AA +0.53 log2); LA and EPA fall.
- **EPA vs DHA by pool** (`data/OXTR/fa_by_pool.csv`): in diacyl
  phospholipid both are kept while the pool shrinks (pool −1.33 log2; EPA
  −0.81, DHA +0.56), and the share of each carried in phospholipid doubles
  (EPA 5.7% → 11.3%, DHA 1.4% → 3.3%). They diverge in TG+DG (pool −1.57):
  EPA is depleted (−1.99, p = 0.0009) while DHA is retained (−0.86). TG
  carries > 95% of milk FA, so this sets whole-milk mol%. The DHA:EPA ratio in
  TG rises ~2.2×, with DPA (−1.20) in between, consistent with more upstream
  EPA → DPA → DHA conversion (peripheral) or selective TG handling;
  plasma/liver FA would distinguish these. So the gland's phospholipid route
  does not discriminate EPA from DHA; the EPA/DHA discordance is a TG/supply
  phenomenon.
- Epithelial *Slc27a4*, *Mfsd2a*, *Lipg* and *Pla2g4a* do not change.
- **LPC-DHA is at the detection limit** (detected in 3/6 flox, 3/5 KO;
  0.005–0.09 nmol/mL) and should not be used as an outcome in this panel.

**Interpretation so far:** milk DHA differences across these mouse models are
not accompanied by consistent changes in mammary uptake-gene expression. That
fits peripheral supply driving them, and puts the weight on the
plasma-adjusted IMAGE-GDM arm as the test of uptake.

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

### OXTR: ready as a group-level contrast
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
- **Milk lipids:** structural lipidomics for 12 dams (532–554), cleaned by
  `clean_oxtr_lipids.qmd` into `data/OXTR/lipids.csv`.
- **Not paired:** the milked dams (532–554) are different animals from the
  sequenced dams. The manifest sets `linkage = group`, and
  `metadata/OXTR_samples.csv` gives each RNA sample's group with the lipid
  table's labels (WT = flox).
- **Checks:** linkage passes at group level (RNA 4 KO / 4 flox; milk 5 KO / 6
  flox without 546). DHA mol% is 8.2 in KO vs 5.1 in flox.
- **Still useful:** the milk collection day.

### Other studies
- **HFD × metformin:** RNA is built (GSE176118, 16 libraries, 4 per group,
  PND16). Milk GC-MS for 23 dams over two batches (2017, 2021), cleaned by
  `clean_hfd_lipids.qmd` into `data/HFD/lipids.csv`.
  - DHA mol%, labelled dams only: HFD lowers it ~2.7-fold (log ratio −1.00,
    p = 0.0003, milk batch as covariate); metformin has no effect. The
    unlabelled 2017 samples (`Ctrl 1–4`, `Met 1`) are excluded from group
    contrasts; QC flags drop a value only for the fatty acid affected
    (`qc_fa`).
  - Flags: 33B has near-zero DHA (missed peak?); 26B has AA = 0 with high 22:0
    (mis-assigned peak?). Five 2017 samples (`Ctrl 1–4`, `Met 1`) have no dam
    ID; Ctrl 1 and 2 have HFD-like DHA (0.24, 0.32).
  - **Key:** `metadata/HFD_id_key.csv`, from the lab's "Mammary gland Seq and
    adiposity table" (library → dam). Every dam with milk data matches its
    library's group.
  - **Paired:** 11 dams: NCD 4, NCD + Met 2 (one is 33B, flagged), HFD 1,
    HFD + Met 4. The sequenced dams 194B, 200B, 193B (HFD) and 191B, 235B
    (NCD + Met) have no milk GC-MS. **Needed:** milk from those 5 dams, if it
    exists, to bring HFD control to 4 paired.
  - The same table has body weight, gonadal WAT and mammary gland weight for 8
    of the sequenced dams; this is probably the "body fat" study.
- **Body fat:** confirm whether this is the GSE176118 mice, with maternal body
  fat as a covariate.
- **IMAGE-GDM:** GEO accession for the milk-cell RNA; lipid, plasma and
  covariate tables (GDM status, BMI, glucose) kept outside git.
- **ATGL, WFD:** validation cohort (see above). Needed later: confirmation
  that mammary tissue is stored, whether it is from the milked dams, and the
  lipid files.

## Open questions

1. Are *LIPG* and *MFSD2A* detected in the GDM milk-cell RNA?
2. ~~Is *Lipg* detected in the bulk mouse data?~~ Yes: in TSC and HFD bulk
   tissue it has 21–259 counts per sample, so it stays a primary gene.
3. ~~Are the elevated-BMI and elevated-glucose groups part of the GDM cohort?~~
   Yes: all three are IMAGE-GDM, so BMI and glucose are covariates in Arm 1.
4. Which glucose measure to use in IMAGE-GDM (fasting, OGTT 2-h, HbA1c)?
5. ~~Do the lipidomics panels include PE-DHA or TG-DHA species?~~ OXTR: yes
   (PE-, LPE-, TG- and DG-DHA); LPC-DHA is at the detection limit. Check the
   IMAGE-GDM and ATGL panels.

## Possible extensions

- A DHA- or fish-oil-supplemented lean mouse with tissue RNA. This would be a
  second DHA-up contrast without metabolic disease.
- Causal tests: mammary *Mfsd2a* loss or gain of function, or a labelled LPC-DHA
  tracer.
