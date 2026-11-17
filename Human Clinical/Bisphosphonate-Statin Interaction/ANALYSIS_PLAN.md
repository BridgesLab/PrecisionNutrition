# Does statin co-treatment modify bisphosphonate efficacy on fracture?

**Analysis plan — Michigan Medicine DataDirect (Primary Care)**
Status: planned, no data pulled yet. Written 2026-11-14.

This is a standalone brief. It assumes no prior context beyond the files it
names. The methodological framework is lifted from
`../Calcium-Cholesterol MACE/`, which should be read before starting —
particularly `ANALYSIS_NOTES.md` (v3 competing-risks design) and
`medication_cleaning.qmd` (drug-interval construction).

---

## 1. The question

Nitrogen bisphosphonates (N-BPs) inhibit farnesyl diphosphate synthase (FDPS).
Statins inhibit HMG-CoA reductase, which sits *upstream* in the same mevalonate
pathway. Both deplete geranylgeranyl pyrophosphate (GGPP) and so impair protein
prenylation in osteoclasts. But only N-BPs cause isopentenyl pyrophosphate (IPP)
to accumulate, because FDPS is its major consumer.

That asymmetry matters. Horlbeck et al. (*Cell* 2018;174:953–967.e22) showed in a
CRISPRi genetic-interaction map that FDPS knockdown raises IPP, depletes dNTPs,
causes replicative DNA damage, and is synthetic lethal with the ATR/9-1-1
checkpoint — and that lovastatin **blocks** the IPP accumulation and abolishes the
interaction. Crucially, *HMGCR* and *HMGCS1* knockdowns show no such interaction:
blocking upstream yields less IPP, not more.

So the two drugs may act convergently (both deplete GGPP) or antagonistically
(the statin starves the N-BP of its toxic intermediate), and which dominates is
an open empirical question with three distinct predictions:

| Model | Mechanism | Prediction for N-BP + statin vs N-BP alone |
|---|---|---|
| **Antagonism** | IPP/replication-stress arm dominates; statin removes the substrate | **Higher** fracture risk |
| **Additivity / neutrality** | Prenylation arm dominates; mature osteoclasts are post-mitotic so the replication-stress arm cannot operate | **No difference** |
| **Enhancement** | Both suppress resorption via prenylation, while the statin spares proliferating osteoblast precursors from N-BP replication stress | **Lower** fracture risk |

Nobody has tested this in humans. Roughly half of N-BP users are also on a statin,
so whichever answer is right is immediately clinically relevant.

### Why this belongs in the grant

It is the human arm of the co-treatment experiment, it is cheap relative to the
mouse work, and it returns an answer on a timescale that can appear as preliminary
data. It also converts a reviewer's likely objection ("statins and bisphosphonates
hit the same pathway — won't they interfere?") into a question the proposal
already answers.

---

## 2. Design, in one paragraph

**New-user, active-comparator cohort study with a drug–drug interaction as the
estimand.** Among new initiators of an anti-resorptive, estimate the effect of
concurrent statin exposure on incident major osteoporotic fracture, and test
whether that effect differs between **N-BP** (mevalonate-dependent) and
**denosumab** (RANKL inhibitor, mevalonate-independent). Fine-Gray competing-risks
regression with death as a competing event; statin modelled time-varying.

### The design element that carries the paper

The comparison that matters is not "N-BP + statin vs N-BP alone" on its own —
that is wide open to confounding by indication. It is the **ratio of ratios**:

```
            statin        no statin
N-BP          a               b
denosumab     c               d

Target estimand:  (a/b) ÷ (c/d)
```

Denosumab treats the same patients for the same indication with the same
healthcare-engagement profile, but does not touch the mevalonate pathway. Any
statin×anti-resorptive interaction that is **specific to N-BP** is hard to explain
by confounding, because the confounders operate equally in the denosumab arm.
This is the same logic as the HMGCR-vs-PCSK9 contrast in the drug-target MR, and
it should be framed that way in the grant.

Non-nitrogen bisphosphonates (etidronate, tiludronate, clodronate) do not inhibit
FDPS and would be a second built-in negative control, but they are rarely
prescribed now; check the count and expect it to be unusable.

---

## 3. Data pull specification

A **new DataDirect pull is required**. The existing `combined_data/` cohort was
defined as "≥1 LDL-C measurement since 2000", which selects on lipid testing and
would bias statin ascertainment badly for this question.

**Base cohort for the new pull:** all Michigan Medicine patients with UM primary
care and ≥1 medication order for a nitrogen bisphosphonate **or** denosumab, any
date. Not restricted to MGI (decided 2026-11-14). The primary-care filter is kept
for more complete capture of fractures and prescriptions. The full request,
including what changed from the 2026-03 pull, is in `DATA_PULL_SPEC.md`.

Expected size: Michigan Medicine primary care is ~352,177 patients
(see `../Calcium-Cholesterol MACE/README.md`); N-BP users should be a few percent,
so order 8,000–15,000 patients. That should come back as a **single pull** — the
earlier 201k cohort needed three ID-batched queries, this should not.

### Drug name strings for the cohort query

```
Nitrogen bisphosphonates: alendronate, Fosamax, Binosto, risedronate, Actonel,
  Atelvia, ibandronate, Boniva, zoledronic, zoledronate, Reclast, Zometa,
  pamidronate, Aredia
Denosumab:                denosumab, Prolia, Xgeva
Non-nitrogen (control):   etidronate, Didronel, tiludronate, Skelid, clodronate
```

Note `Xgeva` and `Zometa` are oncology dosing — flag and most likely exclude
(see §5, malignancy exclusion).

### Files to request

Mirror the existing pull so the cleaning scripts port directly:

| File | Needed for |
|---|---|
| `DemographicInfo.csv` | cohort base, age, sex, race, ethnicity, death date |
| `MedicationOrdersComprehensive.csv` | **all** medication orders, not just the index drugs — needed for statins, glucocorticoids, aromatase inhibitors, PPIs, other anti-resorptives |
| `DiagnosesComprehensiveAll.csv` | fracture outcomes, osteoporosis, comorbidities, exclusions |
| `EncounterAll.csv` | censoring date, healthcare-utilisation covariate |
| `EncounterAnthropometricsBMI.csv` | BMI |
| `LabResults.csv` | LDL-C, calcium, 25-OH vitamin D, creatinine/eGFR |
| `ComorbiditiesOnset.csv` | diabetes, hypertension, obesity, renal failure onset |
| `MichiganDeathIndex.csv` | death ascertainment (adds ~2,400 deaths beyond EHR) |
| **`ProceduresComprehensive.csv`** | **new** — DXA (CPT 77080/77081/77085) for a BMD sub-outcome, and fracture-repair CPTs to corroborate fracture coding |

`ProceduresComprehensive` is the only genuinely new file relative to the previous
pull. If DXA results carry numeric T-scores it opens a continuous secondary
outcome; if it only confirms the scan happened, it is still useful as a
healthcare-utilisation proxy.

### Column conventions (unchanged from the previous pull)

- Patient ID `DeID_PatientID` — **character**, coerce explicitly with `as.character()`
- Lab date `DeID_COLLECTION_DATE`, fallback `DeID_AdmitDate`; parse with multiple orders
- Encounter date `DeID_AdmitDate`, format `mdy_hm()`
- Diagnosis onset columns `<Condition>.onset`, format `ymd()`
- Death `DeID_DeceasedDate` (EHR) and `DeID_MDIDeceasedDate` (MDI) — use the earliest
- `GenderCode` F/M/U; `RaceCode` C/AA/A/O/D/U/AI/P; `EthnicityCode` NonHL/HL/U/D
  (HL overrides race → Hispanic; then C→White, AA→Black, A→Asian, else Other/Unknown)

---

## 4. Run a feasibility count before anything else

Do not build the pipeline until these numbers are known. A counts-only query
answers whether the study is viable:

1. Patients with ≥1 N-BP order; with ≥1 denosumab order; with ≥1 non-nitrogen BP
2. Of each, how many are **new users** (≥12 months of prior encounter history and
   no prior order for any anti-resorptive)
3. Of the new users, how many have ≥1 statin order overlapping the treatment period
4. Incident major osteoporotic fractures after index, by arm
5. Median follow-up after index

**Viability thresholds.** The primary N-BP statin contrast needs roughly ≥300
fractures to detect an HR of 1.3 at 80% power. The denosumab interaction test is
the binding constraint — an interaction term typically needs ~4× the events of a
main effect, so if the denosumab arm yields fewer than ~150 fractures, the ratio
of ratios will be uninformative and the plan should fall back to §8.

---

## 5. Cohort construction

**Index date** = date of first qualifying anti-resorptive order (the new-user index).

**Inclusion**
- ≥18 years at index (realistically the cohort will be ≥50)
- ≥12 months of encounter history before index (establishes new-user status and
  allows baseline covariate ascertainment)
- No anti-resorptive order of any class before index

**Exclusion**
- Active malignancy or bone metastasis before index — this is the main reason to
  flag Zometa/Xgeva, which are dosed for skeletal-related events in cancer, not
  osteoporosis. Oncology dosing is far more frequent and a different drug exposure.
- Paget disease, osteogenesis imperfecta
- Dialysis / ESRD (severe CKD changes both bone biology and drug handling)
- Fracture within 90 days before index (that fracture is the *reason* for treatment)
- Zero or negative follow-up

**Time zero** = index. **Censoring** = last encounter date, consistent with the
previous analyses (do not extend follow-up to the death date — that is informative
censoring; death enters only as a competing event).

---

## 6. Exposure

### Anti-resorptive class (the modifier)
Fixed at index: `N-BP` vs `denosumab` vs `non-nitrogen BP`.
Intention-to-treat on the index drug; switchers handled in sensitivity (§9).

### Statin (the exposure) — time-varying

**Reuse `build_statin_intervals()` from
`../Calcium-Cholesterol MACE/medication_cleaning.qmd` directly.** It already
handles everything needed:

- a `statin_pattern` regex that matches the eight statin molecules by name and
  deliberately excludes nystatin/bystatin
- dose parsing with patches for combination products (Vytorin, niacin, amlodipine)
- ACC/AHA 2013 intensity classification (high / moderate / low)
- `SUPPLY_DAYS <- 90` forward-fill, stop events from Discontinued/Suspend status,
  and collapsing of overlapping or abutting intervals

Apply the identical machinery to the N-BP and denosumab orders to build treatment
intervals for the index drug. Two adjustments are needed:

- **Zoledronate and denosumab are not daily orals.** Zoledronic acid is annual,
  denosumab six-monthly. A 90-day supply window will systematically understate
  their coverage. Use agent-specific windows: oral N-BPs 90 days, zoledronate 365,
  denosumab 180 (with a grace period of ~50% on top).
- **Oral N-BP adherence is notoriously poor** (roughly half discontinue within a
  year). Compute a proportion-of-days-covered and keep it as both a covariate and
  a sensitivity restriction.

### Why time-varying is not optional

This is the single largest threat to the study. Classifying a patient as
"N-BP + statin" on the basis of a statin start that happens *after* the N-BP index
makes all the person-time before the statin start immortal — the patient had to
survive, fracture-free and in care, to receive the statin at all. That bias alone
can manufacture a protective effect of any size. Three defences, all of which
should appear:

1. Time-varying statin in the primary model
2. A **landmark analysis** at 6 and 12 months: classify statin exposure using only
   the landmark window, drop anyone with an event before the landmark, then follow
   forward. This is the cleanest and should be reported alongside the primary.
3. A **prevalent-statin-at-index** definition (statin interval covering the index
   date) as a third specification

If all three agree, the result is believable. If they diverge, the landmark
estimate is the one to trust.

---

## 7. Outcomes

**Primary: incident major osteoporotic fracture (MOF)** — hip, clinical vertebral,
distal forearm, proximal humerus. ICD-10:

```
Hip / proximal femur     S72.0*, S72.1*, S72.2*
Vertebral                S22.0*, S32.0*
Distal forearm / wrist   S52.5*, S52.6*
Proximal humerus         S42.2*
Pathological, osteoporosis  M80.*  (includes site-specific M80.0*)
```

Exclude skull, face, digits, and ankle/foot — conventionally not osteoporotic.
EHR cannot reliably separate high- from low-trauma fracture; note this as a
limitation and address it with the negative-control outcome below rather than
pretending to adjudicate.

Require a fracture code ≥90 days after index to be incident, and require it not to
be a follow-up code for a pre-index fracture (use a 180-day clean window before
index on the same site).

**Secondary**
- Hip fracture alone (best-coded, least misclassified, clinically hardest endpoint)
- Clinical vertebral fracture alone
- **Atypical femoral fracture (ICD-10 M84.75\*)** — exploratory and certainly
  underpowered, but mechanistically pointed: AFF is the classic complication of
  prolonged N-BP suppression, and the one human genetic signal at this pathway is
  a *GGPS1* variant in AFF after six years of bisphosphonate use
  (Roca-Ayats et al.). If statins modify N-BP effects on bone, AFF is where it
  would show. Report the count even if no model will fit.
- DXA T-score change, if `ProceduresComprehensive` yields numeric results

**Competing event:** death (from the earlier of EHR and MDI dates).
Consider MACE as a second competing event for consistency with the previous
three-state osteoporosis models, but it is less obviously a competing risk here —
the two-state version is the cleaner primary.

**Control outcomes** (these are what make the result credible)
- **Negative control:** fracture at a non-osteoporotic site (digit, facial, ankle).
  Neither drug should affect it. A "protective" statin effect here means residual
  confounding by frailty or healthcare engagement, and the primary estimate must
  be discounted accordingly.
- **Positive control:** statin → MACE. The existing
  `ldlc_mace_competing_risks.qmd` machinery already does this. If the statin
  exposure variable does not reproduce the known MACE benefit in this cohort, the
  exposure definition is broken and nothing downstream is trustworthy.

---

## 8. Analysis

### Primary model

Fine-Gray subdistribution hazard for MOF, death competing, among **N-BP new users**:

```
MOF ~ statin(t) + age_at_index + sex + race_ethnicity + BMI
      + prior_fracture + glucocorticoid_use + diabetes + hypertension
      + renal_function + baseline_LDL_C + n_encounters_prior_year
```

`cmprsk::crr()` does not accept time-varying covariates. Two routes:

- Fit the primary Fine-Gray with statin as a **landmark-defined fixed** covariate
  (clean, avoids immortal time, loses within-person variation), and
- Fit a **time-varying Cox** on the subdistribution-weighted data, or use
  `survival::finegray()` + `coxph()` with `tmerge`-built statin intervals, which
  *does* support time-varying covariates. `finegray()` is the better route here
  and is worth preferring over `crr()` for exactly this reason.

### The interaction model (the one that matters)

Pooled across N-BP and denosumab new users:

```
MOF ~ statin(t) * drug_class + [same covariates] + strata(drug_class)
```

The coefficient on `statin × drug_class` is the estimand. Report it as a ratio of
sub-hazard ratios with a CI, and state the power up front — an interaction test
on observational data with a few hundred events will have wide bounds, and that
should be acknowledged rather than discovered by a reviewer.

### Propensity score

Build a PS for statin use at index within each drug class, then either
(a) IPTW with stabilised weights, or (b) 1:1 matching within class. Report
standardised mean differences before and after. Weighting is preferable — matching
on a ~50% prevalent exposure discards a lot of the cohort and the interaction test
cannot afford it.

PS covariates: demographics, BMI, LDL-C and total cholesterol, prior CV disease,
diabetes, hypertension, CKD stage, smoking, prior fracture, glucocorticoid use,
baseline DXA, encounter count, and calendar year of index (statin prescribing
changed sharply over the period).

### Sensitivity analyses

| # | Analysis | Threat addressed |
|---|---|---|
| 1 | Landmark at 6 and 12 months | immortal time |
| 2 | Statin prevalent at index (fixed) | exposure definition |
| 3 | High-intensity statin only, and intensity as ordinal | dose–response; a real mechanism should scale |
| 4 | Restrict to adherent N-BP users (PDC ≥ 0.8) | exposure misclassification |
| 5 | As-treated (censor at index-drug discontinuation or switch) | ITT dilution |
| 6 | Hip fracture only | outcome misclassification |
| 7 | Exclude first 12 months of follow-up | reverse causation, early-event bias |
| 8 | Standard Cox instead of Fine-Gray | quantify competing-risk adjustment |
| 9 | Non-nitrogen BP arm, if n permits | mevalonate specificity |
| 10 | E-value for the primary estimate | how strong must unmeasured confounding be |

Point 3 is worth emphasising. If the interaction is mechanistic, high-intensity
statins should show more of it than low-intensity. A flat dose–response with a
"significant" main effect is a confounding signature.

---

## 9. Threats, ranked

1. **Immortal time** — fatal if mishandled, fully solvable. See §6.
2. **Confounding by indication** — statin users have more CV disease (→ frailty,
   falls) but also more healthcare contact (→ better osteoporosis care). The
   direction is genuinely ambiguous, which is worse than a known direction.
   Mitigated by the denosumab comparator, the negative-control outcome, and the
   E-value.
3. **Healthy-adherer bias** — statin adherence correlates with adherence to
   everything, including the bisphosphonate. Partly handled by conditioning on PDC
   and by the denosumab arm (same bias, different drug mechanism).
4. **Outcome misclassification** — EHR fracture codes cannot separate traumatic
   from fragility fracture. Hip-only secondary and the negative-control site help.
5. **Power for the interaction** — likely the binding constraint. Decide from the
   §4 counts, not after building everything.
6. **Prevalent-user bias** — handled by the new-user design, which should not be
   relaxed even if it costs sample size.

**If the denosumab arm is too small**, fall back to: N-BP + statin vs N-BP + a
non-statin lipid-lowering drug (ezetimibe, PCSK9i, fibrate). This preserves the
mevalonate-specificity logic and mirrors the Aim 1B/1D active-comparator design,
though these groups will also be small. Check their counts in the §4 query too.

---

## 10. Suggested file layout

Mirroring `../Calcium-Cholesterol MACE/`:

```
Bisphosphonate-Statin Interaction/
  ANALYSIS_PLAN.md             <- this file
  README.md                    <- data provenance, pull dates, batch notes
  feasibility_counts.qmd       <- §4; run first, decide go/no-go
  combining_raw_data.qmd       <- only if the pull is batched
  medication_cleaning.qmd      <- port build_statin_intervals(); add N-BP and
                                  denosumab intervals with agent-specific windows
  diagnosis_cleaning.qmd       <- fracture outcomes, exclusions, comorbidities
  labs_cleaning.qmd            <- LDL-C, calcium, vitamin D, creatinine
  cohort_construction.qmd      <- new-user index, inclusion/exclusion, time zero
  nbp_statin_primary.qmd       <- Fine-Gray primary + landmark
  nbp_statin_interaction.qmd   <- the denosumab ratio-of-ratios
  control_outcomes.qmd         <- negative control site, positive control MACE
  combined_data/               <- gitignored
  raw_data/                    <- gitignored
```

Check the repo-root `.gitignore` — PHI must not be committed. The
calcium-cholesterol `.gitignore` is a good model: it ignores the data and keeps a
provenance README tracked.

---

## 11. What to report in the grant

Regardless of which way it comes out, the result is usable:

- **No interaction** → statins do not compromise bisphosphonate therapy; the two
  drugs are safely co-prescribed, and the prenylation model is supported over the
  IPP model in bone. Clean, reassuring, publishable.
- **Antagonism** → a genuine, previously unrecognised drug–drug interaction
  affecting millions of co-prescribed patients. High impact, and it would reorder
  the mouse aims.
- **Enhancement** → statin co-therapy spares the osteoblast lineage; supports
  combination therapy and connects directly to the AFF/over-suppression literature.

The mouse co-treatment arm should be framed as the mechanistic test of whichever
direction this finds, with unprenylated Rap1A as the target-engagement readout and
IPP/ApppI by mass spectrometry as the metabolite readout.
