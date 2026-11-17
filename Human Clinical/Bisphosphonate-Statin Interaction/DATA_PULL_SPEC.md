# DataDirect pull spec — N-BP × statin fracture study

Companion to `ANALYSIS_PLAN.md`. What to request from DataDirect, written as
changes from the 2026-03-23 cholesterol / MACE / osteoporosis pull in
`../Calcium-Cholesterol MACE/`. Written 2026-11-14.

---

## 1. The five changes that matter most

1. **Pull diagnoses without a code filter.** The 2026-03 `DiagnosesComprehensiveAll.csv`
   was code-filtered at source: only 70,116 of 201,073 patients had any row, and
   `diagnosis_cleaning.qmd` only looks for MACE (I21/I22/I46/I60–I63) and
   osteoporosis (M80/M81/733.0). Fracture sites, exclusions and most covariates
   for this study were never pulled.
2. **Pull medications without a drug filter.** The 2026-03
   `MedicationOrdersComprehensive.csv` was statins only. This study needs ~20 drug
   classes (§4). Pulling all orders is simpler and safer than enumerating them in
   the DataDirect filter.
3. **Fix lipid capture.** 177,667 of the 201,073 patients — a cohort *selected* for
   having ≥1 LDL — had no LDL-C in the pull. The lab list contains direct LDL
   (43k rows) but no routine lipid panel: only 19k triglyceride rows across
   201k patients. Calculated LDL from lipid panels was evidently not selected.
   Baseline LDL-C is a PS covariate here, so select lipid-panel **components**
   (including calculated LDL), not order names. PTH had the same problem
   (8 rows in total).
4. **Add procedures (new file) and, if DataDirect offers it, a medication-administration
   table.** Zoledronate and denosumab are given in clinic. Their most reliable record
   is the administration or the HCPCS J-code, not the order.
5. **Tick the code-system column on diagnoses and procedures.** ICD-9 and ICD-10
   codes collide — ICD-9 `V45.11` (dialysis status) vs ICD-10 `V45.1` (car occupant
   injured), ICD-9 `E880` (fall on stairs) vs ICD-10 `E88.0` (plasma-protein
   disorder). Any index date before 1 Oct 2015 also needs ICD-9 outcome codes,
   which the plan does not list yet (§5 here does).

---

## 2. Cohort filter

| Filter | Setting | Why |
|---|---|---|
| Base population | **All Michigan Medicine, Primary Care** (same as the 2026-03 pull). Decided 2026-11-14. | Fractures and prescriptions are captured more completely for patients with UM primary care. The plan's 8–15k size estimate already assumes this filter. Write down the count without it too. |
| Medication | ≥1 order matching any string below, any date | defines the anti-resorptive cohort |
| Age | none at pull; apply ≥18 in `cohort_construction.qmd` | |
| Date range | all available | the 12-month lookback needs history from before index |
| MGI | **not a filter** (decided 2026-11-14) | An MGI-only cohort would be ~5% the size. |

Cohort strings (case-insensitive substring):

```
alendronate, Fosamax, Binosto, risedronate, Actonel, Atelvia, ibandronate, Boniva,
zoledronic, zoledronate, Reclast, Zometa, pamidronate, Aredia,
denosumab, Prolia, Xgeva, Jubbonti, Wyost,
etidronate, Didronel, tiludronate, Skelid, clodronate
```

`denosumab` also matches the biosimilars, whose generic names carry a suffix
(e.g. denosumab-bbdz). Several more were approved in 2025, so audit the distinct
`MedicationName` values that come back instead of relying on the brand list.

If the cohort exceeds DataDirect's ~100k download ceiling, batch it as before.
`combining_raw_data.qmd` ports unchanged.

**Record in `README.md` at pull time:** the pull date, each filter step with its
patient count (the DataDirect funnel), whether the pull was batched, and the exact
string list used.

**Feasibility sequencing.** The DataDirect funnel answers only item 1 of the
plan's §4 checks. Items 2–5 (new-user status, statin overlap, post-index fractures,
follow-up) need record-level data. So the order is: pull → `feasibility_counts.qmd`
on Armis → go/no-go → rest of the pipeline.

---

## 3. Files: keep, change or add

| File | vs 2026-03 | Columns to add or confirm are ticked |
|---|---|---|
| `DemographicInfo` | keep | + marital status, payer/insurance if offered |
| `EncounterAll` | **change** | + encounter type / patient class (inpatient, ED, outpatient, observation), department or specialty, discharge date. Needed to require an inpatient/ED encounter for hip fracture and to count prior-year visits by type. |
| `EncounterAnthropometricsBMI` | keep | BMI, height, weight. Serial height also gives height loss, a vertebral-fracture marker. |
| `DiagnosesComprehensiveAll` | **change: no code filter** | + code system (ICD-9-CM / ICD-10-CM), full code including the 7th character, description, `DeID_EncounterID`, diagnosis source (encounter / problem list / billing / admission) and primary-vs-secondary if offered |
| `MedicationOrdersComprehensive` | **change: no drug filter** | + route, order end / discontinue date, quantity, refills, order class (normal / historical / clinic-administered / OTC), pharmaceutical or therapeutic class, ordering department/specialty, generic name. Already had: name, start, MinDose/MaxDose/UMDose, frequency, status, strength. |
| Medication administrations (MAR) | **new, if offered** | at minimum for the anti-resorptives: administration date, dose, route |
| `LabResults` | **change** | + component/result name, LOINC if offered, abnormal flag. Tests in §7. |
| `ComorbiditiesElixhauserComprehensive`, `ComorbiditiesCharlsonComprehensive` | keep | The plan lists `ComorbiditiesOnset.csv`, but that file is derived: `diagnosis_cleaning.qmd` builds it from these two. It isn't a DataDirect table. |
| `MichiganDeathIndex` | keep | + underlying cause of death if offered |
| `SocialHistory` | **add back** | smoking status (current/former/never), alcohol, pack-years if offered. Listed in the 2026-03 notes but missing from the plan's file list, and smoking is a PS covariate. |
| `GISNeighborhood` | keep | affluence, disadvantage, education (SES confounds both statin use and fracture) |
| `ProceduresComprehensive` | **new** | code, code system (CPT / HCPCS / ICD-9 proc / ICD-10-PCS), description, date, `DeID_EncounterID`. Codes in §6. |
| `NursingVitalSigns` | optional | not needed for the primary analysis |

### Columns that drive specific design decisions

- **Route** separates oral from IV ibandronate. It also lets you drop topical,
  inhaled and intra-articular glucocorticoids and vaginal estrogen.
- **Strength / dose** is the only way to separate oncology from osteoporosis
  dosing on generic orders: zoledronic acid **4 mg** (q3–4 wk, oncology) vs
  **5 mg** (yearly). Denosumab **120 mg** (q4 wk) vs **60 mg** (q6 mo). The brand
  name is often absent on generic orders.
- **Order class = historical** marks a patient already on a bisphosphonate from
  outside, i.e. a prevalent user who should be excluded from the new-user cohort.
- **Quantity + refills** give actual days' supply for PDC. With order dates
  alone, PDC rests on the 90-day assumption.
- **Diagnosis source.** Problem-list dates record when an entry was made, not when
  the fracture happened. Incident fractures should come from encounter or billing
  diagnoses.

---

## 4. Medication classes to identify in the unfiltered file

R patterns for `medication_cleaning.qmd`. Match with
`str_detect(MedicationName, regex(pattern, ignore_case = TRUE))`.

```r
med_patterns <- list(
  # --- index drugs ------------------------------------------------------------
  nbp_oral       = "alendronate|fosamax|binosto|risedronate|actonel|atelvia|ibandronate|boniva",
  nbp_iv         = "zoledron|reclast|zometa|pamidronate|aredia",  # + ibandronate with route == IV
  denosumab      = "denosumab|prolia|xgeva|jubbonti|wyost",
  non_n_bp       = "etidronate|didronel|tiludronate|skelid|clodronate",

  # --- other osteoporosis drugs: prior use = not a new user; later use = switch
  anabolic       = "teriparatide|forteo|bonsity|abaloparatide|tymlos|romosozumab|evenity",
  serm           = "raloxifene|evista|bazedoxifene|duavee",
  calcitonin     = "calcitonin|miacalcin|fortical",

  # --- statins: the existing statin_pattern matches generics only; run this
  #     brand list once to check nothing brand-only is being missed
  statin_brand   = "lipitor|zocor|crestor|pravachol|mevacor|altoprev|lescol|livalo|zypitamag|ezallor|atorvaliq|flolipid|vytorin|caduet|liptruzet|roszet|advicor|simcor|juvisync",

  # --- non-statin lipid lowering (plan's fallback comparator) ----------------
  ezetimibe      = "ezetimibe|zetia",
  pcsk9_sirna    = "evolocumab|repatha|alirocumab|praluent|inclisiran|leqvio",
  fibrate        = "fenofibr|tricor|trilipix|lipofen|fenoglide|antara|gemfibrozil|lopid",
  bile_acid_seq  = "colesevelam|welchol|cholestyramine|questran|prevalite|colestipol|colestid",
  niacin         = "niacin|niaspan",
  omega3         = "icosapent|vascepa|omega-3-acid|lovaza",
  bempedoic      = "bempedoic|nexletol|nexlizet",  # ACLY: upstream of HMGCR -> NOT mevalonate-neutral

  # --- fracture-risk modifiers and confounders --------------------------------
  glucocorticoid = "prednisone|prednisolone|methylprednisolone|medrol|dexamethasone|hydrocortisone|cortisone|budesonide|deflazacort",  # keep route PO/IV only
  aromatase_inh  = "anastrozole|arimidex|letrozole|femara|exemestane|aromasin",
  adt            = "leuprolide|lupron|eligard|goserelin|zoladex|triptorelin|degarelix|firmagon|relugolix|orgovyx|bicalutamide|enzalutamide|apalutamide|abiraterone",
  ppi            = "omeprazole|esomeprazole|pantoprazole|lansoprazole|rabeprazole|dexlansoprazole",
  tzd            = "pioglitazone|rosiglitazone|actos|avandia",
  canagliflozin  = "canagliflozin|invokana|invokamet",
  aed_inducer    = "phenytoin|dilantin|carbamazepine|tegretol|phenobarbital|primidone|oxcarbazepine",
  thyroid        = "levothyroxine|synthroid|levoxyl|unithroid|liothyronine|armour thyroid",
  thiazide       = "hydrochlorothiazide|chlorthalidone|indapamide|metolazone",  # bone-protective AND tracks CV risk
  loop_diuretic  = "furosemide|lasix|bumetanide|torsemide",
  estrogen       = "estradiol|conjugated estrogens|premarin|prempro|esterified estrogens|estropipate",  # drop vaginal route
  calcium_vitd   = "calcium carbonate|calcium citrate|cholecalciferol|ergocalciferol|calcitriol|vitamin d",
  # fall-risk CNS drugs: use the pharmaceutical-class column instead if it comes back
  fall_risk_cns  = "alprazolam|lorazepam|clonazepam|diazepam|temazepam|zolpidem|eszopiclone|zaleplon|oxycodone|hydrocodone|morphine|tramadol|hydromorphone|fentanyl|gabapentin|pregabalin|quetiapine|olanzapine|risperidone|haloperidol|amitriptyline|nortriptyline|sertraline|citalopram|escitalopram|fluoxetine|paroxetine|venlafaxine|duloxetine|mirtazapine|trazodone"
)

# Agent-specific supply windows for build_*_intervals() (plan §6)
supply_days <- c(nbp_oral = 90, nbp_iv_zoledronate = 365, ibandronate_iv = 90,
                 pamidronate = 90, denosumab = 180)

# Oncology-dose flag — exclude, or at minimum stratify
# zoledronic acid 4 mg = oncology, 5 mg = osteoporosis; denosumab 120 mg = oncology, 60 mg = osteoporosis
```

Thiazides deserve explicit adjustment. They are prescribed to the same
cardiovascular patients who get statins, and they independently lower fracture
risk, so leaving them out biases the statin coefficient toward protection.

---

## 5. Diagnosis code lists

Strip the dot first (`code <- str_remove(TermCodeMapped, "\\.")`) and match
**within code system**, never across.

### ICD-10-CM

```r
icd10 <- list(
  # --- primary outcome: major osteoporotic fracture (MOF) ---------------------
  mof_hip        = "^S72[012]|^M80[08]5",          # femoral neck, pertrochanteric, subtrochanteric; osteoporotic femur
  mof_vertebral  = "^S220|^S320|^M485|^M80[08]8",  # thoracic, lumbar, collapsed vertebra NEC, osteoporotic vertebra
  mof_forearm    = "^S52[56]|^M80[08]3",           # distal radius, distal ulna, osteoporotic forearm
  mof_humerus    = "^S422|^M80[08][12]",           # proximal humerus, osteoporotic shoulder/humerus
  mof_m80_unspec = "^M80[08]0",                    # osteoporotic fracture, site unspecified -> composite only
  # M80 site digits 4 (hand), 6 (lower leg), 7 (ankle/foot) are NOT MOF: the plan's "M80.*" over-includes

  # --- secondary ---------------------------------------------------------------
  aff            = "^M8475",                       # atypical femoral fracture; code exists only from 1 Oct 2017

  # --- negative-control fractures --------------------------------------------
  negctl_skull_face = "^S02",
  negctl_digits     = "^S62[56]|^S92[45]",         # fingers/thumb, toes
  negctl_ankle      = "^S82[56]|^S828[4-6]",       # report separately: ankle has a modest BMD association in some cohorts

  # --- any fracture, for the prior-fracture covariate ------------------------
  any_fracture   = "^S[0-9]2|^M80|^M84[34]|^M485|^T08",  # 3rd char "2" = fracture in every S body region
  hx_fracture    = "^Z8731|^Z8781",

  # --- exclusions --------------------------------------------------------------
  malignancy     = "^C",                           # then drop "^C44" (non-melanoma skin); "active" = coded in 12 mo pre-index
  bone_mets      = "^C795",
  myeloma        = "^C90",
  paget          = "^M88",
  osteogenesis_imperfecta = "^Q780",
  esrd_dialysis  = "^N186|^Z992|^Z49",

  # --- covariates / indication -------------------------------------------------
  osteoporosis   = "^M81|^M80",
  osteopenia     = "^M858",
  falls          = "^W0[0-9]|^W1[0-9]|^Z9181|^R296",
  rheumatoid     = "^M05|^M06",
  hyperpara      = "^E21[0-3]",
  hyperthyroid   = "^E05",
  hypogonadism   = "^E283|^E291|^E230",
  malabsorption  = "^K900|^K50|^K51|^Z9884",       # celiac, IBD, bariatric surgery status
  copd           = "^J44",
  parkinson      = "^G20",
  dementia       = "^F0[1-3]|^G30",
  t1d            = "^E10",                         # Elixhauser pools T1D and T2D; T1D fracture risk is much higher
  ckd            = "^N18",
  vitd_deficiency = "^E559",
  alcohol        = "^F10",
  tobacco        = "^F17|^Z87891|^Z720",
  ascvd          = "^I2[0-5]|^I6[3-6]|^I70|^Z951|^Z955",
  frailty        = "^R54|^R26"
)

# 7th character: incident only if the last character is A/B/C (initial encounter).
# D-R = subsequent encounter, S = sequela -> follow-up of an earlier fracture, not incident.
# This is cleaner than the plan's 180-day washout for ICD-10 dates; keep the washout for ICD-9.
is_initial_encounter <- function(code) str_detect(code, "[ABC]$") & nchar(code) == 7
```

### ICD-9-CM (anything dated before 1 Oct 2015)

```r
icd9 <- list(
  mof_hip        = "^820|^73314",
  mof_vertebral  = "^805[2-5]|^806[2-5]|^73313",
  mof_forearm    = "^813[45]|^73312",
  mof_humerus    = "^812[01]|^73311",
  # no AFF code in ICD-9

  negctl_skull_face = "^80[0-4]",
  negctl_digits     = "^816|^826",
  negctl_ankle      = "^824",

  any_fracture   = "^8[0-2][0-9]|^7331",
  hx_fracture    = "^V135[12]|^V1551",
  fx_aftercare   = "^V54[12]",                     # aftercare = follow-up, never incident

  malignancy     = "^1[4-9][0-9]|^20[0-8]",        # then drop "^173" (non-melanoma skin)
  bone_mets      = "^1985",
  myeloma        = "^2030",
  paget          = "^7310",
  osteogenesis_imperfecta = "^75651",
  esrd_dialysis  = "^5856|^V4511|^V56",

  osteoporosis   = "^7330",
  osteopenia     = "^73390",
  falls          = "^E88[0-8]|^V1588",
  rheumatoid     = "^714[0-2]",
  hyperpara      = "^2520",
  hyperthyroid   = "^242",
  hypogonadism   = "^2563|^257[12]",
  malabsorption  = "^5790|^555|^556|^V4586",
  copd           = "^491|^492|^496",
  parkinson      = "^332",
  dementia       = "^290|^294[12]|^3310",
  t1d            = "^250[0-9][13]",                # 5th digit 1 or 3 = type 1
  ckd            = "^585",
  vitd_deficiency = "^2689",
  alcohol        = "^303|^3050",
  tobacco        = "^3051|^V1582",
  ascvd          = "^41[0-4]|^43[3-8]|^440|^V4581|^V4582",
  frailty        = "^7973|^7812"
)
```

MACE codes: reuse `icd_pattern_mace` from `../Calcium-Cholesterol MACE/diagnosis_cleaning.qmd`
unchanged, for the positive-control outcome.

---

## 6. Procedure codes (`ProceduresComprehensive`)

```r
cpt_hcpcs <- list(
  dxa              = "^7708[0-6]$|^7607[5-7]$",  # 77080 axial, 77081 appendicular, 77082 VFA (2007-14),
                                                 # 77085 axial+VFA, 77086 VFA; 76075-76077 pre-2007
  hip_fx_repair    = "^272(3[0-8]|4[0-8])$",     # 27230-27248 femoral neck / trochanteric fracture treatment
  hemiarthroplasty = "^27125$",
  vert_augment     = "^2251[0-5]$|^2252[0-5]$",  # 22510-22515 (2015+), 22520-22525 (pre-2015)
  distal_radius_fx = "^2560[0-9]$",
  prox_humerus_fx  = "^236(00|05|15|16)$",
  dialysis         = "^909[3-9][0-9]$",          # 90935-90999 incl. monthly ESRD services

  # Drug administration billing: catches clinic infusions/injections that orders miss
  zoledronic_j     = "^J348[7-9]$",              # J3489 (2014+); J3487 Zometa, J3488 Reclast before that
  denosumab_j      = "^J0897$",                  # + biosimilar Q51xx codes: match on description "denosumab"
  pamidronate_j    = "^J2430$",
  ibandronate_iv_j = "^J1740$"
)
# ICD-10-PCS (inpatient): 0QS6-0QS9 reposition femur; 0SR9/0SRB hip replacement; 5A1D hemodialysis
# ICD-9 proc: 79.15/79.35 femur reduction + fixation; 81.51/81.52 hip replacement; 81.65/81.66 vertebro/kyphoplasty; 39.95 dialysis
```

A fracture code at the same encounter as a repair code is about as close to
adjudication as EHR data gets. Hip fracture with an inpatient encounter or a
repair CPT makes a good high-specificity secondary definition.

---

## 7. Labs

| Test | Status | Use |
|---|---|---|
| Lipid panel components: total, HDL, TG, **calculated LDL**, direct LDL, non-HDL | **re-select by component** | baseline LDL-C (PS); positive-control check that statin users' LDL drops |
| Calcium (total, ionized), albumin, phosphorus | keep | baseline mineral status |
| 25-OH vitamin D | keep (383k rows last time, fine) | covariate |
| PTH, intact | **re-select** (8 rows last time = name mismatch) | secondary hyperparathyroidism |
| Creatinine, eGFR (CKD-EPI 2021) | keep | renal function; denosumab is channelled to low-eGFR patients |
| CTX (β-CrossLaps), P1NP, NTX, osteocalcin | keep | see below |
| Alkaline phosphatase (total; bone-specific if present) | **add** | Paget screen, turnover |
| HbA1c | **add** | diabetes severity |
| TSH, free T4 | **add** | hyperthyroidism, levothyroxine over-replacement |

**CTX as a target-engagement outcome.** N-BPs and denosumab both suppress CTX
within 3–6 months. Whether a statin changes the depth of that suppression is the
human counterpart of the mouse Rap1A readout, and it needs hundreds of patients
rather than hundreds of fracture events. The last pull had only 1,472 CTX rows
across 201k patients, but an anti-resorptive cohort monitored in endocrinology
should be much richer. Count, in the feasibility script, how many new users have
a pre-index CTX and one 3–12 months after index.

---

## 8. What DataDirect will not give you

- **DXA T-scores.** CPT codes confirm that a scan happened. The numbers sit in
  radiology report text, which needs EMERSE or a separate data request. Treat
  "had a DXA in the year before index" as a covariate, not as a BMD value.
- **Dispensing outside UM.** Orders are not fills. PDC built from orders measures
  prescribing continuity, not adherence. Say so explicitly in the limitations.
- **Fractures and infusions handled elsewhere.** The primary-care filter reduces
  this but doesn't remove it. Zoledronate given at an outside infusion centre
  will look like discontinuation.
- **Linkage to the old pull.** Don't assume `DeID_PatientID` matches the
  2026-03 pull. Treat the new pull as self-contained.
- **Possible date shifting.** Check whether `DeID_` dates are shifted per
  patient. If they are, within-patient intervals are fine, but calendar year (a
  PS covariate) and the Oct 2015 ICD-9→10 cutover blur by up to the shift range.
  Decide ICD version from the code-system column, never from the date.

---

## 9. Armis round-trip checklist

**Stays on Armis:** `raw_data/`, `combined_data/`, any `*.rds` / patient-level
CSV, and every knitr/Quarto `*_cache/` directory. The cache holds serialised R
objects containing patient-level data. The root `.gitignore` excludes `*_cache/`
from git, but `scp -r` of the project folder will carry it.

**Comes back:** `.qmd`, `.html`, `.html.md`, `figures/`, aggregate summary CSVs.

**Before pulling an HTML back, check that:**
- no chunk prints patient-level rows (`head()`, `glimpse()`, `print(df)`, a
  `kable()` of per-patient data). `keep-md: true` means the `.html.md` carries the
  same output.
- no table cell is below the small-cell threshold. Check UM's policy; n < 11 is
  the usual default. AFF and the non-nitrogen BP arm will almost certainly fall
  below it, so report them as "< 11".
- no figure plots individual patients (per-patient scatter). KM and CIF curves
  are fine.
