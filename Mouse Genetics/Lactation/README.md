# Lactation: mammary DHA uptake meta-analysis

Tests whether mammary expression of the LPC-DHA uptake pathway (*Lipg* →
*Mfsd2a*) predicts milk DHA, across mouse models and the human IMAGE-GDM cohort.
See [ANALYSIS_PLAN.md](ANALYSIS_PLAN.md) for the design.

## Files

| File | What it does |
|---|---|
| `ANALYSIS_PLAN.md` | Study design, models and outstanding questions |
| `get_geo_data.qmd` | Downloads public data (GEO, plus the TSC milk lipids from TissueSpecificTscKnockouts) and builds gene-level counts and lipid tables in `data/` |
| `data_check.qmd` | Checks every study's RNA and lipid data; reports PASS / WARN / FAIL / MISSING and a to-do list |
| `clean_oxtr_lipids.qmd` | Turns the OXTR milk lipidomics workbook into one row per dam (`data/OXTR/lipids.csv`, tracked) |
| `clean_hfd_lipids.qmd` | Turns the HFD × metformin GC-MS workbook (`data/HFD+Met GCMS.xlsx`) into one row per dam (`data/HFD/lipids.csv`) |
| `explore_dha_associations.qmd` | Interim mouse analysis: candidate genes, group contrasts, transcriptome screens, cross-model concordance, FATP4 and OXTR lipid-class figures |
| `export_oxtr_annotations.qmd` | One-off: exports per-nucleus animal and cell-type labels from the OXTR Seurat object, which GEO lacks |
| `yap_taz_mechano.qmd` | Side question: YAP/TAZ, Hippo, mechanosensing and ECM genes in the OXTR snRNA (per-animal pseudobulk by compartment; needs the Seurat object). Outputs to `output/mechano/` |
| `hfd_yap_taz_mechano.qmd` | Same gene sets, HFD vs NCD in GSE176118 (DESeq2 + limma `camera`, with a composition check) |
| `hfd_usda_replication.qmd` | Replication in the USDA L11 HFD vs LFD dataset (Cheng, Li & Hernandez; Zenodo FPKM, 3 vs 3, with and without stroma-rich sample 1413); run after `hfd_yap_taz_mechano.qmd` |
| `metadata/` | Tracked sample keys and annotations (GEO accession → mouse ID; OXTR nucleus labels) |
| `data/studies_manifest.csv` | One row per study: species, sample type, lipid method, file paths |
| `data/templates/` | Column layout for lipid tables and RNA–lipid ID keys |

## Public datasets

| Study | GEO | Tissue | Lipids |
|---|---|---|---|
| TSC (adipocyte *Tsc1* KO) | GSE175620 | mammary gland, bulk | GC-MS, from BridgesLab/TissueSpecificTscKnockouts |
| HFD × metformin | GSE176118 | mammary gland, bulk | GC-MS, local workbook → `clean_hfd_lipids.qmd`; dam → library key needed |
| OXTR (adipocyte *Oxtr* KO) | GSE289680 | mammary gland, snRNA | lipidomics, `clean_oxtr_lipids.qmd`; different dams from the RNA, so group-level only |

## Running

1. `export_oxtr_annotations.qmd`: only if `metadata/OXTR_cell_annotations.csv.gz`
   needs regenerating (requires the Seurat object).
2. `get_geo_data.qmd`: fetches and builds the data. Downloads are cached.
3. `data_check.qmd`: checks readiness.

## Data are not in git

Everything under `data/` except the manifest and templates is git-ignored. That
covers unpublished mouse data and human participant data. Keep data files
locally in `data/<STUDY>/` and share them through the lab's usual storage.

## Adding a study

1. Put the raw count matrix (genes × samples, gene symbols in the first column)
   and the lipid table (see `data/templates/lipids_template.csv`) in
   `data/<STUDY>/`.
2. Fill in `rna_path` and `lipid_path` in `data/studies_manifest.csv`. If the RNA
   and lipid sample IDs differ, add a key (`rna_id,lipid_id`) and set
   `id_key_path`.
3. Render `data_check.qmd` and work through the to-do list.
