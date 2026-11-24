# External studies: mammary/milk transcriptome + milk lipids

Candidate external datasets that pair mammary or milk-derived RNA with milk lipid
measurements, beyond our own (Gregg, Bridges, Rosen). Found in a literature search
on 2026-10-30. Items marked *unverified* came from search snippets or memory, so
check the full text before relying on them.

For each paper:
- **Find data**: located a public accession, or confirmed there isn't one.
- **Download**: raw/processed data saved under `data/external/`.
- **Incorporate**: harmonized and used in the analysis (see `ANALYSIS_PLAN.md`).

## Mouse

### Dietary LPC-DHA vs TG-DHA in lactating dams (added 2026-11-24)
Dams fed DHA as LPC or as TG. LPC-DHA raised milk DHA about 5-fold more
efficiently. No mammary RNA found, but it is the most direct functional support
for the LPC-DHA → MFSD2A route, and a design to copy (± mammary RNA).
- Links: [ProQuest record](https://www.proquest.com/docview/3217739353) · [Mfsd2a/LPC background (PMC5234714)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5234714)
- [ ] Find full citation and whether mammary tissue was collected
- [ ] Ask authors for tissue / RNA if so

### Oosting et al., n-3 LC-PUFA diets in lactating mice (added 2026-11-24)
Lactating-mouse diets (including 5% DHA) rapidly shift milk n-3 fatty acids.
Milk fatty acids only, no RNA found.
- Links: [PMC4462764](https://pmc.ncbi.nlm.nih.gov/articles/PMC4462764)
- [ ] Check for mammary tissue / RNA

### Rudolph, McManaman, Neville et al. (U Colorado), Physiol Genomics ~2007
Mammary expression **microarrays**, late pregnancy into early lactation (FVB).
Also 8% vs 40% fat diets on lactation days 5–10, looking at the switch between
de novo and dietary fatty acids, and SREBP-1c regulation.
- Lipid data: milk lipid synthesis / fatty acid outcomes (exact panel *unverified*)
- Links: [PubMed 17105756](https://www.pubmed.gov/17105756/) · [eprints](https://eprints.gla.ac.uk/19190)
- [ ] Find data (likely GEO; accession not yet identified)
- [ ] Download
- [ ] Incorporate

### Rudolph lab follow-ups: Srebf1c-null and mammary SCAP knockout
Knockout models with milk lipid outcomes and diet challenges.
- Links: [SCAP KO (PMC4116404)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4116404)
- [ ] Find data
- [ ] Download
- [ ] Incorporate

### Chen et al. (Purdue), Physiol Genomics 2017: high-fat diet and the milk transcriptome
ICR dams on a 10% vs 60% fat diet, with cross-fostering. Milk RNA-seq (mRNA + miRNA).
- Lipid data: total milk fat and lactose only. No fatty acid profiling found
  (*unverified*; check the supplement)
- Links: [paper](https://journals.physiology.org/doi/full/10.1152/physiolgenomics.00080.2017) · [PURR project](https://purr.purdue.edu/projects/milktranscriptome)
- [ ] Find data (PURR repository and/or GEO)
- [ ] Download
- [ ] Incorporate

### Dietary oil / Scd1 lactation studies (mid-lactation mice)
Mammary Scd1 expression (qPCR-level) plus milk fatty acid profiles under olive vs
safflower oil. Low priority: not genome-wide.
- Links: [record](https://katalog.lib.cas.cz/KNAV/EdsRecord/cmedm,15068059)
- [ ] Find data
- [ ] Download
- [ ] Incorporate

## Human

### Adams et al., J Nutr 2022: DHA 1000 vs 200 mg/d in mothers of preterm infants (checked 2026-11-24)
Randomized trial (Cincinnati, NCT01732874); milk-fat-layer mRNA from n ≈ 4–5
per arm, with milk fatty acids from the parent trial.
- **No public RNA-seq found** (checked by Dave, 2026-11-24). Only usable by
  asking the authors for per-mother expression and milk DHA.
- Links: [eScholarship](https://escholarship.org/uc/item/8pr2n68m) · [milk FA trial (PMC8564506)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8564506/) · [ClinicalTrials.gov](https://clinicaltrials.gov/study/NCT01732874)
- [x] Find data: none public
- [ ] Optional: contact authors

### Mohammad & Haymond (Baylor), ~2013: secretory activation
Milk fat globule mRNA plus milk fatty acid composition in 7 women, from 6 h to 42 d
postpartum. Lipid genes, including SREBF1, tracked rising milk fat and de novo
fatty acids. This is the clearest human RNA + fatty acid pairing.
- Links: [PMC3761196](https://pmc.ncbi.nlm.nih.gov/articles/PMC3761196)
- [ ] Find data (probably arrays; check GEO)
- [ ] Download
- [ ] Incorporate

### Nommsen-Rivers, Lemay et al., Science Advances 2025: normal vs low milk supply
About 30 lactating people. Bulk + scRNA-seq of milk fat globules, milk cells, and
breast tissue. LC2-C epithelial proportion went with higher milk fat.
- Lipid data: milk fat content only, no lipidomics
- Links: [Sci Adv](https://www.science.org/doi/10.1126/sciadv.adr7174) · [medRxiv](https://www.medrxiv.org/content/10.1101/2025.06.22.25329156v1.full)
- [ ] Find data (likely dbGaP/controlled access)
- [ ] Download
- [ ] Incorporate

### Cell Genomics 2024: "Human milk variation is shaped by maternal genetics…" (updated 2026-11-24)
Confirmed: the Minnesota MILK cohort (Demerath/Johnson/Albert). Milk-cell bulk
RNA-seq in ~242 participants at 1 month, plus genetics and macronutrients. Milk
lipids, including DHA, were described as **future work**, so not yet public.
Expression signal is mostly immune cells, not lactocytes, so *MFSD2A* may be
weak. Worth a direct inquiry about milk fatty acid data.
- Links: [Cell Genomics](https://www.cell.com/cell-genomics/fulltext/S2666-979X(24)00242-8) · [UMN news](https://twin-cities.umn.edu/news-events/how-genes-affect-mothers-milk-and-infants)
- [x] Confirm cohort
- [ ] Ask whether milk FA / lipidomics exist for the RNA-seq participants
- [ ] Download (dbGaP?)
- [ ] Incorporate

### MILK cohort milk metabolome + milk-cell transcriptome (PMC13640720) (checked 2026-11-24)
Previously listed as the bioRxiv preprint "Maternal diet and genetics shape the
human milk metabolome". MILK cohort (Minnesota) with milk metabolomics and
milk-cell transcriptomics, but **no lipidomics or fatty acid profiling**
(checked by Dave, 2026-11-24), so no milk DHA outcome.
- Links: [PMC13640720](https://pmc.ncbi.nlm.nih.gov/articles/PMC13640720/) · [bioRxiv](https://www.biorxiv.org/content/10.64898/2026.08.11.744248v1.full)
- [x] Confirm lipid coverage: none
- [ ] Optional: ask whether milk FA was run on a subset; otherwise use only as a
  human *MFSD2A*/*LIPG* expression reference

## Transcriptome only (no lipid data; reference / cell-type deconvolution)

- [ ] Lemay et al. 2013, PLoS ONE: milk fat layer RNA-seq across colostrum, transitional, and mature milk ([PMC3702532](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3702532/))
- [ ] Twigger et al. 2022, Nat Commun: scRNA-seq of milk cells across lactation ([link](https://www.nature.com/articles/s41467-021-27895-0))
- [ ] Comms Biol 2023: scRNA-seq of 128k milk cells, early/transitional milk ([link](https://www.nature.com/articles/s42003-023-04910-2))
- [ ] Mature-stage lactocyte subpopulations ([PMC9242445](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9242445/))

## Other species (lower priority)

- [ ] Ewes, CLA-induced milk fat depression: mammary RNA-seq + milk fatty acids ([PMC6418271](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6418271/))
- [ ] Dairy cattle mammary multi-omics and milk fat QTL ([PMC12054919](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12054919/))
