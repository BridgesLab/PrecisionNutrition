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

### Cell Genomics 2024: "Human milk variation is shaped by maternal genetics…"
Milk-cell gene expression in 269 participants, plus genetics and macronutrients
(n = 171). Probably the Minnesota MILk cohort (Blekhman/Demerath/Albert), which
may also have milk fatty acid data. Both cohort and lipid data are *unverified*.
- Links: [Cell Genomics](https://www.cell.com/cell-genomics/fulltext/S2666-979X(24)00242-8)
- [ ] Confirm cohort and whether lipid / fatty acid data exist
- [ ] Find data
- [ ] Download
- [ ] Incorporate

### bioRxiv preprint, Aug 2026: "Maternal diet and genetics shape the human milk metabolome"
Milk metabolome plus milk-cell transcriptome plus genetics plus diet in one cohort.
Possibly the closest human match. Not peer reviewed. Whether the metabolome
includes lipids is *unverified*.
- Links: [bioRxiv 10.64898/2026.08.11.744248](https://www.biorxiv.org/content/10.64898/2026.08.11.744248v1.full)
- [ ] Confirm lipid coverage and cohort size
- [ ] Find data
- [ ] Download
- [ ] Incorporate

## Transcriptome only (no lipid data; reference / cell-type deconvolution)

- [ ] Lemay et al. 2013, PLoS ONE: milk fat layer RNA-seq across colostrum, transitional, and mature milk ([PMC3702532](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3702532/))
- [ ] Twigger et al. 2022, Nat Commun: scRNA-seq of milk cells across lactation ([link](https://www.nature.com/articles/s41467-021-27895-0))
- [ ] Comms Biol 2023: scRNA-seq of 128k milk cells, early/transitional milk ([link](https://www.nature.com/articles/s42003-023-04910-2))
- [ ] Mature-stage lactocyte subpopulations ([PMC9242445](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9242445/))

## Other species (lower priority)

- [ ] Ewes, CLA-induced milk fat depression: mammary RNA-seq + milk fatty acids ([PMC6418271](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6418271/))
- [ ] Dairy cattle mammary multi-omics and milk fat QTL ([PMC12054919](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12054919/))
