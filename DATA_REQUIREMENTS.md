# RA Synovial Macrophage Data Requirements

## Download strategy

Do not download every RA omics resource at once.

- **P0 核心数据**: needed to generate the primary RA credible sets and macrophage context.
- **P1 验证数据**: needed after Tier 1 candidates are selected.
- **P2 受控或超大数据库**: use through APIs or candidate-specific queries until the final gene set is known.

Estimated first-pass download size: approximately 15-30 GB, excluding raw controlled-access single-cell data. The original IBD data and results are not part of this estimate.

## P0: core public data

### 1. RA GWAS summary statistics

**Primary study**

- Ishigaki et al., *Nature Genetics* 2022.
- DOI: `10.1038/s41588-022-01213-w`.
- Accessions: `GCST90132222` to `GCST90132227`.
- FTP root:
  - https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/
- Download per accession:
  - `README.txt`
  - `*.tsv.gz`
  - `*.tsv.gz-meta.yaml`
  - `md5sum.txt`
  - Prefer the `harmonised/*.h.tsv.gz` file for GRCh38-aligned analysis.
- Raw GRCh37 summary files total about 1.82 GB across the six accessions.

**Historical replication and locus comparison**

- Okada et al., *Nature* 2014.
- DOI: `10.1038/nature12873`.
- Summary-statistics portal:
  - http://plaza.umin.ac.jp/~yokada/datasource/software.htm

### 2. Fine-mapping and locus-to-gene resources

**Open Targets Platform**

- GraphQL endpoint: https://api.platform.opentargets.org/api/v4/graphql
- Disease target: rheumatoid arthritis, EFO `EFO_0000685`.
- Use for credible-set metadata, L2G, tractability, known drugs and clinical candidates.
- No bulk genome-wide download is needed for the first pass.

**LD reference**

- 1000 Genomes high-coverage phased haplotypes for European and East Asian samples.
- Root:
  - https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/
- Required format: VCF/PLINK plus population and sample-panel files.
- Use ancestry-matched LD for fine-mapping and MR. Do not use one pooled LD matrix for all ancestry analyses.

**Variant annotation**

- Ensembl VEP or Open Targets variant consequence annotation.
- gnomAD v4 is available through the API; full VCF download is not required initially:
  - https://gnomad.broadinstitute.org/downloads

### 3. RA synovial single-cell and single-nucleus data

**Alivernini 2020, synovial tissue macrophages**

- DOI: `10.1038/s41591-020-0939-8`.
- STM scRNA-seq: `E-MTAB-8322`.
- STM-FLS coculture scRNA-seq: `E-MTAB-8873`.
- MoM-FLS bulk RNA-seq: `E-MTAB-8316`.
- BioStudies:
  - https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-8322

**AMP RA/SLE Phase 1, Zhang 2019**

- DOI: `10.1038/s41590-019-0378-1`.
- Processed data and metadata: ImmPort `SDY998`.
- Raw scRNA-seq: dbGaP `phs001457.v1.p1`.
- ImmPort:
  - https://www.immport.org/shared/study/SDY998
- dbGaP:
  - https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs001457.v1.p1
- Controlled-access approval may be required for raw data. Start with processed public data.

**Xia 2025, TNF inhibitor and JAK inhibitor response**

- DOI: `10.1038/s41467-025-57361-0`.
- GSA-Human accessions: `HRA003842` and `HRA008066`.
- Portal:
  - https://ngdc.cncb.ac.cn/gsa-human/
- Use for SPP1-associated macrophage and treatment-response validation.

**Synovial single-cell multiome**

- GEO `GSE243917`.
- Multimodal expression and chromatin accessibility in synovial tissue.
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243917

**Additional treatment-response scRNA-seq**

- GEO `GSE296117`.
- Synovial fluid from RA before and after TNF inhibitor or JAK inhibitor treatment.
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296117

**Additional synovial macrophage validation**

- GEO `GSE134420`.
- Resident synovial macrophage scRNA-seq.
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE134420

### 4. RA synovial eQTL and expression data

**PEAC synovial and blood RNA-seq**

- ArrayExpress `E-MTAB-6141`.
- 154 samples; RA synovium and matched peripheral blood.
- https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-6141
- Genotype-linked eQTL summary statistics may require a controlled-access request; obtain the public expression matrices first.

**eQTL Catalogue**

- Portal: https://www.ebi.ac.uk/eqtl/
- Download macrophage, monocyte, T-cell and B-cell eQTL summary statistics.
- Use exact-variant queries first; bulk download can follow after candidate selection.

**GTEx v10**

- Portal: https://gtexportal.org/home/downloads/adult-gtex/qtl
- Use immune and skeletal-muscle tissue eQTLs as orthogonal controls.
- The primary RA evidence should come from synovium, not GTEx.

## P1: public perturbation and drug-response data

### 5. Primary human myeloid CRISPR and Perturb-seq

**GSE327644**

- Title: Virus-like particles enable targeted gene engineering and pooled CRISPR screening in primary human myeloid cells.
- Four donors, resting and LPS states.
- GEO:
  - https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327644
- The 6.5 GB raw archive already exists in the old IBD project and can be copied locally if needed.

**GSE327124**

- Pooled CRISPR knockout screen for TNF and CD80 output in primary human myeloid cells.
- GEO:
  - https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327124

### 6. Public perturbation and drug-signature resources

- Open Targets known drugs and clinical candidates.
- LINCS/CMap signatures through the CLUE portal, if a license or account is available.
- MSigDB Hallmark and Reactome gene sets.
- KEGG pathway membership, subject to the current academic license terms.

### 7. Treatment-response datasets

- `GSE296117`: pre/post TNF inhibitor or JAK inhibitor.
- `HRA003842` and `HRA008066`: TNF/JAK inhibitor response cell states.
- Alivernini remission and flare macrophage states.
- Use these to test direction and state reversal, not to infer causality.

## P2: controlled-access or large databases

These should not be downloaded wholesale before candidate selection.

### 8. Plasma pQTL and protein data

- deCODE plasma proteome summary data:
  - https://www.decode.com/summarydata/
- UK Biobank Pharma Proteomics Project:
  - https://www.synapse.org/Synapse:syn51364943
- Access conditions and file sizes vary. Start with Open Targets and exact-variant summary queries.

### 9. Other QTL resources

- Single-cell eQTL resources for immune cells.
- RA-specific synovial QTL summary statistics when publicly released or available by request.
- pQTL, sQTL and caQTL exact-variant lookup rather than full download.

### 10. Raw controlled-access data

- dbGaP `phs001457.v1.p1`.
- GSA-Human controlled-access raw files.
- Any UK Biobank or other individual-level genotype data.

These require account creation, institutional data-use approval, or controlled-access review.

## What should be downloaded manually

No manual download is required for the first automated step if the public FTP links remain accessible.

The user may need to log in or apply for:

- ImmPort/dbGaP raw data for `SDY998`.
- Controlled-access portions of `HRA003842` and `HRA008066`.
- Synapse/UK Biobank proteomics.
- deCODE plasmid or individual-level data, if requested by the source.
- MSigDB and KEGG accounts or academic licenses.

## First-pass download order

1. RA GWAS harmonized files and checksums for `GCST90132222` to `GCST90132227`.
2. 1000 Genomes European and East Asian LD panels.
3. Open Targets API extracts for RA credible sets, L2G and tractability.
4. Alivernini `E-MTAB-8322`, Zhang `SDY998`, `GSE243917`, `GSE296117` and `GSE134420`.
5. PEAC `E-MTAB-6141` and eQTL Catalogue immune summaries.
6. `GSE327644` and `GSE327124` after candidate-gene coverage is checked.
7. Candidate-specific pQTL and treatment-response queries.
