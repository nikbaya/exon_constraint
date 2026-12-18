# Input data

Inputs are read from `EXON_CONSTRAINT_DATA_DIR` (default: `../complex_constraint/data`, which holds all of them),
except `data/downloads/` in this repository. Nothing under `data/downloads/` is committed.

| Path (relative to the data dir) | What | Source |
|---|---|---|
| `constraint/gnomad.v4.1.per_residue.constraint.parquet` | gnomAD v4.1 per-residue observed / expected, one row per (transcript, residue, amino-acid change, VEP consequence); residue_index 0-based; one transcript per gene (gnomAD canonical) | Provided by the gnomAD constraint team; built from the coverage-corrected per-variant expected table. Reproduces the coverage-corrected transcript metrics exactly (outputs/qc). |
| `constraint/gnomad.v4.1.constraint_metrics.coverage_corrected.reformat.tsv.bgz` | gnomAD v4.1 coverage-corrected transcript-level constraint, canonical = MANE Select transcripts (18,411) | gnomAD constraint team |
| `annotations/gencode.v39.annotation.gtf.gz` | GENCODE v39 comprehensive annotation (= Ensembl 105 / VEP 105) | gencodegenes.org |
| `annotations/reference/GRCh38.primary_assembly.fa.gz` | GRCh38 reference (bgzip; contigs 1..22, X, Y, MT) | Ensembl |
| `annotations/pext_gtex_v10/gnomad.pext.gtex_v10.base_level.tsv.gz` | gnomAD v4.1 base-level pext, GTEx v10 | gs://gcp-public-data--gnomad/release/4.1/pext/ |
| `clinvar/variant_summary_2026-11.txt.gz` | ClinVar variant summary, November 2026 | ftp.ncbi.nlm.nih.gov/pub/clinvar |
| `constraint/rmc_v2.1.1/gnomAD_v2.1.1_transcripts_with_rmc.tsv` | gnomAD v2.1.1 regional missense constraint | gs://gcp-public-data--gnomad/release/2.1.1/regional_missense_constraint/ |

In this repository:

| Path | What | Source |
|---|---|---|
| `data/downloads/gnomad_v4.1_constraint_all_transcripts/gnomad.v4.1.constraint_metrics.tsv` | Public gnomAD v4.1 constraint for ALL Ensembl + RefSeq transcripts. This is the original 2024-04 release, NOT the coverage-corrected version the exon table matches: canonical observed counts are identical in only ~35% of genes. Used only for the version-matched check in `scripts/check_alt_transcripts.py`. | `curl -o ... https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv` (downloaded 2026-12-17) |

Phase 2 reads `gs://gnomad/v4.1/constraint_coverage_corrected/apply_models/transcript_consequences/gnomad.v4.1.per_variant_expected.coverage_corrected.ht`
(not public).
