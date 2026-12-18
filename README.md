# exon_constraint

Exon-level constraint from gnomAD v4.1: observed and expected variant counts, O/E and 90% confidence intervals for
every coding exon, annotated with GENCODE v39 (the annotation gnomAD v4.1 used, via VEP 105).

## What you get

| Output | Content |
|---|---|
| `outputs/exon_constraint.canonical.gnomad_v4.1.{tsv.gz,parquet}` | **Phase 1.** One row per coding exon of the gnomAD canonical transcript of 18,407 genes (186,099 exons). |
| `outputs/exon_catalog.gencode_v39.{tsv.gz,parquet}` | Every coding exon of every GENCODE v39 transcript with a CDS (839,388 rows), with alternative / constitutive status. |
| `outputs/qc/` | Residue-table QC and reconciliation with the released gnomAD metrics. |
| `outputs/sanity/report.md` | 16 sanity checks (mechanical, calibration, biology, data quality) with PASS / WARN / FAIL. |
| `outputs/alt_transcripts/` | Check of exon values on non-canonical transcripts against the public all-transcript table. |
| `outputs/phase2/` | Phase 2 inputs (exon windows for the Hail job) and, once run, all-transcript exon constraint. |

### Main columns of the exon table

- Identity: `gene`, `gene_id`, `transcript`, `uniprot_id`, `exon_id`, `exon_number` (GENCODE, counts UTR-only
  exons), `coding_exon_rank` (0-based, coding exons only), `n_coding_exons`, `position` (first / internal / last /
  only), `frame_class` (internal exons: in-frame = length multiple of 3, so skipping keeps the frame).
- Coordinates (GRCh38, 1-based): `chrom`, `strand`, `exon_start/end`, `cds_start/end`, `cds_len`, `c_start/end`
  (c. positions), `res_first/res_last` (1-based protein positions), `segment_id` (chrom:cds_start-cds_end:strand).
- Residues: `n_codons` (codons whose middle base is in the exon), `n_residues` (present in the gnomAD table),
  `n_residues_missing`, `frac_residues_present`, `n_split_codons`.
- Isoforms (protein-coding transcripts of the gene): `n_pc_tx_gene`, `n_pc_tx_exact`, `n_pc_tx_overlap`,
  `n_pc_tx_spanning`, `n_pc_tx_skipping`, `constitutive` (no isoform skips it), `identical_in_all_pc_tx`,
  `alt_splice_site`, `in_canonical`, `in_mane_select`.
- Per consequence group `g` in `mis`, `syn`, `stop_gained`, `start_lost`, `syn_splice_region`:
  `obs_g`, `exp_g`, `oe_g`, `oe_ci_lower_g` / `oe_ci_upper_g` (90% CI, gnomAD's method: comparable to
  LOEUF / misOEUF, capped below 2), `oe_ci_lower_gamma_g` / `oe_ci_upper_gamma_g` (same posterior, untruncated),
  `z_raw_g`.
- Flags: `low_power` (expected missense < 10), `syn_outlier` (`low` / `high`: synonymous O/E CI entirely below 0.6
  or above 1.5; low outliers are mostly segmental duplications where calls are missing, and would otherwise look
  extremely constrained; **exclude or treat with caution**).

Consequence definitions follow the released gnomAD v4.1 metrics: `mis` = missense_variant only, `syn` =
synonymous_variant only. Synonymous changes in the first / last bases of an exon are annotated
splice_region_variant by VEP and are reported separately as `syn_splice_region`. Phase 1 has no splice donor /
acceptor per exon (see Phase 2), so there is no exon-level pLoF column yet: `stop_gained` is the closest.

## Method

**Phase 1** (`scripts/build_canonical_exon_constraint.py`): gnomAD v4.1 per-residue observed / expected (one
transcript per gene, the gnomAD canonical = MANE Select for all of them) is placed on GENCODE v39 CDS segments.
Residue i is encoded by coding bases 3i..3i+2; a codon split by an intron goes to the exon holding its middle base.
Each transcript's residue numbering is verified by translating its CDS from GRCh38: the table's reference amino acid
matches at all 10.6M residues (28 non-AUG start codons recorded as Met in the table are allowed).

**Phase 2** (`hail/variant_level_exon_constraint.py`, then `scripts/finalize_phase2.py`): sums the gnomAD per-variant
observed / expected table over the coding exons of *every* transcript, adding exons absent from the canonical
transcript and per-exon splice donor / acceptor counts. Needs access to the non-public per-variant table; tested
end-to-end on synthetic data (`hail/test_variant_level_exon_constraint.py`).

## Validation (highlights; full list in `outputs/sanity/report.md`)

- Per-transcript sums of the per-residue table equal the released coverage-corrected gnomAD v4.1 metrics for
  synonymous, missense and lof_classic (obs and exp) in all 18,411 canonical transcripts.
- Exon sums equal transcript sums exactly; the gnomAD CI code reproduces released misOEUF for 100% of transcripts.
- On 4,140 non-canonical transcripts made only of canonical exons, summed exon observed counts equal the public
  release exactly for 92% (missense) / 97% (synonymous) and within 1% for ~99% (differences: codons across new
  exon junctions).
- Synonymous O/E per exon centres on 1 (median 1.003); expected tracks mutational opportunity (r = 0.99, CpG weight
  ~6x).
- Biology: exon O/E follows gene LOEUF decile; low-pext exons and in-frame exons skipped by an isoform are less
  constrained; ClinVar missense P/LP per expected missense falls 10x from exon O/E < 0.4 to >= 1 (1.7x within genes);
  exon O/E correlates with gnomAD v2.1.1 regional missense constraint (r_s = 0.69).

## Known limits

- Short exons have few expected variants: use the CI, and `low_power`.
- ~0.9% of residues (mostly whole exons in segmental duplications) have no data in gnomAD; see `n_residues_missing`.
- Synonymous O/E is inflated (up to ~1.1) in the least constrained genes; this comes from the gnomAD model itself.
- Exon O/E describes how much variation an exon tolerates in the population; it is not a variant classification.

## Website

`site/` is a static browser for curators (no build step; D3 from a CDN): search a gene, exon (`DMD exon 45`),
HGVS c. / p. or GRCh38 variant; see exon O/E along the protein with ClinVar, pext per GTEx tissue and isoform
usage; the exon card gives the exon-skipping consequence (re-translated CDS, NMD prediction) and the ClinGen PVS1
splicing-branch context. Data: `python scripts/build_site_data.py` (writes `site/data/`, ~18k per-gene JSON files;
per-tissue pext needs `outputs/cache/exon_pext_tissues.parquet` from `exon_constraint.site.exon_pext_by_tissue`).
The build also copies the full exon table into `site/data/` for the site's download link.
Run locally with `python -m http.server -d site 8765`; `.github/workflows/pages.yml` deploys `site/` to GitHub Pages.

## Running

```bash
mamba env create -f environment.yml && conda activate exon_constraint
export EXON_CONSTRAINT_DATA_DIR=/path/to/data      # default: ../complex_constraint/data (see data/README.md)
python scripts/build_exon_catalog.py
python scripts/build_canonical_exon_constraint.py   # ~1.5 min, ~8 GB peak
python scripts/qc_residue_table.py
python scripts/sanity_checks.py                     # ~5 min (first run also builds the pext cache)
python scripts/check_alt_transcripts.py             # needs the public all-transcript table, see data/README.md
python scripts/export_exon_intervals.py             # Phase 2 input
pytest                                              # unit tests (no data needed)
```

All scripts run from the repository root with the repository on `PYTHONPATH` (`pip install -e .` or
`PYTHONPATH=.`).
