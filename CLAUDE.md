# exon_constraint — agent notes

Exon-level obs/exp from gnomAD v4.1 (GENCODE v39). User-facing description, columns and validation: README.md.
Input provenance: data/README.md.

## Rules

- **This repo may become public.** `notes/` (internal planning, named people, unpublished ideas) and
  `data/downloads/` are gitignored; never move their content into tracked files. Describe audiences generically in
  tracked docs. Don't commit or push without an explicit ask.
- SpliceAI2 scores (sibling repos) are under non-commercial, no-redistribution terms: never write them to
  `outputs/` or any tracked file.
- Keep the exon table consistent with the released gnomAD definitions (mis = missense_variant only, syn =
  synonymous_variant only, CI = gnomAD grid method). Changing a definition means re-running
  `scripts/sanity_checks.py` and updating README.md.
- After changing anything in `exon_constraint/` or `scripts/build_canonical_exon_constraint.py`, re-run the build,
  `scripts/qc_residue_table.py` and `scripts/sanity_checks.py`, and look at the figures. Don't loosen a sanity-check
  threshold to make it pass without saying why in the check's detail text.

## Layout

```
exon_constraint/   config (paths, consequence groups, flags), gtf, catalog (exon catalog + isoform status),
                   residues (polars loader), assign (residue -> exon), sequence (FASTA, translation, possible
                   SNVs), exons (Phase 1 aggregation), stats (O/E, gnomAD + gamma CIs), phase2 (pure-Python side of
                   Phase 2), cache (parquet cache under outputs/cache)
scripts/           one script per step (see README.md "Running")
hail/              Phase 2 Hail job + its synthetic end-to-end test
site/              static website (vanilla JS + D3, no build); data from scripts/build_site_data.py; helpers in
                   exon_constraint/site.py (exon-skipping consequence, NMD, pext per tissue, ClinVar classes)
tests/             pytest on synthetic inputs
```

## Environments

- `exon_constraint` (environment.yml): everything except Hail. Run scripts with `PYTHONPATH=.` from the repo root.
- `exon_constraint_hail` (python 3.11, openjdk 11, hail): only for `hail/test_variant_level_exon_constraint.py`;
  set `JAVA_HOME=$CONDA_PREFIX/lib/jvm` and `SPARK_LOCAL_IP=127.0.0.1`.

## Gotchas

- Residue numbering is 0-based (`residue_index`); `res_first/res_last` and `c_start/c_end` are 1-based.
- `exon_number` is GENCODE's (counts UTR-only exons); `coding_exon_rank` is 0-based over coding exons.
- Join on `transcript`, never `uniprot_id` (identical paralogs, e.g. histones, share one UniProt ID).
- The public all-transcript constraint table is a different (older) release than the residue table: never compare
  them without the version matching in `scripts/check_alt_transcripts.py`.
- Website: never put SpliceAI2 scores in site/data (link to SpliceAI-lookup instead). Check the site in headless
  Chrome (`--screenshot`) after UI changes; it can't render narrower than ~500 px.
- Hail: interval-keyed `Table.index(..., all_matches=True)` threw a NullPointerException in local tests (hail
  0.2.139); the Phase 2 job joins on transcript instead.
