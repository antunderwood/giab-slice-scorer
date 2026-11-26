Part of: docs/spec.md
Blocked by: none
Labels: bio:ticket, bio:ready-for-agent

# 01. First version end to end on tiny fixtures

Hand-built truth VCF, query VCF, synthetic FASTA (not GRCh38, labelled) and BED under `tests/test-files/`. Work out expected TP/FP/FN counts by hand and commit them as an expected fixture first. Then `compare()` and a thin CLI run hap.py in Docker (pinned image digest) and write `summary.tsv`. Replace the from-memory hap.py column names with the real ones. Store the raw hap.py output of the synthetic fixture as a recorded fixture so parser tests run without Docker. Mark Docker tests `docker`.

**Independent check:** Hand-computed counts for about 10 variants (SNV, indel, unnormalised indel, genotype mismatch, query-only FP, truth-only FN, variant outside the BED).

**Test that fails first:** Parser test against the expected counts fails (no code yet).

**Done when:** `uv run pytest -m "not docker"` passes and is the fast check; `-m docker` passes with the image cached; summary.tsv matches the expected counts.
