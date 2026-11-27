# giab-slice-scorer

Score a small-variant VCF against a slice of the GIAB HG002 GRCh38 truth set. The Python package is `truth-compare` (CLI `truth-compare`): it wraps hap.py (run in Docker), checks every input before hap.py starts, and reports SNV and INDEL counts, recall, precision and F1 for the evaluation region only (the truth window intersected with the GIAB confident region), with a `provenance.json` that records how the result was made. Design: `docs/spec.md`, decisions in `docs/decisions/`.

This repository is the result of a test of the bio-skills worked example **"Package: score a VCF against a GIAB truth slice"**: build a small Python command-line tool that compares a VCF with the Genome in a Bottle (GIAB) HG002 truth set and reports precision and recall, using only the first 2 Mb of chromosome 20 (here chr20:85,259-1,995,502) to keep it small. It grew well beyond "small" (see below). It was built with bio-skills (the author's Claude Code skills plugin for bioinformatics; its repository is currently private) in Claude Code: scoped, specified, ticketed, implemented test-first and reviewed on three axes (engineering, spec faithfulness, scientific validity). See [`docs/how-it-was-built.md`](docs/how-it-was-built.md) for the process, the evidence and the honest gaps.

## Result at a glance

First real run: DeepVariant 1.0.0 calls for HG002 (public case-study output, chr20) against the GIAB v4.2.1 truth, 1.79 Mb evaluation region, counts only:

| Type | Truth TP / FN | Recall | Precision | F1 |
| --- | --- | --- | --- | --- |
| SNP | 2,726 / 27 | 0.9902 | 1.0000 | 0.9951 |
| INDEL | 372 / 1 | 0.9973 | 1.0000 | 0.9987 |

All checks passed, including an independent count of the truth records that equals hap.py's totals exactly. The whole run took under 3 minutes. Details, input checksums and caveats (xcmp engine, small window, old caller): [`docs/results/2026-11-27-hg002-chr20-deepvariant-1.0.0.md`](docs/results/2026-11-27-hg002-chr20-deepvariant-1.0.0.md).

## Test data

The GIAB benchmark files are not redistributed here (`dl/` is gitignored). Public source: `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38` (`HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`, its `.tbi`, and `HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed`). The tests run on small synthetic fixtures in `tests/test-files/`; the one test that needs the real slice skips when `dl/` is absent.

## Requirements

- Python 3.12 or later and [uv](https://docs.astral.sh/uv/).
- Docker, running. hap.py runs from a pinned image (`truth_compare.happy.IMAGE`, hap.py 0.3.15, referenced by digest). On Apple silicon it runs as amd64 under emulation. Pull it once with `docker pull --platform linux/amd64 <IMAGE>`; the error message printed when it is missing gives the exact command.
- A GRCh38 reference FASTA with its `.fai` (the no_alt analysis set, `chr` contig names).
- Truth VCF (plain or bgzip), query VCF and a confident-region BED. VCF headers must carry `##contig` lines (an error otherwise); lengths are strongly recommended, since a contig without one skips the length check with a warning (the REF spot check still runs).

## Install

```
uv sync
```

## Usage

CLI:

```
uv run truth-compare \
    --truth truth.vcf.gz --query query.vcf.gz \
    --bed confident.bed --reference GRCh38.fa --out results/
uv run truth-compare --version   # package, pysam, hap.py version and pinned image digest
```

The evaluation region is derived from the truth file and the BED; it is never typed in or defaulted to the whole BED.

Library:

```python
from pathlib import Path
from truth_compare import HappyError, compare, format_summary

try:
    summary = compare(
        Path("truth.vcf.gz"), Path("query.vcf.gz"), Path("confident.bed"), Path("GRCh38.fa"), Path("results")
    )
except HappyError as e:
    ...  # all expected failures are HappyError
print(format_summary(summary))
```

## Outputs

Written to `--out` (outputs of an earlier run in that directory are removed first):

- `summary.tsv`: one row per type (SNP, INDEL), columns `type truth_tp truth_fn query_tp query_fp query_unk fp_gt recall precision f1`. `query_unk` is query calls hap.py did not assess (chiefly outside the evaluation region). `fp_gt` is a subset of `query_fp`. A rate with a zero denominator is `NA` (recall when truth has no variants of the type, precision when the query has no assessed calls of the type). F1 is 0 when exactly one of them is `NA` and `NA` only when both are. This differs from the raw `happy.summary.csv`, which is kept.
- `region.bed`: the evaluation region (0-based half-open).
- `provenance.json`: status, the result of each check, hap.py version, image digest and arguments, evaluation region, input checksums (by basename), tool and library versions, git commit. Written on success and on failure after hap.py starts. `summary.tsv` is written only if parsing and the invariant checks pass.
- Raw hap.py aggregate files. Per-variant output is always deleted.

## Exit codes

| Code | Meaning |
| --- | --- |
| 0 | success |
| 1 | `HappyError` (bad inputs, contig mismatch, Docker or hap.py failure, failed check) |
| 2 | command-line usage error (argparse) |

## Checks and test markers

Fast check, no Docker, a few seconds:

```
uv run pytest -q
```

Slower end-to-end tests through hap.py in Docker (marker `docker`, about 80 s for the nine tests on arm64 emulation with the image cached):

```
uv run pytest -m docker
```

`-m 'not docker'` is the default in `pyproject.toml`, so a plain `uv run pytest` skips them. Full clean check:

```
uv run ruff format --check . && uv run ruff check . && uv run pyright && uv run pytest -q
```

Test inputs are synthetic and hand-written (`tests/test-files/README.md`); the synthetic reference is not GRCh38.

## Data policy

Restricted (`.bio-skills.yaml`). Fixtures are hand-written or synthetic. Real data under `dl/` is never printed or committed, outputs hold counts only, and per-variant hap.py output is deleted.

## Limitations

- The build is verified by contig names and lengths, by the contigs the records use, and by a REF spot check of the first 1,000 PASS records per evaluated contig of each file (not the whole sequence; it cannot detect liftover artefacts). The query pass (sample count, sort order, duplicates, record contigs) costs about 1.5 s per million records on a synthetic VCF; not measured on a real caller VCF. Query records on contigs outside the evaluation region are reported but not assessed.
- The matching engine is hap.py xcmp (ADR 0002); xcmp was ratified for the first real result (ADR 0002); vcfeval has not been compared, so metrics are xcmp-based.
- Rule 1 is exact (REF-span overlap, at least one called non-reference allele, one count per record; see `docs/spec.md`) and rests on hap.py 0.3.15 xcmp observations; vcfeval has not been checked. Truth `*` and symbolic alleles, half-calls, duplicates and unsorted input, a truth or query without exactly one sample, and duplicate query records are rejected before hap.py runs. Typing a multi-allelic record with only some ALTs called is assumed, not observed.
- No open tickets. The first real run (DeepVariant 1.0.0 HG002 against the GIAB v4.2.1 chr20 slice) is in `docs/results/2026-11-27-hg002-chr20-deepvariant-1.0.0.md`; a vcfeval comparison is a listed follow-up (ADR 0002).
- Structural variants, vcfeval, downloading references, per-variant output, stratified metrics and plots are out of scope.

## Licence

MIT, see `LICENSE`.
