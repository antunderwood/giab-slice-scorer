# How this was built

The package was built end to end in one Claude Code session using the bio-skills workflow (the author's Claude Code skills plugin; version 0.5.0 at the start, a 0.6.0 working copy later in the session; its repository is currently private, so there is no public link). The human made every scientific decision and signed off every set of expected values; the agent did the scoping, implementation, review orchestration and record keeping. This page records what was done and how well it worked, including what was not done.

## The exercise

This repository came out of a test of the bio-skills example **"Package: score a VCF against a GIAB truth slice"**: build a small Python command-line tool that compares a VCF with the GIAB HG002 truth set and reports precision and recall, using only the first 2 Mb of chromosome 20 to keep it small. The truth slice here is `chr20:85,259-1,995,502` (3,279 records) of GIAB v4.2.1.

Two honest differences from the "small tool" the exercise describes: the matching itself is done by hap.py (a design decision recorded in the scoping note and ADR 0002) rather than by new code, and the surrounding checks and provenance grew the project to ten tickets because the reviews kept finding things worth guarding.

### What was done, in order

1. **Setup.** Inspected the empty `uv` package (a `pysam` dependency and a `dl/` folder with the GIAB slice, BED and index), interviewed for the project type (python package), data policy (restricted: no records printed or committed), reviewer (none) and tracker (plain files, no remote yet), then wrote `.bio-skills.yaml`, `GLOSSARY.md`, the first decision record and the gitignore guard.
2. **Scope.** Classified the task as a package, searched for prior art (hap.py, vcfeval, Truvari, nf-core/variantbenchmarking) and read the data headers and aggregate counts only. Found the slice (3,279 PASS records, `chr20:85,259-1,995,502`) next to a genome-wide BED, which would deflate recall if used as is. Decided: wrap hap.py in Docker, library plus CLI, derive the region from the truth, hand-built fixture as the independent check.
3. **Spec.** Wrote `docs/spec.md` with the problem, outcome, rules that must always hold, interfaces, the fast feedback loop, what is out of scope and the data policy.
4. **Tickets.** Eight thin end-to-end tickets, the first being a working first version on tiny hand-built fixtures; two more (exact rule 1, record-level checks) were added later from review findings.
5. **Implementation, ticket by ticket, test first.** First version end to end; evaluation region; edge inputs (empty query, bgzip, undefined rates); contig and length checks; invariants and provenance; observed hap.py edge cases; record-level checks; packaging. Expected values were hand-worked and signed off by the human before code; each ticket was reviewed by three independent reviewers and the findings fixed or recorded.
6. **Parallel work.** In `all ready` mode two tickets ran as worktree sub-agents (packaging, and a study of hap.py edge cases that became the exact rule 1).
7. **Real data.** The user had no call set, so a public HG002 DeepVariant 1.0.0 output was used (a first candidate turned out to be HG003 and was rejected); the user supplied the hg38 FASTA; the truth slice and BED were verified against the GIAB source; the engine (xcmp) was ratified; the first real run and its result were recorded.
8. **Publication.** Cleaned history (noreply identity, private session links removed), MIT licence, CI, README and this record.

## The workflow, step by step

| bio-skills step | What it produced here |
| --- | --- |
| `bio-setup` | `.bio-skills.yaml` (python package, uv, restricted data policy, GRCh38), `GLOSSARY.md`, decision records, gitignore guard for raw data |
| `bio-scope` | `docs/scoping/2026-11-26-hg002-truth-comparison.md`: prior art (hap.py, vcfeval, Truvari, nf-core/variantbenchmarking), facts about the inputs, risks, pre-mortem, decision to wrap hap.py instead of writing a matcher |
| `bio-spec` | `docs/spec.md`: problem, outcome, scientific requirements (rules that must always hold), engineering requirements, feedback loop, out of scope |
| `bio-tickets` | ten tickets in `docs/issues/`, each with an independent check and the test that must fail first |
| `bio-implement` | every ticket implemented test first; two tickets ran as parallel worktree sub-agents (`all ready` mode) |
| `bio-review` | three independent reviewers per ticket: engineering, spec faithfulness, scientific validity |
| supporting skills | `bio-tdd`, `bio-test-files`, `bio-conventions`, `bio-repro`, `bio-python-package`, `bio-data-policy` applied throughout |

Tickets: 01 first version end to end, 02 evaluation region from the truth window, 03 contig and length checks, 04 invariants and provenance, 05 edge inputs, 06 GIAB provenance, 07 first real run, 08 packaging, 09 observed hap.py edge cases (exact rule 1), 10 record-level contig and REF checks.

## What the final product does

- Runs hap.py 0.3.15 (xcmp, pinned by image digest, amd64 under emulation on Apple silicon) and parses its summary.
- Derives the evaluation region from the truth records and the confident BED; the region is never typed in.
- Rejects bad inputs before any container starts: contig, length and BED mismatches, records on contigs missing from the FASTA, REF alleles that disagree with the FASTA, truth `*` and symbolic alleles, half-calls, duplicates, unsorted VCFs, wrong sample counts.
- Checks its own output: an independent pysam count of the truth records per type must equal hap.py's totals (rule 1); the written rates must recompute from the counts (rule 2); undefined rates are `NA`. If a check fails, `summary.tsv` is not written.
- Writes `provenance.json` (image digest, hap.py settings, input checksums by basename, region, checks, git state, versions).

## How it performed

See the README and `docs/results/` for the real run. Evidence behind the numbers:

- Rule 1 agreed exactly with hap.py on real data (SNP 2,753 and INDEL 373 truth records, including 23 multi-allelic ones); two reviewers reproduced the counts with separate scripts.
- The truth slice was verified byte for byte against the GIAB source (same 3,279 records, same BED checksum).
- 175 fast tests (about 2 seconds) and 30 Docker end-to-end tests (about 5 minutes); ruff and pyright clean.

## Software development practices actually followed

- **Specification before code, decisions on record.** The spec, a scoping note and three decision records (data policy, matching engine, evaluation region) were kept current as facts changed.
- **Tests first, per ticket, in separate commits.** Each ticket was merged as a tests commit (red) then an implementation commit (green); the git history shows the order.
- **Independent expected values.** Expected counts were hand-worked and signed off before hap.py ran on them (25 hap.py runs in the ticket 09 study alone). When hap.py disagreed with a hand value, the observed value went to the human for sign-off; no expected value was edited to make a test pass.
- **Mutation checking.** For each new branch the code was deliberately broken to confirm a test fails; surviving mutants produced new tests (for example the BED boundary off-by-one, a missing `INFO/END` case, lower-case REF).
- **Three-axis review of every substantial change.** Real defects it found: a wrong F1 formula, false rule 1 failures on valid truth records, false REF rejections for records with `INFO/END`, a failed check that left `summary.tsv` behind, a REF sample that never touched the evaluated contig, stale and missing documentation.
- **Fail closed and fail early.** Inputs are rejected before Docker; failures write a `failed` provenance and no result file; errors are single readable lines with file and position.
- **Reproducibility.** `uv.lock` committed, hap.py pinned by digest, a recorded hap.py output fixture whose digest a test checks, provenance on every run, a clean-copy install check.
- **Data policy.** Restricted: fixtures are synthetic or hand-written, real GIAB and caller data stay out of the repository, results are counts only.
- **Honest records.** Surprises are written down where they happened (for example: a candidate query turned out to be HG003, hap.py silently drops records on contigs missing from the reference, the hand-worked predictions about hap.py disagreed with its behaviour in 8 of 28 edge cases).

## Gaps and limits (not done, or done less fully)

- **Review depth:** ticket 08 (README and `--version`) got a lighter review than the others because of a usage limit; tickets 06 and 07 were documentation only and were not independently reviewed.
- **No property-based tests.** The bio-skills guidance suggests randomised tests of invariants; hand-worked cases and mutation checks were used instead.
- **Layout:** flat modules rather than the `io/`, `types.py`, `core/` split suggested by `bio-python-package`; not recorded as a decision at the time.
- **CI and release:** a GitHub Actions workflow was added only at publication and runs the fast checks (format, lint, pyright, fast tests); its first run on GitHub passed. The Docker end-to-end tests are not run in CI. There is no PyPI or bioconda release and no changelog.
- **Science scope:** one sample, one chromosome window, DeepVariant 1.0.0 (not a current caller), the xcmp engine only. A vcfeval comparison is listed but not done. Rule 1 is pinned to observed hap.py 0.3.15 xcmp behaviour; a multi-allelic record with only some alleles called, and haploid calls, are assumed from the rule and not observed.
- **Sign-off:** there was no separate human scientific reviewer (`science_reviewer: none`); the human's sign-offs on expected values were the human oversight.
- **Provenance of the history:** the published history was rewritten once to use a GitHub noreply address and to remove links to private session transcripts; the content and order of commits are otherwise unchanged.
