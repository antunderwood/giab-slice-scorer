Part of: docs/spec.md
Blocked by: docs/issues/01-*.md
Labels: bio:ticket

# 03. Fail fast on contig mismatches

Before running hap.py, error clearly if contig names or lengths differ between truth, query, BED and FASTA, or if truth and query share no contig (`1` vs `chr1`).

**Independent check:** Hand-written failing fixtures, each with the expected error message.

**Test that fails first:** A mismatched-name fixture currently reaches hap.py and returns zero matches; the test expects an error.

**Done when:** Each failing fixture raises the expected error before any container starts.

## Added from ticket 01 review

Also record how a chr/no-chr mismatch behaves in hap.py today (error, or everything FN/UNK) before adding the check.
- `derive_region` drops silently: truth contigs with no BED interval, BED contigs absent from truth, and query contigs outside the region (they become UNK). Log or warn about each, and cover 'truth contig with no BED interval' in the acceptance tests.

## Work notes (2026-11-26)

- Done: `src/truth_compare/contigs.py` (`check_contigs`, header-based) called from `compare()` before `derive_region` and before the Docker image check; `derive_region` now raises when the BED and truth share no contig name and logs a warning for each truth contig without an evaluation region. Cases A to J hand-written and signed off by the human, plus a boundary test (BED end equal to the contig length passes, one beyond fails) added after a surviving mutant.
- Decisions by the human: query header contigs missing from the FASTA are an error; a BED interval ending beyond the contig length is an error.
- Observation (asked for by this ticket): hap.py 0.3.15 `--fixchr` (default auto) silently adds the chr prefix, so a query with bare `20` names against a `chr20` reference and truth gave exactly the same counts as the chr-named query. We still fail fast on it (human decision 2026-11-26): the fix is explicit and reproducible, and hap.py's renaming is unverified beyond chr20 (for example chrM versus MT). Revisit if users want chr-prefix-only differences accepted.
- Not covered: query records on contigs outside the evaluation region still become UNK without a message (needs a pass over the query).
- Real-data sanity: the `dl/` truth header lists 195 contigs, chr20 length 64444167 (no GRCh38 FASTA is available to compare against; ticket 07 will).
- Review follow-ups (three axes), decided by the human: a header with no `##contig` lines is an error; BED contigs missing from the FASTA are an error (case F split: F2 tests the new check, F now uses valid FASTA names absent from truth); headers without lengths pass with a warning; record-level checks and a REF spot check moved to ticket 10 (header-based as agreed). Also: bounded warnings (one line each) for truth contigs without a region and BED contigs without truth records, `.fai` errors with file and line and duplicate detection, BED path in the length error, decoy/alt/HLA hint, private helper names, `fmt_names` shared in `errors.py`, `--no-fixchr` passed to hap.py (flag checked in the pinned image help), tests for malformed `.fai`, unreadable header, and that no Docker call precedes a contig error.
- Limitation recorded in the spec and ticket 10: header-only checks cannot see records on contigs missing from their header; those can deflate recall partially and silently.

- Changed by ticket 10 (2026-11-27): header-only extra contigs warn and records on a missing contig are the error; cases A, B and E changed accordingly (A and B use records, E became 'no query record on an evaluation region contig'); the header share check was removed.
