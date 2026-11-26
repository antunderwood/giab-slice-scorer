# Scoping: compare a caller VCF to the HG002 truth

- Date: 2026-11-26
- Workflow: Package (full)
- Next command: /bio-spec

## Request

Provide a Python CLI and small library that compares a query call set to the HG002 GRCh38 v4.2.1 truth set within the confident region and reports SNV and INDEL precision, recall and F1.

## Why this workflow

New reusable code in a python-package repo. Runner-up: Analysis (one-off comparison), rejected because reuse was wanted. Prior art says wrap, not rebuild.

## Prior art (searched 2026-11-26, web search only, release dates unverified)

| Candidate | Version | Licence | Maintained? | Fit | Decision |
| --- | --- | --- | --- | --- | --- |
| hap.py (Illumina) | 0.3.15 seen | not checked | unknown | GA4GH reference for small variants | use (ADR 0002) |
| rtg-tools vcfeval | 3.13 (May 2025) | BSD (RTG Core, per announcement) | yes | matching engine inside hap.py | use via hap.py |
| Truvari | not checked | not checked | not checked | structural variants only | not suitable |
| nf-core/variantbenchmarking | 1.6.1 docs | not checked | not checked | pipeline, not a library | not suitable (no reusable Python API) |

## Findings

### Facts

- Truth slice: 3,279 PASS records, chr20:85,259-1,995,502, sample HG002, VCF 4.2 (dl/truth_chr20_slice.vcf).
- Genotypes: 2,253 0/1, 985 1/1, 9 1/0, 10 1/2, 22 2/1.
- Truth contig headers: human_GRCh38_no_alt_analysis_set.fasta, `chr` names. BED: chr1 to chr22, `chr` names, no X or Y.
- .tbi in dl/ belongs to the full-genome truth VCF, which is absent.
- hap.py and rtg not installed; Docker present; host arm64.
- Sha256 prefixes: BED fba9a57c, tbi 23162712, slice ddd4bf8f.

### Risks

| Risk | Likelihood | Impact | Mitigation |
| --- | --- | --- | --- |
| Recall deflated by comparing outside the slice | high if unhandled | wrong headline number | ADR 0003, region derived from truth |
| Query assembly or contig naming differs from truth | medium | silent zero matches | fail fast on contig names and lengths (bio-conventions) |
| Unnormalised indels counted as errors | medium | wrong indel F1 | hap.py normalises; hand-built test includes this case |
| amd64 emulation slow or flaky on arm64 | medium | slow dev loop | Docker tests marked, tiny fixtures for the fast loop |
| Unpinned hap.py image drifts | medium | non-reproducible numbers | pin digest, record in output |
| Query VCF records leak into git or transcript | low | policy breach | restricted policy, summary-only output, gitignore |

### Open questions

| Question | Owner | Blocking? |
| --- | --- | --- |
| Path and provenance of the user's HG002 caller VCF (caller, version, reference) | user | blocking for the real run only |
| Reference FASTA path (GRCh38 no_alt analysis set) and its checksum | user | blocking for any hap.py run |
| Exact GIAB source and release of dl/ files (reference `source` and `release` still unknown in config) | user | no |
| Is `noinconsistent` BED the intended confident-region file? | user | no, but check before reporting |

## Cost of being wrong

Low: a benchmark number in a scratch repo. No human reviewer (science_reviewer: none, accepted). Independent check is a hand-built fixture with known counts, plus a plausibility check on the real run (SNV F1 high, indel lower), not an exact match.

## Pre-mortem

1. Metrics reported for the wrong region (whole BED or slice mismatch): region derived from truth and printed in every output.
2. Query on a different build or naming: contig check fails fast.
3. Numbers not reproducible: image digest, tool version, inputs checksums stored beside results.

## Decisions

- Decision record 0002: hap.py in Docker (proposed)
- Decision record 0003: evaluation region (proposed)
- Interface: CLI plus small library; library is the tested boundary.
- Reference: user-supplied FASTA, checked against VCF contig headers; no downloads.
- Output: TSV of counts and rates (SNV, INDEL) plus raw hap.py output, no per-variant records.

## Out of scope

- Structural variants, Truvari, rtg vcfeval as a second engine, downloading references or call sets, per-variant output, stratified metrics, multi-sample or other samples than HG002, plots.
