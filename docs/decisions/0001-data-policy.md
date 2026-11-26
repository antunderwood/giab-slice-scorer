# 0001. Data policy is restricted

- Status: accepted
- Date: 2026-11-26
- Deciders: none (solo repo)
- Kind: data-policy

## Context

dl/ holds GIAB HG002 GRCh38 v4.2.1 benchmark files (truth VCF slice, BED, tabix index). HG002 is a publicly released reference sample, but clearance for agent use was not confirmed. Future data in this repo is unknown.

## Options considered

1. restricted: agent reads headers and summaries only; safe default
2. open for tests/ only: not needed yet, no tests exist
3. open: requires confirmation all data is public or cleared

## Decision

data_policy: restricted. No controlled-access data (controlled_access: false).

## Consequences

Agent will not print, copy or commit records from dl/ or other data. Revisit with a new record if the data is confirmed public.
