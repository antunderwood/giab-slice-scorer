Part of: docs/spec.md
Blocked by: docs/issues/01-*.md, docs/issues/02-*.md
Labels: bio:ticket

# 04. Rules that must always hold, plus provenance

Check truth_tp + truth_fn equals the truth records in the region per type; recompute recall and precision from counts to 1e-9; write `provenance.json` (hap.py version, image digest, command line, region interval and bases, sha256 of inputs); keep raw hap.py files. No per-variant records.

**Independent check:** Fixture counts and recomputation from them.

**Test that fails first:** Test that tampers with a count and expects the invariant check to fail.

**Done when:** All spec section 3 rules 1 and 2 are checks that pass on the fixture and fail on tampered input.
