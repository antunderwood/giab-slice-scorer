Part of: docs/spec.md
Blocked by: docs/issues/01-*.md
Labels: bio:ticket

# 05. Edge inputs

Support bgzip with tabix index, empty query VCF, and a region with no records (explicit result instead of division by zero).

**Independent check:** Hand-written edge fixtures with expected results.

**Test that fails first:** Empty-query fixture currently crashes or yields NaN silently.

**Done when:** Each edge fixture gives the expected, documented result.
