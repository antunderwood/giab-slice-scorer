Part of: docs/spec.md
Blocked by: none
Labels: bio:ticket, bio:needs-human, bio:ready-for-agent

# 06. Decide the confident-region BED and dl/ provenance

Human confirms the `noinconsistent` BED is the intended confident region and records the GIAB source and release of the `dl/` files. Update `reference.source` and `reference.release` in `.bio-skills.yaml`, and add a decision record if the BED choice changes any result.

**Independent check:** Human confirms against the GIAB README for v4.2.1.

**Test that fails first:** Not code: `.bio-skills.yaml` still says `source: other`, `release: unknown`.

**Done when:** Config and decision record updated.
