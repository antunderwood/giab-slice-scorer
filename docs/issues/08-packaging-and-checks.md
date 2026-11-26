Part of: docs/spec.md
Blocked by: docs/issues/04-*.md
Labels: bio:ticket

# 08. Packaging and checks

Console script entry in `pyproject.toml`, README usage, ruff and pyright clean, test markers documented.

**Independent check:** Fresh `uv sync` then the fast check passes.

**Test that fails first:** CLI entry point test fails before the entry exists.

**Done when:** `uv run <cli> --help` works and checks are clean.
