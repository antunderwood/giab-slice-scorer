Part of: docs/spec.md
Blocked by: docs/issues/04-*.md
Labels: bio:ticket

# 08. Packaging and checks

Console script entry in `pyproject.toml`, README usage, ruff and pyright clean, test markers documented.

**Independent check:** Fresh `uv sync` then the fast check passes.

**Test that fails first:** CLI entry point test fails before the entry exists.

**Done when:** `uv run <cli> --help` works and checks are clean.

## Work notes (2026-11-27)

- Done by a sub-agent in a worktree (wave 2): `--version` (package, pysam, hap.py version, pinned image digest), `--help` and usage-error tests in `tests/test_cli.py` (the `--version` test failed first), `README.md` (requirements, install, CLI and library usage, outputs, exit codes, test markers, data policy, limitations), a pyproject comment documenting the `docker` marker. The console script entry already existed.
- Checks: ruff format and check, pyright clean; 101 fast tests pass (a few seconds); the fast check also passes in a clean copy after `uv sync --locked`.
- README corrections after review: contig lengths are recommended, not required (a missing length warns); the Docker tests take about 80 s for nine tests.
- Review: a small diff (README, test_cli.py, cli.py `--version`, a pyproject comment); read against the ticket by the orchestrating session, not by three independent reviewers (weekly usage limit).
