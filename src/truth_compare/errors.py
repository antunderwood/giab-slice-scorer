class HappyError(Exception):
    """Expected failure (bad input, missing Docker, unreadable hap.py output); the CLI reports it in one line."""
