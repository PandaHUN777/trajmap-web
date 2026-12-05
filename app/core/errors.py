class TrajMapError(Exception):
    """Expected error the user can read (bad input, bounds, dimensions).
    Distinct from an unexpected exception, which means a bug in the code."""
