__all__ = ["main"]


def main(*args, **kwargs):
    """Lazy CLI entry point.

    Importing config_tools should not import the full generator stack because
    lightweight helpers/tests do not need ROOT-backed efficiency utilities.
    """
    from .generate_config import main as _main

    return _main(*args, **kwargs)
