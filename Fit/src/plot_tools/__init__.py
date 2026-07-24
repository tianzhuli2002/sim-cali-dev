__all__ = ["main"]


def main(*args, **kwargs):
    """Lazy plotsf entry point; package imports remain ROOT/Matplotlib-free."""
    from .all_in_one_scale_factor import main as _main

    return _main(*args, **kwargs)
