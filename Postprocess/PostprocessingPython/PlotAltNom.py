from __future__ import annotations

try:
    from .plot_alt_nom import main, plot_series_for_mode, translate_compat_args
except ImportError:
    from plot_alt_nom import main, plot_series_for_mode, translate_compat_args  # type: ignore


if __name__ == "__main__":
    main()
