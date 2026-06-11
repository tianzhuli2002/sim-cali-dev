from __future__ import annotations

try:
    from .plot_flavour_yields_by_pt_and_variable import (
        build_hist_path,
        main,
        plot_flavour_yields_by_pt,
        project_pt_in_abs_eta_bin,
    )
except ImportError:
    from plot_flavour_yields_by_pt_and_variable import (  # type: ignore
        build_hist_path,
        main,
        plot_flavour_yields_by_pt,
        project_pt_in_abs_eta_bin,
    )


plot_leading_jet_pt = plot_flavour_yields_by_pt


if __name__ == "__main__":
    main()
