"""Unified ttbar electron b-enhanced raw-score and WP-reference study."""
from __future__ import annotations

from pathlib import Path

from b_enh_selections import BEnhSelection
from diagnostics.b_enh_metrics import run as run_raw_score_study
from diagnostics.wp_antitag_equivalence import (
    validate_equivalence_table,
    validate_rank_raw_equivalence,
)


def run(
    *,
    sources: dict[str, Path],
    sample_names: dict[str, str],
    pt_edges: tuple[float, ...],
    scans: dict,
    backgrounds: tuple[Path, ...],
    selections: dict[str, BEnhSelection],
    output: Path,
    formats: tuple[str, ...],
    tables_only: bool = False,
    plots_only: bool = False,
) -> dict:
    output.mkdir(parents=True, exist_ok=True)
    if plots_only:
        from diagnostics.render_b_enhanced import render_core_plots

        return render_core_plots(output, formats)

    raw_report = run_raw_score_study(
        sources=sources,
        sample_names=sample_names,
        pt_edges=pt_edges,
        scans=scans,
        backgrounds=backgrounds,
        selections=selections,
        output=output,
    )
    equivalence_sources = {
        "nominal": sources["nominal"],
        "alternative": sources["alternative"],
    }
    equivalence_table = output / "tables" / "wp_equivalence.csv"
    try:
        equivalence = validate_equivalence_table(
            equivalence_table,
            expected_sources=equivalence_sources,
            pt_edges=pt_edges,
        )
        equivalence["reused"] = True
    except RuntimeError:
        equivalence = validate_rank_raw_equivalence(
            equivalence_sources,
            pt_edges,
            output_table=equivalence_table,
        )
        equivalence["reused"] = False
    plots = None
    if not tables_only:
        from diagnostics.render_b_enhanced import render_core_plots

        plots = render_core_plots(output, formats)
    return {
        "raw_score_study": raw_report,
        "wp_raw_equivalence": equivalence,
        "plots": plots,
        "output": str(output),
    }
