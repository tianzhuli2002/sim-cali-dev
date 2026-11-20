from messages import info
import config_tools.arguments_utils as arguments_utils
from config_tools import config_audit
from config_tools import fit_paths
from config_tools.fit_model import config_output_dir, config_path
from config_tools.trex_model import build_model
from config_tools.model_artifact import write_model_artifact
import contextlib
import io
import logging
import os
from dataclasses import replace
import shlex
import subprocess
import sys
from pathlib import Path
from selection_catalogue import require_selection


def main():
    parser = arguments_utils.parser_arguments()
    parser.add_argument("--fit-plot", action="store_true", help="Prepare observations, fit, and plot using the configured target")
    parser.add_argument("--explain", action="store_true", help="Describe the resolved model and sources in plain language; reads no ROOT input")
    cli = parser.parse_args()
    if not cli.settings_file:
        parser.error("--settings is required")
    logging.basicConfig(level=logging.DEBUG if cli.verbose else logging.INFO, format="%(message)s")
    try:
        args = replace(arguments_utils.args_from_config(cli, parser), fit_plot=cli.fit_plot)
        profile = "ttbar" if args.calibration_profile == "ttbar_sl" else args.calibration_profile
        print(f"Fit: {args.fit_name}\nProfile: {profile}\nTarget: {args.fit_target}")
        print(f"Config: {fit_paths.resolve_generated_config(args)}")
        print(f"Output: {fit_paths.resolve_trex_output_dir(args)}")
        for topology, regime in (("ttbar", args.fit_model.ttbar_sl), ("zll", args.fit_model.zll)):
            if regime.enabled:
                print(f"{topology} model: {regime.nominal_source}")
        for role, source in args.sample_owners.items():
            print(f"{role}: {source}")
        if cli.explain:
            from config_tools.explain import explain_text
            print("")
            print(explain_text(args))
            return 0
        if args.dry_run:
            return 0
        refuse_existing_fit(args)
        generated = build_config(args)
        if args.fit_plot:
            _run_fit_plot(args, generated)
        return 0
    except (ValueError, FileNotFoundError, FileExistsError, RuntimeError, subprocess.CalledProcessError) as exc:
        if cli.verbose:
            raise
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


FIT_DIR = Path(__file__).resolve().parents[2]


def refuse_existing_fit(args):
    """Fail before writing anything into a TREx job that already holds a workspace or fit result.

    Regenerating the config and refitting in place would overwrite an accepted fit. A changed prescription, or a
    rerun, needs its own fit name/output_root.
    """
    output_dir = Path(fit_paths.resolve_trex_output_dir(args)).expanduser()
    tag = output_dir.name
    existing = [
        p
        for p in (
            output_dir / "Fits" / f"{tag}.root",
            output_dir / "Fits" / f"{tag}.txt",
            fit_paths.resolve_workspace_file(args),
        )
        if Path(p).exists()
    ]
    if existing:
        raise FileExistsError(
            "Refusing to regenerate the config or refit into an existing TREx job "
            f"({output_dir}); it already holds:\n  "
            + "\n  ".join(map(str, existing))
            + "\nGive the new or rerun fit its own output_root (a new fit identity). "
            "Post-fit plots of an existing fit: plotsf --settings ... [--fit-dir VIEW]."
        )


def _fit_plot_commands(args, generated_config=None):
    """Return the exact local workspace/fit and SF-plot commands."""

    config = Path(
        generated_config
        if generated_config is not None
        else fit_paths.resolve_generated_config(args)
    ).expanduser().resolve()
    settings = Path(args.settings_file).expanduser().resolve()

    return (
        (
            "TREx histogram, workspace and fit",
            [
                str(FIT_DIR / "trex-fit.sh"),
                str(config),
                "hwf",
            ],
        ),
        (
            "Scale-factor plots",
            [
                sys.executable,
                "-m",
                "plot_tools.all_in_one_scale_factor",
                "--settings",
                str(settings),
            ],
        ),
    )


def _print_command(label, command):
    print(f"[{label}] {shlex.join([str(item) for item in command])}", flush=True)


def _print_fit_plot_commands(args):
    """Print the fit-and-plot workflow without executing it."""

    for label, command in _fit_plot_commands(args):
        _print_command(label, command)


def _run_fit_plot(args, generated_config):
    """Run the configured TREx histogram/workspace/fit chain and SF plots."""

    if args.fit_target == "alt_mc":
        from workflow_tools.genconfig_alt import run_closure
        run_closure(args, generated_config, fit=True, plot=True)
        return
    generated_config = Path(generated_config).expanduser().resolve()
    if not generated_config.is_file():
        raise FileNotFoundError(
            "Generated TREx config is missing after config generation: "
            f"{generated_config}"
        )

    wrapper = FIT_DIR / "trex-fit.sh"
    if not wrapper.is_file():
        raise FileNotFoundError(f"Missing local TREx wrapper: {wrapper}")

    output_dir = Path(
        fit_paths.resolve_trex_output_dir(args)
    ).expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    commands = _fit_plot_commands(args, generated_config)
    for label, command in commands:
        _print_command(label, command)
        subprocess.run(
            [str(item) for item in command],
            check=True,
            # trex-fit.sh copies the matching runtime version and job schema
            # into its working directory; keep those runtime files inside the
            # unique settings-derived fit output, including concurrent runs.
            cwd=output_dir if label == "TREx histogram, workspace and fit" else FIT_DIR,
        )

        if label == "TREx histogram, workspace and fit":
            expected = {
                "histogram directory": output_dir / "Histograms",
                "workspace": fit_paths.resolve_workspace_file(args),
                "fit result": fit_paths.resolve_fit_result_file(args),
            }
            missing = [f"{name}: {path}" for name, path in expected.items() if not path.exists()]
            if missing:
                raise RuntimeError(
                    "TREx hwf completed but expected settings-derived products are missing:\n  "
                    + "\n  ".join(missing)
                )
            info("Validated TREx hwf products: " + ", ".join(map(str, expected.values())))

    info("Fit and scale-factor plotting completed")


def require_root_inputs(args):
    """List every missing fit-facing ROOT file before any histogram is read."""
    from config_tools.fit_model import resolve_source_path
    from config_tools.resolved_settings import _sample_files

    missing = {}
    for topology, regime in (("ttbar", args.fit_model.ttbar_sl), ("zll", args.fit_model.zll)):
        if not regime.enabled:
            continue
        for role, stems in _sample_files(args, topology, regime).items():
            for stem, paths in stems.items():
                if not paths["splitByPt_exists"]:
                    missing.setdefault(paths["splitByPt"], set()).add(role)
    for role, stem in args.sample_owners.items():
        if role in {"zll_yields", "zll_templates"}:
            path = resolve_source_path(args.split_dir, stem, args.isRun2).resolve()
            if not path.is_file():
                missing.setdefault(str(path), set()).add(role)
    if missing:
        listing = "\n  ".join(
            f"{path}  [{', '.join(sorted(roles))}]" for path, roles in sorted(missing.items())
        )
        hint = (
            "\nA *Shape_*Yield file is a derived hybrid: build it with "
            "Postprocess/assemble_run3_data_release.py, not by pointing at another release."
            if any("Shape_" in path for path in missing) else ""
        )
        raise FileNotFoundError(
            f"{len(missing)} required ROOT input(s) missing under {args.split_dir}:\n  {listing}{hint}"
        )


def build_config(args):
    """Build one resolved model and serialise it as a TREx configuration."""
    require_root_inputs(args)
    if getattr(args, "verbose", False):
        model = build_model(args)
    else:
        captured = io.StringIO()
        with contextlib.redirect_stdout(captured):
            model = build_model(args)
        logging.getLogger(__name__).debug(captured.getvalue())
    out_file_name = output_config(args, "")
    import uuid
    staged = Path(out_file_name).with_name("." + Path(out_file_name).name + "." + uuid.uuid4().hex)
    write_out_config(
        staged,
        model.job,
        model.fit,
        model.regions,
        model.samples,
        model.norm_factors,
    )
    # These checks protect the fit itself.  Development inventories and
    # migration reports are deliberately kept out of normal generation.
    try:
        config_audit.audit_config_file(staged)
        report = config_audit.audit_all_histogram_references(staged)
        os.replace(staged, out_file_name)
    finally:
        staged.unlink(missing_ok=True)
    if getattr(args, "d1c_migration", None) is not None:
        import csv
        rows = args.d1c_migration_audit
        path = Path(out_file_name).with_suffix(".d1c_migration.csv")
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(dict.fromkeys(key for row in rows for key in row)))
            writer.writeheader()
            writer.writerows(rows)
    if getattr(args, "bottom_subinterval", None) is not None:
        import json
        Path(out_file_name).with_suffix(".bottom_subinterval.json").write_text(
            json.dumps(args.runtime_cache["bottom_subinterval_record"], indent=1) + "\n")
    require_selection(args.ttbar_b_enh_sel, fit_approved=True)
    resolved_snapshot = write_model_artifact(args, model, out_file_name)
    systematic_count = sum(
        line.startswith("Systematic:")
        for line in Path(out_file_name).read_text().splitlines()
    )
    print(f"Model: {len(model.regions)} regions, {len(model.samples)} samples, "
          f"{len(model.norm_factors)} NormFactors, {systematic_count} systematics")
    print(f"Validation: model OK; {report['histograms']} histogram references OK")
    print(f"Wrote {out_file_name}\nWrote {resolved_snapshot}")
    return Path(out_file_name)


def write_out_config(
    out_file_name,
    job_block,
    fit_block,
    region_block_list,
    sample_block_list,
    normfa_block_list,
):
    """Write all resolved blocks through one deterministic file handle."""
    with open(out_file_name, "w") as out_file:
        write_block(out_file, job_block, "Job", leading_blank=False)
        write_block(out_file, fit_block, "Fit")
        for reg in region_block_list:
            write_block(out_file, reg, "Region")
        for samp in sample_block_list:
            write_block(out_file, samp, "Sample")
        for nf in normfa_block_list:
            write_block(out_file, nf, "NormFactor")


def write_block(out_file, block_dict, first_block_line, *, leading_blank=True):
    """write blocks into a trex-fitter config file"""

    if leading_blank:
        out_file.write("\n")
    for keys, values in block_dict.items():
        if isinstance(values, bool):
            values = "TRUE" if values else "FALSE"
        elif isinstance(values, str) and values in ("True", "False"):
            values = "TRUE" if values == "True" else "FALSE"
        if keys == first_block_line:
            line = f"{keys}: {values}\n"
        else:
            line = f"  {keys}: {values}\n"
        out_file.write(line)


def output_config(args, wp):
    """create trexfitter config output dir and generates its name"""
    out_dir = config_output_dir(args)
    if not os.path.exists(out_dir):
        os.makedirs(out_dir)
    return config_path(args, wp)


if __name__ == "__main__":
    raise SystemExit(main())
