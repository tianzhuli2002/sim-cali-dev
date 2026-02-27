import argparse
import re


def _iter_root_objects(tdir, prefix=""):
    """Yield (full_path, obj) pairs for objects under a TDirectory."""
    keys = tdir.GetListOfKeys()
    if not keys:
        return

    for key in keys:
        name = key.GetName()
        obj = tdir.Get(name)
        full_path = f"{prefix}{name}" if prefix else name

        # Directory recursion
        if hasattr(obj, "GetListOfKeys") and callable(getattr(obj, "GetListOfKeys")):
            yield from _iter_root_objects(obj, prefix=f"{full_path}/")
        else:
            yield full_path, obj


def _ensure_outdir(outfile, dir_path):
    """Create/get nested directories in outfile and return the final TDirectory."""
    if not dir_path:
        return outfile

    cur = outfile
    for part in dir_path.split("/"):
        if not part:
            continue
        nxt = cur.GetDirectory(part)
        if not nxt:
            nxt = cur.mkdir(part)
        cur = nxt
    return cur


def _is_hist1(obj):
    # Avoid importing ROOT at module import time.
    import ROOT

    return isinstance(obj, ROOT.TH1)


def _fluctuate_hist(hist, rng, mode):
    """Return a detached clone with Poisson, Asimov, or MC-stat bin contents."""
    import numpy as np

    hnew = hist.Clone()
    hnew.SetDirectory(0)

    # Global bin numbering includes under/overflow for TH1/TH2/TH3.
    n_cells = int(hist.GetNcells())
    for i in range(n_cells):
        mu = float(hist.GetBinContent(i))
        if mu < 0:
            mu = 0.0

        if mode == "poisson":
            k = int(rng.poisson(mu))
            hnew.SetBinContent(i, float(k))
            hnew.SetBinError(i, float(np.sqrt(k)))
        elif mode == "asimov":
            hnew.SetBinContent(i, mu)
            hnew.SetBinError(i, float(np.sqrt(mu)))
        elif mode == "mcstat":
            hnew.SetBinContent(i, mu)
            hnew.SetBinError(i, float(hist.GetBinError(i)))
        else:
            raise ValueError(f"Unknown mode: {mode}")

    return hnew


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Create pseudo-data ROOT histograms from an input ROOT file by "
            "Poisson-fluctuating TH1 bin contents (useful for MC-as-data closure tests)."
        )
    )
    parser.add_argument("--input", required=True, help="Input ROOT file (alt MC)")
    parser.add_argument("--output", required=True, help="Output ROOT file (pseudo-data)")
    parser.add_argument(
        "--mode",
        choices=("poisson", "asimov", "mcstat"),
        default="poisson",
        help=(
            "Pseudo-data mode: Poisson toy, Asimov (no fluctuations), or mcstat "
            "(no fluctuations, keep MC bin errors)"
        ),
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=1,
        help="Random seed (only used for --mode poisson)",
    )
    parser.add_argument(
        "--hist-regex",
        default=r"^pTSplits/Zll_basic_final_",
        help=(
            "Only fluctuate histograms whose full path matches this regex. "
            "Others are copied unchanged. Default targets Zll_basic_final under pTSplits."
        ),
    )
    args = parser.parse_args()

    try:
        import ROOT
    except Exception as exc:  # pragma: no cover
        raise SystemExit(
            "PyROOT is required to run this tool (import ROOT failed). "
            "Make sure your ROOT environment is set up."
        ) from exc

    import numpy as np

    ROOT.gROOT.SetBatch(True)

    in_file = ROOT.TFile.Open(args.input, "READ")
    if not in_file or in_file.IsZombie():
        raise SystemExit(f"Could not open input ROOT file: {args.input}")

    out_file = ROOT.TFile.Open(args.output, "RECREATE")
    if not out_file or out_file.IsZombie():
        raise SystemExit(f"Could not create output ROOT file: {args.output}")

    path_re = re.compile(args.hist_regex)
    rng = np.random.default_rng(args.seed)

    n_fluct = 0
    n_copy = 0

    for full_path, obj in _iter_root_objects(in_file):
        # Skip things that can't/shouldn't be written.
        if obj is None:
            continue

        dir_path, _, obj_name = full_path.rpartition("/")
        out_dir = _ensure_outdir(out_file, dir_path)
        out_dir.cd()

        if _is_hist1(obj) and path_re.search(full_path):
            hnew = _fluctuate_hist(obj, rng, args.mode)
            hnew.SetName(obj_name)
            hnew.Write(obj_name)
            n_fluct += 1
        else:
            # Copy unchanged (best-effort): clone if possible, else write directly.
            try:
                cloned = obj.Clone()
                cloned.SetDirectory(0) if hasattr(cloned, "SetDirectory") else None
                cloned.Write(obj_name)
            except Exception:
                obj.Write(obj_name)
            n_copy += 1

    out_file.Close()
    in_file.Close()

    print(f"Wrote pseudo-data file: {args.output}")
    print(f"Fluctuated histograms: {n_fluct}")
    print(f"Copied objects: {n_copy}")


if __name__ == "__main__":
    main()
