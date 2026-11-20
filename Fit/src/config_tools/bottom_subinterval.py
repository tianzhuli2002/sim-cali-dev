"""Bottom sub-interval response inside PCBT 65-0.

The tight interval is split by the raw GN2v01 discriminant D_b in the W probes (GN2lt6 / GN2ge6 children of the
65 x 100-90 pair templates) and in Z (HIER3: RAW_HIGH is D_b >= 3.5), but bottom is calibrated only for the whole
interval.  This model component measures, per calibration pT bin p, the data/MC ratios

    RbZ_p : P(D_b < 3.5 | b, 65-0)        RbW_p : P(D_b < 6 | b, 65-0)

in the bottom-pure bLep 65-0 region of the W-antitag selection, which is replaced by three single-bin children
L (D_b < 3.5), M (3.5 <= D_b < 6), H (D_b >= 6), and applies them, yield conserving, to every tight bottom template
that is split by D_b:

    bLep children  L x RbZ,  M x [RbW (1 + L/M) - RbZ L/M],  H x [1 - (RbW - 1)(L + M)/H]
    Z HIER3 b      RAW_LOW_* x RbZ dZ,   RAW_HIGH x [1 - (RbZ dZ - 1) low/high]
    W 65 x 100-90  GN2lt6 x RbW dW,      GN2ge6 x [1 - (RbW dW - 1) lt/ge]      (per template pair, tight jet = b)

dZ_p and dW_p are the population-transfer factors (top b to Z b, bLep b to W-probe b).  The optional light m_lb tilt
Tmlb_<lt|ge>_p is a linear, yield-conserving tilt over the four m_lb bins of the light-labelled bLep 100-90 templates.

In a ttbar-only fit there is no Z term: RbZ_p is then only the D_b < 3.5 fraction of the bLep bottom children, and RbW_p
still carries the bLep bottom D_b response to the W probes.  A Z-only fit has no bLep children to measure RbZ_p in,
so the component is not defined there.

The 60 tagged scale factors are not touched: every factor here moves yield between sub-divisions of one tagged
interval, or between m_lb bins of one untagged template.

The children are read from `<stem>_blepDb.root` next to each fit input (Postprocess/blep_db_children.py).
The yield ratios used in the expressions are written next to the config as `<config>.bottom_subinterval.json`.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
import fnmatch
import math
import re

from .fit_settings import ParameterSetting

CHILDREN = ("L", "M", "H")
CHILD_FILE_SUFFIX = "_blepDb"
# The A90 population (both W jets fail WP90) has two exact spellings: the A90 cell of the A90/X90 partition
# (regions *_WMax2_lt_WP90, ROOT region ..._B_WMax2_lt_WP90) and the single selection blep_selection = WAnti90 without
# complement (no region suffix, ROOT region ..._B_WAnti90, bin-for-bin the same histograms).  The D_b children are
# published once, under the partition spelling.
A90_PARTITION_ROOT = "Electron_basic_final_HyPER_B_WMax2_lt_WP90"
A90_SELECTION_ROOT = "Electron_basic_final_HyPER_B_WAnti90"
BLEP_REGION = re.compile(r"^B_ENHANCED_PASSPCBT65_(\d+_\d+)(?:_WMax2_lt_WP90)?$")
BLEP_HISTOGRAM = re.compile(
    r"^pTSplits/(Electron_basic_final_HyPER_B_(?:WMax2_lt_WP90|WAnti90)_passPCBTWP65)(_[bcl])?/"
    r"jet_bLep_SV_mass_pt(\d+to\d+)_\1(?:_[bcl])?$"
)
Z_SAMPLE = "Zll_b_jets_pass_pcbt65_HIER3_{child}_{pt}"
Z_CHILDREN = ("RAW_HIGH", "RAW_LOW_C_HIGH", "RAW_LOW_C_LOW")
W_SAMPLE = re.compile(r"^clenh_PCBT(65|100)_PCBT(65|100)_GN2(ge|lt)6_([lcb])([lcb])_(\d+)_(\d+)$")
W_PT = {"2040": "20_40", "4060": "40_60", "60140": "60_140", "140400": "140_400"}
MLB_REGION = re.compile(r"^B_ENHANCED_SPLIT_PCBT100_mLB_(\w+?)_(\d+_\d+)(?:_WMax2_(lt|ge)_WP90)?$")
EXPRESSION_RANGE = {"Nominal": 1.0, "Min": 0.0, "Max": 1000.0}


@dataclass(frozen=True)
class BottomSubintervalSettings:
    z_transfer: ParameterSetting | None     # None: ttbar-only fit, no Z HIER3 templates
    w_transfer: ParameterSetting
    light_mlb_tilt: bool


def parse(reader, target, has_ttbar, has_zll):
    """Read [bottom_subinterval]; None when the section is absent."""
    section = "bottom_subinterval"
    if not reader.config.has_section(section):
        return None
    if not has_ttbar:
        raise ValueError(f"[{section}] needs the ttbar bLep D_b children, which measure RbZ and RbW; "
                         "it is not defined for a Z-only fit")
    if reader.choice(section, "response", {"float"}) != "float":
        raise ValueError("unreachable")
    if not has_zll and reader.has(section, "z_transfer"):
        raise ValueError(f"[{section}].z_transfer is irrelevant without the Z regions")
    transfers = {}
    for key in ("z_transfer", "w_transfer") if has_zll else ("w_transfer",):
        setting = reader.policy(section, key, target)
        if setting.mode not in ("float", "gaussian") and not (setting.mode == "fixed" and setting.fixed_value == 1.0):
            raise ValueError(f"[{section}].{key}: use float, fixed or gaussian:<percent>%")
        transfers[key] = setting
    tilt = reader.choice(section, "blep_light_mlb_tilt", {"float", "none"})
    return BottomSubintervalSettings(transfers.get("z_transfer"), transfers["w_transfer"], tilt == "float")


class _Yields:
    """Template integrals over the fitted range of a sample's region, summed over its HistoFiles."""

    def __init__(self, histo_path, regions):
        import ROOT

        self._root = ROOT
        self._path = histo_path
        self._files = {}
        self._range = {}
        for region in regions:
            edges = [float(x) for x in str(region["Binning"]).split(",")]
            self._range[region["Region"]] = (edges[0], edges[-1])

    def _file(self, stem):
        if stem not in self._files:
            handle = self._root.TFile.Open(f"{self._path}/{stem}.root")
            if not handle or handle.IsZombie():
                raise FileNotFoundError(f"{self._path}/{stem}.root")
            self._files[stem] = handle
        return self._files[stem]

    def __call__(self, sample):
        low, high = self._range[sample["Regions"]]
        total = 0.0
        for stem in (s.strip() for s in sample["HistoFiles"].split(",")):
            histogram = self._file(stem).Get(sample["HistoNames"])
            if not histogram:
                raise KeyError(f"{stem}.root:{sample['HistoNames']} (sample {sample['Sample']})")
            axis = histogram.GetXaxis()
            first, last = axis.FindFixBin(low + 1e-9 * (high - low)), axis.FindFixBin(high - 1e-9 * (high - low))
            value = histogram.Integral(first, last)
            if not math.isfinite(value):
                raise ValueError(f"non-finite yield in {stem}.root:{sample['HistoNames']}")
            total += value
        return total

    def close(self):
        for handle in self._files.values():
            handle.Close()


def _factor(name, samples, *, expression=None, setting=None, low=0.3, high=3.0):
    if not samples:
        raise ValueError(f"{name}: no samples")
    block = {"NormFactor": name}
    if expression is not None:
        block.update(EXPRESSION_RANGE)
        block["Expression"] = expression
    else:
        block.update({"Nominal": 1.0, "Min": low, "Max": high})
    block["Samples"] = ", ".join(samples)
    if setting is not None and setting.mode == "gaussian":
        block["Tau"] = f"{setting.tau:.10g}"
    return block


def _is_fixed_source(name):
    return name.startswith("fixed_ppdl__")


def _flavour(name):
    stripped = name.replace("fixed_ppdl__", "").replace("blepBackground_", "")
    for prefix, flavour in (("b_jets_", "b"), ("c_jets_", "c"), ("light_jets_", "l")):
        if stripped.startswith(prefix):
            return flavour
    return None


SPLIT_SAMPLE = re.compile(r"^(.*)__(Db[LMH])$")
DB_CHILD_HISTOGRAM = re.compile(r"^pTSplits/(\w+?)_Db[LMH](_[bcl])?/jet_bLep_Db_pt(\w+?)_\1_Db[LMH](?:_[bcl])?$")


def parent_blocks(blocks):
    """Generated Sample blocks with the bLep D_b children folded back into their parent template.

    For consumers that need the physical template of an exclusive PCBT bin (efficiency coefficients of the plotting and
    truth tools), not the fitted sub-division. The parent histogram is read from the fit input itself
    (`<stem>.root`), which the children reproduce exactly.
    """
    out, done = [], set()
    for block in blocks:
        match = SPLIT_SAMPLE.match(str(block.get("Sample", "")))
        if not match:
            out.append(block)
            continue
        if match[1] in done:
            continue
        done.add(match[1])
        histogram = str(block["HistoNames"])
        db = DB_CHILD_HISTOGRAM.match(histogram)
        if not db:
            raise ValueError(f"split sample {block['Sample']} with an unexpected histogram {histogram}")
        directory = db[1] + (db[2] or "")
        parent_histogram, suffix = f"pTSplits/{directory}/jet_bLep_SV_mass_pt{db[3]}_{directory}", CHILD_FILE_SUFFIX
        region = str(block["Regions"]).rsplit("__Db", 1)[0]
        stems = [s.strip() for s in str(block["HistoFiles"]).split(",")]
        if not all(s.endswith(suffix) for s in stems):
            raise ValueError(f"split sample {block['Sample']} does not read {suffix} files: {stems}")
        out.append({**block, "Sample": match[1], "Regions": region, "HistoNames": parent_histogram,
                    "HistoFiles": ", ".join(s[:-len(suffix)] for s in stems)})
    return out


def _reattach(norm_factors, old_names, sample_children, region_children):
    """NormFactors follow split samples (old name -> child names) and split regions."""
    factors = []
    for factor in norm_factors:
        patterns = [p.strip() for p in factor.get("Samples", "").split(",") if p.strip()]
        attached = [n for n in old_names if any(fnmatch.fnmatchcase(n, p) for p in patterns)]
        if not any(n in sample_children for n in attached) and not any(
            r.strip() in region_children for r in factor.get("Regions", "").split(",")
        ):
            factors.append(factor)
            continue
        updated = {**factor, "Samples": ", ".join(c for n in attached for c in sample_children.get(n, [n]))}
        if "Regions" in factor:
            updated["Regions"] = ", ".join(
                c for r in factor["Regions"].split(",") for c in region_children.get(r.strip(), [r.strip()])
            )
        factors.append(updated)
    return factors


def _split_blep(model):
    """Replace every bLep 65-0 W-antitag region and its samples by the three D_b children."""
    region_children, sample_children = {}, {}
    regions, samples = [], []
    for region in model.regions:
        match = BLEP_REGION.match(region["Region"])
        if not match:
            regions.append(region)
            continue
        names = [f"{region['Region']}__Db{child}" for child in CHILDREN]
        region_children[region["Region"]] = names
        for child, name in zip(CHILDREN, names):
            regions.append({
                **region, "Region": name, "Binning": "0,1",
                "Label": f"{region['Label']}, D_b child {child}", "VariableTitle": f"GN2v01 D_b child {child}",
            })
    if not region_children:
        raise ValueError("[bottom_subinterval] needs the bLep 65-0 W-antitag regions (blep_selection = WAnti90)")
    for sample in model.samples:
        if sample["Regions"] not in region_children:
            samples.append(sample)
            continue
        match = BLEP_HISTOGRAM.match(sample["HistoNames"])
        if not match:
            raise ValueError(f"unexpected bLep 65-0 histogram for {sample['Sample']}: {sample['HistoNames']}")
        base, flavour, pt = match[1].replace(A90_SELECTION_ROOT, A90_PARTITION_ROOT), match[2] or "", match[3]
        stems = ", ".join(s.strip() + CHILD_FILE_SUFFIX for s in sample["HistoFiles"].split(","))
        names = []
        for child, region in zip(CHILDREN, region_children[sample["Regions"]]):
            directory = f"{base}_Db{child}{flavour}"
            name = f"{sample['Sample']}__Db{child}"
            names.append(name)
            samples.append({
                **sample, "Sample": name, "Regions": region, "HistoFiles": stems,
                "HistoNames": f"pTSplits/{directory}/jet_bLep_Db_pt{pt}_{directory}",
            })
        sample_children[sample["Sample"]] = names
    factors = _reattach(model.norm_factors, [s["Sample"] for s in model.samples], sample_children, region_children)
    return replace(model, regions=regions, samples=samples, norm_factors=factors), region_children


def _blep_factors(model, yields, region_children):
    factors, record = [], {}
    for parent, children in region_children.items():
        pt = BLEP_REGION.match(parent)[1]
        bottom = {child: [] for child in CHILDREN}
        for sample in model.samples:
            if sample["Regions"] in children and sample["Type"] != "DATA" and _flavour(sample["Sample"]) == "b" \
                    and not _is_fixed_source(sample["Sample"]):
                bottom[CHILDREN[children.index(sample["Regions"])]].append(sample)
        total = {child: sum(yields(s) for s in bottom[child]) for child in CHILDREN}
        if min(total.values()) <= 0:
            raise ValueError(f"empty bLep bottom D_b child at {pt}: {total}")
        l_over_m = total["L"] / total["M"]
        lm_over_h = (total["L"] + total["M"]) / total["H"]
        names = {child: [s["Sample"] for s in bottom[child]] for child in CHILDREN}
        factors.append((pt, "L", names["L"]))
        factors.append(_factor(
            f"bsub_blepM_{pt}", names["M"],
            expression=f"RbW_{pt}*(1+{l_over_m:.15g})-RbZ_{pt}*({l_over_m:.15g}):RbW_{pt},RbZ_{pt}"))
        factors.append(_factor(
            f"bsub_blepH_{pt}", names["H"], expression=f"1-(RbW_{pt}-1)*({lm_over_h:.15g}):RbW_{pt}"))
        record[pt] = {"bottom_yields": total, "L_over_M": l_over_m, "LM_over_H": lm_over_h}
    return factors, record


def _z_factors(model, yields, settings, pts):
    by_name = {s["Sample"]: s for s in model.samples}
    factors, low_samples, record = [], {}, {}
    for pt in pts:
        samples = {child: by_name.get(Z_SAMPLE.format(child=child, pt=pt)) for child in Z_CHILDREN}
        if any(s is None for s in samples.values()):
            raise ValueError(f"[bottom_subinterval] needs the Z HIER3 bottom templates at {pt} ([zll].hier3 = true)")
        high = yields(samples["RAW_HIGH"])
        low = yields(samples["RAW_LOW_C_HIGH"]) + yields(samples["RAW_LOW_C_LOW"])
        if high <= 0 or low <= 0:
            raise ValueError(f"empty Z HIER3 bottom child at {pt}: low {low}, high {high}")
        low_samples[pt] = [samples[c]["Sample"] for c in ("RAW_LOW_C_HIGH", "RAW_LOW_C_LOW")]
        transfer = "" if settings.z_transfer.mode == "fixed" else f"*dZ_{pt}"
        deps = f"RbZ_{pt}" + ("" if not transfer else f",dZ_{pt}")
        if transfer:
            factors.append(_factor(f"dZ_{pt}", low_samples[pt], setting=settings.z_transfer, low=0.5, high=1.5))
        factors.append(_factor(
            f"bsub_zhigh_{pt}", [samples["RAW_HIGH"]["Sample"]],
            expression=f"1-(RbZ_{pt}{transfer}-1)*({low / high:.15g}):{deps}"))
        record[pt] = {"low": low, "high": high, "low_over_high": low / high}
    return factors, low_samples, record


def _w_factors(model, yields, settings, pts):
    """W 65 x 100-90 template pairs whose tight jet is bottom: GN2lt6 x RbW dW, GN2ge6 compensates."""
    cells = {}
    for sample in model.samples:
        match = W_SAMPLE.match(sample["Sample"])
        if not match or sample["Type"] == "DATA" or _is_fixed_source(sample["Sample"]):
            continue
        k1, k2, child, f1, f2, p1, p2 = match.groups()
        if {k1, k2} != {"65", "100"}:
            continue
        flavour, pt = (f1, W_PT[p1]) if k1 == "65" else (f2, W_PT[p2])
        if flavour == "b":
            cells.setdefault((k1, k2, f1, f2, p1, p2, pt), {})[child] = sample
    if not cells:
        raise ValueError("[bottom_subinterval] needs the raw-GN2 W children (wprobe_raw_gn2_parents = 65x100, 100x65)")
    lt_samples = {pt: [] for pt in pts}
    factors, record = [], []
    for index, (key, pair) in enumerate(sorted(cells.items())):
        if set(pair) != {"lt", "ge"}:
            raise ValueError(f"W template pair without both raw-GN2 children: {key}")
        lt, ge = yields(pair["lt"]), yields(pair["ge"])
        pt = key[6]
        if lt <= 0 or ge <= 0:
            # Nothing to move, or nothing to compensate with: the pair keeps its MC split.
            record.append({"lt": pair["lt"]["Sample"], "ge": pair["ge"]["Sample"], "lt_yield": lt, "ge_yield": ge,
                           "pt": pt, "response": False})
            continue
        lt_samples[pt].append(pair["lt"]["Sample"])
        transfer = "" if settings.w_transfer.mode == "fixed" else f"*dW_{pt}"
        deps = f"RbW_{pt}" + ("" if not transfer else f",dW_{pt}")
        factors.append(_factor(
            f"bsub_wge_{index}", [pair["ge"]["Sample"]],
            expression=f"1-(RbW_{pt}{transfer}-1)*({lt / ge:.15g}):{deps}"))
        record.append({"lt": pair["lt"]["Sample"], "ge": pair["ge"]["Sample"], "lt_yield": lt, "ge_yield": ge,
                       "pt": pt, "response": True})
    for pt in pts:
        if not lt_samples[pt]:
            raise ValueError(f"no W template pair with a tight bottom jet at {pt}")
        if settings.w_transfer.mode != "fixed":
            factors.append(_factor(f"dW_{pt}", lt_samples[pt], setting=settings.w_transfer, low=0.5, high=1.5))
    return factors, lt_samples, record


def _tilt_factors(model, yields):
    """Linear, yield-conserving m_lb tilt of the light-labelled bLep 100-90 templates."""
    order = {}
    for region in model.regions:
        match = MLB_REGION.match(region["Region"])
        if match:
            # without the complement the only category is A90, the "lt" of the partition: same parameter name
            order.setdefault((match[3] or "lt", match[2]), []).append(region["Region"])
    if not order:
        raise ValueError("blep_light_mlb_tilt needs the bLep 100-90 m_lb regions (blep_mlb_bins)")
    factors, record = [], {}
    for (category, pt), regions in sorted(order.items()):
        regions.sort(key=lambda name: float(MLB_REGION.match(name)[1].split("_")[0]))
        light = [[s for s in model.samples if s["Regions"] == region and s["Type"] != "DATA"
                  and _flavour(s["Sample"]) == "l" and not _is_fixed_source(s["Sample"])] for region in regions]
        weight = [sum(yields(s) for s in samples) for samples in light]
        if len(regions) < 2 or min(weight) <= 0:
            raise ValueError(f"light m_lb templates at {category} {pt}: {weight}")
        mean = sum(i * w for i, w in enumerate(weight)) / sum(weight)
        lever = [i - mean for i in range(len(regions))]
        name = f"Tmlb_{category}_{pt}"
        factors.append(_factor(name, [s["Sample"] for s in light[0]], low=0.5, high=1.5))
        for i in range(1, len(regions)):
            factors.append(_factor(
                f"bsub_tilt_{category}_{i}_{pt}", [s["Sample"] for s in light[i]],
                expression=f"1+({name}-1)*({lever[i] / lever[0]:.15g}):{name}"))
        record[f"{category}_{pt}"] = {"regions": regions, "light_yields": weight, "lever": lever}
    return factors, record


def apply(settings, model):
    """Return the model with the bottom sub-interval response; a no-op without [bottom_subinterval]."""
    component = getattr(settings, "bottom_subinterval", None)
    if component is None:
        return model
    model, region_children = _split_blep(model)
    pts = [BLEP_REGION.match(parent)[1] for parent in region_children]
    yields = _Yields(model.job["HistoPath"], model.regions)
    try:
        blep, blep_record = _blep_factors(model, yields, region_children)
        if component.z_transfer is not None:
            z_factors, z_low, z_record = _z_factors(model, yields, component, pts)
        else:
            z_factors, z_low, z_record = [], {pt: [] for pt in pts}, {}
        w_factors, w_lt, w_record = _w_factors(model, yields, component, pts)
        tilt, tilt_record = _tilt_factors(model, yields) if component.light_mlb_tilt else ([], {})
    finally:
        yields.close()
    factors = []
    for entry in blep:
        if isinstance(entry, tuple):
            pt, _, low_children = entry
            factors.append(_factor(f"RbZ_{pt}", low_children + z_low[pt]))
            factors.append(_factor(f"RbW_{pt}", w_lt[pt]))
        else:
            factors.append(entry)
    factors += z_factors + w_factors + tilt
    names = [f["NormFactor"] for f in list(model.norm_factors) + factors]
    if len(names) != len(set(names)):
        raise ValueError("bottom sub-interval factor names collide with existing NormFactors")
    record = {"blep": blep_record, "zll": z_record, "wprobe_pairs": w_record, "light_mlb_tilt": tilt_record}
    settings.runtime_cache["bottom_subinterval_record"] = record
    return replace(model, norm_factors=list(model.norm_factors) + factors)
