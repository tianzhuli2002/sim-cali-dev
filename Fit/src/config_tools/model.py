"""The fitted regions and samples, built once from the settings.

Every MC sample carries the physical identity of its probe jets (`Probe`: response population, truth flavour, pT
bin and exclusive PCBT interval). Scale factors, AntiSFs, normalisations, conditional responses, efficiencies and
truth references are all derived from these identities; nothing is recovered later from generated names.

The region, sample and histogram names are the established TREx and Postprocess naming contract.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from selection_catalogue import BASE_ROOT_REGION, require_selection

from .settings import TAGGED, UNTAGGED, INTERVAL_LABEL, RECO, Settings

PCBT = (*TAGGED, UNTAGGED)                       # FastFrames histogram order 90, 85, 77, 70, 65, 100
# cc: double charm; p: light label with a prompt soft muon (both W+c only)
FLAVOUR_NAME = {"b": "b", "c": "c", "l": "light", "cc": "cc", "p": "prompt"}
FLAVOUR_STYLE = {"b": 41, "c": 38, "l": 50, "cc": 30, "p": 46}
TAU_STYLE = 6                                   # ROOT colour of the tau parts
W_PAIRS = ("bb", "cc", "cb", "bc", "lb", "bl", "ll", "lc", "cl")
W_PURITY_PAIRS = ("ll", "lc", "cl")          # split into correct and wrong pairs with [response.wpair_purity]
W_PAIR_STYLE = {"bb": (41, None), "cc": (38, None), "cb": (30, "bc+cb"), "bc": (30, "bc+cb"), "lb": (29, "bl+lb"),
                "bl": (29, "bl+lb"), "ll": (45, None), "lc": (40, "lc+cl"), "cl": (39, "lc+cl")}
BLEP_DB_CHILDREN = ("L", "M", "H")              # raw D_b < 3.5, 3.5-6, >= 6 inside 65-0
BLEP_DB_ROOT = f"Electron_basic_final_{RECO}_B_WMax2_lt_WP90"   # the D_b children are published for A90 only
WPROBE_DB_CHILDREN = ("lt", "ge")               # raw D_b of the 65-0 jet below / above 6
ZLL_CVSLIGHT_CHILDREN = ("low", "high")          # CvsLight below / above 0.90
ZLL_DB_CHILDREN = ("RAW_HIGH", "RAW_LOW_C_HIGH", "RAW_LOW_C_LOW")   # D_b >= 3.5; D_b < 3.5 x CvsLight high / low
WC_SIGNS = ("OS", "SS")                          # lepton x soft-muon charge of the W+c probe
WC_LEPTONS = {"electron": "el", "muon": "mu"}    # lepton channel -> token of directories, samples and NFs
WC_ZONES = ("SR", "CR")                          # no other tagged jet / bottom control region
WC_COMPONENTS = ("b", "c", "cc", "l", "p")       # templates of one W+c region, in the order of the samples


def wc_population(sign, lepton, zone, component):
    """Efficiency population of W+c probes: per sign, lepton and region; single charm, b and light share the name (their
    flavour distinguishes them), double charm (_cc) and prompt muons (_p) have their own."""
    suffix = {"cc": "_cc", "p": "_p"}.get(component, "")
    return f"wc_{sign}_{WC_LEPTONS[lepton]}_{zone}{suffix}"


WC_POPULATIONS = tuple(dict.fromkeys(wc_population(sign, lepton, zone, component) for sign in WC_SIGNS
                                     for lepton in WC_LEPTONS for zone in WC_ZONES for component in WC_COMPONENTS))


def wc_component(sample):
    """b, c, cc, l or p of one W+c template."""
    suffix = sample.probes[0].population.rsplit("_", 1)[1]
    return suffix if suffix in ("cc", "p") else sample.probes[0].flavour


@dataclass(frozen=True)
class Probe:
    population: str                 # blep | w1 | w2 | zll | dilepton | one of WC_POPULATIONS: response population of its MC efficiencies
    flavour: str                    # b | c | l
    pt: tuple[int, int]
    pcbt: str                       # 90, 85, 77, 70, 65 (tagged) or 100 (100-90)
    tau: bool = False               # a hadronic tau (flavour l): no SF, no AntiSF, not in light efficiencies


@dataclass(frozen=True)
class Region:
    name: str
    label: str
    variable: str
    binning: tuple
    family: str                     # blep | wprobe | zll | dilepton | wc
    pt: tuple                       # (lo, hi), or ((W1 lo, hi), (W2 lo, hi))
    pcbt: tuple[str, ...]           # (interval,) or (W1, W2)
    child: str | None = None        # subdivision inside the PCBT parent (D_b, m_lb or CvsLight child)
    log_scale: bool = False
    lepton: str = "muon"            # W pairs and W+c: lepton channel, with its own rates
    sign: str | None = None         # W+c: lepton x soft-muon charge, OS or SS
    zone: str | None = None         # W+c: SR (no other tagged jet) or CR (bottom control region)


@dataclass(frozen=True)
class Sample:
    name: str
    region: Region
    files: tuple[str, ...]          # run-tagged ROOT stems in the split directory
    histograms: tuple[str, ...]     # summed by TREx
    title: str
    probes: tuple[Probe, ...] = ()  # empty for data
    signal: bool = False
    colour: int | None = None
    group: str | None = None
    pairing: str | None = None      # W probes, ll/lc/cl with purity: correct (both daughters of one W) or wrong
    tau_child: str = ""             # with [response.tau], templates with a light leg: _tau0 (real), _tau, _tau1, ...

    @property
    def is_data(self) -> bool:
        return not self.probes

    @property
    def flavours(self) -> str:
        return "".join(probe.flavour for probe in self.probes)


@dataclass(frozen=True)
class Model:
    regions: tuple[Region, ...]
    samples: tuple[Sample, ...]

    def mc(self, family=None):
        return [s for s in self.samples if not s.is_data and (family is None or s.region.family == family)]


def _edges(values) -> str:
    return ",".join("inf" if v == math.inf else str(v) for v in values)


def _pt(pt) -> str:
    return f"{pt[0]}_{pt[1]}"


def _compact(pt) -> str:
    return f"{pt[0]}{pt[1]}"


def child_path(path, suffix):
    """The route of one component of a stored template: the suffix goes before the directory suffix of the name."""
    directory = path.split("/")[1]
    if not path.endswith("_" + directory):
        raise ValueError(f"{path}: the histogram name does not end with its directory")
    return f"{path[:-len(directory) - 1]}{suffix}_{directory}"


def _sources(settings: Settings, topology: str):
    sources = {"ttbar": settings.ttbar, "zll": settings.zll, "dilepton": settings.dilepton,
               "wc": settings.wc}[topology]
    return (tuple(map(settings.stem, sources.prediction)),
            tuple(map(settings.stem, sources.observed)))


# --- bLep: electron channel, the HyPER leptonic b candidate is the probe ------------------------------------------


def _add_flavours(regions, samples, region, histograms, title, data_title, mc_files, data_files,
                  signal_flavour, observed_flavours, flavours=("b", "c", "l"), tau=False):
    """One bLep, Z, dilepton or W+c region with its flavour templates and its data.

    `histograms` are path templates in which {f} is the flavour suffix (`_b`, `_c`, `_l`, `_cc`, `_p`, empty for data);
    `title` has {name} for the flavour name. The `cc` (double charm) and `p` (prompt soft muon in a light jet)
    templates of W+c hold probes of flavour c and l in populations of their own.
    """
    regions.append(region)
    for flavour in flavours:
        true_flavour = {"cc": "c", "p": "l"}.get(flavour, flavour)
        population = (wc_population(region.sign, region.lepton, region.zone, flavour) if region.family == "wc"
                      else region.family)
        paths = tuple(h.format(f="_" + flavour) for h in histograms)
        # With tau, the light template is the sum of the real light jets (_tau0) and the taus (_tau).
        for child in (("_tau0", "_tau") if tau and flavour == "l" else ("",)):
            is_tau = child == "_tau"
            samples.append(Sample(
                region_sample(region, flavour) + ("_tau" if is_tau else ""), region, mc_files,
                tuple(child_path(p, child) for p in paths) if child else paths,
                title.format(name="tau" if is_tau else FLAVOUR_NAME[flavour]),
                (Probe(population, true_flavour, region.pt, region.pcbt[0], is_tau),),
                _signal(region, true_flavour, signal_flavour),
                TAU_STYLE if is_tau else FLAVOUR_STYLE[flavour], "tau" if is_tau else None, tau_child=child))
    if data_files:
        # Mapped observations use the sum of their physical flavour templates.
        # Legacy Zll products retain an independently scaled inclusive view.
        samples.append(Sample(region_sample(region, "data"), region, data_files,
                              tuple(h.format(f=f) for h in histograms for f in observed_flavours), data_title))


def blep_sv_histogram(root, pcbt, pt, mlb="", flavour="{f}"):
    """SV-mass route in a bLep PCBT parent or one m_lb child."""
    lo, hi = pt
    directory = f"{root}_passPCBTWP{pcbt}{flavour}"
    return f"pTSplits/{directory}/jet_bLep_SV_mass_pt{lo}to{hi}{mlb}_{directory}"


def blep_selection_root(selection):
    return BASE_ROOT_REGION if selection == "base" else require_selection(selection, fit_approved=True).root_region


def mc_parent_histogram(settings, sample):
    """Unsplit physical parent, or one disjoint m_lb component of the stored parent; with tau, its part of the sample."""
    parent = _stored_parent(settings, sample)
    if sample.tau_child and parent != sample.histograms[0]:      # m_lb samples already carry the part
        return child_path(parent, sample.tau_child)
    return parent


def _stored_parent(settings, sample):
    region = sample.region
    flavour = "_" + sample.flavours
    if region.family == "wprobe":
        return wprobe_parent_histogram(region.pt, region.pcbt, flavour, region.lepton)
    if region.family == "wc":
        return sample.histograms[0]
    if region.family == "dilepton":
        # As bLep: the m_lb children of 100-90 are an exhaustive partition of the stored parent.
        return sample.histograms[0] if region.child else dilepton_sv_histogram(region.pcbt[0], region.pt,
                                                                              flavour=flavour)
    if region.family == "blep":
        # The bLep 100–90 WAnti90 parent is stored as an exhaustive m_lb
        # partition. Each component contributes its physical moments once.
        if region.child and region.child.startswith("mLB_"):
            return sample.histograms[0]
        return blep_sv_histogram(blep_selection_root(settings.blep.selection), region.pcbt[0], region.pt,
                                 flavour=flavour)
    return zll_parent_histogram(settings.tagger, region.pcbt[0], region.pt, flavour)


def _blep(settings: Settings):
    cfg = settings.blep
    root = blep_selection_root(cfg.selection)
    mc_files, data_files = _sources(settings, "ttbar")
    regions, samples = [], []
    observed_flavours = ("_b", "_c", "_l") if settings.ttbar.mapped_alternative else ("",)
    add = lambda region, histogram, title, data_title: _add_flavours(
        regions, samples, region, (histogram,), title, data_title, mc_files, data_files, "b", observed_flavours,
        tau=settings.tau)
    for pt in settings.pt_bins:
        lo, hi = pt
        title = f"{{name}}-jets [{lo}-{hi}] GeV"
        for k in TAGGED:
            label = f"b-enh. tagged PCBT{k}, [{lo}-{hi}] GeV"
            if k == "65" and cfg.db_split:
                for child in BLEP_DB_CHILDREN:
                    d = f"{BLEP_DB_ROOT}_passPCBTWP65_Db{child}"
                    region = Region(f"B_ENHANCED_PASSPCBT65_{_pt(pt)}__Db{child}", f"{label}, D_b child {child}",
                                    f"GN2v01 D_b child {child}", (0, 1), "blep", pt, ("65",), f"Db{child}")
                    add(region, f"pTSplits/{d}{{f}}/jet_bLep_Db_pt{lo}to{hi}_{d}{{f}}", title,
                        f"data [{lo}-{hi}] GeV")
                continue
            binning = (cfg.sv_mass_edges[0], cfg.sv_mass_edges[-1]) if k in cfg.sv_mass_inclusive else cfg.sv_mass_edges
            region = Region(f"B_ENHANCED_PASSPCBT{k}_{_pt(pt)}", label, "SV Mass [a.u.]", binning, "blep", pt, (k,))
            add(region, blep_sv_histogram(root, k, pt), title, f"data [{lo}-{hi}] GeV")
        if cfg.mlb_edges is None:
            region = Region(f"B_ENHANCED_FAILWP90_{_pt(pt)}", f"b-enh. inclusive WP90 fail, [{lo}-{hi}] GeV",
                            "SV Mass [a.u.]", cfg.sv_mass_edges, "blep", pt, (UNTAGGED,), log_scale=True)
            add(region, blep_sv_histogram(root, UNTAGGED, pt), title, "data")
            continue
        for a, b in zip(cfg.mlb_edges, cfg.mlb_edges[1:]):
            a, b = _edges((a,)), _edges((b,))
            child = f"mLB_{a}_{b}"
            region = Region(f"B_ENHANCED_SPLIT_PCBT100_{child}_{_pt(pt)}", f"b-enh. PCBT100 {child}, [{lo}-{hi}] GeV",
                            "SV Mass [a.u.]", cfg.sv_mass_edges, "blep", pt, (UNTAGGED,), child)
            add(region, blep_sv_histogram(root, UNTAGGED, pt, f"_mLB_{a}to{b}"),
                f"{{name}}-jets {child} [{lo}-{hi}] GeV", "data")
    return regions, samples


def _signal(region: Region, flavour: str, signal_flavour: str) -> bool:
    """TREx Type SIGNAL for the calibrated flavour of bLep (b) and Z (light), except in an unsplit 100-90 region.

    The Type is not cosmetic: TREx repairs empty and negative bins (FixEmptyBins) in every non-SIGNAL MC sample, so
    this established assignment is part of the likelihood.
    """
    return flavour == signal_flavour and not (region.pcbt == (UNTAGGED,) and region.child is None)


def region_sample(region: Region, flavour: str) -> str:
    """bLep, dilepton, W+c and Zll sample name of one flavour ('data' for data) in one region."""
    prefix = {"zll": "Zll_", "dilepton": "Dilepton_"}.get(region.family, "")
    if region.family == "wc":
        prefix = f"Wc_{region.sign}_{WC_LEPTONS[region.lepton]}_{region.zone}_"
    name = f"{prefix}{'data' if flavour == 'data' else FLAVOUR_NAME[flavour]}_jets"
    lo, hi = region.pt
    k = region.pcbt[0]
    if region.family in ("blep", "dilepton", "wc"):
        if k != UNTAGGED:
            return f"{name}_pass_pcbt{k}_{lo}_{hi}" + (f"__{region.child}" if region.child else "")
        return f"{name}_fail_split_{region.child}_{lo}_{hi}" if region.child else f"{name}_fail_{lo}_{hi}"
    if region.child in ZLL_DB_CHILDREN:
        return f"{name}_pass_pcbt65_HIER3_{region.child}_{lo}_{hi}"
    if region.child:
        return f"{name}_pass_pcbt{k}_{lo}_{hi}_{region.child}"
    return f"{name}_pass_pcbt{k}_{lo}_{hi}" if k != UNTAGGED else f"{name}_fail_{lo}_{hi}"


# --- W probes: ordered HyPER W1 (harder) and W2 jets; muon channel, optionally also the electron channel ------------

WPROBE_DIRECTORY = {"muon": f"Muon_basic_final_{RECO}_B", "electron": f"ElectronW_basic_final_{RECO}_B"}
WPROBE_TOKEN = {"muon": "", "electron": "EL_"}  # in region names; lower case in sample names


def w_cells(settings: Settings):
    """The W1/W2 pT cells: pairs of physical pT bins with W1 in the harder or the same bin."""
    bins = settings.pt_bins
    return [(bins[i], bins[j]) for i in range(len(bins)) for j in range(i + 1)]


def wprobe_parent_histogram(pt, pcbt, flavours, lepton="muon", child=""):
    """SV route for the ordered joint W parent, or one of its components: `child` = `_mjj_<a>to<b>` (dijet mass)
    and/or `_correct` / `_wrong` (pair matching)."""
    (lo1, hi1), (lo2, hi2) = pt
    k1, k2 = pcbt
    directory = f"{WPROBE_DIRECTORY[lepton]}_PCBTWP{k1}_PCBTWP{k2}{flavours}"
    return (f"pTSplits/{directory}/jet_bLep_SV_mass_ptW1_{lo1}to{hi1}"
            f"_ptW2_{lo2}to{hi2}{child}_{directory}")


def _wprobe(settings: Settings):
    cfg = settings.wprobe
    mc_files, data_files = _sources(settings, "ttbar")
    edges = cfg.sv_mass_edges
    observed_pairs = tuple("_" + pair for pair in W_PAIRS) if settings.ttbar.mapped_alternative else ("",)
    purity = settings.wpair_purity is not None
    regions, samples = [], []
    for lepton in cfg.leptons:
        token = WPROBE_TOKEN[lepton]
        for w1_pt, w2_pt in w_cells(settings):
            pts = f"_ptW1_{w1_pt[0]}to{w1_pt[1]}_ptW2_{w2_pt[0]}to{w2_pt[1]}"
            for k1 in PCBT:
                for k2 in PCBT:
                    if lepton == "electron" and k1 == k2 == UNTAGGED:
                        continue        # these electron events are the WAnti90 b-enhanced population
                    untagged = UNTAGGED in (k1, k2)
                    directory = f"{WPROBE_DIRECTORY[lepton]}_PCBTWP{k1}_PCBTWP{k2}"
                    variable = "mean(SV Mass) [a.u.]" if untagged else "Event yield"
                    binning = edges if untagged else (edges[0], edges[-1])
                    prefix = f"clenh_{token.lower()}PCBT{k1}_PCBT{k2}"
                    if (k1, k2) in cfg.db_parents:
                        for child in WPROBE_DB_CHILDREN:
                            name = (f"CL_ENHANCED_{token}PCBT{k1}_PCBT{k2}_GN2{child}6_{_pt(w1_pt)}_{_pt(w2_pt)}")
                            label = (f"c/l-enh. {token}PCBT{k1}/PCBT{k2} GN2{child}6, W1 [{w1_pt[0]}-{w1_pt[1]}] GeV, "
                                     f"W2 [{w2_pt[0]}-{w2_pt[1]}] GeV")
                            region = Region(name, label, variable, binning, "wprobe", (w1_pt, w2_pt), (k1, k2),
                                            f"GN2{child}6", lepton=lepton)
                            histogram = lambda p, s="", c=child: (f"pTSplits/{directory}{p}/average_SV_mass_Wjets_{RECO}"
                                                                  f"{pts}_GN2_{c}6{s}_{directory}{p}")
                            _w_samples(samples, region, histogram, mc_files, data_files, observed_pairs,
                                       f"{prefix}_GN2{child}6", f" PCBT{k1}/PCBT{k2} GN2{child}6", purity,
                                       settings.tau)
                            regions.append(region)
                        continue
                    cell = f"{_compact(w1_pt)}_{_compact(w2_pt)}"
                    name, label = f"CL_ENHANCED_{token}PCBT{k1}_PCBT{k2}", f"c/l-enh. {token}{k1}_{k2}"
                    # the both-untagged pairs, optionally in dijet-mass categories
                    masses = [None]
                    if cfg.mass_edges and k1 == k2 == UNTAGGED:
                        masses = [(_edges((a,)), _edges((b,))) for a, b in zip(cfg.mass_edges, cfg.mass_edges[1:])]
                    for mass in masses:
                        child = f"mjj_{mass[0]}_{mass[1]}" if mass else None
                        tag, split = (f"_{child}", f"_mjj_{mass[0]}to{mass[1]}") if mass else ("", "")
                        region = Region(f"{name}{tag}_{cell}", f"{label}{tag}_{cell}", variable, binning, "wprobe",
                                        (w1_pt, w2_pt), (k1, k2), child, log_scale=True, lepton=lepton)
                        histogram = lambda p, s="", m=split: wprobe_parent_histogram((w1_pt, w2_pt), (k1, k2), p,
                                                                                     lepton, m + s)
                        _w_samples(samples, region, histogram, mc_files, data_files, observed_pairs, prefix + tag,
                                   f" m(jj) {mass[0]}-{mass[1]} GeV" if mass else "", purity, settings.tau)
                        regions.append(region)
    return regions, samples


def _w_samples(samples, region, histogram, mc_files, data_files, observed_pairs, prefix, title_suffix, purity, tau):
    (w1_pt, w2_pt), (k1, k2) = region.pt, region.pcbt
    cell = f"{_compact(w1_pt)}_{_compact(w2_pt)}"
    for pair in W_PAIRS:
        colour, group = W_PAIR_STYLE[pair]
        # With tau, a pair with light legs is the sum of its parts: _tau0 (real), _tau1, _tau2, _tau12 (tau legs).
        legs = [j for j in (0, 1) if pair[j] == "l"] if tau else []
        tau_legs = [(), *((j,) for j in legs), *([tuple(legs)] if len(legs) == 2 else [])]
        matches = ("correct", "wrong") if purity and pair in W_PURITY_PAIRS else (None,)
        for match in matches:
            name = f"{prefix}_{pair}{f'_{match}' if match else ''}_{cell}"
            for taus in tau_legs:
                child = "_tau" + ("".join(str(j + 1) for j in taus) or "0") if legs else ""
                probes = (Probe("w1", pair[0], w1_pt, k1, 0 in taus), Probe("w2", pair[1], w2_pt, k2, 1 in taus))
                samples.append(Sample(
                    name + (child if taus else ""), region, mc_files,
                    (histogram("_" + pair, (f"_{match}" if match else "") + child),), pair + title_suffix, probes,
                    colour=TAU_STYLE if taus else colour,
                    group="tau" if taus else (group or pair) if match else group, pairing=match, tau_child=child))
    if data_files:
        samples.append(Sample(f"{prefix}_data_{cell}", region, data_files,
                              tuple(histogram(p) for p in observed_pairs), "data"))


# --- Z+jets: the leading jet is the probe ------------------------------------------------------------------------


def zll_parent_histogram(tagger, pcbt, pt, flavour="{f}"):
    """Unsplit SV-mass route for one physical Zll PCBT parent."""
    lo, hi = pt
    directory = f"Zll_basic_final_{tagger}_passPCBTWP{pcbt}{flavour}"
    return f"pTSplits/{directory}/jet1_SV_mass_pt{lo}to{hi}_{directory}"


def _zll(settings: Settings):
    cfg = settings.zll_regions
    mc_files, data_files = _sources(settings, "zll")
    regions, samples = [], []
    observed_flavours = ("_b", "_c", "_l") if settings.zll.mapped_alternative else ("",)
    add = lambda region, histograms, title, data_title: _add_flavours(
        regions, samples, region, histograms, title, data_title, mc_files, data_files, "l", observed_flavours)
    for pt in settings.pt_bins:
        lo, hi = pt
        for k in PCBT:
            d = f"Zll_basic_final_{settings.tagger}_passPCBTWP{k}"
            binning = (cfg.sv_mass_edges[0], cfg.sv_mass_edges[-1]) if k in cfg.sv_mass_inclusive else cfg.sv_mass_edges
            if k == "65" and cfg.db_split:
                for child in ZLL_DB_CHILDREN:
                    region = Region(f"Zll_HIER3_{child}_{_pt(pt)}", f"Zll PCBT65 HIER3 {child}, [{lo}-{hi}] GeV",
                                    "SV Mass [a.u.]", binning, "zll", pt, (k,), child)
                    add(region, (f"pTSplits/ZllCalibrationJoint65/jet1_SV_mass_pt{lo}to{hi}_{child}{{f}}",),
                        f"{{name}}-jets PCBT65 HIER3 {child} [{lo}-{hi}] GeV", "data")
            elif k in cfg.cvslight_parents:
                interval = INTERVAL_LABEL[k]
                for child in ZLL_CVSLIGHT_CHILDREN:
                    tag = f"C_{child}_t0p90"
                    region = Region(f"Zll_SCORE_{interval.replace('-', '_')}_{tag}_{_pt(pt)}",
                                    f"Zll {interval} {tag}, [{lo}-{hi}] GeV", "SV Mass [a.u.]", binning, "zll", pt,
                                    (k,), tag)
                    add(region, (f"pTSplits/{d}{{f}}/jet1_SV_mass_pt{lo}to{hi}_{tag}_{d}{{f}}",),
                        f"{{name}}-jets {interval} {tag} [{lo}-{hi}] GeV", "data")
            elif k == UNTAGGED and cfg.cvslight_parents:
                # The CvsLight production stores 100-90 only as its two CvsLight children: the region sums them.
                region = Region(f"Zll_SCORE_100_90_INCL_{_pt(pt)}", f"Zll 100-90 INCL, [{lo}-{hi}] GeV",
                                "SV Mass [a.u.]", binning, "zll", pt, (k,), "INCL")
                add(region, tuple(f"pTSplits/{d}{{f}}/jet1_SV_mass_pt{lo}to{hi}_C_{c}_t0p90_{d}{{f}}"
                                  for c in ZLL_CVSLIGHT_CHILDREN),
                    f"{{name}}-jets 100-90 INCL [{lo}-{hi}] GeV", "data")
            else:
                untagged = k == UNTAGGED
                region = Region(f"Zll_FAILWP90_{_pt(pt)}" if untagged else f"Zll_PASSPCBT{k}_{_pt(pt)}",
                                f"Z->ll. inclusive WP90 fail, [{lo}-{hi}] GeV" if untagged else
                                f"Z->ll. tagged PCBT{k}, [{lo}-{hi}] GeV", "SV Mass [a.u.]", binning, "zll", pt, (k,),
                                log_scale=untagged)
                add(region, (zll_parent_histogram(settings.tagger, k, pt),),
                    f"{{name}}-jets [{lo}-{hi}] GeV", f"data [{lo}-{hi}] GeV")
    return regions, samples


# --- tt dilepton: either of the two jets is the probe when the other is tagged ------------------------------------


def dilepton_sv_histogram(pcbt, pt, mlb="", flavour="{f}"):
    """SV-mass route in a dilepton PCBT parent or one m_lb child of 100-90."""
    lo, hi = pt
    directory = f"Dilepton_passPCBTWP{pcbt}{flavour}"
    return f"pTSplits/{directory}/jet_dilepton_SV_mass_pt{lo}to{hi}{mlb}_{directory}"


def _dilepton(settings: Settings):
    cfg = settings.dilepton_regions
    mc_files, data_files = _sources(settings, "dilepton")
    regions, samples = [], []
    observed_flavours = ("_b", "_c", "_l") if settings.dilepton.mapped_alternative else ("",)
    add = lambda region, histogram, title, data_title: _add_flavours(
        regions, samples, region, (histogram,), title, data_title, mc_files, data_files, "b", observed_flavours)
    for pt in settings.pt_bins:
        lo, hi = pt
        title = f"{{name}}-jets [{lo}-{hi}] GeV"
        for k in TAGGED:
            region = Region(f"DILEPTON_PASSPCBT{k}_{_pt(pt)}", f"dilepton tagged PCBT{k}, [{lo}-{hi}] GeV",
                            "SV Mass [a.u.]", cfg.sv_mass_edges, "dilepton", pt, (k,))
            add(region, dilepton_sv_histogram(k, pt), title, f"data [{lo}-{hi}] GeV")
        for a, b in zip(cfg.mlb_edges, cfg.mlb_edges[1:]):
            a, b = _edges((a,)), _edges((b,))
            child = f"mLB_{a}_{b}"
            region = Region(f"DILEPTON_SPLIT_PCBT100_{child}_{_pt(pt)}", f"dilepton PCBT100 {child}, [{lo}-{hi}] GeV",
                            "SV Mass [a.u.]", cfg.sv_mass_edges, "dilepton", pt, (UNTAGGED,), child)
            add(region, dilepton_sv_histogram(UNTAGGED, pt, f"_mLB_{a}to{b}"),
                f"{{name}}-jets {child} [{lo}-{hi}] GeV", "data")
    return regions, samples


# --- W+c: the jet with the soft muon; opposite and same sign, electron and muon, signal and bottom control region ----


def wc_sv_histogram(sign, lepton, zone, pcbt, pt, flavour="{f}"):
    """SV-mass route of one W+c charge sign, lepton channel, region and PCBT interval."""
    lo, hi = pt
    directory = f"Wc_{sign}_{WC_LEPTONS[lepton]}_{zone}_passPCBTWP{pcbt}{flavour}"
    return f"pTSplits/{directory}/jet_Wc_SV_mass_pt{lo}to{hi}_{directory}"


def _wc(settings: Settings):
    cfg = settings.wc_regions
    mc_files, data_files = _sources(settings, "wc")
    regions, samples = [], []
    for pt in cfg.pt_bins:
        lo, hi = pt
        for sign in cfg.signs:
            for lepton in cfg.leptons:
                for zone in cfg.zones:
                    for k in PCBT:
                        token = WC_LEPTONS[lepton]
                        where = f"{sign} {lepton} {zone}"
                        region = Region(f"WC_{sign}_{token}_{zone}_PASSPCBT{k}_{_pt(pt)}",
                                        f"W+c {where} PCBT {INTERVAL_LABEL[k]}, [{lo}-{hi}] GeV", "SV Mass [a.u.]",
                                        cfg.sv_mass_edges, "wc", pt, (k,), log_scale=k == UNTAGGED, lepton=lepton,
                                        sign=sign, zone=zone)
                        _add_flavours(regions, samples, region, (wc_sv_histogram(sign, lepton, zone, k, pt),),
                                      f"{{name}}-jets {where} [{lo}-{hi}] GeV", f"data {where} [{lo}-{hi}] GeV",
                                      mc_files, data_files, "c", ("",), WC_COMPONENTS)
    return regions, samples


def build_model(settings: Settings) -> Model:
    """All fitted regions and samples, in a fixed order: bLep, W probes, Z+jets, dilepton, W+c."""
    regions, samples = [], []
    for enabled, builder in ((settings.has_ttbar, _blep), (settings.has_ttbar, _wprobe), (settings.has_zll, _zll),
                             (settings.has_dilepton, _dilepton), (settings.has_wc, _wc)):
        if enabled:
            r, s = builder(settings)
            regions += r
            samples += s
    names = [s.name for s in samples] + [r.name for r in regions]
    if len(names) != len(set(names)):
        raise RuntimeError("duplicate generated region or sample name")
    return Model(tuple(regions), tuple(samples))


def representative_regions(model, family):
    """Representative unsplit SV and conditional regions at one configured pT cell."""
    regions = [region for region in model.regions if region.family == family]
    if not regions:
        raise ValueError(f"The settings have no {family} regions")
    pt_cells = list(dict.fromkeys(region.pt for region in regions))
    cell = pt_cells[min(1, len(pt_cells) - 1)]
    selected = []
    for region in regions:
        if region.pt != cell:
            continue
        if family == "wprobe":
            include = region.child is not None or region.pcbt == ("100", "100")
        elif family == "blep":
            include = region.child is not None or region.pcbt in (("90",), ("100",))
        else:
            include = region.pcbt in (("90",), ("100",), ("65",))
        if include:
            selected.append(region.name)
    return selected
