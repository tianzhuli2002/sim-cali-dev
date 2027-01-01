"""MC tagging efficiencies of the fitted templates: AntiSF coefficients, generator truth SFs and input checks.

Efficiencies are counted from the probe identities of the fitted samples (`model.Probe`): a W-pair template counts
once for its W1 jet and once for its W2 jet. A response population (bLep, W1, W2, Z, dilepton, W+c per sign for single and double charm) has its own
efficiencies; the shared SF of a pooled truth reference uses the union of fit_populations (without W+c). Integrals cover the no-SV underflow
and all regular bins (`Integral(0, nbins)`), as TREx reads them.
"""

from __future__ import annotations

import ctypes
import json
import math
from pathlib import Path
import shlex
from dataclasses import dataclass

from template_mapping import STATISTICS

from .model import PCBT, WC_POPULATIONS, Model, Sample, mc_parent_histogram
from .settings import TAGGED, UNTAGGED, Settings


class Histograms:
    """Fit-input histograms of one split directory, one open file per stem."""

    def __init__(self, split_dir):
        import ROOT

        self._root = ROOT
        self.split_dir = split_dir
        self._files = {}
        self._cache = {}

    def file(self, stem):
        handle = self._files.get(stem)
        if handle is None:
            handle = self._root.TFile.Open(f"{self.split_dir}/{stem}.root", "READ")
            if not handle or handle.IsZombie():
                raise FileNotFoundError(f"cannot open {self.split_dir}/{stem}.root")
            self._files[stem] = handle
        return handle

    def get(self, stem, path):
        histogram = self.file(stem).Get(path)
        if not histogram or not histogram.InheritsFrom("TH1") or histogram.GetDimension() != 1:
            raise RuntimeError(f"missing one-dimensional histogram {stem}.root:{path} (every [binning] pt bin, "
                               "selection and subdivision of the settings must exist in the input release)")
        return histogram

    def integral(self, stem, path) -> tuple[float, float]:
        """Sumw and Sumw2 of the no-SV underflow and all regular bins."""
        key = (stem, path)
        if key not in self._cache:
            histogram = self.get(stem, path)
            error = ctypes.c_double(0.0)
            value = float(histogram.IntegralAndError(0, histogram.GetNbinsX(), error))
            if not math.isfinite(value) or not math.isfinite(error.value):
                raise RuntimeError(f"non-finite integral of {stem}.root:{path}")
            self._cache[key] = (value, float(error.value) ** 2)
        return self._cache[key]

    def fitted_integral(self, stem, path, edges) -> tuple[float, float]:
        """Sumw and Sumw2 inside the fitted observable range."""
        low, high = edges[0], edges[-1]
        histogram = self.get(stem, path)
        axis = histogram.GetXaxis()
        first = axis.FindFixBin(low + 1e-9 * (high - low))
        last = axis.FindFixBin(high - 1e-9 * (high - low))
        error = ctypes.c_double(0.0)
        value = float(histogram.IntegralAndError(first, last, error))
        if not math.isfinite(value) or not math.isfinite(error.value):
            raise RuntimeError(f"non-finite fitted integral of {stem}.root:{path}")
        return value, error.value ** 2

    def fitted_yield(self, sample: Sample) -> float:
        """Yield inside the region Binning range, summed over all input templates."""
        return sum(self.fitted_integral(stem, path, sample.region.binning)[0]
                   for stem in sample.files for path in sample.histograms)

    def close(self):
        for handle in self._files.values():
            handle.Close()
        self._files.clear()


def source_files(settings: Settings, sample: Sample, source: str, *, physical=False) -> tuple[str, ...]:
    """Nominal or alternative with unchanged backgrounds, using the yield owner for physical parent moments."""
    sources = {"zll": settings.zll, "dilepton": settings.dilepton,
               "wc": settings.wc}.get(sample.region.family, settings.ttbar)
    primary = (sources.yield_owner(source) if physical else
               sources.nominal if source == "nominal" else sources.alternative)
    if primary is None:
        raise RuntimeError("truth references need [fit] target = alt_mc and an alternative sample")
    backgrounds = sources.backgrounds if source == "nominal" else sources.observed_backgrounds
    return tuple(settings.stem(stem) for stem in (primary, *backgrounds))


def tagging_counts(settings: Settings, model: Model, histograms: Histograms, populations, flavour, pt,
                   source="nominal", *, physical=False) -> dict[str, list[float]]:
    """Sumw and Sumw2 per exclusive PCBT interval of matching probes."""
    counts = {k: [0.0, 0.0] for k in PCBT}
    found = False
    seen_parents = set()
    for sample in model.mc():
        matches = [p for p in sample.probes
                   if p.population in populations and p.flavour == flavour and p.pt == pt and not p.tau]
        if not matches or (sample.region.family == "wprobe" and sample.region.lepton != "muon"):
            continue        # the electron W pairs miss the all-untagged events: the muon pairs define the efficiencies
        found = True
        files = source_files(settings, sample, source, physical=physical)
        paths = sample.histograms
        if physical:
            parent = mc_parent_histogram(settings, sample)
            if parent in seen_parents:
                continue
            seen_parents.add(parent)
            paths = (parent,)
        sumw = sumw2 = 0.0
        for stem in files:
            for path in paths:
                value, variance = histograms.integral(stem, path)
                sumw += value
                sumw2 += variance
        for probe in matches:
            counts[probe.pcbt][0] += sumw
            counts[probe.pcbt][1] += sumw2
    if not found:
        raise RuntimeError(f"no fitted {flavour} probes of {populations} at pT {pt}")
    return counts


@dataclass(frozen=True)
class AntiSF:
    """AntiSF = (1 - sum_k eff_k SF_k) / eff_100, with the nominal efficiencies of one response population."""

    flavour: str
    pt: tuple[int, int]
    efficiencies: dict          # tagged interval -> nominal efficiency
    untagged_efficiency: float
    names: dict                 # tagged interval -> likelihood parameter (a tied interval shares its partner's)

    def parameters(self):
        return list(dict.fromkeys(self.names[k] for k in TAGGED))

    def expression(self, transfer: dict | None = None, common: str | None = None) -> str:
        """`transfer`: {tagged interval: factor of the tagged yield} (W+c, T_Wc_*), so that the effective SFs of those
        intervals are T x SF. `common`: a factor on top of `transfer` in all its intervals (TC_Wc_c)."""
        transfer = transfer or {}
        both = f"{common}*" if common else ""
        factor = lambda k: f"{transfer[k]}*{both}" if k in transfer else ""
        terms = "".join(f"-({factor(k)}{self.names[k]}*{self.efficiencies[k]:.17g})" for k in TAGGED)
        parameters = self.parameters() + list(dict.fromkeys(transfer[k] for k in TAGGED if k in transfer))
        parameters += [common] if common else []
        return f"(1{terms})/({self.untagged_efficiency:.17g}):{','.join(parameters)}"

    def evaluate(self, sf_values, sf_errors=None, sf_covariance=None) -> tuple[float, float]:
        """AntiSF and its uncertainty from SF values (keyed by interval) with diagonal errors (keyed by interval) or a
        covariance keyed by parameter name. Tied intervals are one parameter: their gradients add."""
        names = self.parameters()
        value = (1 - sum(self.efficiencies[k] * sf_values[k] for k in TAGGED)) / self.untagged_efficiency
        by_name = {n: 0.0 for n in names}
        for k in TAGGED:
            by_name[self.names[k]] -= self.efficiencies[k] / self.untagged_efficiency
        gradient = [by_name[n] for n in names]
        if sf_covariance is None:
            error = {self.names[k]: sf_errors[k] for k in TAGGED}
            variance = sum((by_name[n] * error[n]) ** 2 for n in names)
        else:
            import numpy as np
            if hasattr(sf_covariance, "loc"):
                matrix = np.asarray(sf_covariance.loc[names, names], dtype=float)
            else:
                matrix = np.asarray([[sf_covariance[(a, b)] if (a, b) in sf_covariance else sf_covariance[(b, a)]
                                      for b in names] for a in names], dtype=float)
            variance = float(np.asarray(gradient) @ matrix @ np.asarray(gradient))
            if variance < -1e-12:
                raise RuntimeError(f"negative AntiSF variance {variance} for {names}")
        if not math.isfinite(value) or not math.isfinite(variance):
            raise RuntimeError(f"non-finite AntiSF for {names}")
        return value, math.sqrt(max(0.0, variance))

    def cumulative(self, wp, sf_values, sf_covariance) -> tuple[float, float]:
        """SF of the cumulative working point wp: sum_k eff_k SF_k / sum_k eff_k over the tagged intervals at least
        as tight as wp (wp 90: all tagged intervals; wp 65: the 65-0 interval alone), covariance keyed by name."""
        import numpy as np

        intervals = TAGGED[TAGGED.index(str(wp)):]
        total = sum(self.efficiencies[k] for k in intervals)
        names = list(dict.fromkeys(self.names[k] for k in intervals))
        by_name = {n: 0.0 for n in names}
        for k in intervals:
            by_name[self.names[k]] += self.efficiencies[k] / total
        value = sum(self.efficiencies[k] * sf_values[k] for k in intervals) / total
        gradient = np.array([by_name[n] for n in names])
        matrix = np.asarray([[sf_covariance[(a, b)] if (a, b) in sf_covariance else sf_covariance[(b, a)]
                              for b in names] for a in names], dtype=float)
        variance = float(gradient @ matrix @ gradient)
        if not math.isfinite(value) or variance < -1e-12:
            raise RuntimeError(f"invalid cumulative SF for {names}: {value}, variance {variance}")
        return value, math.sqrt(max(0.0, variance))


def antisf(settings, model, histograms, populations, flavour, pt) -> AntiSF:
    counts = tagging_counts(settings, model, histograms, populations, flavour, pt)
    yields = {k: counts[k][0] for k in PCBT}
    if all(p in WC_POPULATIONS for p in populations):
        # Sparse W+c cells: a negative yield (generator weights) within two standard deviations of zero is zero, as
        # TRExFitter makes of that bin.
        yields = {k: 0.0 if v < 0 and v * v < 4 * counts[k][1] else v for k, v in yields.items()}
    total = sum(yields.values())
    if any(v < 0 for v in yields.values()) or total <= 0 or yields[UNTAGGED] <= 0:
        raise RuntimeError(f"invalid {flavour} tagging yields of {populations} at pT {pt}: {yields}")
    return AntiSF(flavour, pt, {k: yields[k] / total for k in TAGGED}, yields[UNTAGGED] / total,
                  {k: sf_parameter(settings, flavour, k, pt) for k in TAGGED})


def weighted_efficiency(pass_yield, fail_yield, pass_sumw2, fail_sumw2):
    """P / (P + F) with independent weighted pass and fail uncertainties."""
    total = pass_yield + fail_yield
    if total <= 0 or pass_sumw2 < 0 or fail_sumw2 < 0:
        raise RuntimeError(f"invalid efficiency inputs: pass={pass_yield}, fail={fail_yield}")
    variance = (fail_yield ** 2 * pass_sumw2 + pass_yield ** 2 * fail_sumw2) / total ** 4
    return pass_yield / total, math.sqrt(variance)


@dataclass(frozen=True)
class TruthSF:
    flavour: str
    pcbt: str
    pt: tuple[int, int]
    eff_nom: float
    eff_nom_error: float
    eff_alt: float
    eff_alt_error: float
    same_yield_owners: bool = False

    @property
    def ratio(self) -> float:
        return self.eff_alt / self.eff_nom

    @property
    def ratio_error(self) -> float:
        if self.same_yield_owners:
            return 0.0
        return math.hypot(self.eff_alt_error / self.eff_nom, self.eff_alt * self.eff_nom_error / self.eff_nom ** 2)


def truth_sf(settings, model, histograms, flavour, pcbt, pt, populations=None) -> TruthSF:
    """Alternative / nominal efficiency of one PCBT interval, pooled over the fitted populations by default.

    With [response.ttbar_light] the default light reference is that of the Z probes, which define the light SF.
    """
    populations = populations or (("zll",) if flavour == "l" and settings.ttbar_light else fit_populations(settings))
    points = []
    accepted = (pcbt,) if isinstance(pcbt, str) else tuple(pcbt)   # several intervals: a cumulative working point
    for source in ("nominal", "alt"):
        counts = tagging_counts(settings, model, histograms, populations, flavour, pt, source, physical=True)
        passed = [sum(counts[k][i] for k in accepted) for i in (0, 1)]
        failed = [sum(counts[k][i] for k in PCBT if k not in accepted) for i in (0, 1)]
        points.append(weighted_efficiency(passed[0], failed[0], passed[1], failed[1]))
    (nom, nom_error), (alt, alt_error) = points
    if nom <= 0:
        raise RuntimeError(f"zero nominal {flavour} efficiency at PCBT {pcbt}, pT {pt}")
    source_groups = ((settings.ttbar, {"blep", "w1", "w2"}), (settings.zll, {"zll"}),
                     (settings.dilepton, {"dilepton"}), (settings.wc, set(WC_POPULATIONS)))
    same_yield_owners = all(sources.yield_owner("nominal") == sources.yield_owner("alt")
                            and sources.observed_backgrounds == sources.backgrounds
                            for sources, group in source_groups if group.intersection(populations))
    return TruthSF(flavour, pcbt, pt, nom, nom_error, alt, alt_error, same_yield_owners)


def drop_empty_tau_parts(model, histograms) -> Model:
    """The model without the tau parts whose nominal templates are zero in every bin."""
    def filled(sample):
        for stem in sample.files:
            for path in sample.histograms:
                histogram = histograms.get(stem, path)
                if any(histogram.GetBinContent(i) for i in range(histogram.GetNbinsX() + 1)):
                    return True
        return False

    return Model(model.regions, tuple(s for s in model.samples
                                      if not any(p.tau for p in s.probes) or filled(s)))


def fit_populations(settings) -> tuple[str, ...]:
    """The populations of the pooled efficiencies (pooled 100-90 SFs, truth references, plotting, export). The W+c
    populations are not among them: all their jets contain a muon."""
    return ((("blep", "w1", "w2") if settings.has_ttbar else ()) + (("zll",) if settings.has_zll else ())
            + (("dilepton",) if settings.has_dilepton else ()))


def sf_name(flavour, pcbt, pt) -> str:
    return f"SF{flavour}_pcbt{pcbt}_{pt[0]}_{pt[1]}"


def is_tied(settings, flavour, pcbt) -> bool:
    """Light 65-0 shares the 70-65 parameter ([scale_factors] l_65 = tie_to_70)."""
    return (flavour == "l" and str(pcbt) == "65" and settings.light_65 is not None
            and settings.light_65.mode == "tie_to_70")


def sf_parameter(settings, flavour, pcbt, pt) -> str:
    """The likelihood parameter of one physical SF: its own NormFactor, or SFl_pcbt70 for a tied light 65-0."""
    return sf_name(flavour, "70" if is_tied(settings, flavour, pcbt) else pcbt, pt)


class Efficiencies:
    """Efficiency queries for one fit, used by genconfig and the plotting commands."""

    def __init__(self, settings: Settings, model: Model | None = None):
        from .model import build_model

        self.settings = settings
        self.model = model or build_model(settings)
        self.histograms = Histograms(settings.split_dir)
        try:
            check_mapping_provenance(settings, self.histograms)
        except Exception:
            self.histograms.close()
            raise

    def antisf(self, flavour, pt, populations=None) -> AntiSF:
        return antisf(self.settings, self.model, self.histograms, populations or fit_populations(self.settings),
                      flavour, (int(pt[0]), int(pt[1])))

    def truth(self, flavour, pcbt, pt, populations=None) -> TruthSF:
        pcbt = str(pcbt) if isinstance(pcbt, (str, int)) else tuple(map(str, pcbt))
        return truth_sf(self.settings, self.model, self.histograms, flavour, pcbt, (int(pt[0]), int(pt[1])),
                        populations)

    def close(self):
        self.histograms.close()


def check_inputs(settings: Settings, model: Model, histograms: Histograms):
    """Every referenced histogram exists in every file, is finite and has the region Binning edges on its axis."""
    checked = 0
    for sample in model.samples:
        edges = [float(v) for v in sample.region.binning]
        for stem in sample.files:
            for path in sample.histograms:
                histogram = histograms.get(stem, path)
                axis = histogram.GetXaxis()
                available = [axis.GetBinLowEdge(i) for i in range(1, axis.GetNbins() + 2)]
                missing = [e for e in edges if not any(abs(e - a) <= 1e-9 * max(1.0, abs(e)) for a in available)]
                if missing:
                    raise RuntimeError(f"{stem}.root:{path} has no bin edge at {missing} (region "
                                       f"{sample.region.name} Binning {sample.region.binning})")
                for i in range(axis.GetNbins() + 2):
                    if not (math.isfinite(histogram.GetBinContent(i)) and math.isfinite(histogram.GetBinError(i))):
                        raise RuntimeError(f"{stem}.root:{path} bin {i} is not finite")
                checked += 1
    return checked


_OPEN = {}


def efficiencies(settings: Settings) -> Efficiencies:
    """One shared Efficiencies per fit within a plotting process."""
    key = (settings.settings_file, settings.postprocess_root)
    if key not in _OPEN:
        _OPEN[key] = Efficiencies(settings)
    return _OPEN[key]


def check_mapping_provenance(settings: Settings, histograms: Histograms):
    """Verify mapped input identity before using either its shapes or its physical yield owners."""
    for sources in (settings.ttbar, settings.zll):
        if not sources:
            continue
        for mapping in (sources.mapped_nominal, sources.mapped_alternative):
            if not mapping:
                continue
            check_mapped_product(settings, mapping, histograms.file(settings.stem(mapping.stem)), histograms.split_dir)


def check_mapped_product(settings: Settings, mapping, root_file, split_dir):
    """Verify the provenance of one selected mapped ROOT product."""
    stem = settings.stem(mapping.stem)
    record = root_file.Get("template_mapping")
    command = shlex.join(mapping.command(settings.run_period, settings.postprocess_root))
    message = (f"{stem}.root has invalid template_mapping provenance for {mapping.yields} yields and "
               f"{mapping.templates} templates. Prepare it from the repository root with {command}")
    try:
        if not record or not record.InheritsFrom("TObjString"):
            raise ValueError("missing ROOT record")
        found = json.loads(str(record.GetString().Data()))
        if not isinstance(found, dict):
            raise ValueError("record is not an object")
        if found.get("statistics") != STATISTICS or found.get("preserve") != list(mapping.preserve):
            raise ValueError("physical or statistical contract mismatch")
        contract_fields = {"topology": mapping.topology, "period": settings.run_period,
                           "parent_contract": mapping.parent_contract}
        # The accepted Zll mapping predates these fields. Its exact owner paths,
        # including the period in both basenames, already encode that identity.
        historical_zll = mapping.topology == "zll" and not contract_fields.keys() & found.keys()
        if not historical_zll and any(found.get(key) != value for key, value in contract_fields.items()):
            raise ValueError("topology, period or parent contract mismatch")
        fallback = found.get("fallback", "strict")
        retained = found.get("retained_parents", {})
        if (
            fallback not in ("strict", "yields")
            or (fallback == "yields" and mapping.topology != "ttbar")
            or not isinstance(retained, dict)
            or (fallback == "strict" and retained)
            or (fallback == "yields" and "retained_parents" not in found)
        ):
            raise ValueError("invalid yield-owner fallback record")
        for role in ("yields", "templates"):
            filename = settings.stem(getattr(mapping, role)) + ".root"
            recorded = Path(found[role])
            expected = Path(split_dir) / filename
            if recorded.name != filename or recorded.resolve(strict=True) != expected.resolve(strict=True):
                raise ValueError(f"{role} file {recorded} differs from {expected}")
    except (KeyError, TypeError, ValueError, OSError) as error:
        raise RuntimeError(f"{message} ({error})") from error
