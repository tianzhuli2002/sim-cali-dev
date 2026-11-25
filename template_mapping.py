"""Shared exact source-ownership contract for yield/template products."""

from dataclasses import dataclass
from sample_naming import SOURCE_REGISTRY
from itertools import permutations

STATISTICS = (
    "yield_source_parent_sumw2_allocated_by_normalized_"
    "template_bin_yield; independent_per_bin_mcstat"
)

_OWNER_LABELS = {
    "ttbar_nonallhad": "Pythia",
    "ttbar_nonallhad_Herwig": "Herwig",
    "ttbar_nonallhad_Sherpa": "Sherpa",
    "Zll_Z_jets_Sherpa": "Sherpa",
    "Zll_Z_jets_MadGraph": "MadGraph",
    "Zll_Z_jets_Powheg_Pythia": "PowhegPythia",
}


@dataclass(frozen=True)
class MappedTemplate:
    yields: str
    templates: str

    def __post_init__(self):
        for source in (self.yields, self.templates):
            if source not in SOURCE_REGISTRY or not SOURCE_REGISTRY[source].fit_primary:
                raise ValueError(
                    f"Unknown primary source {source!r}; choose an exact registered source"
                )
        if (
            SOURCE_REGISTRY[self.yields].topology
            != SOURCE_REGISTRY[self.templates].topology
        ):
            raise ValueError(
                "Yield and template owners must belong to the same topology"
            )

    @property
    def stem(self):
        if self.yields == self.templates:
            return self.yields
        if self.templates not in _OWNER_LABELS or self.yields not in _OWNER_LABELS:
            raise ValueError(
                "Composite sources cannot be remapped; specify two primitive source owners"
            )
        prefix = {"ttbar": "ttbar_nonallhad", "zll": "Zll_Z_jets"}[self.topology]
        return f"{prefix}_{_OWNER_LABELS[self.templates]}Shape_{_OWNER_LABELS[self.yields]}Yield"

    @property
    def topology(self):
        return SOURCE_REGISTRY[self.yields].topology

    @property
    def parent_contract(self):
        if self.topology == "ttbar":
            return "ttbar_blep_selection_flavour_pt_pcbt_and_ordered_wpair"
        return "zll_flavour_pt_pcbt"

    @property
    def preserve(self):
        if self.topology == "ttbar":
            return ("selection", "flavour", "pt", "pcbt", "probe_order")
        return ("flavour", "pt", "pcbt")

    @classmethod
    def from_stem(cls, stem, topology):
        """Resolve an exact registered pair of physical owners, or return None."""
        owners = [owner for owner in _OWNER_LABELS if SOURCE_REGISTRY[owner].topology == topology]
        for yields, templates in permutations(owners, 2):
            mapping = cls(yields, templates)
            if mapping.stem == stem:
                return mapping
        return None

    def command(self, period, output_root):
        return ["python3", "Postprocess/runPostprocessing.py", "map-templates", self.topology,
                "--yields", self.yields, "--templates", self.templates, "--period", period,
                "--output-root", str(output_root)]
