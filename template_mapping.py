"""Shared exact source-ownership contract for yield/template products."""

from dataclasses import dataclass
from sample_naming import SOURCE_REGISTRY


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
        shape, yields = SOURCE_REGISTRY[self.templates], SOURCE_REGISTRY[self.yields]
        labels = {
            "ttbar_nonallhad": "Pythia",
            "ttbar_nonallhad_Herwig": "Herwig",
            "ttbar_nonallhad_Sherpa": "Sherpa",
            "Zll_Z_jets_Sherpa": "Sherpa",
            "Zll_Z_jets_MadGraph": "MadGraph",
            "Zll_Z_jets_Powheg_Pythia": "PowhegPythia",
        }
        if self.templates not in labels or self.yields not in labels:
            raise ValueError(
                "Composite sources cannot be remapped; specify two primitive source owners"
            )
        prefix = {"ttbar": "ttbar_nonallhad", "zll": "Zll_Z_jets"}[shape.topology]
        return f"{prefix}_{labels[self.templates]}Shape_{labels[self.yields]}Yield"

    @property
    def preserve(self):
        return ("flavour", "pt", "pcbt")
