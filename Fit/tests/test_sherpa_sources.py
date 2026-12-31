"""The two derived Sherpa ttbar samples: Sherpa single-lepton plus a Powheg+Pythia8 or a Sherpa dilepton part."""
from pathlib import Path

import pytest
import yaml

from config_tools.settings import read_settings
from sample_naming import RUN_PERIODS, SOURCE_REGISTRY

REPO = Path(__file__).resolve().parents[2]
DERIVED = {"ttbar_nonallhad_SherpaSL_PPy8DL": ("ttbar_dilep_PPy8", [601230]),
           "ttbar_nonallhad_SherpaSL_SherpaDL": ("ttbar_dilep_Sherpa", [700808])}


@pytest.mark.parametrize("derived", DERIVED)
def test_derived_sample_is_the_sum_of_its_components(derived):
    dilepton, dsids = DERIVED[derived]
    components = ("ttbar_nonallhad_Sherpa", dilepton)
    assert SOURCE_REGISTRY[derived].components == components
    assert SOURCE_REGISTRY[dilepton].role == "component"
    merge = yaml.safe_load((REPO / "Postprocess/configs/postprocess.yml").read_text())
    entries = []

    def find(node):
        if isinstance(node, dict):
            if f"{derived}_run3.root" in node and isinstance(node[f"{derived}_run3.root"], dict):
                entries.append(node[f"{derived}_run3.root"])
            for value in node.values():
                find(value)

    find(merge)
    assert len(entries) == 1
    assert entries[0]["inputs"] == [f"{c}_{year}.root" for c in components for year in RUN_PERIODS["run3"]]
    fastframes = yaml.safe_load((REPO / "FastFramesConfig/TtbarSingleLeptonCalibration.yml").read_text())
    samples = {s["name"]: s for s in fastframes["samples"]}
    for year in RUN_PERIODS["run3"]:
        assert samples[f"ttbar_nonallhad_Sherpa_{year}"]["dsids"] == [700809, 700810]
        assert samples[f"{dilepton}_{year}"]["dsids"] == dsids


@pytest.mark.parametrize("derived", DERIVED)
def test_derived_sample_can_be_the_pseudodata(tmp_path, derived):
    base = REPO / "Fit/settings/mc-mc/combined/tt-PP8_to_Sh__Z-ShxMG__Wc/combined.ini"
    text = base.read_text()
    maintained = "alternative = ttbar_nonallhad_SherpaSL_SherpaDL\n"
    assert text.count(maintained) == 1
    path = tmp_path / "fit.ini"
    path.write_text(text.replace(maintained, f"alternative = {derived}\n"))
    fit = read_settings(path, postprocess_root=tmp_path, output_root=tmp_path / "out")
    assert derived in fit.ttbar.observed
