"""Pure-Python tests for validated pseudo-data idempotency metadata."""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace
import sys
import unittest

REPO = Path(__file__).resolve().parents[1]
FIT_SRC = REPO / "Fit" / "src"
if str(FIT_SRC) not in sys.path:
    sys.path.insert(0, str(FIT_SRC))

from root_tools import trex_pseudodata as pseudo  # noqa: E402


class _Axis:
    def __init__(self, edges):
        self.edges = tuple(edges)

    def GetNbins(self):
        return len(self.edges) - 1

    def GetBinLowEdge(self, index):
        return self.edges[index - 1]

    def GetBinUpEdge(self, index):
        return self.edges[index]


class _Histogram:
    def __init__(self, values=(1.0, 2.0, 3.0), errors=(0.1, 0.2, 0.3)):
        self.values = tuple(values)
        self.errors = tuple(errors)
        self.axis = _Axis((0.0, 1.0))

    def InheritsFrom(self, name):
        return name == "TH1"

    def ClassName(self):
        return "TH1D"

    def GetDimension(self):
        return 1

    def GetNcells(self):
        return len(self.values)

    def GetXaxis(self):
        return self.axis

    def GetYaxis(self):
        return self.axis

    def GetZaxis(self):
        return self.axis

    def GetBinContent(self, cell):
        return self.values[cell]

    def GetBinError(self, cell):
        return self.errors[cell]


class _Named:
    def __init__(self, payload):
        self.payload = payload

    def GetTitle(self):
        return json.dumps(self.payload, sort_keys=True)


class _RootFile:
    def __init__(self, payload, objects):
        self.objects = dict(objects)
        self.objects[pseudo.METADATA_KEY] = _Named(payload)

    def Get(self, path):
        return self.objects.get(path)


class PseudodataMetadataPolicyTests(unittest.TestCase):
    def _fixture(self):
        changed = _Histogram()
        preserved = _Histogram(values=(4.0, 5.0, 6.0))
        payload = {
            "mode": "round",
            "data_samples": ["data"],
            "negative_bins": "error",
            "flow_bins": "exclude",
            "changed_objects": ["data/nominal/h"],
            "changed_object_count": 1,
            "after_fingerprints": {
                "data/nominal/h": pseudo.histogram_fingerprint(changed),
            },
            "preserved_fingerprints": {
                "data/original/h": pseudo.histogram_fingerprint(preserved),
            },
        }
        root_file = _RootFile(payload, {
            "data/nominal/h": changed,
            "data/original/h": preserved,
        })
        args = SimpleNamespace(
            mode="round", negative_bins="error", flow_bins="exclude"
        )
        return payload, root_file, args

    def test_exact_existing_transformation_is_valid(self):
        _, root_file, args = self._fixture()
        metadata = pseudo.validate_existing_pseudodata(
            root_file, Path("example.root"), args, ("data",)
        )
        self.assertEqual(metadata["mode"], "round")

    def test_changed_request_is_rejected(self):
        _, root_file, args = self._fixture()
        args.mode = "poisson"
        with self.assertRaisesRegex(RuntimeError, "request differs"):
            pseudo.validate_existing_pseudodata(
                root_file, Path("example.root"), args, ("data",)
            )

    def test_mutated_transformed_histogram_is_rejected(self):
        _, root_file, args = self._fixture()
        root_file.objects["data/nominal/h"] = _Histogram(values=(9.0, 2.0, 3.0))
        with self.assertRaisesRegex(RuntimeError, "fingerprint mismatch"):
            pseudo.validate_existing_pseudodata(
                root_file, Path("example.root"), args, ("data",)
            )

    def test_mutated_preserved_histogram_is_rejected(self):
        _, root_file, args = self._fixture()
        root_file.objects["data/original/h"] = _Histogram(values=(7.0, 5.0, 6.0))
        with self.assertRaisesRegex(RuntimeError, "fingerprint mismatch"):
            pseudo.validate_existing_pseudodata(
                root_file, Path("example.root"), args, ("data",)
            )


if __name__ == "__main__":
    unittest.main()
