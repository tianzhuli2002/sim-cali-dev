"""Direct contract tests for the maintained Postprocess job registries."""

from __future__ import annotations

import importlib
import unittest

from postprocess_jobs import (
    PRODUCTION_JOBS,
    resolve_diagnostic_job,
    resolve_production_job,
)


from postprocess_diagnostic_jobs import DIAGNOSTIC_JOBS

PRODUCTION_EXPECTED = {
    "map-templates": (None, "Preserve explicit Zll flavour/pT/PCBT yields and conditional templates; atomic output.", {"zll"}),
    "merge": (
        "merge",
        "Read configured FastFrames shards; write all/ ROOT files; modifies ROOT; no truth required.",
        {"ttbar", "zll"},
    ),
    "make-inputs": (
        "split",
        "Read all/; atomically write splitByPt/ ROOT files; modifies ROOT; no truth required.",
        {"ttbar", "zll"},
    ),
    "check": (
        None,
        "Read all/ or splitByPt/; validate only; no ROOT modification; truth not required.",
        {"ttbar", "zll"},
    ),
}

DIAGNOSTIC_EXPECTED = {
    "flavour-fractions": (
        "flavour_fractions",
        "Read all/; write diagnostics tables/plots; no ROOT modification; truth required.",
        {"ttbar", "zll"},
    ),
    "sv-mass": (
        "sv_mass",
        "Read all/; write diagnostics plots; no ROOT modification; truth required.",
        {"ttbar", "zll"},
    ),
    "per-flavour-plots": (
        "per_flavour",
        "Read all/; write per-flavour plots; no ROOT modification; truth required.",
        {"ttbar", "zll"},
    ),
    "alt-nom": (
        "alt_nom_plots",
        "Read all/; write nominal/alternative plots; no ROOT modification; truth required.",
        {"ttbar", "zll"},
    ),
    "flavour-yields": (
        "flavour_yields",
        "Read all/; write Zll flavour-yield plots; no ROOT modification; truth required.",
        {"zll"},
    ),
    "b-enh-diagnostics": (
        "b_enhanced_diagnostics",
        "Produce b-enhanced selection, flavour-composition, generator-modelling and continuous W anti-tag score diagnostics.",
        {"ttbar"},
    ),
    "probe-diagnostics": (
        "probe_diagnostics",
        "Project compact GN2 diagnostic parents and exact selection/score partitions.",
        {"ttbar", "zll"},
    ),
    "probe-score-plots": (
        "probe_diagnostics",
        "Render compact TREx-like probe score composition and threshold-selection plots.",
        {"ttbar", "zll"},
    ),
    "score-study": (
        "probe_diagnostics",
        "Read compact parents once per sample and write charm/light score-study plots and tables; never modifies ROOT inputs.",
        {"ttbar", "zll"},
    ),
}


class PostprocessJobRegistryTests(unittest.TestCase):
    def test_exact_public_registry_contract(self):
        self.assertEqual(list(PRODUCTION_JOBS), list(PRODUCTION_EXPECTED))
        self.assertEqual(list(DIAGNOSTIC_JOBS), list(DIAGNOSTIC_EXPECTED))

        for registry, expected in (
            (PRODUCTION_JOBS, PRODUCTION_EXPECTED),
            (DIAGNOSTIC_JOBS, DIAGNOSTIC_EXPECTED),
        ):
            for name, (config_section, description, topologies) in expected.items():
                with self.subTest(registry=registry, job=name):
                    spec = registry[name]
                    self.assertEqual(spec.name, name)
                    self.assertEqual(spec.config_section, config_section)
                    self.assertEqual(spec.description, description)
                    self.assertEqual(set(spec.topologies), topologies)
                    self.assertTrue(spec.description)
                    self.assertTrue(callable(spec.handler))

    def test_registry_names_are_unique_and_disjoint(self):
        names = list(PRODUCTION_JOBS) + list(DIAGNOSTIC_JOBS)
        self.assertEqual(len(names), len(set(names)))
        self.assertTrue(set(PRODUCTION_JOBS).isdisjoint(DIAGNOSTIC_JOBS))

    def test_important_jobs_resolve_and_point_to_owned_modules(self):
        for name in ("merge", "make-inputs", "check"):
            self.assertIs(resolve_production_job(name), PRODUCTION_JOBS[name])
        for name in (
            "b-enh-diagnostics",
            "probe-diagnostics",
            "probe-score-plots",
            "score-study",
        ):
            self.assertIs(resolve_diagnostic_job(name), DIAGNOSTIC_JOBS[name])

        self.assertEqual(PRODUCTION_JOBS["merge"].handler.__module__, "postprocess_production")
        self.assertEqual(PRODUCTION_JOBS["make-inputs"].handler.__module__, "postprocess_production")
        self.assertEqual(PRODUCTION_JOBS["check"].handler.__module__, "postprocess_validation")
        for name in DIAGNOSTIC_JOBS:
            self.assertEqual(
                DIAGNOSTIC_JOBS[name].handler.__module__,
                "postprocess_diagnostics",
            )

    def test_facade_and_entrypoint_imports_are_light_and_acyclic(self):
        for name in (
            "postprocess_jobs",
            "postprocess_production",
            "postprocess_diagnostics",
            "runPostprocessing",
            "runDiagnostics",
        ):
            with self.subTest(module=name):
                self.assertIsNotNone(importlib.import_module(name))


if __name__ == "__main__":
    unittest.main(verbosity=2)
