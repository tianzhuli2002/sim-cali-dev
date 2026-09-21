import math

from plot_tools.sf_references import populate_reference_differences


def test_fit_only_and_reference_aware_pulls_are_distinct():
    row = {
        "sf": 1.10,
        "sf_error": 0.10,
        "reference_sf": 1.00,
        "reference_error": 0.20,
        "reference_type": "truth",
        "flavour": "l",
        "wp": "90",
    }

    out = populate_reference_differences(row)

    assert math.isclose(out["delta"], 0.10)
    assert math.isclose(out["pull_fit_uncertainty"], 1.0)
    assert math.isclose(
        out["pull_total_uncertainty"],
        0.10 / math.hypot(0.10, 0.20),
    )
    assert out["within_fit_1sigma"]
    assert out["within_fit_2sigma"]
    assert out["closure_eligible"]


def test_fit_only_closure_flags_outside_two_sigma():
    row = {
        "sf": 1.25,
        "sf_error": 0.10,
        "reference_sf": 1.00,
        "reference_error": 0.20,
        "reference_type": "truth",
        "flavour": "l",
        "wp": "90",
    }

    out = populate_reference_differences(row)

    assert math.isclose(out["pull_fit_uncertainty"], 2.5)
    assert not out["within_fit_1sigma"]
    assert not out["within_fit_2sigma"]
    assert out["closure_eligible"]


def test_fixed_point_is_not_fit_closure_eligible():
    row = {
        "sf": 1.0,
        "sf_error": 0.0,
        "reference_sf": 0.90,
        "reference_error": 0.10,
        "reference_type": "truth",
        "flavour": "l",
        "wp": "65",
    }

    out = populate_reference_differences(row)

    assert not out["closure_eligible"]
    assert math.isnan(out["pull_fit_uncertainty"])
    assert math.isnan(out["within_fit_1sigma"])
    assert math.isnan(out["within_fit_2sigma"])

    # Existing reference-aware pull remains defined.
    assert math.isfinite(out["pull"])
    assert math.isclose(out["pull_total_uncertainty"], out["pull"])


def test_missing_reference_is_not_closure_eligible():
    row = {
        "sf": 1.0,
        "sf_error": 0.1,
        "reference_sf": math.nan,
        "reference_error": math.nan,
        "reference_type": "truth",
        "flavour": "l",
        "wp": "90",
    }

    out = populate_reference_differences(row)

    assert not out["closure_eligible"]
    assert math.isnan(out["pull_fit_uncertainty"])
    assert math.isnan(out["pull_total_uncertainty"])
