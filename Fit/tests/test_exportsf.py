"""exportsf: CDI round trip, exact AntiSF shift, covariance and table validation."""

import math
from types import SimpleNamespace

import numpy as np
import pytest

from config_tools.cdi import cdi_records
from config_tools.efficiency import AntiSF, sf_name
from config_tools.settings import FLAVOURS, TAGGED
from workflow_tools.export_sf import (antisf_component_shift, read_generator_table, total_covariance,
                                      write_cdi, write_covariance, write_uncertainties)

PT_BINS = ((20, 40), (40, 60))
EXPECTED = [sf_name(f, k, pt) for f in FLAVOURS for k in TAGGED for pt in PT_BINS]


def write_table(path, rows):
    path.write_text("sf,component,shift\n" + "".join(f"{s},{c},{v}\n" for s, c, v in rows))
    return path


def full_rows(components=("genA", "genB"), skip=None):
    return [(sf, c, 0.01 * (i + 1) * (1 if j == 0 else -2)) for j, c in enumerate(components)
            for i, sf in enumerate(EXPECTED) if (sf, c) != skip]


def toy_antisf():
    efficiencies = {"90": 0.30, "85": 0.20, "77": 0.15, "70": 0.10, "65": 0.05}
    return AntiSF("c", (20, 40), efficiencies, 0.20, {k: sf_name("c", k, (20, 40)) for k in TAGGED})


def test_round_trip_through_cdi_records(tmp_path):
    components = ["genA", "genB"]
    rows = []
    for index, pcbt in enumerate(("100", *TAGGED)):
        for pt in PT_BINS:
            rows.append({"flavour": "c", "pcbt": pcbt, "pt": pt, "sf": 1.0 + 0.05 * index, "stat": 0.02 * (1 + index),
                         "shifts": {"genA": 0.01 * (index + 1), "genB": -0.03 + 0.002 * index}})
    path = tmp_path / "c_toy.txt"
    write_cdi(path, "c", "GN2v01", rows, components)
    settings = SimpleNamespace(cdi=SimpleNamespace(base_dir=str(tmp_path), files={"c": str(path)}))
    for pcbt in ("100", *TAGGED):
        records = cdi_records(settings, "c", pcbt)
        written = [r for r in rows if r["pcbt"] == pcbt]
        assert len(records) == len(written) == len(PT_BINS)
        for record, row in zip(records, written):
            assert (record["pt_lo"], record["pt_hi"]) == row["pt"]
            assert record["sf"] == pytest.approx(row["sf"], rel=1e-9)
            expected = math.sqrt(row["stat"] ** 2 + sum((row["sf"] * s) ** 2 for s in row["shifts"].values()))
            assert record["err"] == pytest.approx(expected, rel=1e-9)
    # the uncertainty CSV total is the same quantity
    write_uncertainties(tmp_path / "u.csv", rows, components)
    lines = (tmp_path / "u.csv").read_text().splitlines()
    assert lines[0].split(",")[-3:] == ["genA", "genB", "total"]
    first = rows[0]
    assert float(lines[1].split(",")[-1]) == pytest.approx(cdi_records(settings, "c", "100")[0]["err"], rel=1e-9)
    assert first["pcbt"] == "100"


def test_antisf_component_shift_is_analytic():
    antisf = toy_antisf()
    sf = {"90": 1.05, "85": 0.98, "77": 1.10, "70": 0.90, "65": 1.20}
    delta = {"90": 0.02, "85": -0.04, "77": 0.07, "70": 0.0, "65": -0.10}
    nominal = antisf.evaluate(sf, sf_errors={k: 0.0 for k in TAGGED})[0]
    analytic = -sum(antisf.efficiencies[k] * sf[k] * delta[k] for k in TAGGED) / (antisf.untagged_efficiency * nominal)
    assert antisf_component_shift(antisf, sf, delta) == pytest.approx(analytic, rel=1e-9)


def test_covariance_is_stat_plus_fully_correlated_components(tmp_path):
    sf = [1.1, 0.9]
    stat = np.array([[0.04, 0.01], [0.01, 0.09]])
    shifts = {"genA": [0.05, -0.02], "genB": [0.0, 0.10]}
    total = total_covariance(stat, sf, shifts)
    v_a, v_b = np.array([1.1 * 0.05, 0.9 * -0.02]), np.array([0.0, 0.9 * 0.10])
    assert np.array_equal(total, stat + np.outer(v_a, v_a) + np.outer(v_b, v_b))
    for k in range(2):
        assert total[k, k] == pytest.approx(stat[k, k] + v_a[k] ** 2 + v_b[k] ** 2, rel=1e-12)
    write_covariance(tmp_path / "cov.csv", ["SFa", "SFb"], total)
    assert (tmp_path / "cov.csv").read_text().splitlines()[0] == ",SFa,SFb"


def test_valid_table_is_read(tmp_path):
    components, shifts = read_generator_table(write_table(tmp_path / "t.csv", full_rows()), EXPECTED)
    assert components == ["genA", "genB"] and len(shifts) == 2 * len(EXPECTED)


def test_missing_entry_fails_naming_it(tmp_path):
    skip = (EXPECTED[7], "genB")
    path = write_table(tmp_path / "t.csv", full_rows(skip=skip))
    with pytest.raises(ValueError, match=f"genB.*{EXPECTED[7]}"):
        read_generator_table(path, EXPECTED)


def test_nan_shift_fails_naming_it(tmp_path):
    rows = full_rows()
    rows[3] = (rows[3][0], rows[3][1], "nan")
    with pytest.raises(ValueError, match=f"row 5.*{rows[3][0]}.*{rows[3][1]}.*non-finite"):
        read_generator_table(write_table(tmp_path / "t.csv", rows), EXPECTED)


def test_unknown_sf_fails_naming_it(tmp_path):
    rows = full_rows() + [("SFc_pcbt85_999_1000", "genA", 0.0)]
    with pytest.raises(ValueError, match="SFc_pcbt85_999_1000.*genA.*not a tagged SF"):
        read_generator_table(write_table(tmp_path / "t.csv", rows), EXPECTED)


def test_duplicate_row_fails_naming_it(tmp_path):
    rows = full_rows() + [(EXPECTED[2], "genA", 0.0)]
    with pytest.raises(ValueError, match=f"{EXPECTED[2]}.*genA.*duplicate"):
        read_generator_table(write_table(tmp_path / "t.csv", rows), EXPECTED)


def test_missing_column_fails(tmp_path):
    path = tmp_path / "t.csv"
    path.write_text("sf,component\nSFb_pcbt90_20_40,genA\n")
    with pytest.raises(ValueError, match="columns must be exactly"):
        read_generator_table(path, EXPECTED)


def test_uncorrelated_component_is_usys_and_diagonal(tmp_path):
    """A component named *_MCstat is written as usys and enters the covariance as a diagonal term only."""
    from workflow_tools.export_sf import total_covariance, uncorrelated, write_cdi
    assert uncorrelated("gen_MCstat") and uncorrelated("x_stat") and not uncorrelated("gen")
    cov = total_covariance(np.zeros((2, 2)), [1.0, 2.0], {"gen": [0.1, 0.1], "gen_MCstat": [0.05, 0.05]})
    v = np.array([0.1, 0.2]); m = np.array([0.05, 0.1])
    assert np.allclose(cov, np.outer(v, v) + np.diag(m * m), rtol=0, atol=1e-15)
    rows = [{"pcbt": "85", "pt": (20, 40), "sf": 1.0, "stat": 0.01, "shifts": {"gen": 0.1, "gen_MCstat": 0.05}}]
    path = tmp_path / "c_x.txt"
    write_cdi(path, "c", "GN2v01", rows, ["gen", "gen_MCstat"])
    text = path.read_text()
    assert "usys(gen_MCstat," in text and "    sys(gen," in text


def test_antisf_uncorrelated_component_is_quadrature():
    """For a per-bin-independent component, the AntiSF shift is the quadrature of the single-bin propagations."""
    from workflow_tools.export_sf import antisf_component_shift
    from config_tools.settings import TAGGED

    class Toy:
        flavour, pt = "c", (20, 40)
        eff = {k: 0.05 * (i + 1) for i, k in enumerate(TAGGED)}
        e0 = 1 - sum(eff.values())

        def evaluate(self, sf, sf_errors=None):
            return ((1 - sum(self.eff[k] * sf[k] for k in TAGGED)) / self.e0,)

    toy = Toy(); sf = {k: 1.0 for k in TAGGED}; d = {k: 0.02 for k in TAGGED}
    single = [antisf_component_shift(toy, sf, {j: (d[k] if j == k else 0.0) for j in TAGGED}) for k in TAGGED]
    analytic = math.sqrt(sum((toy.eff[k] * d[k] / toy.e0) ** 2 for k in TAGGED))
    assert abs(math.sqrt(sum(x * x for x in single)) - analytic) < 1e-12
