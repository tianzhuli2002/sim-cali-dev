"""Names of the W-pair charm abundances ([normalisation.wprobe] charm)."""
import pytest

from config_tools.normfactor_semantics import describe_normfactor


@pytest.mark.parametrize("pair", ["cl", "lc"])
def test_charm_abundance_description(pair):
    d = describe_normfactor(f"Norm_W_charm_{pair}_140_400")
    assert (d.topology, d.category, d.parameter_kind) == ("muon_wprobe", pair, "pair_abundance")
    assert (d.pt_low, d.pt_high, d.second_pt_low) == (140, 400, None)


def test_other_pairs_have_no_abundance():
    with pytest.raises(ValueError):
        describe_normfactor("Norm_W_charm_cc_140_400")


def test_electron_rates_keep_the_meaning_of_the_muon_ones():
    e, m = describe_normfactor("Norm_We_lcl_140_400_20_40"), describe_normfactor("Norm_W_lcl_140_400_20_40")
    assert (e.topology, e.family) == ("electron_wprobe", "Norm_We_lcl")
    assert (e.category, e.parameter_kind, e.pt_low, e.second_pt_high) == (m.category, m.parameter_kind, m.pt_low, m.second_pt_high)
