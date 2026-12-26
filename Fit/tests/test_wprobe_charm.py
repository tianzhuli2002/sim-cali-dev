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
