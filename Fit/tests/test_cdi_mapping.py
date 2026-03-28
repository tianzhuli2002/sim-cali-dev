import os
import sys

proj_root = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
sys.path.insert(0, os.path.join(proj_root, 'src'))

from plot_tools.readCDI import map_light_pt_to_cdi_range, get_cdi_sf_for_light_bin_from_path


def test_map_ranges():
    # light bins -> expected CDI ranges
    assert map_light_pt_to_cdi_range(20, 50, 'b') == (20, 40)
    assert map_light_pt_to_cdi_range(50, 100, 'b') == (40, 60)
    assert map_light_pt_to_cdi_range(100, 150, 'b') == (60, 140)
    assert map_light_pt_to_cdi_range(150, 300, 'b') == (140, 400)
    assert map_light_pt_to_cdi_range(300, 500, 'b') == (140, 400)

    assert map_light_pt_to_cdi_range(20, 50, 'c') == (20, 40)
    assert map_light_pt_to_cdi_range(150, 300, 'c') == (140, 250)
    assert map_light_pt_to_cdi_range(350, 1000, 'c') == (140, 250)


def test_read_real_cdi_file():
    base_dir = os.path.abspath(os.path.join(proj_root, 'comb_CDI', 'CalibrationResults', 'analyses', '2025-RUN3-MC23-official'))
    b_rel = 'bjets/ttbar_pdf/continuous/btag_ttbarPDF_v1.0_24-2-02_GN2v01_FixedCutBEff_Continuous_17Oct2024_RUN3-updated-formatted.txt'
    c_rel = 'cjets/ttbarC/continuous/ttbar1+2lepC_GN2v01_FixedCutBEff_PFlow_Continuous_4bins_RUN3_25Sep24-updated-formatted.txt'

    # Sanity: files must exist in the repo for this test to run
    assert os.path.exists(os.path.join(base_dir, b_rel))
    assert os.path.exists(os.path.join(base_dir, c_rel))

    sf_b = get_cdi_sf_for_light_bin_from_path(base_dir, b_rel, 'b', '70', 20, 50)
    sf_c = get_cdi_sf_for_light_bin_from_path(base_dir, c_rel, 'c', '70', 20, 50)

    assert sf_b is not None
    assert sf_c is not None
    assert isinstance(sf_b, float)
    assert isinstance(sf_c, float)
