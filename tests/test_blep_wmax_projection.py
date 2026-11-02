"""Normal Postprocess publishes exactly supported, exhaustive WMax inputs."""
from pathlib import Path
import tempfile
import unittest
import yaml

from blep_wmax_projection import project_blep_wmax
from postprocess_context import ConfigError
from postprocess_legacy import load_context
from tools.generate_synthetic_ttbar_parents import generate

REPO = Path(__file__).resolve().parents[1]


class WMaxProjectionTests(unittest.TestCase):
    def test_source_partition_and_saved_bins_close_for_mc_and_data(self):
        import ROOT
        for is_data in (False, True):
            with self.subTest(is_data=is_data), tempfile.TemporaryDirectory() as directory:
                source_path = Path(directory)/'source.root'
                generate(source_path, is_data=is_data)
                source = ROOT.TFile.Open(str(source_path), 'READ')
                output_path = Path(directory)/'output.root'
                output = ROOT.TFile.Open(str(output_path), 'RECREATE')
                written = project_blep_wmax(source, output, is_data, (('90',),),
                                            (20,40), write=True)
                output.Close()
                output = ROOT.TFile.Open(str(output_path), 'READ')
                checked = project_blep_wmax(source, output, is_data, (('90',),), (20,40))
                self.assertEqual(written, checked)
                self.assertEqual(checked['histogram_objects'], 18 if is_data else 72)
                self.assertGreater(checked['closure_checks'], checked['histogram_objects'])
                output.Close(); source.Close()

    def test_explicit_supported_configuration_and_invalid_geometry(self):
        path = REPO/'Postprocess/configs/archive/ttbar_wprobe_primitives.yml'
        context = load_context(path)
        self.assertEqual(context.split_settings('ttbar')['blep_wmax_partitions'], [['90']])
        config = yaml.safe_load(path.read_text())
        for entries, selections in (([['85']], ['base']), ([['90']], ['WAnti90']),
                                     ([['90'],['90']], ['base'])):
            with self.subTest(entries=entries, selections=selections), tempfile.TemporaryDirectory() as directory:
                split=config['jobs']['split']['ttbar']
                split['blep_wmax_partitions']=entries; split['derived_selections']=selections
                invalid=Path(directory)/'invalid.yml';invalid.write_text(yaml.safe_dump(config))
                with self.assertRaises(ConfigError):load_context(invalid)


if __name__ == '__main__':unittest.main()
