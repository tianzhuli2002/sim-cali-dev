"""Physical contracts for declarative bLep parent/complement odds transfers."""
from pathlib import Path
import configparser
import fnmatch
import tempfile
import unittest
from unittest.mock import patch

from config_tools import legacy_settings as arguments_utils, blep_model, fit_yield_contract, parameter_policy
from config_tools import region_renderer, sample_renderer, sf_samples

ROOT = Path(__file__).resolve().parents[1]
SETTINGS = ROOT / "Fit/settings/fullstat_run3/experimental/ttbar_sherpa_blep_complement_validation.ini"
EXPECTED = {"WAntiMigration_b", "WAntiMigration_c_20_40",
            *(f"WAntiMigration_l_{pt}" for pt in ("20_40", "40_60", "60_140", "140_400"))}


def parse(changes=()):
    config = configparser.ConfigParser(interpolation=None)
    config.read(SETTINGS)
    for section, key, value in changes:
        config[section][key] = value
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "settings.ini"
        with path.open("w") as stream:
            config.write(stream)
        parser = arguments_utils.parser_arguments()
        return arguments_utils.args_from_config(parser.parse_args(["--settings", str(path)]), parser)


class BlepWMaxTransferTests(unittest.TestCase):
    def test_six_parameter_scope_and_existing_policies(self):
        args = parse()
        specs = blep_model.transfer_specs(args.blep_wmax_transfer, (20, 40, 60, 140, 400))
        self.assertEqual({spec.name for spec in specs}, EXPECTED)
        self.assertEqual(len(next(spec for spec in specs if spec.name == "WAntiMigration_b").children), 4)
        args = parse((("normalisation.blep_wmax_transfer", "charm", "gaussian:20%"),))
        self.assertEqual(args.blep_wmax_transfer.policies["c"].tau, 5)

    def test_invalid_combinations(self):
        for changes in (
            (("region_partition.blep_wmax", "enabled", "false"),),
            (("regions", "blep_selection", "WAnti90"),),
            (("normalisation.blep_wmax_transfer", "boundary", "85"),),
            (("normalisation.blep_wmax_transfer", "charm_pt_bins", "[20,50]"),),
            (("normalisation.blep_wmax_transfer", "parameterisation", "multiply_selected_only"),),
            (("normalisation.blep_wmax_transfer", "bottom_pt_bins", "[20,40]"),),
            (("normalisation.blep_wmax_transfer", "light_pt_bins", "[20,60,140,400]"),),
            (("normalisation.blep", "model", "independent_children"),),
            (("region_split.blep_charm", "wmax_categories", "absent"),),
        ):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                args = parse(changes)
                blep_model.transfer_specs(args.blep_wmax_transfer, (20, 40, 60, 140, 400))

    def test_total_preservation_for_every_family_and_bounds(self):
        args = parse()
        for spec in blep_model.transfer_specs(args.blep_wmax_transfer, (20, 40, 60, 140, 400)):
            for pt in spec.children:
                for p in (0.1, 0.45149695119767386, 0.81079175882691834, 0.95):
                    for r in (0.3, 0.77, 1, 1.9, 3):
                        a, x = blep_model.odds_weights(p, r)
                        self.assertAlmostEqual(100*p*a + 100*(1-p)*x, 100, places=12)
                        self.assertAlmostEqual((p*a/((1-p)*x))/(p/(1-p)), r, places=12)
        for p, r in ((0, 1), (1, 1), (0.5, 0), (float("nan"), 1)):
            with self.assertRaises(ValueError):
                blep_model.odds_weights(p, r)

    def test_shared_attachments_and_mlb_replacement(self):
        args = parse()
        samples = sample_renderer.build_samples(args)
        regions = {block["Region"] for block in region_renderer.build_regions(args)}
        a = "WMax2_lt_WP90"
        x = "WMax2_ge_WP90"
        self.assertIn(f"B_ENHANCED_PASSPCBT90_20_40_{x}", regions)
        self.assertNotIn(f"B_ENHANCED_PASSPCBT90_20_40_{a}", regions)
        self.assertFalse(any("SCORE_PCBT90" in region and region.endswith(x) for region in regions))
        for flavour, prefix in (("b", "b"), ("c", "c"), ("l", "light")):
            value = sf_samples.pt_binned_samples_list(args, "SF", args.jet_pt,
                                                      [prefix + "_jets_pass"], flavour, 20, 40, "77")
            self.assertEqual(set(value.split(", ")), {f"{prefix}_jets_pass_pcbt77_20_40_{side}" for side in (a, x)})
            sf = blep_model.attach_shared_background_factors(
                [{'NormFactor':f'SF{flavour}_pcbt77_20_40','Samples':value}], samples)
            self.assertEqual(set(sf[0]['Samples'].split(', ')),
                             {f'{bg}{prefix}_jets_pass_pcbt77_20_40_{side}'
                              for side in (a,x) for bg in ('',blep_model.BACKGROUND_PREFIX)})
        with patch.object(blep_model, "transfer_source_points", return_value={"nominal": ((70, 7), (30, 3))}):
            factors = parameter_policy.build_blep_norm_factors(args, sample_blocks=samples)
        factors = blep_model.attach_shared_background_factors(factors, samples)
        self.assertEqual({f["NormFactor"] for f in factors if f["NormFactor"].startswith("WAntiMigration_")}, EXPECTED)
        self.assertEqual(sum(f["NormFactor"].startswith("WAntiMigrationCorr_") for f in factors), 18)
        parents = [f for f in factors if f["NormFactor"].startswith("Norm_bLep_")]
        self.assertEqual(len(parents), 10)
        selected = {sample["Sample"] for sample in samples if sample["Type"] != "DATA" and "WMax" in sample["Sample"]}
        for sample in selected:
            attached = [f for f in parents if any(fnmatch.fnmatchcase(sample, p.strip()) for p in f["Samples"].split(","))]
            self.assertEqual(len(attached), 1, sample)
        for spec in blep_model.transfer_specs(args.blep_wmax_transfer, (20, 40, 60, 140, 400)):
            for pt in spec.children:
                groups = blep_model.transfer_sample_groups(args, spec, pt, samples)
                for group in groups:
                    self.assertEqual(sum("fail_split_mLB_" in record["sample_block"] for record in group), 4)
                    self.assertTrue(all(record["sample_block"] in selected for record in group))
        for f in factors:
            if f["NormFactor"] in EXPECTED:
                self.assertEqual((f["Nominal"], f["Min"], f["Max"]), (1, 0.3, 3))
                self.assertNotIn("Tau", f)

    def test_process_owned_migration_and_background_invariance(self):
        args = parse()
        samples = sample_renderer.build_samples(args)
        by_name = {s['Sample']: s for s in samples}
        primary = 'ttbar_nonallhad_Sherpa_run3'
        with patch.object(blep_model, 'transfer_source_points', return_value={'nominal': ((70, 7), (30, 3))}):
            factors = parameter_policy.build_blep_norm_factors(args, sample_blocks=samples)
        factors = blep_model.attach_shared_background_factors(factors, samples)
        for sample in samples:
            if 'WMax2_' not in sample['Sample'] or sample['Type'] == 'DATA':
                continue
            is_background = sample['Sample'].startswith(blep_model.BACKGROUND_PREFIX)
            self.assertEqual(primary in sample['HistoFiles'].split(', '), not is_background)
            attached = [f for f in factors if any(fnmatch.fnmatchcase(sample['Sample'], p.strip())
                                                   for p in f['Samples'].split(','))]
            if is_background:
                self.assertFalse(any(f['NormFactor'].startswith('WAntiMigration') for f in attached))
                original = by_name[sample['Sample'].removeprefix(blep_model.BACKGROUND_PREFIX)]
                self.assertEqual(sample['HistoNames'], original['HistoNames'])
                self.assertEqual(sample['Regions'], original['Regions'])
            self.assertEqual(sum(f['NormFactor'].startswith('Norm_bLep_') for f in attached), 1)
        no_transfer = parse((('normalisation.blep_wmax_transfer', 'enabled', 'false'),))
        self.assertEqual(samples, sample_renderer.build_samples(no_transfer))
        migration = {f['NormFactor']: f for f in factors if f['NormFactor'].startswith('WAntiMigration')}
        specs = blep_model.transfer_specs(args.blep_wmax_transfer, (20, 40, 60, 140, 400))
        for r in (.3, .77, 1, 1.9, 3):
            for spec in specs:
                for pt in spec.children:
                    weights = []
                    for side in ('A', 'X'):
                        block = migration[f'WAntiMigrationCorr_{side}_{spec.flavour}_{pt[0]}_{pt[1]}']
                        weight = eval(block['Expression'].split(':')[0], {'__builtins__': {}}, {spec.name: r})
                        weights.append(weight*r if side == 'A' else weight)
                    self.assertAlmostEqual(70*weights[0]+30*weights[1], 100, places=12)

    def test_truth_is_odds_not_selected_yield_ratio(self):
        args = parse()
        spec = blep_model.transfer_specs(args.blep_wmax_transfer, (20, 40, 60, 140, 400))[1]
        source = {"nominal": ((70, 7), (30, 3)), "alt": ((60, 6), (40, 4))}
        with patch.object(blep_model, "transfer_source_points", return_value=source):
            point = blep_model.transfer_truth_point(args, spec)
        self.assertAlmostEqual(point["ratio"], (60/40)/(70/30))
        self.assertGreater(point["ratio_error"], 0)

    def test_disabled_transfer_keeps_existing_parent_model(self):
        args = parse((("normalisation.blep_wmax_transfer", "enabled", "false"),))
        self.assertIsNone(args.blep_wmax_transfer)
        samples = sample_renderer.build_samples(args)
        factors = parameter_policy.build_blep_norm_factors(args, sample_blocks=samples)
        self.assertEqual(len(factors), 10)
        self.assertFalse(any("Migration" in f["NormFactor"] for f in factors))

    def test_yield_cache_tracks_attachment_contents(self):
        args = parse()
        blocks = [{"Sample": "same", "HistoNames": "first"}]
        def records(*_args, **kwargs):
            return [{"histogram_path": kwargs["sample_blocks"][0]["HistoNames"]}]
        def sums(_args, _source, histograms):
            return (1 if histograms[0]["histogram_path"] == "first" else 2), 1
        fit_yield_contract._ELECTRON_CACHE.clear()
        with patch.object(fit_yield_contract, "electron_pcbt_histogram_records", side_effect=records), patch.object(fit_yield_contract, "sum_histogram_records", side_effect=sums):
            first = fit_yield_contract.electron_pcbt_bin_points(args, "source", "b", 20, 40, blocks)
            blocks[0]["HistoNames"] = "second"
            second = fit_yield_contract.electron_pcbt_bin_points(args, "source", "b", 20, 40, blocks)
        self.assertEqual(first["77"][0], 1)
        self.assertEqual(second["77"][0], 2)

    def test_source_truth_counts_process_owned_histogram_once(self):
        args = parse()
        blocks = [dict(Sample='primary', Type='BACKGROUND', HistoNames='pTSplits/r/h', HistoFiles='ttbar'),
                  dict(Sample='background', Type='BACKGROUND', HistoNames='pTSplits/r/h', HistoFiles='other')]
        with patch.object(fit_yield_contract, '_config_normfactor_patterns', return_value=['*']):
            records = fit_yield_contract.normfactor_histogram_records(
                args, 'Norm_bLep_b_20_140', blocks, source_sample='ttbar')
        self.assertEqual([r['sample_block'] for r in records], ['primary'])


if __name__ == "__main__":
    unittest.main(verbosity=2)
