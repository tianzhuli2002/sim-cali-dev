"""Rich ordered-score scope stays separate from the PCBT65 discriminator."""
import unittest
from types import SimpleNamespace
from selection_catalogue import (require_wprobe_score_parent_pair,
    require_raw_gn2_parent_pair, score_child_token, score_category_tokens, wprobe_score_label)
from Postprocess.ttbar_projection import _wprobe_score_category_selections


class ScoreScopeTests(unittest.TestCase):
    def test_retained_ordered_and_scalar_pilots(self):
        for score in ('ordered_c_vs_light', 'exact1c_vs_ll'):
            mode = 'ordered' if score == 'ordered_c_vs_light' else 'binary'
            category = score_category_tokens(wprobe_score_label(score), mode, (0.7,))[0]
            for parent in ('100x77', '77x100', '100x65', '65x100'):
                self.assertEqual(require_wprobe_score_parent_pair(score, parent), parent)
                self.assertTrue(score_child_token(score, parent, mode, (0.7,), category))

    def test_original_domains_retained_and_unsupported_pairs_rejected(self):
        self.assertEqual(require_wprobe_score_parent_pair('ordered_c_vs_light', '100x90'), '100x90')
        self.assertEqual(require_wprobe_score_parent_pair('ordered_c_vs_light', '65x85'), '65x85')
        for score in ('ordered_c_vs_light', 'exact1c_vs_ll'):
            with self.assertRaises(ValueError):
                require_wprobe_score_parent_pair(score, '65x65')
        with self.assertRaises(ValueError):
            require_wprobe_score_parent_pair('exact1c_vs_ll', '65x85')
        with self.assertRaises(ValueError):
            require_raw_gn2_parent_pair('100x77')

    def test_counted_ordered_categories_merge_only_lc_and_cl(self):
        mode = 'ordered_count'
        categories = score_category_tokens(
            wprobe_score_label('ordered_c_vs_light'), mode, (0.7,)
        )
        self.assertEqual(len(categories), 4)
        self.assertTrue(categories[0].endswith('_count0_t0p70'))
        self.assertTrue(categories[1].endswith('_count1_t0p70'))
        self.assertTrue(categories[2].endswith('_count2_t0p70'))
        spec = SimpleNamespace(score='ordered_c_vs_light', mode=mode, edges=(0.7,))
        self.assertEqual(len(_wprobe_score_category_selections(spec, 0)), 1)
        one_charm = _wprobe_score_category_selections(spec, 1)
        self.assertEqual(len(one_charm), 2)
        self.assertEqual(
            tuple(tuple(selector[2:] for selector in group[1]) for group in one_charm),
            (((0.0, 0.7), (0.7, 1.0)), ((0.7, 1.0), (0.0, 0.7))),
        )
        self.assertEqual(len(_wprobe_score_category_selections(spec, 2)), 1)
        self.assertEqual(len(_wprobe_score_category_selections(spec, 3)), 1)


if __name__ == '__main__':
    unittest.main()
