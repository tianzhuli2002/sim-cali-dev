"""Physics checks of nested tag selection and exhaustive exclusive-rank shells."""
import unittest
from selection_catalogue import muon_tag_side_selections

SETTINGS=dict(baseline=dict(blep_min_wp=85,bhad_min_wp=77),
              variants=[dict(name='current_85_77',blep_min_wp=85,bhad_min_wp=77),
                        dict(name='both77',blep_min_wp=77,bhad_min_wp=77),
                        dict(name='bhad65',blep_min_wp=85,bhad_min_wp=65)],
              shells=[dict(name='bhad77to65',side='bhad',tight_wp=65),
                      dict(name='blep85to77',side='blep',tight_wp=77)])

class TagSideTest(unittest.TestCase):
    def test_exact_nested_partitions(self):
        selections={s.name:s for s in muon_tag_side_selections(SETTINGS)}
        for l in range(-1,8):
            for h in range(-1,8):
                base=selections['baseline'].accepts(l,h)
                self.assertEqual(base,selections['current_85_77'].accepts(l,h))
                self.assertEqual(int(base),int(selections['bhad65'].accepts(l,h))+int(selections['bhad77to65'].accepts(l,h)))
                self.assertEqual(int(base),int(selections['both77'].accepts(l,h))+int(selections['blep85to77'].accepts(l,h)))
    def test_unknown_wp_fails(self):
        settings={**SETTINGS,'baseline':dict(blep_min_wp=80,bhad_min_wp=77)}
        with self.assertRaisesRegex(ValueError,'Unknown tag-side WP'):muon_tag_side_selections(settings)
    def test_non_nested_shell_fails(self):
        settings={**SETTINGS,'shells':[dict(name='bad',side='bhad',tight_wp=85)]}
        with self.assertRaisesRegex(ValueError,'strictly inside'):muon_tag_side_selections(settings)
    def test_duplicate_name_fails(self):
        settings={**SETTINGS,'variants':[dict(name='baseline',blep_min_wp=85,bhad_min_wp=77)]}
        with self.assertRaisesRegex(ValueError,'unique'):muon_tag_side_selections(settings)

if __name__=='__main__':unittest.main()
