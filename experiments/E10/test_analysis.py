"""Synthetic checks. Run inside this directory with python3 -m unittest."""
import unittest

import numpy as np
import pandas as pd

from analyse import build_tables, compare, exact_permutation


def example():
    rows = []
    for animal, genotype, aliquot, offset in [
        ("A", "wt", "a", 0), ("B", "wt", "b", 0), ("C", "del", "c", 1),
        ("D", "del", "d1", 1), ("D", "del", "d2", 3), ("E", "?", "e", 20),
    ]:
        for gene, values in [("Tbp", [27.0, 27.0]),
                             ("Nr0b1", [28.0 + offset] * 2),
                             ("Sox9", [29.0, np.nan]),
                             ("Wnt4", [26.0, 28.1])]:
            for value in values:
                rows.append(dict(day=13, plate="p", animal=animal, aliquot=aliquot,
                                 sex="XY", genotype=genotype, gene=gene, ntc=0,
                                 well=str(len(rows)), cq=value))
    return pd.DataFrame(rows)


class AnalysisTests(unittest.TestCase):
    def test_reference_and_split_aliquots(self):
        animals, qc = build_tables(example())
        out = compare(animals, [13])
        row = out.query("rule=='strict' & gene=='Nr0b1' & stratum=='XY'").iloc[0]
        self.assertEqual((row.n_a, row.n_b), (2, 2))
        self.assertAlmostEqual(row.effect_cycles, -1.5)
        self.assertAlmostEqual(row.exact_p, 1 / 3)
        self.assertEqual(qc.set_index("gene").loc["Sox9", "partial_or_failed"], 6)
        self.assertEqual(qc.set_index("gene").loc["Wnt4", "discordant"], 6)
        strict = animals[animals["mode"] == "strict"]
        self.assertEqual(set(strict.gene), {"Nr0b1"})
        self.assertEqual(set(animals.gene), {"Wnt4", "Nr0b1"})

    def test_failed_reference_removes_match(self):
        frame = example()
        frame.loc[(frame.animal == "B") & (frame.gene == "Tbp"), "cq"] = np.nan
        animals, _ = build_tables(frame)
        self.assertNotIn("B", set(animals.animal))
        out = compare(animals, [13])
        self.assertTrue(out.effect_cycles.isna().all())

    def test_permutation_ties(self):
        self.assertEqual(exact_permutation(np.ones(3), np.ones(2)), 1)


if __name__ == "__main__":
    unittest.main()
