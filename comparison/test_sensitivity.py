"""Run from the repository root: python comparison/test_sensitivity.py"""
import unittest

import pandas as pd

import sensitivity as s


class TestSensitivity(unittest.TestCase):
    def test_rule_and_common_panel(self):
        rows = pd.DataFrame([
            ["A","p1","completed",True], ["A","p2","completed",False],
            ["A","p3","completed",False], ["B","p1","completed",False],
            ["B","p2","completed",False], ["B","p3","error",False]],
            columns=["method","parent_id","status","success"])
        rows = rows.assign(seed=0, task="HBD -1", strict_success=False)
        d = pd.DataFrame({"HBD":[1,0,2]}, index=["p1","p2","p3"])
        t = s.decreases(rows, d).set_index(["panel","method"])
        self.assertEqual(t.loc[("full","A"),"eligible_rate"], .5)
        self.assertEqual(t.loc[("common","A"),"eligible_rate"], 1)
        self.assertEqual(t.loc[("common","B"),"eligible"], 1)
        rows.loc[1,"success"] = True
        with self.assertRaises(ValueError):
            s.decreases(rows, d)

    def test_budget(self):
        row = dict(parent_id="p", method="A", task="T", status="completed",
                   n_hits=1, n_unique=20, n_strict=0, evaluated_emitted=30,
                   success=True, strict_success=False)
        for k in s.c.BUDGETS:
            row[f"prefix_{k}"] = k > 10
            row[f"strict_prefix_{k}"] = False
            row[f"random_{k}"] = min(k/20, 1)
            row[f"strict_random_{k}"] = 0.
        t = s.budgets(pd.DataFrame([row]))
        self.assertTrue(t.loc[t.k == 10, "random_unique"].eq(.5).all())
        self.assertTrue(t.loc[t.k == 100, "mean_unique_drawn"].eq(20).all())
        row["random_10"] = .9
        with self.assertRaises(ValueError):
            s.budgets(pd.DataFrame([row]))

    def test_positive_control(self):
        from scaffold_tuner import propose_structures
        p = "CC(c1cccc(C#N)n1)C1OCCO1"  # CHEMBL67566 from broader validation
        hits = propose_structures(p, target="HBA", delta=-1, strict=True, max_candidates=None)
        parent = s.c.features(s.c.mol(p))
        product = "CC(c1cccc(F)n1)C1OCCO1"
        self.assertIn(product, [r["generated_smiles"] for r in hits])
        self.assertEqual(s.c.features(s.c.mol(product)), dict(parent, HBA=parent["HBA"] - 1))


if __name__ == "__main__":
    unittest.main()
