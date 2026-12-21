"""Run with python comparison/test_fair_report.py; synthetic data only."""
import tempfile
import unittest
from types import SimpleNamespace
from pathlib import Path
import pandas as pd
import fair_report as f


class AuditTests(unittest.TestCase):
    def setUp(self):
        self.ids = {str(i) for i in range(50)}
        self.frame = pd.DataFrame([(i,t) for i in self.ids for t in f.TASKS],
                                  columns=['parent_id','task'])
        self.frame = self.frame.assign(method='A', seed=0, status='completed',
                                       evaluated_emitted=1, emitted=1, invalid=0,
                                       lost_core=0, n_unique=1, top1_similarity=0.8)
        self.frame[f.FLAGS] = True

    def test_shared_denominator(self):
        b = self.frame.assign(method='B')
        mask = b.parent_id.isin(['0','1'])
        b.loc[mask, 'status'] = 'error'
        b.loc[mask, f.FLAGS] = False
        f.validate(b, self.ids)
        result = f.tables(pd.concat([self.frame, b]))
        self.assertEqual(set(result.query("panel=='common'").parents), {48})
        self.assertEqual(set(result.query("panel=='full' and method=='B'").success), {.96})
        self.assertTrue(result.query("panel=='common'").success.eq(1).all())

    def test_bad_grid(self):
        with self.assertRaises(ValueError):
            f.validate(self.frame.iloc[1:], self.ids)
        with self.assertRaises(ValueError):
            f.validate(pd.concat([self.frame.iloc[1:], self.frame.iloc[[1]]]), self.ids)

    def test_unknown_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            job = SimpleNamespace(error='CalledProcessError', emitted=0)
            (path/'inputs.smi').write_text('CI\nCC\n')
            (path/'console.log').write_text('KeyError: "I is not supported! Supported tokens are []"')
            self.assertEqual(f.evidence(path,job)['containing_literal'], 1)
            (path/'console.log').write_text('RuntimeError: unrelated')
            with self.assertRaises(ValueError):
                f.evidence(path,job)


if __name__ == '__main__':
    unittest.main()
