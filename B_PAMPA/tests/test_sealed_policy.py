"""Fictitious cases only. Run with python -m unittest discover -s tests -p test_sealed_policy.py."""
import contextlib
import hashlib
import io
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import sealed_policy as s

EXAMPLE = ROOT / 'examples' / 'sealed_policy'


class SealedPolicy(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.base = Path(folder.name)
        for key in ('menus', 'reads', 'outcomes'):
            path = self.base / (key + '.csv')
            path.write_bytes((EXAMPLE / path.name).read_bytes())
            setattr(self, key, path)
        self.lock = self.base / 'lock.json'
        self.data = self.menus.read_bytes()
        self.sha = self.plan()

    def plan(self, budget='3'):
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            s.main(['plan', '--menus', str(self.menus), '--budget', budget,
                    '--pair-sd', '.5', '--radius', '.05', '--out', str(self.lock)])
        return output.getvalue().strip()

    def score(self, sha=None):
        return s.score(self.menus, self.lock, sha or self.sha, self.reads, self.outcomes)

    def test_reused_product_and_fixed_prior(self):
        plan = json.loads(self.lock.read_bytes())
        self.assertEqual(self.sha, hashlib.sha256(self.lock.read_bytes()).hexdigest())
        self.assertEqual(plan['purchased'], ['P1', 'P2', 'P3'])
        self.assertEqual(plan['spend'], 3)
        self.assertAlmostEqual(plan['planning_utility'], .10009156264255614)
        result = self.score()
        self.assertTrue(result['bound_applies'])
        for key, value in dict(prior_regret=.32625, protected_regret=.015, gain=.31125,
                               conditional_bound=.255).items():
            self.assertAlmostEqual(result['metrics'][key], value)
        self.assertEqual(result['menus'][2]['protected'], [.5, .5])

    def test_no_access_to_outcomes_in_plan_or_decisions(self):
        before = self.score()
        self.outcomes.unlink()
        self.reads.unlink()
        self.lock.unlink()
        self.assertEqual(self.plan(), self.sha)
        self.reads.write_bytes((EXAMPLE / 'reads.csv').read_bytes())
        self.outcomes.write_bytes((EXAMPLE / 'outcomes.csv').read_bytes()
                                  .replace(b'0.21', b'1.8').replace(b'0.6\n', b'3.2\n'))
        after = self.score()
        self.assertEqual(before['decision_sha256'], after['decision_sha256'])
        self.assertFalse(after['bound_applies'])
        self.assertEqual(after['outside_radius'], ['P1'])
        self.assertLess(after['metrics']['gain'], 0)

    def test_inventory_errors_and_label_columns(self):
        for bad in [self.data.replace(b'prior', b'prior,outcome'),
                    self.data.replace(b'prior', b'outcome'),
                    self.data.replace(b'a2', b'a1'), self.data.replace(b'a2,P2', b'a2,P1'),
                    self.data.replace(b'P1', b' P1'), self.data.replace(b'-0.1', b'-0.2'),
                    self.data.replace(b'-0.1', b'NaN'), self.data.replace(b'0.55', b'0.75'),
                    self.data.replace(b'0.35', b'0.3', 1), self.data + b'\n']:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                s.allocate(bad, 3, 1, .05, .5)

    def test_invalid_budget_and_scales(self):
        for args in [(-1, 1, 0, 1), (17, 1, 0, 1), (1, 0, 0, 1),
                     (2, 1, -.1, 1), (2, 1, 0, 0), (2, 1, 0, float('inf'))]:
            with self.subTest(args=args), self.assertRaises(ValueError):
                s.allocate(self.data, *args)
        self.assertEqual(s.allocate(self.data, 7, 2, 0, .5)[0]['spend'], 6)

    def test_reject_partial_duplicate_and_unpaid_values(self):
        for path in (self.reads, self.outcomes):
            good = path.read_bytes()
            for bad in [good + b'P1,4\n', good + b'P4,7\n', good.split(b'P3,')[0],
                        good.replace(b'P1,', b'P1,NaN,'), good.replace(b'P2,', b' P2,')]:
                path.write_bytes(bad)
                with self.assertRaises(ValueError):
                    self.score()
            path.write_bytes(good)

    def test_tamper_and_overwrite(self):
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            self.plan()
        original = self.lock.read_bytes()
        self.lock.write_bytes(original.replace(b'P2', b'P4'))
        with self.assertRaisesRegex(ValueError, 'digest'):
            self.score()
        with self.assertRaisesRegex(ValueError, 'implementation'):
            self.score(s.digest(self.lock.read_bytes()))
        self.lock.write_bytes(original)
        self.menus.write_bytes(self.data.replace(b'a2', b'a3'))
        with self.assertRaisesRegex(ValueError, 'inventory'):
            self.score()

    def test_no_affordable_comparison(self):
        self.lock.unlink()
        self.sha = self.plan('1')
        self.reads.write_bytes(b'product_id,read\n')
        result = self.score()
        self.assertEqual(result['spend'], 0)
        self.assertEqual(result['metrics']['gain'], 0)

    def test_three_options_and_touching_intervals(self):
        self.menus.write_bytes(self.data.splitlines()[0] +
                               b'\nA,a,P1,1,0\nA,b,P2,1,0\nA,c,P3,1,0\n')
        self.lock.unlink()
        self.sha = self.plan('2')
        self.reads.write_bytes(b'product_id,read\nP1,0\nP2,0.1\n')
        self.outcomes.write_bytes(b'product_id,outcome\nP1,0\nP2,0.1\nP3,3\n')
        menu = self.score()['menus'][0]
        self.assertEqual(menu['protected'], menu['prior'])
        self.reads.write_bytes(b'product_id,read\nP1,0\nP2,0.12\n')
        menu = self.score()['menus'][0]
        self.assertEqual(menu['protected'], [0., 2 / 3, 1 / 3])


if __name__ == '__main__':
    unittest.main()
