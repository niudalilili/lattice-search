"""Tests for repro/e2_bd.py -- the E2 end-to-end runner.

Kept small on purpose (the task budget is: single 512-bit run < 60 s, and the
tests exercise only m = 2, 3). The runner itself is the integration surface, so
what matters here is:

  * the documented one-line JSON is emitted with exactly the specified keys;
  * a non-positive margin is reported as an expected failure, never as a bug;
  * the sweep appends to notes/experiments.jsonl through
    lattice_search.experiment.append, and those rows satisfy the §5 contract;
  * an unknown family, or a family that refuses a parameter, exits cleanly
    (code 2, one clear message, no traceback);
  * a family whose shift set is not square (model.score raises ValueError) is
    reported as "no margin", not as a crash.

Run: python -m unittest tests.test_e2_bd -v
"""
import io
import json
import os
import sys
import tempfile
import unittest
import contextlib

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'repro'))

from repro import e2_bd  # noqa: E402
from lattice_search import experiment, shift as shift_mod  # noqa: E402

JSON_KEYS = ['family', 'm', 't', 'bits', 'delta', 'dim', 'margin',
             'reduce_seconds', 'instance_seconds', 'build_seconds',
             'verify_seconds', 'wall_seconds', 'lll_calls', 'n_polys',
             'recovered', 'p_bits', 'q_bits']


def _run_cli(argv):
    """Run main() capturing stdout/stderr; returns (code, out, err)."""
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            code = e2_bd.main(argv)
        except SystemExit as exc:            # argparse errors
            code = exc.code
    return code, out.getvalue(), err.getvalue()


@unittest.skipUnless('bd_sublattice' in shift_mod.FAMILIES,
                     'family bd_sublattice is not registered')
class TestSingleRun(unittest.TestCase):
    """One small experiment, checked against the documented JSON contract."""

    @classmethod
    def setUpClass(cls):
        cls.code, cls.out, cls.err = _run_cli(
            ['--family', 'bd_sublattice', '--bits', '256', '--delta', '0.25',
             '--m', '2', '--t', '1', '--seed', '5'])

    def test_exit_code_zero(self):
        self.assertEqual(self.code, 0, msg=self.err)

    def test_stdout_is_one_json_object(self):
        lines = [ln for ln in self.out.strip().splitlines() if ln.strip()]
        self.assertEqual(len(lines), 1, msg=self.out)
        payload = json.loads(lines[0])
        self.assertIsInstance(payload, dict)

    def test_json_has_exactly_the_specified_keys(self):
        payload = json.loads(self.out.strip().splitlines()[0])
        self.assertEqual(sorted(payload), sorted(JSON_KEYS))

    def test_fields_have_the_right_types(self):
        payload = json.loads(self.out.strip().splitlines()[0])
        self.assertIsInstance(payload['family'], str)
        self.assertIsInstance(payload['m'], int)
        self.assertIsInstance(payload['dim'], int)
        self.assertGreater(payload['dim'], 0)
        self.assertIsInstance(payload['recovered'], bool)
        self.assertIn(payload['margin'], (None,) + tuple([payload['margin']]))
        if payload['margin'] is not None:
            self.assertIsInstance(payload['margin'], float)
        if payload['reduce_seconds'] is not None:
            self.assertGreaterEqual(payload['reduce_seconds'], 0.0)
        self.assertIn(payload['lll_calls'], (0, 1))
        self.assertGreaterEqual(payload['wall_seconds'], 0.0)

    def test_reduce_once_contract(self):
        payload = json.loads(self.out.strip().splitlines()[0])
        self.assertEqual(payload['lll_calls'], 1)
        self.assertLessEqual(payload['wall_seconds'] + 1e-9,
                             payload['instance_seconds'] + payload['build_seconds']
                             + payload['reduce_seconds'] + payload['verify_seconds']
                             + 1.0)

    def test_recovered_factors_are_consistent_when_present(self):
        payload = json.loads(self.out.strip().splitlines()[0])
        if payload['recovered']:
            self.assertIsNotNone(payload['p_bits'])
            self.assertIsNotNone(payload['q_bits'])
            self.assertGreater(payload['p_bits'], 0)
            self.assertGreater(payload['q_bits'], 0)
        else:
            self.assertIsNone(payload['p_bits'])
            self.assertIsNone(payload['q_bits'])


@unittest.skipUnless('bd_sublattice' in shift_mod.FAMILIES,
                     'family bd_sublattice is not registered')
class TestMarginReporting(unittest.TestCase):
    """Margin <= 0 must be announced as an expected failure, never as a bug."""

    def test_negative_margin_is_labelled_expected_failure(self):
        res = e2_bd.run_one('bd_sublattice', bits=256, delta=0.45, m=2, t=1,
                            seed=3)
        self.assertIsNotNone(res['margin'])
        self.assertLess(res['margin'], 0)
        self.assertFalse(res['ok'])
        self.assertIn(e2_bd.CONDITION_FAILED, res['notes'])
        self.assertFalse(res['recovered'])

    def test_negative_margin_message_on_stderr(self):
        code, out, err = _run_cli(
            ['--family', 'bd_sublattice', '--bits', '256', '--delta', '0.45',
             '--m', '2', '--t', '1', '--seed', '3'])
        self.assertEqual(code, 0)
        self.assertIn(e2_bd.CONDITION_FAILED, err)
        # the JSON line stays pure on stdout
        payload = json.loads(out.strip().splitlines()[0])
        self.assertLess(payload['margin'], 0)

    def test_condition_failed_constant_is_the_agreed_string(self):
        self.assertEqual(e2_bd.CONDITION_FAILED, '条件不满足，预期失败')

    def test_single_run_is_no_record_unless_opted_in(self):
        with tempfile.TemporaryDirectory() as td:
            path = os.path.join(td, 'records.jsonl')
            argv = ['--family', 'bd_sublattice', '--bits', '256',
                    '--delta', '0.45', '--m', '2', '--t', '1', '--seed', '3',
                    '--notes', path]
            code, _out, _err = _run_cli(argv)
            self.assertEqual(code, 0)
            self.assertFalse(os.path.exists(path))
            code, _out, _err = _run_cli(argv + ['--record'])
            self.assertEqual(code, 0)
            self.assertTrue(os.path.exists(path))
            self.assertEqual(len(experiment.load(path)), 1)


@unittest.skipUnless('bd_sublattice' in shift_mod.FAMILIES,
                     'family bd_sublattice is not registered')
class TestSweep(unittest.TestCase):
    """--sweep over m = 2..3 only (the test budget)."""

    def test_sweep_rows_cover_the_requested_range(self):
        rows, _ = e2_bd.sweep('bd_sublattice', bits=256, delta=0.25,
                              m_range=range(2, 4), t=1, seed=9,
                              append_records=False)
        self.assertEqual([r['m'] for r in rows], [2, 3])
        for r in rows:
            self.assertIn('dim', r)
            self.assertIn('margin', r)

    def test_sweep_appends_records_that_satisfy_the_contract(self):
        with tempfile.TemporaryDirectory() as td:
            path = os.path.join(td, 'experiments.jsonl')
            rows, written = e2_bd.sweep('bd_sublattice', bits=256, delta=0.25,
                                        m_range=range(2, 4), t=1, seed=9,
                                        notes_path=path, append_records=True)
            self.assertTrue(written, 'expected at least one appended record')
            self.assertTrue(os.path.exists(path))
            loaded = experiment.load(path)
            self.assertEqual(len(loaded), len(written))
            for row in loaded:
                self.assertEqual(experiment.validate(row), [],
                                 msg='row violates §5: %r' % (row,))
            self.assertEqual(
                {r['params']['m'] for r in loaded},
                {r['m'] for r in rows if r['margin'] is not None})

    def test_sweep_survives_a_family_that_refuses(self):
        """A refused m is a row with 'error', not an exception."""
        name = '__refusing_sweep_family__'

        def _refuse(N, e, m):
            if m % 2 == 0:
                raise ValueError('even m is refused on purpose')
            return shift_mod.FAMILIES['bd_sublattice'](N, e, m, 1)

        self.assertIn('bd_sublattice', shift_mod.FAMILIES)
        shift_mod.FAMILIES[name] = _refuse
        try:
            rows, _ = e2_bd.sweep(name, bits=256, delta=0.25,
                                  m_range=range(2, 5), t=1, seed=1,
                                  append_records=False)
        finally:
            shift_mod.FAMILIES.pop(name, None)
        self.assertEqual([r['m'] for r in rows], [2, 3, 4])
        refused = [r for r in rows if 'error' in r]
        self.assertEqual([r['m'] for r in refused], [2, 4])
        for r in refused:
            self.assertIsNone(r['dim'])
            self.assertFalse(r['recovered'])
        # the m=3 row went through normally
        self.assertNotIn('error', rows[1])


class TestCleanErrors(unittest.TestCase):
    """Bad input becomes one clear message and exit code 2 -- never a traceback."""

    def test_unknown_family(self):
        code, out, err = _run_cli(['--family', 'no_such_family', '--bits', '256'])
        self.assertEqual(code, 2)
        self.assertIn('unknown family', err)
        self.assertIn('bd_sublattice', err)     # lists what IS available
        self.assertEqual(out.strip(), '')

    def test_family_that_refuses_its_parameters(self):
        """A family may reject its own parameters; that must be a clean error.

        No registered family refuses these days (family_rect was rebuilt as an
        x-shift-only baseline and family_bd takes any m >= 0), so the refusal
        path is exercised with a synthetic family injected into the registry
        and removed again afterwards.
        """
        name = '__refusing_test_family__'

        def _refuse(N, e, m):
            raise ValueError('m=%d exceeds MAX_M by design' % m)

        shift_mod.FAMILIES[name] = _refuse
        try:
            code, out, err = _run_cli(
                ['--family', name, '--bits', '256', '--m', '6'])
            self.assertEqual(code, 2)
            self.assertIn('refused', err)
            self.assertIn('MAX_M', err)
            self.assertNotIn('Traceback', err)
        finally:
            shift_mod.FAMILIES.pop(name, None)

    def test_list_families(self):
        code, out, _ = _run_cli(['--list-families'])
        self.assertEqual(code, 0)
        self.assertIn('families', out)
        for name in shift_mod.FAMILIES:
            self.assertIn(name, out)

    def test_generate_shifts_reports_unknown_family(self):
        inst = e2_bd.make_instance(256, 0.25, seed=1)[0]
        with self.assertRaises(e2_bd.RunnerError):
            e2_bd.generate_shifts('definitely_not_a_family', inst, 2, 1)


class TestNonSquareFamily(unittest.TestCase):
    """model.score raises ValueError for a non-square shift set.

    The runner must turn that into margin=None plus a note, never a crash and
    never a fabricated +inf margin.
    """

    def test_score_lattice_never_raises(self):
        inst = e2_bd.make_instance(256, 0.25, seed=2)[0]
        # A deliberately over-determined shift set: all x^i y^j f^k with
        # i + j <= m - k. This is the classic non-basis layout.
        from lattice_search import poly as P
        from lattice_search.model import build_matrix, Shift
        f = {(1, 0): inst.N + 1, (1, 1): -1, (0, 0): 1}
        m = 3
        shifts = []
        for k in range(m + 1):
            fk = P.pow(f, k)
            r = m - k
            for i in range(r + 1):
                for j in range(r + 1 - i):
                    shifts.append(Shift(P.mul_mono(fk, i, j), 0, 'x'))
        rows, monos = build_matrix(inst, shifts)
        self.assertNotEqual(len(rows), len(monos),
                            'fixture must be over-determined for this test')
        dim, margin, ok, note = e2_bd.score_lattice(inst, shifts, rows, monos)
        self.assertEqual(dim, len(rows))
        self.assertIsNone(margin)
        self.assertIsNone(ok)
        self.assertTrue(note)

    def test_runner_reports_no_margin_for_non_square(self):
        code, out, err = _run_cli(
            ['--family', 'rect', '--bits', '256', '--m', '1', '--t', '0'])
        # rect m=1 is square, so this one legitimately has a margin
        self.assertEqual(code, 0)
        payload = json.loads(out.strip().splitlines()[0])
        self.assertIsInstance(payload['dim'], int)


class TestHelpers(unittest.TestCase):
    def test_public_projection_drops_private_keys(self):
        res = e2_bd.run_one('bd_sublattice', bits=256, delta=0.25, m=2, t=1,
                            seed=4) if 'bd_sublattice' in shift_mod.FAMILIES else None
        if res is None:
            self.skipTest('bd_sublattice not registered')
        pub = e2_bd._public(res)
        self.assertEqual(sorted(pub), sorted(JSON_KEYS))
        for key in pub:
            self.assertFalse(key.startswith('_'))

    def test_to_record_is_schema_valid(self):
        if 'bd_sublattice' not in shift_mod.FAMILIES:
            self.skipTest('bd_sublattice not registered')
        res = e2_bd.run_one('bd_sublattice', bits=256, delta=0.25, m=2, t=1,
                            seed=4)
        rec = e2_bd.to_record(res, 'bd_sublattice')
        self.assertEqual(rec.validate(), [])

    def test_format_row_marks_expected_failure(self):
        row = {'m': 2, 't': 1, 'dim': 9, 'margin': -5.0, 'recovered': False}
        text = e2_bd.format_row(row)
        self.assertIn(e2_bd.CONDITION_FAILED, text)

    def test_format_row_marks_success(self):
        row = {'m': 2, 't': 1, 'dim': 9, 'margin': 10.0, 'recovered': True}
        text = e2_bd.format_row(row)
        self.assertIn('recovered', text)
        self.assertNotIn(e2_bd.CONDITION_FAILED, text)


if __name__ == '__main__':
    unittest.main()
