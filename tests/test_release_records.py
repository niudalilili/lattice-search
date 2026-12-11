"""Schema-v2 release records: completeness, uniqueness and factor receipts."""
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import release_records as R  # noqa: E402


def valid_record(**over):
    rec = {
        'id': 'E2-test-m2-t1-256b-s1',
        'family': 'custom_all_yshift_e',
        'params': {'m': 2, 't': 1, 'delta': 0.25},
        'instance': {'N_bits': 256, 'e_bits': 254, 'seed': 1},
        'lattice': {'rows': 9, 'cols': 9, 'rank': 9,
                    'kind': 'square_full', 'det_kind': 'det',
                    'log2_det': 1.0, 'backend': 'flint'},
        'condition': {'margin_bits': -1.0, 'dimension_used': 9, 'ok': False},
        'run': {'instance_seconds': 0.01, 'build_seconds': 0.01,
                'reduce_seconds': 0.01, 'verify_seconds': 0.01,
                'wall_seconds': 0.05, 'lll_calls': 1},
        'recovery': {'recovered': False, 'route': None,
                     'p_times_q_equals_N': False},
        'gates': {'g1': 'pass', 'g2': 'not_applicable', 'g3': False,
                  'g4_claim_trace': True},
        'status': 'expected_failure',
        'code_commit': 'abc1234',
        'claim_level': 'L1',
        'notes': 'test',
    }
    rec.update(over)
    return rec


class TestSchema(unittest.TestCase):
    def test_valid_record(self):
        rec = R.make_record(**valid_record())
        self.assertEqual(R.validate_record(rec), [])

    def test_missing_field_rejected(self):
        rec = valid_record()
        rec.pop('lattice')
        self.assertTrue(any('missing fields' in e for e in R.validate_record(rec)))

    def test_recovered_requires_real_factor_receipt(self):
        rec = valid_record(recovery={'recovered': True, 'route': 'resultant_x',
                                     'p_times_q_equals_N': True})
        self.assertTrue(any('p_bits' in e for e in R.validate_record(rec)))
        rec['recovery'].update(p_bits=128, q_bits=128)
        self.assertEqual(R.validate_record(R.make_record(**rec)), [])

    def test_recovered_without_split_rejected(self):
        rec = valid_record(recovery={'recovered': True, 'route': 'x',
                                     'p_times_q_equals_N': False,
                                     'p_bits': 128, 'q_bits': 128})
        self.assertTrue(any('p_times_q' in e for e in R.validate_record(rec)))

    def test_rank_deficient_must_have_no_det(self):
        rec = valid_record()
        rec['lattice'].update(kind='rank_deficient', det_kind='det', rank=8)
        self.assertTrue(any('det_kind=none' in e for e in R.validate_record(rec)))

    def test_duplicate_id_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            path = os.path.join(td, 'x.jsonl')
            rec = R.make_record(**valid_record())
            R.append_record(path, rec)
            with self.assertRaises(R.RecordError):
                R.append_record(path, rec)

    def test_check_file_reports_duplicates(self):
        with tempfile.TemporaryDirectory() as td:
            path = os.path.join(td, 'x.jsonl')
            rec = R.make_record(**valid_record())
            R.append_record(path, rec, unique=False)
            R.append_record(path, rec, unique=False)
            rows, errors = R.check_file(path)
            self.assertEqual(len(rows), 2)
            self.assertTrue(any('duplicate id' in e for e in errors))


if __name__ == '__main__':
    unittest.main()
