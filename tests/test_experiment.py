"""Tests for lattice_search.experiment -- §5 record contract and the G1/G2/G3 gates.

Every test that touches disk writes into a tempfile.TemporaryDirectory: the
real notes/experiments.jsonl is never opened here.
"""
import json
import os
import random
import sys
import tempfile
import unittest
from datetime import datetime

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import experiment as ex  # noqa: E402
from lattice_search import lattice  # noqa: E402


def sample(**over):
    # params carries y_e because §5 now demands it: true/false whenever t >= 1
    # (it is the only field that separates the corrected bd_sublattice family
    # from bd_published), null for t = 0 where no y-shift row exists.
    kw = dict(id="E2-bd-m6-t1", family="rect", N_bits=1024, e_bits=1024,
              dim=3, log2_det=12.5, backend="flint", margin_bits=-1.0,
              params={"m": 6, "t": 1, "delta": 0.29, "y_e": True},
              reduce_seconds=0.4,
              roots_found=0, factor_recovered=False,
              g1_manual_det=True, g2_dim_sweep=[20, 40, 80], g3_root=False,
              notes="")
    kw.update(over)
    return ex.make_record(**kw)


#: Every success-path fixture carries the factor receipt the schema now demands
#: (run.factor_recovered == true needs a notes entry saying how it was checked).
RECEIPT = "recovered 512+512 bit factor; p*q == N re-verified"


def ok_sample(**over):
    kw = dict(margin_bits=31.2, roots_found=1, factor_recovered=True,
              g3_root=True, notes=RECEIPT)
    kw.update(over)
    return sample(**kw)


class TestSchema(unittest.TestCase):

    def test_good_record_is_compliant(self):
        rec = ok_sample()
        self.assertEqual(ex.validate(rec), [])
        self.assertEqual(ex.validate(rec.to_dict()), [])

    def test_json_shape_matches_doc_5(self):
        row = json.loads(sample().to_json())
        self.assertEqual(list(row), list(ex.TOP_LEVEL))
        self.assertEqual(sorted(row["instance"]), ["N_bits", "e_bits"])
        self.assertEqual(sorted(row["lattice"]), ["backend", "dim", "log2_det"])
        self.assertEqual(sorted(row["condition"]), ["margin_bits", "ok"])
        self.assertEqual(sorted(row["run"]),
                         ["factor_recovered", "reduce_seconds", "roots_found"])
        self.assertEqual(sorted(row["gates"]),
                         ["g1_manual_det", "g2_dim_sweep", "g3_root"])
        self.assertEqual(row["condition"], {"margin_bits": -1.0, "ok": False})

    def test_timestamp_is_local_iso_with_offset(self):
        ts = sample().timestamp
        dt = datetime.fromisoformat(ts)
        self.assertIsNotNone(dt.tzinfo, "timestamp must carry a UTC offset: " + ts)
        self.assertIsNotNone(dt.utcoffset())
        self.assertGreater(abs((datetime.now().astimezone() - dt).total_seconds()), -1)
        self.assertLess(abs((datetime.now().astimezone() - dt).total_seconds()), 3600)

    def test_extra_top_level_field_is_caught(self):
        d = sample().to_dict()
        d["sneaky"] = 1
        errs = ex.validate(d)
        self.assertTrue(any("sneaky" in e for e in errs), errs)

    def test_extra_nested_field_is_caught(self):
        d = sample().to_dict()
        d["lattice"]["lll_delta"] = 0.99
        errs = ex.validate(d)
        self.assertTrue(any("lll_delta" in e for e in errs), errs)

    def test_missing_field_is_caught(self):
        d = sample().to_dict()
        del d["run"]
        self.assertTrue(any("run" in e for e in ex.validate(d)))
        d = sample().to_dict()
        del d["condition"]["ok"]
        self.assertTrue(any("ok" in e for e in ex.validate(d)))

    def test_condition_ok_must_agree_with_margin_sign(self):
        d = ok_sample().to_dict()
        d["condition"]["ok"] = False
        errs = ex.validate(d)
        self.assertTrue(any("disagrees" in e for e in errs), errs)
        d = ok_sample().to_dict()
        d["condition"]["margin_bits"] = -0.01
        self.assertTrue(any("disagrees" in e for e in ex.validate(d)))

    def test_type_confusions_are_caught(self):
        for path, bad in ((("lattice", "dim"), "84"),
                          (("lattice", "dim"), 84.0),
                          (("lattice", "dim"), True),
                          (("instance", "N_bits"), 0),
                          (("run", "roots_found"), -1),
                          (("run", "factor_recovered"), 1),
                          (("condition", "ok"), "true"),
                          (("run", "reduce_seconds"), -0.5),
                          (("lattice", "log2_det"), float("nan")),
                          (("notes",), None)):
            d = sample().to_dict()
            node = d
            for key in path[:-1]:
                node = node[key]
            node[path[-1]] = bad
            self.assertTrue(ex.validate(d), "{}.{}={!r} was accepted".format(
                path[0], path[-1], bad))

    def test_factor_recovered_without_roots_is_caught(self):
        d = sample().to_dict()
        d["run"]["factor_recovered"] = True
        self.assertTrue(any("roots_found" in e for e in ex.validate(d)))

    def test_gate_sweep_must_be_increasing(self):
        for bad in ([20], [80, 40], [20, 20], [20, "40"]):
            self.assertTrue(ex.validate(sample(g2_dim_sweep=bad)),
                            "g2_dim_sweep={!r} was accepted".format(bad))
        self.assertEqual(ex.validate(sample(g2_dim_sweep=None)), [])

    def test_unrun_gates_may_be_null(self):
        rec = sample(g1_manual_det=None, g2_dim_sweep=None, g3_root=None,
                     margin_bits=None, reduce_seconds=None)
        self.assertEqual(ex.validate(rec), [])
        self.assertIsNone(rec.to_dict()["condition"]["ok"])

    def test_transient_ok_is_rejected(self):
        d = sample().to_dict()
        d["condition"]["ok"] = None
        self.assertTrue(ex.validate(d))

    def test_bad_timestamps(self):
        for bad in ("2026-12-07T17:00:00", "yesterday", "", 20261207):
            d = sample().to_dict()
            d["timestamp"] = bad
            self.assertTrue(ex.validate(d), "timestamp={!r} was accepted".format(bad))
        d = sample().to_dict()
        d["timestamp"] = "2026-12-07T17:00:00Z"
        self.assertEqual(ex.validate(d), [])
        d["timestamp"] = "2026-12-07T17:00:00+08:00"
        self.assertEqual(ex.validate(d), [])

    def test_whitespace_in_id_rejected(self):
        self.assertTrue(ex.validate(sample(id="E2 bd")))
        self.assertTrue(ex.validate(sample(id="  ")))


class TestStore(unittest.TestCase):
    """Append-only semantics, on a temp file -- never on the real notes/."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.path = os.path.join(self.tmp.name, "notes", "experiments.jsonl")

    def tearDown(self):
        self.tmp.cleanup()

    def test_roundtrip(self):
        rec = ok_sample()
        written = ex.append(self.path, rec)
        self.assertEqual(written, rec.to_dict())
        rows = ex.load(self.path)
        self.assertEqual(rows, [rec.to_dict()])
        self.assertEqual(rec.to_dict(), rec.to_dict())
        self.assertEqual(ex.validate(rows[0]), [])

    def test_appends_never_overwrites(self):
        recs = [ok_sample(id="E2-a"), sample(id="E2-b"), ok_sample(id="E3-a")]
        sizes = []
        for rec in recs:
            ex.append(self.path, rec)
            sizes.append(os.path.getsize(self.path))
        self.assertEqual(sizes, sorted(sizes))
        self.assertTrue(sizes[0] < sizes[1] < sizes[2])
        with open(self.path, "r", encoding="utf-8") as fh:
            raw = fh.read()
        self.assertEqual(raw.count("\n"), 3)
        self.assertTrue(raw.endswith("\n"))
        self.assertEqual([r["id"] for r in ex.load(self.path)],
                         ["E2-a", "E2-b", "E3-a"])

    def test_append_preserves_existing_bytes_exactly(self):
        ex.append(self.path, ok_sample(id="first"))
        with open(self.path, "rb") as fh:
            before = fh.read()
        ex.append(self.path, ok_sample(id="second"))
        with open(self.path, "rb") as fh:
            after = fh.read()
        self.assertTrue(after.startswith(before), "append rewrote earlier bytes")
        self.assertEqual(len(after) - len(before), len(after.splitlines()[-1]) + 1)

    def test_invalid_record_is_refused_and_not_written(self):
        d = sample().to_dict()
        d["run"]["roots_found"] = "many"
        with self.assertRaises(ex.SchemaError) as ctx:
            ex.append(self.path, d)
        self.assertTrue(ctx.exception.errors)
        self.assertFalse(os.path.exists(self.path), "a rejected record created the file")
        ex.append(self.path, ok_sample())
        size = os.path.getsize(self.path)
        d = sample(id="bad").to_dict()
        del d["gates"]
        with self.assertRaises(ex.SchemaError):
            ex.append(self.path, d)
        self.assertEqual(os.path.getsize(self.path), size)

    def test_non_schema_key_is_refused(self):
        d = ok_sample().to_dict()
        d["extra"] = {"anything": 1}
        with self.assertRaises(ex.SchemaError):
            ex.append(self.path, d)
        self.assertFalse(os.path.exists(self.path))

    def test_duplicate_id_is_refused(self):
        ex.append(self.path, ok_sample(id="dup"))
        with self.assertRaises(ex.ExperimentError):
            ex.append(self.path, ok_sample(id="dup"))
        ex.append(self.path, ok_sample(id="dup"), allow_duplicate_id=True)
        self.assertEqual(len(ex.load(self.path)), 2)

    def test_creates_missing_directories(self):
        deep = os.path.join(self.tmp.name, "a", "b", "c.jsonl")
        ex.append(deep, ok_sample())
        self.assertEqual(len(ex.load(deep)), 1)

    def test_directory_target_rejected(self):
        with self.assertRaises(ex.ExperimentError):
            ex.append(self.tmp.name, ok_sample())

    def test_load_reports_broken_line(self):
        ex.append(self.path, ok_sample())
        with open(self.path, "a", encoding="utf-8") as fh:
            fh.write("{not json}\n")
        with self.assertRaises(ex.ExperimentError) as ctx:
            ex.load(self.path)
        self.assertIn(":2:", str(ctx.exception))

    def test_load_skips_blank_lines(self):
        ex.append(self.path, ok_sample(id="x"))
        with open(self.path, "a", encoding="utf-8") as fh:
            fh.write("\n\n")
        self.assertEqual(len(ex.load(self.path)), 1)

    def test_load_observations(self):
        ex.append(self.path, sample(id="a", dim=20, margin_bits=-3.0))
        ex.append(self.path, sample(id="b", dim=40, margin_bits=-1.0))
        ex.append(self.path, sample(id="c", dim=80, margin_bits=None))
        self.assertEqual(ex.load_observations(self.path), [(20, -3.0), (40, -1.0)])

    def test_one_line_per_record_and_utf8(self):
        note = "中文备注 · σ=0.29 · factor recovered 512+512 bit"
        ex.append(self.path, ok_sample(notes=note))
        rows = ex.load(self.path)
        self.assertEqual(rows[0]["notes"], note)
        with open(self.path, "r", encoding="utf-8") as fh:
            self.assertEqual(len(fh.read().splitlines()), 1)


def diag_basis(diag, width=None):
    """A diagonal-style basis whose determinant is exactly prod(diag)."""
    width = width or len(diag)
    return [[(diag[i] if i == j else 0) for j in range(width)] for i in range(len(diag))]


class TestG1ManualDet(unittest.TestCase):
    """G1: the determinant of a lattice must be reproducible by hand."""

    def test_diagonal_exact(self):
        rows = diag_basis([3, 5, 7])
        self.assertAlmostEqual(ex.manual_log2_abs_det(rows),
                               2 ** 0 * 3 * 5 * 7 and __import__("math").log2(105),
                               places=12)

    def test_matches_float_route_on_random_matrices(self):
        rng = random.Random(5)
        with_offsets = 0
        from lattice_search import lll
        for _ in range(40):
            n = rng.randint(2, 6)
            rows = [[rng.randint(-(2 ** 40), 2 ** 40) for _ in range(n)] for _ in range(n)]
            if lll.det_abs(rows) == 0:
                continue
            with_offsets += 1
            g1 = ex.gate1(rows, [(i, 0) for i in range(n)])
            self.assertTrue(g1["ok"], g1["errors"])
            self.assertEqual(g1["tag"], "det")
            self.assertAlmostEqual(g1["manual_log2_det"],
                                   lattice.log2_abs_det(rows), places=6)
        self.assertGreater(with_offsets, 20)

    def test_survives_2_pow_8000(self):
        """Where the float route would overflow if it were not row-scaled."""
        big = 2 ** 4000
        rows = [[big, 0], [0, big * 3]]
        self.assertAlmostEqual(ex.manual_log2_abs_det(rows), 8000 + __import__("math").log2(3),
                               places=9)
        self.assertTrue(ex.gate1(rows, [(0, 0), (1, 0)], log2_det_claimed=8001.585)["ok"])

    def test_row_operations_do_not_change_the_determinant(self):
        rng = random.Random(9)
        n = 5
        rows = [[rng.randint(-99, 99) for _ in range(n)] for _ in range(n)]
        base = ex.gate1(rows, [(i, 0) for i in range(n)])
        moved = [row[:] for row in rows]
        moved[0] = [a + 7 * b for a, b in zip(moved[0], moved[1])]
        after = ex.gate1(moved, [(i, 0) for i in range(n)])
        self.assertAlmostEqual(base["manual_log2_det"], after["manual_log2_det"], places=9)

    def test_rank_deficient_is_reported(self):
        rows = [[1, 2], [2, 4]]
        g1 = ex.gate1(rows, [(0, 0), (1, 0)])
        self.assertFalse(g1["ok"])
        self.assertEqual(g1["tag"], "rank-deficient")
        self.assertEqual(ex.manual_log2_abs_det(rows, [(0, 0), (1, 0)]), float("-inf"))
        self.assertIn("rank-deficient", g1["errors"][0])

    def test_claimed_value_mismatch_is_caught(self):
        rows = diag_basis([3, 5, 7])
        exact = ex.manual_log2_abs_det(rows)
        good = ex.gate1(rows, [(0, 0), (1, 0), (2, 0)], log2_det_claimed=exact)
        self.assertTrue(good["ok"], good["errors"])
        bad = ex.gate1(rows, [(0, 0), (1, 0), (2, 0)], log2_det_claimed=exact + 0.2)
        self.assertFalse(bad["ok"])
        self.assertTrue(any("claimed" in e for e in bad["errors"]))

    def test_rectangular_basis_uses_gram_determinant(self):
        """A 2-row basis in a 3-monomial space: det undefined, Gram determinant is not."""
        monos = [(0, 0), (1, 0), (0, 1)]
        rows = [[2, 1, 0], [0, 1, 3]]
        # M M^T = [[5, 1], [1, 10]] -> det = 49, sqrt = 7
        g1 = ex.gate1(rows, monos)
        self.assertEqual(g1["tag"], "gram")
        self.assertTrue(g1["ok"], g1["errors"])
        self.assertAlmostEqual(g1["manual_log2_det"], __import__("math").log2(7), places=12)

    def test_gram_agrees_with_exact_hand_computation(self):
        rng = random.Random(21)
        for _ in range(10):
            n, k = 3, 5
            rows = [[rng.randint(-50, 50) for _ in range(k)] for _ in range(n)]
            g = ex.gram_log2_abs_det(rows)
            # independent: sqrt(det(G))^2 == det(G), recompute G by brute force
            G = [[sum(a * b for a, b in zip(ri, rj)) for rj in rows] for ri in rows]
            from lattice_search import lll
            det2 = 4 ** g                 # 2^(2 log2 D) == D^2 == det(G), exactly,
            self.assertAlmostEqual(det2, lll.det_abs(G), delta=1e-6 * lll.det_abs(G))


class TestG2Convergence(unittest.TestCase):

    def test_settling_margin_converges(self):
        """The real Boneh-Durfee shape: the margin decays towards a limit."""
        obs = [(20, -55.0), (40, -27.0), (80, -13.0), (160, -6.0)]
        g2 = ex.gate2([20, 40, 80, 160], obs)
        self.assertTrue(g2["ok"], g2["reason"])
        self.assertGreater(g2["last_step_rel"], 0.0)

    def test_sign_flip_is_a_finite_size_artefact(self):
        obs = [(20, -30.0), (40, -5.0), (80, 2.0), (160, -0.1)]
        g2 = ex.gate2([20, 40, 80, 160], obs)
        self.assertFalse(g2["ok"])
        self.assertFalse(g2["converged"])
        self.assertIn("flips", g2["reason"])

    def test_late_flip_only(self):
        obs = [(20, 1.0), (40, 0.5), (80, -0.2)]
        self.assertFalse(ex.gate2([20, 40, 80], obs)["ok"])

    def test_accelerating_drift_fails(self):
        """A step that GROWS relative to the value never converges (ratio > 1)."""
        obs = [(20, -4.0), (40, -8.0), (80, -20.0), (160, -60.0)]
        g2 = ex.gate2([20, 40, 80, 160], obs)
        self.assertFalse(g2["ok"])
        self.assertIn("drifting", g2["reason"])
        self.assertGreater(g2["ratio"], 1.0)

    def test_monotone_geometric_decay_passes_but_says_it_is_not_population_evidence(self):
        """r < 1 for the whole sweep is convergence in shape, not in envelope.

        The sweep is still moving (116% of the value on the last step), so the
        verdict passes on shape only and must say so -- that honesty is the
        whole point of the evidence field.
        """
        obs = [(20, -55.0), (40, -27.0), (80, -13.0), (160, -6.0)]
        g2 = ex.gate2([20, 40, 80, 160], obs)
        self.assertTrue(g2["ok"], g2["reason"])
        self.assertIn("NOT evidence", g2["evidence"])
        self.assertLess(g2["ratio"], 1.0)

    def test_proportional_decay_is_shape_convergence_not_envelope(self):
        """Halving every step keeps the ratio at 0.5: converging in shape only.

        This is the honest limit of a 4-point sweep -- the criterion cannot tell
        "limit is -1" from "limit is 0", so the pass is labelled as shape.
        """
        obs = [(20, -4.0), (40, -3.0), (80, -1.5), (160, -0.75)]
        g2 = ex.gate2([20, 40, 80, 160], obs)
        self.assertTrue(g2["ok"])
        self.assertIn("NOT evidence", g2["evidence"])

    def test_dims_without_margins_are_not_evidence(self):
        g2 = ex.gate2([20, 40, 80])
        self.assertFalse(g2["ok"])

    def test_single_dim_rejected(self):
        self.assertFalse(ex.gate2([20], [(20, 1.0)])["ok"])

    def test_mismatched_dims_rejected(self):
        self.assertFalse(ex.gate2([20, 40, 80], [(20, 1.0), (40, 0.9)])["ok"])

    def test_unsorted_dims_rejected(self):
        self.assertFalse(ex.gate2([80, 40, 20],
                                  [(20, -3.0), (40, -1.0), (80, -0.5)])["ok"])


class TestG3Root(unittest.TestCase):

    def test_integer_pair_with_identity(self):
        """The Boneh-Durfee replay: the small root is y0 = p + q, not p + q - 1.

        f(x, y) = x*(N + 1 - y) + 1 and phi(N) = (p-1)(q-1) = N + 1 - (p + q), so
        f(k, p+q) = k*phi + 1 = e*d = 0 (mod e). The wrong root p+q-1 leaves
        f = k*(phi + 1) + 1 = e*d + k = k (mod e): not a root at all.
        """
        p, q = 1009, 1013
        N = p * q
        phi = (p - 1) * (q - 1)
        y0 = p + q
        self.assertEqual(N + 1 - y0, phi)          # phi = N + 1 - (p + q)
        self.assertNotEqual(N + 1 - (p + q - 1), phi)
        d = 35591                                  # gcd(d, phi) == 1
        e = pow(d, -1, phi)
        k = (e * d - 1) // phi
        self.assertEqual(k * phi, e * d - 1)
        # the defining property of the root: f(k, y0) == 0 (mod e)
        self.assertEqual((k * (N + 1 - y0) + 1) % e, 0)
        self.assertEqual((k * (N + 1 - (y0 - 1)) + 1) % e, k)   # p+q-1 is NOT a root
        # the verifier rebuilds k from y0 using public data only: phi = N + 1 - y0
        g3 = ex.gate3_root((k, y0), expected=(k, y0),
                           u_of=lambda v: (e * d - 1) // (N + 1 - v))
        self.assertTrue(g3["ok"], g3["errors"])
        self.assertTrue(g3["identity_ok"])
        wrong = ex.gate3_root((k + 1, y0), u_of=lambda v: (e * d - 1) // (N + 1 - v))
        self.assertFalse(wrong["ok"])

    def test_pair_with_wrong_identity_fails(self):
        g3 = ex.gate3_root((5, 101), u_of=lambda v: v + 1)
        self.assertFalse(g3["ok"])
        self.assertFalse(g3["identity_ok"])

    def test_expected_mismatch_fails(self):
        self.assertFalse(ex.gate3_root((5, 9), expected=(5, 10))["ok"])

    def test_missing_root_fails(self):
        self.assertFalse(ex.gate3_root(None)["ok"])

    def test_factor_candidate(self):
        N = 1009 * 1013
        g3 = ex.gate3_root(1009, modulus=N, verify_exact=lambda c: N % c == 0)
        self.assertTrue(g3["ok"], g3["errors"])
        self.assertFalse(ex.gate3_root(3, modulus=N, verify_exact=lambda c: N % c == 0)["ok"])

    def test_object_root_needs_a_verifier(self):
        self.assertFalse(ex.gate3_root("x0")["ok"])


class TestGateReport(unittest.TestCase):

    def test_only_evidence_backs_a_gate(self):
        rep = ex.gates(rows=diag_basis([3, 5, 7]), monomials=[(0, 0), (1, 0), (2, 0)])
        self.assertIs(rep.g1_manual_det, True)
        self.assertIsNone(rep.g2_dim_sweep)
        self.assertIsNone(rep.g3_root)
        self.assertFalse(rep.all_pass)
        self.assertEqual(rep.as_gates(), {"g1_manual_det": True,
                                         "g2_dim_sweep": None, "g3_root": None})

    def test_all_three_gates(self):
        rows = diag_basis([3, 5, 7])
        rep = ex.gates(
            rows=rows, monomials=[(0, 0), (1, 0), (2, 0)],
            dim_sweep=[20, 40, 80],
            observations=[(20, -55.0), (40, -27.0), (80, -13.0)],
            root=(11, 44), expected=(11, 44))
        self.assertTrue(rep.all_pass)
        self.assertEqual(rep.as_gates(), {"g1_manual_det": True,
                                         "g2_dim_sweep": [20, 40, 80],
                                         "g3_root": True})

    def test_failing_g2_records_no_sweep(self):
        rep = ex.gates(rows=diag_basis([3, 5, 7]),
                       monomials=[(0, 0), (1, 0), (2, 0)],
                       dim_sweep=[20, 40, 80],
                       observations=[(20, -3.0), (40, 1.0), (80, -0.4)])
        self.assertIsNone(rep.g2_dim_sweep)
        self.assertFalse(rep.all_pass)

    def test_gate_report_is_a_valid_record_section(self):
        rep = ex.gates(rows=diag_basis([3, 5, 7]),
                       monomials=[(0, 0), (1, 0), (2, 0)])
        rec = sample(g1_manual_det=rep.g1_manual_det,
                     g2_dim_sweep=rep.g2_dim_sweep, g3_root=rep.g3_root)
        self.assertEqual(ex.validate(rec), [])



class TestG2Pending(unittest.TestCase):
    """A sweep that has not settled is PENDING, not a verdict."""

    def test_flip_on_the_last_step_is_pending(self):
        """A 2-dim sweep that only just crosses cannot settle: ask for more dims.

        (With min_dims=3 observational points in the tail, a crossing is always
        inside the tail by construction, so the pending case needs min_dims=2.)
        """
        obs = [(3, -1.626), (9, 11.304)]
        g2 = ex.gate2([3, 9], obs, min_dims=2)
        self.assertFalse(g2["ok"])
        self.assertEqual(g2["status"], "pending")
        self.assertIn("extend the sweep", g2["reason"])

    def test_three_point_crossing_is_judged_inside_the_tail(self):
        """The real BD sweep 3 -> 9 -> 14 flips at position -2: that IS a verdict."""
        g2 = ex.gate2([3, 9, 14], [(3, -1.626), (9, 11.304), (14, 18.561)])
        self.assertEqual(g2["status"], "fail")
        self.assertIn("finite-size artefact", g2["reason"])

    def test_flip_inside_the_tail_is_fail(self):
        obs = [(3, -1.0), (9, 11.0), (14, -3.0), (20, 5.0)]
        g2 = ex.gate2([3, 9, 14, 20], obs)
        self.assertEqual(g2["status"], "fail")
        self.assertIn("finite-size artefact", g2["reason"])
        # a two-point crossing with min_dims=2 is pending; with the default it
        # is judged, because two points is not a convergence claim anyway
        self.assertEqual(ex.gate2([3, 9], [(3, -1.0), (9, 11.0)])["status"], "pending")

    def test_pass_status(self):
        obs = [(20, -55.0), (40, -27.0), (80, -13.0), (160, -6.0)]
        self.assertEqual(ex.gate2([20, 40, 80, 160], obs)["status"], "pass")

    def test_float_route_crash_is_reported_not_swallowed(self):
        """lattice.log2_abs_det has no zero-pivot guard; G1 must survive it."""
        rows = diag_basis([3, 5, 7])
        value, warn = ex._safe_log2_det(rows, "det")
        self.assertAlmostEqual(value, __import__("math").log2(105), places=12)
        self.assertIsNone(warn)
        # swap the route for one that blows up the way the repo route does
        crashed, warn = ex._safe_log2_det(
            rows, "det", route=lambda target: __import__("math").log2(0.0))
        self.assertEqual(crashed, float("-inf"))
        self.assertIn("ValueError", warn)


if __name__ == "__main__":
    unittest.main()
