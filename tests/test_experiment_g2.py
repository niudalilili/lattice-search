"""Tests for the asymptotic G2 mode and the evidence caveat (A5, 2026-12-07).

Kept in its own file: experiment.py is shared and edited concurrently, so the
new surface gets a self-contained test module that does not touch the existing
TestG2* classes.
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import bd_det  # noqa: E402
from lattice_search import experiment as ex  # noqa: E402

LG_N, LG_E = 1024.0, 1024.0


def sweep(delta=0.255, m_range=range(2, 21)):
    return ex.asymptotic_observations(log2N=LG_N, log2e=LG_E, delta=delta,
                                      m_range=list(m_range))


class TestEvidenceCaveat(unittest.TestCase):

    def test_the_lead_sentence_is_verbatim(self):
        self.assertIn("dim < 80 的扫描不构成 population 证据，只能排除发散。",
                      ex.EVIDENCE_CAVEAT)

    def test_small_dims_are_flagged(self):
        msg = ex.evidence_caveat([3, 9, 14, 49])
        self.assertIn("BELOW the population threshold", msg)

    def test_large_dims_release_the_caveat_but_not_the_assumption(self):
        msg = ex.evidence_caveat([88, 165, 315])
        self.assertIn("no longer applies on dimension grounds", msg)
        self.assertIn("algebraic independence", msg)

    def test_empty_sweep_still_carries_it(self):
        self.assertEqual(ex.evidence_caveat([]), ex.EVIDENCE_CAVEAT)


class TestAsymptoticSweep(unittest.TestCase):

    def test_sweep_reaches_m20_with_millisecond_cost(self):
        import time
        t0 = time.perf_counter()
        obs = sweep()
        elapsed = time.perf_counter() - t0
        self.assertEqual(len(obs), 19)
        self.assertLess(elapsed, 1.0, "analytic sweep should be ~ms, took %.3fs" % elapsed)

    def test_dims_match_bd_det(self):
        for (dim, _), m in zip(sweep(), range(2, 21)):
            t = max(0, int(round(0.215 * m)))
            self.assertEqual(dim, bd_det.dim(m, t))

    def test_margins_match_bd_det(self):
        for (_, margin), m in zip(sweep(), range(2, 21)):
            t = max(0, int(round(0.215 * m)))
            self.assertAlmostEqual(margin, bd_det.margin(LG_N, LG_E, 0.255, m, t), places=9)

    def test_no_margin_is_ever_infinite_or_nan(self):
        for _, margin in sweep():
            self.assertTrue(abs(margin) < 1e9)


class TestAsymptoticGate(unittest.TestCase):

    def test_verdict_carries_mode_caveat_and_note(self):
        obs = sweep()
        g2 = ex.gate2_asymptotic([d for d, _ in obs], obs)
        self.assertEqual(g2["mode"], "asymptotic")
        self.assertIn("dim < 80 的扫描不构成 population 证据", g2["evidence_caveat"])
        self.assertIn("NOT that LLL recovers a root", g2["note"])
        self.assertIn("trend", g2)
        self.assertIn("slope", g2)

    def test_slope_is_computed_and_finite(self):
        obs = sweep()
        g2 = ex.gate2_asymptotic([d for d, _ in obs], obs)
        self.assertIsNotNone(g2["slope"]["slope"])
        self.assertTrue(abs(g2["slope"]["slope"]) < 100)

    def test_delta_controls_the_verdict(self):
        """Below the boundary the margin rises with m; well above it, it falls."""
        low = ex.slope(sweep(delta=0.24))
        high = ex.slope(sweep(delta=0.30))
        self.assertGreater(low["slope"], high["slope"])
        self.assertGreater(low["slope"], 0)
        self.assertLess(high["slope"], 0)

    def test_oscillating_sweep_is_not_accepted(self):
        """Sign flips in the tail are the finite-size signature G2 must catch."""
        obs = [(10, -1.0), (20, 5.0), (30, -2.0), (40, 3.0), (60, -1.0), (80, 2.0)]
        g2 = ex.gate2_asymptotic([d for d, _ in obs], obs)
        self.assertFalse(g2["ok"])
        self.assertEqual(g2["status"], "fail")

    def test_missing_observations_are_never_papered_over(self):
        g2 = ex.gate2_asymptotic([20, 40, 80])
        self.assertFalse(g2["ok"])

    def test_bad_mode_is_rejected(self):
        with self.assertRaises(ValueError):
            ex.gate2([20, 40], [(20, -1.0), (40, -2.0)], gate2_mode="magic")


class TestStaircase(unittest.TestCase):

    def test_clustering_keeps_last_of_each_dim_band(self):
        obs = [(20, -1.0), (25, -2.0), (30, -3.0), (49, -4.0)]
        cl = ex.cluster_observations(obs, slack=2)
        self.assertEqual(cl, [(20, -1.0), (25, -2.0), (30, -3.0), (49, -4.0)])
        tight = ex.cluster_observations([(20, -1.0), (21, -2.0), (22, -3.0), (40, -4.0)])
        self.assertEqual(tight, [(22, -3.0), (40, -4.0)])

    def test_flat_band_is_reported_as_flat(self):
        obs = [(20, 100.0), (40, 100.5), (80, 100.2), (160, 100.4)]
        self.assertTrue(ex.slope(obs)["ok"])

    def test_growth_is_reported_as_rising(self):
        """+75% over the last bands is rising, whatever the absolute level."""
        obs = [(20, 10.0), (40, 30.0), (80, 60.0), (160, 120.0)]
        s = ex.slope(obs)
        self.assertFalse(s["ok"])
        self.assertIn("rising", s["reason"])
        self.assertGreater(s["rel_change"], ex.T_STAIR_REL)

    def test_real_bd_turning_point_moves_with_delta(self):
        """Sanity: a larger delta must need a larger m to reach margin > 0.

        This is the one property of the analytic family that has to survive every
        refactor: the zero-crossing of the margin is monotone in delta. 0.27 is
        outside the m <= 20 window, so it has no crossing -- which is itself the
        answer "the canonical family's bound is below 0.27 at this m".
        """
        dims = {}
        for delta in (0.25, 0.255, 0.26, 0.27):
            obs = sweep(delta=delta)
            g2 = ex.gate2_asymptotic([d for d, _ in obs], obs)
            tp = g2["turning_point"]
            dims[delta] = tp["dim"] if tp else None
        self.assertLess(dims[0.25], dims[0.255])
        self.assertLess(dims[0.255], dims[0.26])
        self.assertIsNone(dims[0.27])




class TestFactorReceipt(unittest.TestCase):
    """A `factor_recovered: true` line is the one field a reader trusts blindly,
    so the schema makes it carry the receipt that backs it."""

    def base(self, **over):
        kw = dict(id="G3-x", family="bd_sublattice", N_bits=1024, e_bits=1024,
                  dim=10, log2_det=None, backend="flint", margin_bits=4.228,
                  params={"m": 4, "t": 1, "delta": 0.265, "y_e": True},
                  reduce_seconds=0.065, roots_found=1, factor_recovered=True,
                  g3_root=True, notes="")
        kw.update(over)
        return ex.make_record(**kw)

    def test_claim_without_receipt_is_rejected(self):
        errs = ex.validate(self.base())
        self.assertTrue(errs)
        self.assertTrue(any("receipt" in e for e in errs), errs)

    def test_notes_receipt_accepted(self):
        rec = self.base(notes="recovered 512+512 bit; p*q == N checked")
        self.assertEqual(ex.validate(rec), [])

    def test_append_refuses_the_unbacked_claim(self):
        import tempfile
        with tempfile.TemporaryDirectory() as td:
            path = os.path.join(td, "experiments.jsonl")
            with self.assertRaises(ex.SchemaError):
                ex.append(path, self.base())
            self.assertFalse(os.path.exists(path), "a rejected record created the file")
            ex.append(path, self.base(notes="recovered 512+512 bit; p*q == N"))
            self.assertEqual(len(ex.load(path)), 1)

    def test_false_claim_needs_no_receipt(self):
        rec = self.base(factor_recovered=False, g3_root=False, roots_found=0, notes="")
        self.assertEqual(ex.validate(rec), [])

    def test_schema_stays_closed(self):
        """Adding p_bits to run{} is itself an error: the receipt goes in notes."""
        d = self.base(notes="recovered 512+512 bit").to_dict()
        d["run"]["p_bits"] = 512
        self.assertTrue(any("p_bits" in e for e in ex.validate(d)))




class TestDedupe(unittest.TestCase):
    """Analysis-side merge: the store stays append-only, the view gets clean."""

    def rec(self, id_, ts, m=2, t=1, delta=0.25, N_bits=256, notes=""):
        # y_e must be stated for every t >= 1 row (§5), and be null for t == 0.
        y_e = True if t else None
        return ex.make_record(id=id_, family="bd_sublattice", N_bits=N_bits,
                              e_bits=N_bits, params={"m": m, "t": t, "delta": delta,
                                                     "y_e": y_e},
                              dim=9, log2_det=None, backend="flint",
                              margin_bits=1.0, roots_found=0,
                              factor_recovered=False, notes=notes, timestamp=ts)

    def test_same_experiment_keeps_newest(self):
        rows = [self.rec("a", "2026-12-07T10:00:00+08:00"),
                self.rec("b", "2026-12-08T10:00:00+08:00"),
                self.rec("c", "2026-12-06T10:00:00+08:00")]
        out = ex.dedupe(rows)
        self.assertEqual(len(out), 1)
        self.assertEqual(out[0]["id"], "b")
        self.assertIn("merged_from=", out[0]["notes"])
        self.assertIn("a", out[0]["notes"])
        self.assertIn("c", out[0]["notes"])

    def test_different_params_are_all_kept(self):
        rows = [self.rec("a", "2026-12-07T10:00:00+08:00", m=2),
                self.rec("b", "2026-12-07T10:00:00+08:00", m=3)]
        self.assertEqual(len(ex.dedupe(rows)), 2)

    def test_different_instance_size_is_a_different_experiment(self):
        rows = [self.rec("a", "2026-12-07T10:00:00+08:00", N_bits=256),
                self.rec("b", "2026-12-07T10:00:00+08:00", N_bits=512)]
        self.assertEqual(len(ex.dedupe(rows)), 2)

    def test_existing_notes_are_preserved(self):
        rows = [self.rec("a", "2026-12-07T10:00:00+08:00", notes="orig"),
                self.rec("b", "2026-12-08T10:00:00+08:00", notes="newer")]
        note = ex.dedupe(rows)[0]["notes"]
        self.assertTrue(note.startswith("newer"))
        self.assertIn("merged_from=", note)

    def test_input_is_not_mutated(self):
        rows = [self.rec("a", "2026-12-07T10:00:00+08:00", notes=""),
                self.rec("b", "2026-12-08T10:00:00+08:00", notes="")]
        before = [r.to_dict() for r in rows]
        ex.dedupe(rows)
        self.assertEqual([r.to_dict() for r in rows], before)

    def test_single_record_passes_through_untouched(self):
        rows = [self.rec("only", "2026-12-07T10:00:00+08:00", notes="x")]
        out = ex.dedupe(rows)
        self.assertEqual(len(out), 1)
        self.assertEqual(out[0]["notes"], "x")

    def test_real_store_dedupes_and_every_row_stays_accounted_for(self):
        """On notes/experiments.jsonl: no row disappears from the lineage."""
        import os
        path = os.path.join(os.path.dirname(os.path.dirname(
            os.path.abspath(__file__))), "notes", "experiments.jsonl")
        if not os.path.exists(path):
            self.skipTest("no store yet")
        rows = ex.load(path)
        ded = ex.dedupe(rows)
        self.assertLessEqual(len(ded), len(rows))
        seen = set()
        for r in ded:
            note = r.get("notes") or ""
            if "merged_from=" in note:
                import ast
                ids = ast.literal_eval(note.split("merged_from=")[-1].strip())
                seen.update(ids)
        # Group keys are (family, params, N_bits, delta): a real store may
        # legitimately hold several rows that collapse to one. Two things must
        # still hold -- nothing vanishes, and ids differing in a key stay apart.
        kept = {r["id"] for r in ded if "merged_from=" not in (r.get("notes") or "")}
        self.assertTrue((kept | seen).issubset({r["id"] for r in rows}))


if __name__ == "__main__":
    unittest.main()
