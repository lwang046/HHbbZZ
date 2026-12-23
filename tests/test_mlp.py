"""Lightweight regression checks, no CMSSW needed."""

import ctypes
import hashlib
import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from MLPInference import ERA, MLPInference, load_aliases, route


class Output(dict):
    def fillBranch(self, name, value):
        self[name] = value


class DummyLib:
    def __init__(self):
        self.destroyed = 0

    def mlp_finish(self, engine, fold, n, scores):
        assert n == 2 and fold == 4
        scores[0], scores[1] = 0.25, 0.75

    def mlp_destroy(self, engine):
        self.destroyed += 1


class TestMLP(unittest.TestCase):
    def test_hash(self):
        vectors = [
            (0, 0, 0, 0),
            (1, 1, 1, 4),
            (1, 1, 2, 3),
            (367995, 128, 4294967317, 1),
            (2**32 - 1, 2**32 - 1, 2**64 - 1, 2),
            (1, 402, 2**53 + 3, 3),
        ]
        for run, lumi, event, fold in vectors:
            self.assertEqual(route(run, lumi, event, {}), fold)
        self.assertEqual(route(1, 1, 1, {(1, 1, 1): 2}), 2)
        self.assertEqual(sorted(ERA.values()), list(range(5)))

    def test_route_rejects_invalid_run_or_lumi(self):
        for run, lumi in [(-1, 0), (0, -1), (2**32, 0), (0, 2**32)]:
            with self.assertRaises(ValueError):
                route(run, lumi, 1, {})

    def test_unsupported_era_raises_value_error(self):
        with self.assertRaisesRegex(ValueError, "Unsupported MLP era"):
            MLPInference(2018, "")
        with self.assertRaisesRegex(ValueError, "Unsupported MLP era"):
            MLPInference(2024, "pre_EE")

    def test_packaged_assets(self):
        home = ROOT / "data/MLP"
        meta = json.loads((home / "manifest.json").read_text())
        self.assertEqual(meta["version"], "MLP_splitmix_v1")
        self.assertEqual(len(meta["folds"]), 5)
        for k, group in enumerate(meta["folds"]):
            self.assertEqual([info["seed"] for info in group], [42, 137, 314])
            self.assertIn(f"fold{k}.pt", meta["sha256"])
        for name, checksum in meta["sha256"].items():
            self.assertEqual(hashlib.sha256((home / name).read_bytes()).hexdigest(), checksum)
        aliases = load_aliases(home / "aliases.txt")
        self.assertEqual(len(aliases), len((home / "aliases.txt").read_text().splitlines()))
        for (run, lumi, event), fold in aliases.items():
            self.assertIn(fold, range(5))
            self.assertNotEqual(route(run, lumi, event, {}), fold)

    def test_load_aliases_rejects_malformed_or_duplicate(self):
        with tempfile.TemporaryDirectory() as tmp:
            bad_fold = Path(tmp) / "bad_fold.txt"
            bad_fold.write_text("1 2 3 5\n")
            with self.assertRaisesRegex(ValueError, "Invalid fold"):
                load_aliases(bad_fold)

            duplicate = Path(tmp) / "dup.txt"
            duplicate.write_text("1 2 3 0\n1 2 3 1\n")
            with self.assertRaisesRegex(ValueError, "Duplicate alias key"):
                load_aliases(duplicate)

    def test_migration_close_and_branch_filters(self):
        mlp = object.__new__(MLPInference)
        mlp.fold, mlp.values, mlp.engine, mlp.lib = 4, [-1.0, 0.6, -1.0, 0.4], ctypes.c_void_p(1), DummyLib()
        mlp.masses = [(-1.0, -1.0), (3.0, 5.0), (-1.0, -1.0), (7.0, 9.0)]
        mlp.init = mlp.elapsed = 0.0
        mlp.scored = 0
        out = Output()
        mlp.fill_branches(out)
        self.assertEqual(out["MLP_score"], -1.0)
        self.assertEqual(out["Sel_MLP_score"], [-1.0, 0.25, -1.0, 0.75])
        self.assertEqual(out["D_bkg_kin"], -1.0)
        self.assertEqual(out["Sel_D_bkg_kin"], mlp.values)
        self.assertEqual(out["MLP_fold"], 4)
        self.assertEqual(out["Sel_MLP_jet1Mass"], [-1.0, 3.0, -1.0, 7.0])
        self.assertEqual(out["Sel_MLP_jet2Mass"], [-1.0, 5.0, -1.0, 9.0])

        # Closing twice must only destroy the native engine once.
        mlp.close()
        mlp.close()
        self.assertEqual(mlp.lib.destroyed, 1)

        for name in ["keep_and_drop.txt", "keep_and_drop_data.txt"]:
            lines = (ROOT / name).read_text().splitlines()
            for branch in ("MLP_fold", "MLP_score", "D_bkg_kin", "Sel_*"):
                self.assertIn("keep " + branch, lines)


if __name__ == "__main__":
    unittest.main()
