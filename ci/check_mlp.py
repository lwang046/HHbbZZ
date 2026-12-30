#!/usr/bin/env python3
"""Check MLP output against the same MC skim run without inference.

Usage: check_mlp.py REF_ROOT MLP_ROOT
"""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

SKIM = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SKIM))
from MLPInference import load_aliases, route
from selection_variations import VIEWS

EXPECTED_MLP_BRANCHES = {
    "D_bkg_kin",
    "MLP_fold",
    "MLP_score",
    "Sel_D_bkg_kin",
    "Sel_MLP_score",
    "Sel_MLP_jet1Mass",
    "Sel_MLP_jet2Mass",
}


def check(reference, scored):
    models = SKIM / "data" / "MLP"
    payload = (models / "manifest.json").read_bytes()
    digest = hashlib.sha256(payload).hexdigest()
    version = json.loads(payload)["version"]
    aliases = load_aliases(models / "aliases.txt")

    meta = scored["MLPMetadata"]
    assert meta["version"].array(library="np").tolist() == [version], "MLPMetadata version mismatch"
    assert meta["manifestSHA256"].array(library="np").tolist() == [digest], "MLPMetadata SHA-256 mismatch"
    eras = meta["era"].array(library="np").tolist()
    assert len(eras) == 1 and eras[0] in range(5), f"Unexpected MLPMetadata era: {eras}"
    assert tuple(scored["SelectionViews"]["viewName"].array(library="np")) == VIEWS, "SelectionViews mismatch"

    tree = scored["Events"]
    original = reference["Events"]
    orig_branches = set(original.keys())
    scored_branches = set(tree.keys())
    assert orig_branches.issubset(scored_branches), (
        f"Missing base branches: {orig_branches - scored_branches}"
    )
    added = scored_branches - orig_branches
    assert added == EXPECTED_MLP_BRANCHES, f"Unexpected added branches: {sorted(added)}"

    keys = ("run", "luminosityBlock", "event")
    for name in keys + ("genWeight", "Sel_isSR", "Sel_isZXCR", "Sel_nJet", "Sel_mass4l"):
        assert ak.almost_equal(tree[name].array(), original[name].array(), rtol=0, atol=0), name

    events = zip(*(tree[name].array(library="np") for name in keys))
    expected = [route(*key, aliases) for key in events]
    folds = tree["MLP_fold"].array(library="np")
    np.testing.assert_array_equal(folds, expected)

    for name in ("MLP_score", "D_bkg_kin"):
        values = ak.to_numpy(tree["Sel_" + name].array())
        assert values.shape == (tree.num_entries, len(VIEWS)), name
        np.testing.assert_array_equal(values[:, 0], tree[name].array(library="np"))
        assert np.all((values == -1) | ((values >= 0) & (values <= 1))), name

    scores = ak.to_numpy(tree["Sel_MLP_score"].array())
    valid = scores >= 0
    np.testing.assert_array_equal(valid, ak.to_numpy(tree["Sel_D_bkg_kin"].array()) >= 0)
    for name in ("Sel_MLP_jet1Mass", "Sel_MLP_jet2Mass"):
        masses = ak.to_numpy(tree[name].array())
        assert masses.shape == (tree.num_entries, len(VIEWS)), name
        assert np.all(np.isfinite(masses)), name
        assert np.all(masses[valid] >= 0), name
        assert np.all(masses[~valid] == -1), name

    assert set(folds[valid[:, 0]]) == set(range(5)), "Expected all 5 folds in valid nominal events"
    assert np.all(valid.sum(axis=0) > 0), "Expected valid scores in every selection view"
    assert np.ptp(scores[valid]) > 0, "Expected non-constant MLP scores"
    print(f"MLP: {tree.num_entries} events, {valid[:, 0].sum()} nominal scores, {valid.sum()} scored views")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path, help="Skim ROOT file produced without --mlp")
    parser.add_argument("scored", type=Path, help="Skim ROOT file produced with --mlp")
    args = parser.parse_args()
    with uproot.open(args.reference) as reference, uproot.open(args.scored) as scored:
        check(reference, scored)


if __name__ == "__main__":
    main()
