"""Run 3 b-tagging shape scale factors for HHbbZZ analysis.

Store nominal good-jet SFs and event-level variations for 2022 and 2023 MC.
Data and 2024 MC are skipped. The 2024 UParT shape payload is unavailable in the configuration checked for this version.
References:
https://btv-wiki.docs.cern.ch/PerformanceCalibration/shapeCorrectionSFRecommendations/

1. Nominal per-jet branches (2)
-------------------------------
goodJet_btagShapeSF[ngoodJets]        Float_t
    Central RobustParT SF for good jet i, aligned with goodJet_pt[i] and goodJet_btagRPT[i].
    Its MC flavour is Jet_hadronFlavour[goodJet_idx[i]] (5 = b, 4 = c, 0 = light/gluon).

goodJet_btagShapeSFValid[ngoodJets]   Bool_t
    True if the SF was evaluated, even when it equals 1. Skipped jets keep SF = 1
    and False for |eta| >= 2.5, a finite negative score or an inactive nominal view.

2. Nominal event branch (1)
---------------------------
allgoodJet_btagShapeWeightRaw         Float_t
    Product of SFs for all eligible good jets, including those outside the Hbb pair.

    Finite b-jet calibration sample size, shape component 2.
allgoodJet_btagShapeWeightRaw_lfstats1Up  allgoodJet_btagShapeWeightRaw_lfstats1Down
    Finite light-jet calibration sample size, shape component 1.
allgoodJet_btagShapeWeightRaw_lfstats2Up  allgoodJet_btagShapeWeightRaw_lfstats2Down
    Finite light-jet calibration sample size, shape component 2.
allgoodJet_btagShapeWeightRaw_cferr1Up    allgoodJet_btagShapeWeightRaw_cferr1Down
    Charm-jet SF uncertainty, component 1.
allgoodJet_btagShapeWeightRaw_cferr2Up    allgoodJet_btagShapeWeightRaw_cferr2Down
    Charm-jet SF uncertainty, component 2.

3. B-tag SF uncertainties (8 sources, 16 Float_t event weights)
--------------------------------------------------------------
Use these branches to build Up/Down MLP templates for the b-tag calibration.
Keep the nominal event selection, jet ranking, b-tag scores and MLP score. Only the weight used to fill the histogram changes.

Each branch is a complete raw product. 
For the hfUp template, for example, use allgoodJet_btagShapeWeightRaw_hfUp as B in section 5 instead of the nominal product. 
Vary one source at a time. Up can give a smaller weight.

The names describe the source of the uncertainty. 
The iterative calibration couples b and light jets, so both vary together for hf, lf and the four stats sources. 
Only c jets vary for cferr1/2. All other jets keep their central SF.

allgoodJet_btagShapeWeightRaw_hfUp        allgoodJet_btagShapeWeightRaw_hfDown
    Uncertainty in the b/c jet fraction in the light-jet calibration sample.
allgoodJet_btagShapeWeightRaw_lfUp        allgoodJet_btagShapeWeightRaw_lfDown
    Uncertainty in the light/c jet fraction in the b-jet calibration sample.
allgoodJet_btagShapeWeightRaw_hfstats1Up  allgoodJet_btagShapeWeightRaw_hfstats1Down
    Finite b-jet calibration sample size, shape component 1.
allgoodJet_btagShapeWeightRaw_hfstats2Up  allgoodJet_btagShapeWeightRaw_hfstats2Down
    Finite b-jet calibration sample size, shape component 2.
allgoodJet_btagShapeWeightRaw_lfstats1Up  allgoodJet_btagShapeWeightRaw_lfstats1Down
    Finite light-jet calibration sample size, shape component 1.
allgoodJet_btagShapeWeightRaw_lfstats2Up  allgoodJet_btagShapeWeightRaw_lfstats2Down
    Finite light-jet calibration sample size, shape component 2.
allgoodJet_btagShapeWeightRaw_cferr1Up    allgoodJet_btagShapeWeightRaw_cferr1Down
    Charm-jet SF uncertainty, component 1.
allgoodJet_btagShapeWeightRaw_cferr2Up    allgoodJet_btagShapeWeightRaw_cferr2Down
    Charm-jet SF uncertainty, component 2.
    
4. Weights for lepton and jet momentum shifts (1 array)
-------------------------------------------------------
Sel_allgoodJet_btagShapeWeightRaw[nSel]   Float_t
    Entry k is the raw product for the good jets selected after momentum shift k. 
    A jet can cross the pT threshold or be removed by lepton cleaning.

Use this array when building electron, muon, JES or JER templates. 
For each k,
check Sel_isSR[k] or Sel_isZXCR[k] for the target region, even if nominal fails.
Use Sel_nJet[k] for the category and the matching inputs for MLP inference.
Fill the shifted score using entry k as B in section 5. Inactive slots store 1.

    Index 0 equals allgoodJet_btagShapeWeightRaw. Check SelectionViews for available slots.
    Object     scaleUp   scaleDn   smearUp   smearDn
    Electron       1         2         3         4
    Muon           5         6         7         8
    Jet            9        10        11        12

Example: 
JES Down (k = 10) can move a 4l2j event into 4l1j. Use the 4l1j MLP and Sel_allgoodJet_btagShapeWeightRaw[10] for that event if it passes 4l1j.
JES uses up_jes/down_jes for b and light jets. JER and lepton shifts use central SFs on the shifted selection. 
Include this effect in the same momentum nuisance. Do not add a separate b-tag nuisance for it.

5. Shape SF normalization before plotting or building templates
--------------------------------------------------------------
Apply this normalization to b-tagging shape SFs only.

For each process, normalization group and systematic variation, use the full pre-tag sample to calculate:
    r = sum(w) / sum(w * B)
    w_final = w * B * r
    where w is the original signed MC event weight excluding b-tagging corrections, and B is the raw event-level shape SF.


"""


import argparse
import hashlib
import math
import os
from pathlib import Path

# Keep the production payload version or checksum for reproducibility.
ROOT = Path("/cvmfs/cms-griddata.cern.ch/cat/metadata/BTV")
REF = {
    "22": "Run3-22CDSep23-Summer22-NanoAODv12/latest",
    "22EE": "Run3-22EFGSep23-Summer22EE-NanoAODv12/latest",
    "23": "Run3-23CSep23-Summer23-NanoAODv12/latest",
    "23BPix": "Run3-23DSep23-Summer23BPix-NanoAODv12/latest",
    "24": "Run3-24CDEReprocessingFGHIPrompt-Summer24-NanoAODv15/latest",
}
ERA = {(2022, "pre_EE"): "22", (2022, "post_EE"): "22EE",
       (2023, "pre_BPix"): "23", (2023, "post_BPix"): "23BPix",
       (2024, None): "24"}
SOURCES = ("hf", "lf", "hfstats1", "hfstats2", "lfstats1", "lfstats2", "cferr1", "cferr2")
LABELS = {s + d: d.lower() + "_" + s for s in SOURCES for d in ("Up", "Down")}
JES = {"Jet_scaleUp": "up_jes", "Jet_scaleDn": "down_jes"}
BASE = "allgoodJet_btagShapeWeightRaw"
VIEW = "Sel_" + BASE

def path_for(era):
    return Path(os.environ.get("HHBBZZ_BTV_" + era, ROOT / REF[era] / "btagging.json.gz"))

def load_set(era):
    import correctionlib
    path = path_for(era)
    if not path.is_file():
        raise FileNotFoundError(str(path))
    # Record which payload "latest" meant when running this job.
    print(f"[BTagShapeSF] {era} SHA256: {hashlib.sha256(path.read_bytes()).hexdigest()}", flush=True)
    return correctionlib.CorrectionSet.from_file(str(path))


def check_inputs(corr):
    types = [x.type for x in corr.inputs]
    names = [x.name.lower().replace("_", "") for x in corr.inputs]
    if types != ["string","int","real","real","real"] or any(
        n not in allowed for n, allowed in zip(names, [
            ("systematic", "syst", "variation"), ("flavor", "flavour", "hadronflavour"),
            ("abseta",), ("pt",), ("discriminant", "discriminator", "discr", "score", "btag")])):
        raise ValueError("Review correction input schema: %s %s" % (names, types))

def evaluate(corr, label, flav, eta, pt, score):
    if flav not in (0, 4, 5) or not (0 <= score <= 1 and 0 <= eta < 2.5 and
                                      pt >= 20 and math.isfinite(pt)):
        raise ValueError("Invalid jet for shape trial: %r" % ((flav, eta, pt, score),))
    # Vary b and light simultaneously. Only cferr1/2 vary charm.
    if label != "central" and (flav == 4) != ("_cferr" in label):
        label = "central"
    args = (label, flav, eta, pt, score)
    try:
        value = float(corr.evaluate(*args))
    except Exception as exc:
        raise RuntimeError("BTV evaluation failed for %r" % (args,)) from exc
    if not math.isfinite(value) or value <= 0:
        raise ValueError("Review non-positive/non-finite SF %r for %r" % (value, args))
    return value

def probe(corr, with_jes):
    check_inputs(corr)
    for label in ["central", *LABELS.values(), *(JES.values() if with_jes else ())]:
        for flav in (0, 4, 5):
            for pt in (25., 65.):
                evaluate(corr, label, flav, 0.7, pt, 0.6)

class ShapeTrial:
    def __init__(self, corr, score, views):
        self.corr, self.score, self.views = corr, score, tuple(views)
        if not self.views or self.views[0] != "nominal":
            raise ValueError("Expected nominal in slot 0")
        probe(corr, any(v in JES for v in self.views))
        
    def book(self, out):
        for key in [BASE] + [BASE + "_" + s for s in LABELS]:
            out.branch(key, "F")
        out.branch(VIEW, "F", lenVar="nSel")
        out.branch("goodJet_btagShapeSF", "F", lenVar="ngoodJets")
        out.branch("goodJet_btagShapeSFValid", "O", lenVar="ngoodJets")

    def fill(self, out, jets, results, shifted_value):
        if len(self.views) != len(results):
            raise ValueError("Selection view count mismatch")
        cache = {}
        # Preserve the nominal goodJet_idx ordering, even for skipped jets and
        # events kept only by a shifted view. A unit SF alone does not imply invalidity.
        n = len(results[0]["goodJetIdx"])
        jet_sf = [1.0] * n
        jet_valid = [False] * n

        def product(view, row, label, *, save_jets=False):
            if not (row["isSR"] or row["isZXCR"]):
                return 1.0  # inactive view: use Sel_isSR[k] or Sel_isZXCR[k]
            indices = row["goodJetIdx"]
            if len(set(indices)) != len(indices) or len(indices) != row["nJet"]:
                raise ValueError("Inconsistent goodJetIdx")
            w = 1.
            for pos, i in enumerate(indices):
                if not 0 <= i < len(jets):
                    raise IndexError(i)
                j = jets[i]
                # Preserve the analysis jets; only central jets enter the SF.
                eta = abs(float(j.eta))
                if not math.isfinite(eta):
                    raise ValueError("Invalid jet eta")
                if eta >= 2.5:
                    continue
                pt = float(shifted_value(j, "Jet", "pt", view))
                score = float(getattr(j, self.score))
                # Preserve the existing analysis convention for negative scores.
                if math.isfinite(score) and score < 0.0:
                    continue
                key = (i, pt, label)
                if key not in cache:
                    cache[key] = evaluate(self.corr, label, int(j.hadronFlavour),
                                          eta, pt, score)
                if save_jets:
                    jet_sf[pos] = cache[key]
                    jet_valid[pos] = True
                w *= cache[key]
            if not math.isfinite(w) or w <= 0:
                raise ValueError("Invalid shape product")
            return w

        # Total JES: shift both the jet kinematics and the SF label.
        # JER and lepton shifts use the central SF on their own selected jets.
        # Each output stores an absolute product, never a ratio to nominal.
        weights = [
            product(v, row, JES.get(v, "central"), save_jets=(k == 0))
            for k, (v, row) in enumerate(zip(self.views, results))
        ]
        out.fillBranch("goodJet_btagShapeSF", jet_sf)
        out.fillBranch("goodJet_btagShapeSFValid", jet_valid)
        out.fillBranch(VIEW, weights)
        out.fillBranch(BASE, weights[0])
        for name,label in LABELS.items():
            out.fillBranch(BASE + "_" + name, product("nominal",results[0],label))

def configure(year, tag, nano, mc, mode, views):
    if not mc or mode not in ("4l", "4l2j") or year < 2022:
        return None

    if year == 2024:
        era = "24"
    else:
        era = ERA[(year, tag)]
    if era == "24":
        print(
            "[WARNING] UParTAK4_shape is unavailable "
            "for 2024. B-tagging shape SF is disabled.",
            flush=True
        )
        return None
    if nano not in (12, 13):
        raise ValueError(
            f"Unsupported NanoAOD version for b-tag shape SF: {nano}"
        )
    name = "robustParticleTransformer_shape"
    cs = load_set(era)
    if name not in cs.keys():
        raise KeyError(
            f"Missing correction {name} in {path_for(era)}. "
            f"Available keys: {list(cs.keys())}"
        )
    print(
        f"[BTagShapeSF] Campaign: {era}",
        f"[BTagShapeSF] JSON: {path_for(era)}",
        f"[BTagShapeSF] Correction: {name}",
        sep="\n",
        flush=True
    )
    return ShapeTrial(cs[name], "btagRobustParTAK4B", views)


def normalization(sum_before, sum_after):
    """Use global signed sums in the same pre-tag bin, separately per SF variation."""
    if not all(math.isfinite(x) and x > 0 for x in (sum_before,sum_after)):
        raise ValueError("Review sparse or non-positive normalization bin")
    return sum_before / sum_after

class ShapeNormalization:
    """Two passes over one complete pre-tag MC population, after merging jobs.

    group is a hashable key supplied by the analysis, for example
    (campaign, process, region, njet_bin, flavour_composition).
    For each view use its own pre-tag selection, group and signed base weight.
    The base weight must exclude b tagging. Add each event once per variation.
    Use add_event on pass 1, finalize once, then weight on pass 2.
    """
    def __init__(self):
        self.sums = {}
        self.factors = None

    @staticmethod
    def products(event, k=0):
        """Read a PyROOT event. An inactive view must never enter the sums."""
        if not 0 <= k < event.nSel:
            raise IndexError(k)
        if not (event.Sel_isSR[k] or event.Sel_isZXCR[k]):
            raise ValueError("Skip inactive selection views before normalization")
        if k:
            return {("view", k): float(getattr(event, VIEW)[k])}
        return {("nominal", name): float(getattr(event, name))
                for name in [BASE] + [BASE + "_" + s for s in LABELS]}

    def add_event(self, event, group, base_weight, k=0):
        if self.factors is not None:
            raise RuntimeError("Normalization already finalized")
        w = float(base_weight)
        if not math.isfinite(w):
            raise ValueError("Non-finite base weight")
        for variation, raw in self.products(event, k).items():
            if not math.isfinite(raw) or raw <= 0:
                raise ValueError(f"Invalid b-tag product for {variation}")
            sums = self.sums.setdefault((group, variation), [0., 0., 0.])
            sums[0] += w
            sums[1] += w * raw
            sums[2] += abs(w)


    def finalize(self):
        if not self.sums:
            raise ValueError("No pre-tag entries")
        factors = {}
        for key, (before, after, absolute) in self.sums.items():
            try:
                factors[key] = normalization(before, after)
                if not math.isfinite(factors[key]) or factors[key] <= 0:
                    raise ValueError("Invalid normalization factor")
            except ValueError as exc:
                raise ValueError(f"Review or merge sparse bin {key}: "
                                 f"before={before}, after={after}, sumAbsW={absolute}") from exc
        self.factors = factors
        return dict(factors)

    def weight(self, event, group, base_weight, k=0, source=None):
        """Return the full signed MC weight. source is e.g. 'hfUp' or None."""
        if self.factors is None:
            raise RuntimeError("Call finalize after summing the full pre-tag sample")
        if source is not None and (k or source not in LABELS):
            raise ValueError("Choose one b-tag source OR one shifted selection")
        if not 0 <= k < event.nSel or not (event.Sel_isSR[k] or event.Sel_isZXCR[k]):
            raise ValueError("Skip inactive or missing selection views")
        if k:
            key = ("view", k)
            raw = float(getattr(event, VIEW)[k])
        else:
            name = BASE if source is None else BASE + "_" + source
            key = ("nominal", name)
            raw = float(getattr(event, name))
        return float(base_weight) * raw * self.factors[group, key]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--inspect", choices=list(REF), nargs="+", required=True)
    args = ap.parse_args()
    failed = False
    for era in args.inspect:
        print("=" * 80)
        print(era, path_for(era))
        try:
            cs = load_set(era)
            print("Available keys",sorted(cs.keys()))
            target = "UParTAK4_shape" if era == "24" else "robustParticleTransformer_shape"
            for name in sorted(cs.keys()):
                if name.endswith("_shape"):
                    print(name,[(x.name,x.type) for x in cs[name].inputs])
            if target not in cs.keys():
                if era == "24":
                    print("[WARNING] UParTAK4_shape is not available for 2024. Skipping shape SF inspection.")
                    continue
                raise KeyError(f"Missing correction {target} for {era}")
            c = cs[target]
            print(c.description)
            probe(c, False)
            print("Central and 8 source smoke tests passed")
            probe(c, True)
            print("Total JES smoke test passed. Check physical prescription separately.")
        except Exception as exc:
            failed = True
            print("CHECK:",repr(exc),repr(exc.__cause__))
    raise SystemExit(int(failed))
