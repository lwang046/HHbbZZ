"""Run 3 MLP scores for the nominal and shifted four-lepton candidates."""

import ctypes
import hashlib
import json
import os
import time
from pathlib import Path

_UINT32_LIMIT = 1 << 32
_UINT64_MASK = (1 << 64) - 1
_EXPECTED_VERSION = "MLP_splitmix_v1"
_MELA_CHANNELS = ("4e", "4mu", "2e2mu")

ERA = {
    (2022, "pre_EE"): 0,
    (2022, "post_EE"): 1,
    (2023, "pre_BPix"): 2,
    (2023, "post_BPix"): 3,
    (2024, None): 4,
}


def mix(x):
    """SplitMix64 with the same unsigned arithmetic used in training."""
    x = (x + 0x9E3779B97F4A7C15) & _UINT64_MASK
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & _UINT64_MASK
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & _UINT64_MASK
    return x ^ (x >> 31)


def route(run, lumi, event, aliases):
    """Return the deterministic 5-fold test assignment for an event."""
    run_id = int(run)
    lumi_id = int(lumi)
    if not (0 <= run_id < _UINT32_LIMIT and 0 <= lumi_id < _UINT32_LIMIT):
        raise ValueError(f"Expected unsigned 32-bit run/lumi, got ({run_id}, {lumi_id})")
    # Different event IDs for the same simulated event must share the test fold.
    key = (run_id, lumi_id, int(event) & _UINT64_MASK)
    return aliases.get(key, mix(mix((key[0] << 32) | key[1]) ^ key[2]) % 5)


def load_aliases(path):
    """Load the (run, lumi, event) -> fold override table."""
    aliases = {}
    for line_no, line in enumerate(Path(path).read_text().splitlines(), 1):
        parts = line.split()
        if len(parts) != 4:
            raise ValueError(f"Malformed alias entry at {path}:{line_no}")
        run, lumi, event, fold = map(int, parts)
        if fold not in range(5):
            raise ValueError(f"Invalid fold {fold} at {path}:{line_no}")
        key = (run, lumi, event)
        if key in aliases:
            raise ValueError(f"Duplicate alias key {key} at {path}:{line_no}")
        aliases[key] = fold
    return aliases


def _check_error(error):
    if error:
        raise RuntimeError(error.decode("utf-8", errors="replace"))


def check_mlp_files(tarball, reuse):
    """Check the CMSSW library, MELA library, and dictionaries from the interactive skim."""
    raw_base = Path(os.environ["CMSSW_BASE"])
    base = raw_base.resolve()
    skim = Path(__file__).resolve().parent
    scram_arch = os.environ["SCRAM_ARCH"]

    required = [
        base / "lib" / scram_arch / "libPhysicsToolsMLPInference.so",
        skim / "JHUGenMELA" / "MELA" / "data" / scram_arch / "libJHUGenMELAMELA.so",
    ]
    for name in ("GenAnalysis", "H4LTools", "BackgroundMela"):
        required.extend(skim / "src" / (name + suffix) for suffix in ("_cc.so", "_cc_ACLiC_dict_rdict.pcm"))
    required.extend(skim / "data/MLP" / f"fold{k}.pt" for k in range(5))
    required.extend(skim / "data/MLP" / name for name in ("manifest.json", "aliases.txt"))
    constants = skim / "CoupleConstantsForMELA"
    required.append(constants / "provenance.json")
    required.extend(
        constants / f"SmoothKDConstant_m4l_Dbkgkin_{channel}13TeV.root" for channel in _MELA_CHANNELS
    )

    if reuse:
        import tarfile

        tarball_path = Path(tarball)
        if not tarball_path.is_file():
            raise FileNotFoundError(f"Tarball {tarball_path} not found for --DontCreateTarFile.")
        with tarfile.open(tarball_path, "r:gz") as archive:
            archived = set(archive.getnames())
        archive_root = raw_base.name
        missing = [
            path
            for path in required
            if f"{archive_root}/{path.relative_to(base).as_posix()}" not in archived
        ]
    else:
        missing = [path for path in required if not path.is_file()]

    if missing:
        preview = ", ".join(str(path) for path in missing[:3])
        extra = f" (+{len(missing) - 3} more)" if len(missing) > 3 else ""
        raise FileNotFoundError(
            f"Missing {preview}{extra}. Check scram b, JHUGenMELA setup, "
            "and run post_proc.py --mlp before packaging."
        )


def load_skim_libraries():
    """Load the dictionaries built before packaging, without running ACLiC on the worker."""
    import ROOT

    source = Path(__file__).resolve().parent / "src"
    for name in ("GenAnalysis", "H4LTools"):
        library = source / (name + "_cc.so")
        if not library.is_file() or ROOT.gSystem.Load(str(library)) < 0 or not hasattr(ROOT, name):
            raise RuntimeError(f"Cannot load {library}. Run post_proc.py --mlp locally before packaging.")


class MLPInference:
    def __init__(self, year, tag):
        if (year, tag) not in ERA:
            raise ValueError(
                f"Unsupported MLP era (year={year!r}, dataTag={tag!r}); expected Run 3 (2022-2024)."
            )
        import ROOT

        start = time.perf_counter()
        self.address = ROOT.addressof
        self.era = ERA[year, tag]
        self.engine = ctypes.c_void_p()
        self.lib = None
        base = Path(__file__).resolve().parent
        self._load_models(base)
        ROOT.gInterpreter.AddIncludePath(str(base / "JHUGenMELA/MELA/interface"))
        if ROOT.gSystem.Load("libJHUGenMELAMELA.so") < 0:
            raise RuntimeError("Cannot load JHUGenMELA. Source setup_mela_env.sh first.")
        self._load_mela_wrapper(base, ROOT)
        self.mela = ROOT.BackgroundMela(str(base))
        self._load_library(base)
        self.init = time.perf_counter() - start
        self.elapsed = 0.0
        self.scored = 0

    def _load_mela_wrapper(self, base, ROOT):
        library = base / "src" / "BackgroundMela_cc.so"
        if "_CONDOR_SCRATCH_DIR" in os.environ:
            if (
                not library.is_file()
                or ROOT.gSystem.Load(str(library)) < 0
                or not hasattr(ROOT, "BackgroundMela")
            ):
                raise RuntimeError(
                    f"Cannot load {library}. Run post_proc.py --mlp locally before packaging."
                )
            return
        if "/BackgroundMela_cc.so" in ROOT.gSystem.GetLibraries():
            return
        if not os.environ.get("MELA_LIB_DIR"):
            raise RuntimeError("MELA_LIB_DIR is not set. Source setup_mela_env.sh first.")
        # Avoid embedding the local absolute path of libJHUGenMELAMELA.so into BackgroundMela_cc.so.
        link = ROOT.gSystem.GetMakeSharedLib()
        try:
            libs = '-Wl,--as-needed $(root-config --libs) -L"$MELA_LIB_DIR" -lJHUGenMELAMELA'
            ROOT.gSystem.SetMakeSharedLib(link.replace("$LinkedLibs", libs))
            ROOT.gROOT.ProcessLine(f".L {base}/src/BackgroundMela.cc+O")
        finally:
            ROOT.gSystem.SetMakeSharedLib(link)
        if not hasattr(ROOT, "BackgroundMela"):
            raise RuntimeError("Failed to compile or load BackgroundMela.cc.")

    def _load_models(self, base):
        """Verify the weights, fold mapping, and MELA constants before processing events."""
        models = base / "data" / "MLP"
        payload = (models / "manifest.json").read_bytes()
        self.sha256 = hashlib.sha256(payload).hexdigest()
        manifest = json.loads(payload)
        self.version = manifest["version"]
        if self.version != _EXPECTED_VERSION:
            raise ValueError(f"Unexpected MLP model version: {self.version!r}")
        for name in ["aliases.txt"] + [f"fold{k}.pt" for k in range(5)]:
            if hashlib.sha256((models / name).read_bytes()).hexdigest() != manifest["sha256"][name]:
                raise ValueError("MLP checksum mismatch: " + name)

        expected_constants = {
            f"SmoothKDConstant_m4l_Dbkgkin_{channel}13TeV.root" for channel in _MELA_CHANNELS
        }
        verified_constants = set()
        for record in json.loads((base / "CoupleConstantsForMELA/provenance.json").read_text())["files"]:
            if record["file"].endswith(".root"):
                path = base / "CoupleConstantsForMELA" / record["file"]
                if hashlib.sha256(path.read_bytes()).hexdigest() != record["sha256"]:
                    raise ValueError("CJLST checksum mismatch: " + path.name)
                verified_constants.add(path.name)
        if not expected_constants.issubset(verified_constants):
            missing = sorted(expected_constants - verified_constants)
            raise ValueError("Missing CJLST provenance entries: " + ", ".join(missing))

        self.aliases = load_aliases(models / "aliases.txt")

    def _load_library(self, base):
        """Set the C interface types before passing the H4LTools pointer to the worker."""
        self.lib = ctypes.CDLL("libPhysicsToolsMLPInference.so")
        self.lib.mlp_create.argtypes = [ctypes.c_char_p, ctypes.c_void_p, ctypes.POINTER(ctypes.c_void_p)]
        self.lib.mlp_create.restype = ctypes.c_char_p
        self.lib.mlp_eval.argtypes = [
            ctypes.c_void_p,
            ctypes.c_void_p,
            ctypes.c_int,
            ctypes.c_bool,
            ctypes.c_float,
            ctypes.c_float,
            ctypes.c_float,
            ctypes.POINTER(ctypes.c_float),
        ]
        self.lib.mlp_eval.restype = ctypes.c_char_p
        self.lib.mlp_finish.argtypes = [
            ctypes.c_void_p,
            ctypes.c_int,
            ctypes.c_int,
            ctypes.POINTER(ctypes.c_float),
        ]
        self.lib.mlp_finish.restype = ctypes.c_char_p
        self.lib.mlp_reset.argtypes = [ctypes.c_void_p]
        self.lib.mlp_reset.restype = None
        self.lib.mlp_destroy.argtypes = [ctypes.c_void_p]
        self.lib.mlp_destroy.restype = None
        _check_error(
            self.lib.mlp_create(os.fsencode(base), self.address(self.mela), ctypes.byref(self.engine))
        )

    def close(self):
        if self.lib is not None and self.engine:
            self.lib.mlp_destroy(self.engine)
            self.engine = ctypes.c_void_p()
            print(f"MLP init_s={self.init:.6f} eval_s={self.elapsed:.6f} scored_views={self.scored}")

    def metadata(self):
        """Write one metadata row per input file, preserved by haddnano."""
        from array import array

        import ROOT

        tree = ROOT.TTree("MLPMetadata", "MLP model and fold routing")
        version = ROOT.std.string(self.version)
        digest = ROOT.std.string(self.sha256)
        era = array("i", [self.era])
        tree.Branch("version", version)
        tree.Branch("manifestSHA256", digest)
        tree.Branch("era", era, "era/I")
        tree.Fill()
        tree.Write()
        tree.SetDirectory(0)

    def book(self, out):
        out.branch("MLP_fold", "I")
        for field in ("D_bkg_kin", "MLP_score"):
            out.branch(field, "F")
            out.branch("Sel_" + field, "F", lenVar="nSel")
        for field in ("Sel_MLP_jet1Mass", "Sel_MLP_jet2Mass"):
            out.branch(field, "F", lenVar="nSel")

    def begin_event(self, event):
        self.fold = route(event.run, event.luminosityBlock, event.event, self.aliases)
        self.lib.mlp_reset(self.engine)
        self.values = []
        self.masses = []

    def add_view(self, event, worker, result):
        start = time.perf_counter()
        values = (ctypes.c_float * 3)(-1.0, -1.0, -1.0)
        # Exclude the 2P1F region. The C++ worker checks the remaining feature ranges.
        if (result["isSR"] or result["isZXCR"]) and result["CRtype"] != 1 and result["nJet"] >= 2:
            _check_error(
                self.lib.mlp_eval(
                    self.engine,
                    self.address(worker),
                    self.era,
                    result["isSR"],
                    event.PuppiMET_pt,
                    event.PuppiMET_phi,
                    event.PuppiMET_sumEt,
                    values,
                )
            )
        self.values.append(values[0])
        self.masses.append((values[1], values[2]))
        self.elapsed += time.perf_counter() - start

    def fill_branches(self, out):
        if not self.values:
            raise RuntimeError("MLP fill_branches called before any view was added")
        start = time.perf_counter()
        n_valid = sum(x >= 0 for x in self.values)
        scores = (ctypes.c_float * n_valid)()
        _check_error(self.lib.mlp_finish(self.engine, self.fold, n_valid, scores))
        self.scored += n_valid
        # Only valid views are batched. Restore the SelectionViews order, including migrations.
        it = iter(scores)
        aligned = [next(it) if kd >= 0 else -1.0 for kd in self.values]
        self.elapsed += time.perf_counter() - start
        out.fillBranch("MLP_fold", self.fold)
        for i in range(2):
            out.fillBranch(f"Sel_MLP_jet{i + 1}Mass", [pair[i] for pair in self.masses])
        for field, values in (("D_bkg_kin", self.values), ("MLP_score", aligned)):
            out.fillBranch(field, values[0])
            out.fillBranch("Sel_" + field, values)
