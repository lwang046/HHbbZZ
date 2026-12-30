"""Check the interactive skim and tarball prerequisites without running CMSSW."""

import os
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from MLPInference import check_mlp_files

sys.path.insert(0, str(ROOT / "Utils"))
from makeTarFile import filter_function


class TestMLPPackaging(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.work = Path(work.name).resolve()
        self.base = self.work / "CMSSW"
        self.skim = self.base / "src" / "nanoAOD_skim"
        self.skim.mkdir(parents=True)
        self.tarball = self.base.parent / "CMSSW.tgz"
        for mock in (
            patch.dict(os.environ, CMSSW_BASE=str(self.base), SCRAM_ARCH="el9"),
            patch("MLPInference.__file__", str(self.skim / "MLPInference.py")),
        ):
            mock.start()
            self.addCleanup(mock.stop)

    def _populate_required(self):
        files = [
            self.base / "lib/el9/libPhysicsToolsMLPInference.so",
            self.skim / "JHUGenMELA/MELA/data/el9/libJHUGenMELAMELA.so",
            self.skim / "data/MLP/manifest.json",
            self.skim / "data/MLP/aliases.txt",
            self.skim / "CoupleConstantsForMELA/provenance.json",
        ]
        for name in ("GenAnalysis", "H4LTools", "BackgroundMela"):
            files.extend(
                self.skim / "src" / (name + suffix) for suffix in ("_cc.so", "_cc_ACLiC_dict_rdict.pcm")
            )
        files.extend(self.skim / "data/MLP" / f"fold{k}.pt" for k in range(5))
        files.extend(
            self.skim / "CoupleConstantsForMELA" / f"SmoothKDConstant_m4l_Dbkgkin_{channel}13TeV.root"
            for channel in ("4e", "4mu", "2e2mu")
        )
        for path in files:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.touch()

    def test_missing_scram_library(self):
        with self.assertRaisesRegex(FileNotFoundError, "libPhysicsToolsMLPInference.so"):
            check_mlp_files(self.tarball, False)

    def test_missing_mela_library(self):
        lib = self.base / "lib/el9/libPhysicsToolsMLPInference.so"
        lib.parent.mkdir(parents=True)
        lib.touch()
        with self.assertRaisesRegex(FileNotFoundError, "libJHUGenMELAMELA.so"):
            check_mlp_files(self.tarball, False)

    def test_missing_dictionary(self):
        for rel in (
            self.base / "lib/el9/libPhysicsToolsMLPInference.so",
            self.skim / "JHUGenMELA/MELA/data/el9/libJHUGenMELAMELA.so",
        ):
            rel.parent.mkdir(parents=True, exist_ok=True)
            rel.touch()
        with self.assertRaisesRegex(FileNotFoundError, "GenAnalysis_cc.so"):
            check_mlp_files(self.tarball, False)

    def test_mela_runtime_link(self):
        entry = tarfile.TarInfo("nanoAOD_skim/input.DAT")
        entry.type = tarfile.SYMTYPE
        entry.linkname = "/tmp/skim/JHUGenMELA/MELA/data/input.DAT"
        self.assertIsNone(filter_function(entry))
        entry.linkname = "JHUGenMELA/MELA/data/input.DAT"
        self.assertIs(filter_function(entry), entry)
        entry.type = tarfile.REGTYPE
        entry.name = "nanoAOD_skim/JHUGenMELA/MELA/data/input.DAT"
        self.assertIs(filter_function(entry), entry)

    def test_reuse_checks_archive_and_symlinked_cmssw_base(self):
        with tarfile.open(self.tarball, "w:gz") as archive:
            archive.add(self.base, arcname=self.base.name)
        with patch.object(Path, "is_file", return_value=True):
            check_mlp_files(self.tarball, False)
            with self.assertRaisesRegex(FileNotFoundError, "libPhysicsToolsMLPInference.so"):
                check_mlp_files(self.tarball, True)

        self._populate_required()
        link_dir = self.work / "link_parent"
        link_dir.mkdir()
        cmssw_link = link_dir / "CMSSW_link"
        cmssw_link.symlink_to(self.base)
        with tarfile.open(self.tarball, "w:gz") as archive:
            archive.add(self.base, arcname=cmssw_link.name)
        with patch.dict(os.environ, CMSSW_BASE=str(cmssw_link), SCRAM_ARCH="el9"):
            check_mlp_files(self.tarball, False)
            check_mlp_files(self.tarball, True)

    def test_condor_setup_rejects_mlp_with_2l2j(self):
        import condor_setup_lxplus

        args = SimpleNamespace(
            submission_name="test",
            use_custom_eos=False,
            use_custom_eos_cmd="",
            input_file="dummy.dat",
            mode="2l2j",
            mlp=True,
            eos_output_path="/tmp",
            condor_log_path="/tmp",
            condor_file_name="submit",
            condor_queue="espresso",
            DontCreateTarFile=False,
        )
        with self.assertRaisesRegex(ValueError, "--mlp requires --mode 4l or 4l2j"):
            condor_setup_lxplus.main(args)


if __name__ == "__main__":
    unittest.main()
