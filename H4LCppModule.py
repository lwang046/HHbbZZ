from PhysicsTools.NanoAODTools.postprocessing.framework.eventloop import Module
from PhysicsTools.NanoAODTools.postprocessing.framework.datamodel import Collection
import ROOT
import yaml
import os
import math
from array import array
from Helper import *
from selection_variations import VIEWS, FIELDS, shifted_value, validate_inputs, snapshot, fill_results
from corrections_config import (
    book_hzz_ele_sf_branches,
    fill_hzz_ele_sf_branches,
    book_lowptmva_mu_sf_branches,
    fill_lowptmva_mu_sf_branches,
    book_per_lepton_source_sf_branches,
    fill_per_lepton_source_sf_branches,
    book_lepton_datamc_branches,
    fill_lepton_datamc_branches,
)
from LepIDsf_run3.Ele_HZZid_SF import HZZElectronIDSF
from LepIDsf_run3.Mu_LowptMVA_SF import HZZMuonLowPtMVASF
from btag_shape_run3 import configure as configure_btag_shape
ROOT.PyConfig.IgnoreCommandLineOptions = True


class HZZAnalysisCppProducer(Module):
    def __init__(self, year, cfgFile, isMC, isFSR, analysisMode, nanoVersion, doSystematics=True, dataTag=None, doMLP=False):
        base = "$CMSSW_BASE/src/PhysicsTools/NanoAODTools/python/postprocessing/analysis/nanoAOD_skim"

        if doMLP:
            if analysisMode not in ("4l", "4l2j") or not isFSR:
                raise ValueError("MLP requires 4l or 4l2j with FSR")
            from MLPInference import MLPInference, load_skim_libraries
            if "_CONDOR_SCRATCH_DIR" in os.environ:
                load_skim_libraries()

        # Keep ACLiC from linking unused libraries by their local CMSSW paths.
        link = ROOT.gSystem.GetMakeSharedLib()
        try:
            ROOT.gSystem.SetMakeSharedLib(link.replace("$LinkedLibs", "-Wl,--as-needed $LinkedLibs"))

            if "/GenAnalysis_cc.so" not in ROOT.gSystem.GetLibraries():
                print("Load GenAnalysis C++ module")
                base = "$CMSSW_BASE/src/PhysicsTools/NanoAODTools/python/postprocessing/analysis/nanoAOD_skim"
                if base:
                    ROOT.gROOT.ProcessLine(".L %s/src/GenAnalysis.cc+O" % base)
                else:
                    base = "$CMSSW_BASE//src/PhysicsTools/NanoAODTools"
                    ROOT.gSystem.Load("libPhysicsToolsNanoAODTools.so")
                    ROOT.gROOT.ProcessLine(".L %s/interface/GenAnalysis.h" % base)

            if "/H4LTools_cc.so" not in ROOT.gSystem.GetLibraries():
                print("Load H4LTools C++ module")
                base = "$CMSSW_BASE/src/PhysicsTools/NanoAODTools/python/postprocessing/analysis/nanoAOD_skim"
                if base:
                    ROOT.gROOT.ProcessLine(".L %s/src/H4LTools.cc+O" % base)
                else:
                    base = "$CMSSW_BASE//src/PhysicsTools/NanoAODTools"
                    ROOT.gSystem.Load("libPhysicsToolsNanoAODTools.so")
                    ROOT.gROOT.ProcessLine(".L %s/interface/H4LTools.h" % base)
        finally:
            ROOT.gSystem.SetMakeSharedLib(link)

        self.mlp = MLPInference(year, dataTag) if doMLP else None
        self.year = year
        self.isMC = isMC
        self.analysisMode = analysisMode
        self.nanoVersion = nanoVersion
        self.hzzElectronIDSF = (
            HZZElectronIDSF(year, dataTag)
            if isMC and year in (2022, 2023, 2024)
            else None
        )
        self.LowptMVAMuonIDSF = (
            HZZMuonLowPtMVASF(year, dataTag)
            if isMC and year in (2022, 2023, 2024)
            else None
        )
        self.genworker = ROOT.GenAnalysis()

        self.isFSR = isFSR
        with open(cfgFile, 'r') as ymlfile:
            self.selectionConfig = yaml.full_load(ymlfile)
        self.worker = self._make_worker()
        self.views = VIEWS if self.isMC and doSystematics and self.year >= 2022 else VIEWS[:1]
        # Run 3 b-tagging shape scale factors
        self.btagShapeSF = configure_btag_shape(
            year=year,
            tag=dataTag,
            nano=nanoVersion,
            mc=isMC,
            mode=analysisMode,
            views=self.views
        )
        self.variationWorker = self._make_worker() if len(self.views) > 1 else None
        self._branchTree = None
        self._inputBranches = None

        self.passtrigEvts = 0
        self.passZZEvts = 0
        self.cfgFile = cfgFile
        self.print_count = 0

    def _make_worker(self):
        cfg = self.selectionConfig
        worker = ROOT.H4LTools(self.isMC)
        worker.InitializeElecut(
            cfg['Electron']['pTcut'], cfg['Electron']['Etacut'], cfg['Electron']['Sip3dcut'],
            cfg['Electron']['Loosedxycut'], cfg['Electron']['Loosedzcut'],
            cfg['Electron']['BDTWP']['LowEta']['LowPT'], cfg['Electron']['BDTWP']['MedEta']['LowPT'], cfg['Electron']['BDTWP']['HighEta']['LowPT'],
            cfg['Electron']['BDTWP']['LowEta']['HighPT'], cfg['Electron']['BDTWP']['MedEta']['HighPT'], cfg['Electron']['BDTWP']['HighEta']['HighPT']
        )
        worker.InitializeMucut(
            cfg['Muon']['pTcut'], cfg['Muon']['Etacut'], cfg['Muon']['Sip3dcut'],
            cfg['Muon']['Loosedxycut'], cfg['Muon']['Loosedzcut']
        )
        worker.InitializeFsrPhotonCut(
            cfg['FsrPhoton']['pTcut'], cfg['FsrPhoton']['Etacut'],
            cfg['FsrPhoton']['Isocut'], cfg['FsrPhoton']['dRlcut'],
            cfg['FsrPhoton']['dRlOverPtcut']
        )
        worker.InitializeJetcut(cfg['Jet']['pTcut'], cfg['Jet']['Etacut'], cfg['Jet']['Ncut'])
        worker.InitializeEvtCut(
            cfg['MZZcut'], cfg['Higgscut']['down'], cfg['Higgscut']['up'],
            cfg['Zmass'], cfg['MZ1cut'], cfg['MZcut']['down'], cfg['MZcut']['up']
        )

        worker.isFSR = self.isFSR
        worker.SetAnalysisMode(self.analysisMode)
        worker.SetNanoVersion(self.nanoVersion)
        return worker

    def beginJob(self):
        pass

    def endJob(self):
        if self.mlp:
            self.mlp.close()
        print(("AnalysisMode: " + str(self.analysisMode)))
        print(("PassTrig: " + str(self.passtrigEvts) + " Events"))
        print(("Pass4eCut: " + str(self.worker.cut4e) + " Events"))
        print(("Pass4eGhostRemoval: " + str(self.worker.cutghost4e) + " Events"))
        print(("Pass4eLepPtCut: " + str(self.worker.cutLepPt4e) + " Events"))
        print(("Pass4eQCDSupress: " + str(self.worker.cutQCD4e) + " Events"))
        print(("PassmZ1mZ2Cut_4e: " + str(self.worker.cutZZ4e) + " Events"))
        print(("Passm4l_105_160_Cut_4e: " + str(self.worker.cutm4l4e) + " Events"))
        print(("Pass4muCut: " + str(self.worker.cut4mu) + " Events"))
        print(("Pass4muGhostRemoval: " + str(self.worker.cutghost4mu) + " Events"))
        print(("Pass4muLepPtCut: " + str(self.worker.cutLepPt4mu) + " Events"))
        print(("Pass4muQCDSupress: " + str(self.worker.cutQCD4mu) + " Events"))
        print(("PassmZ1mZ2Cut_4mu: " + str(self.worker.cutZZ4mu) + " Events"))
        print(("Passm4l_105_160_Cut_4mu: " + str(self.worker.cutm4l4mu) + " Events"))
        print(("Pass2e2muCut: " + str(self.worker.cut2e2mu) + " Events"))
        print(("Pass2e2muGhostRemoval: " + str(self.worker.cutghost2e2mu) + " Events"))
        print(("Pass2e2muLepPtCut: " + str(self.worker.cutLepPt2e2mu) + " Events"))
        print(("Pass2e2muQCDSupress: " + str(self.worker.cutQCD2e2mu) + " Events"))
        print(("PassmZ1mZ2Cut_2e2mu: " + str(self.worker.cutZZ2e2mu) + " Events"))
        print(("Passm4l_105_160_Cut_2e2mu: " + str(self.worker.cutm4l2e2mu) + " Events"))
        print(("PassZZSelection: " + str(self.passZZEvts) + " Events"))

        if self.isMC:
            print(("PassGEN4eCut: " + str(self.genworker.nGEN4e) + " Events"))
            print(("PassGEN4eZ1Cut: " + str(self.genworker.nGEN4epassZ1) + " Events"))
            print(("PassGEN4efidCut: " + str(self.genworker.nGEN4epassFid) + " Events"))
            print(("PassGEN2e2muCut: " + str(self.genworker.nGEN2e2mu) + " Events"))
            print(("PassGEN2e2muZ1Cut: " + str(self.genworker.nGEN2e2mupassZ1) + " Events"))
            print(("PassGEN2e2mufidCut: " + str(self.genworker.nGEN2e2mupassFid) + " Events"))
            print(("PassGEN4muCut: " + str(self.genworker.nGEN4mu) + " Events"))
            print(("PassGEN4muZ1Cut: " + str(self.genworker.nGEN4mupassZ1) + " Events"))
            print(("PassGEN4mufidCut: " + str(self.genworker.nGEN4mupassFid) + " Events"))
            
        if self.analysisMode == "2l2j":
            print("========== 2l2j Cutflow ==========")
            print(("PassTrig: " + str(self.passtrigEvts) + " Events"))
            print(("Pass two tight leptons: " + str(self.worker.passTwoTightLeps) + " Events"))
            print(("Pass Z candidate: " + str(self.worker.passZCand) + " Events"))
            print(("Pass at least two raw jets: " + str(self.worker.passAtLeastTwoRawJets) + " Events"))
            print(("Pass at least two pt/eta jets: " + str(self.worker.passAtLeastTwoPtEtaJets) + " Events"))
            print(("Pass at least two jetId jets: " + str(self.worker.passAtLeastTwoJetIdJets) + " Events"))
            print(("Pass two good jets: " + str(self.worker.passTwoGoodJets) + " Events"))
            print(("Pass dijet: " + str(self.worker.passDijet) + " Events"))
            print(("Pass final selection: " + str(self.worker.passFinal) + " Events"))

    def beginFile(self, inputFile, outputFile, inputTree, wrappedOutputTree):
        self.initReaders(inputTree)
        self._branchTree = None
        self._inputBranches = None
        self.out = wrappedOutputTree
        book_hzz_ele_sf_branches(self.out)
        book_lowptmva_mu_sf_branches(self.out)
        # Per-lepton efficiency SF branches are stored only for MC 4l samples.
        if self.isMC and self.analysisMode in ("4l", "4l2j"):
            book_per_lepton_source_sf_branches(self.out)
            book_lepton_datamc_branches(self.out)

        for field, kind in FIELDS.items():
            self.out.branch("Sel_" + field, kind, lenVar="nSel")
        # Run 3 b-tagging shape SF branches
        if self.btagShapeSF is not None:
            self.btagShapeSF.book(self.out)
        self.out.branch("Sel_goodJetIdx", "I", lenVar="nSelGoodJet")
        if self.mlp:
            self.mlp.book(self.out)
        self.out.branch("mass4l", "F")
        self.out.branch("GENmass4l", "F")
        self.out.branch("mass4e", "F")
        self.out.branch("mass4mu", "F")
        self.out.branch("mass2e2mu", "F")
        self.out.branch("pT4l", "F")
        self.out.branch("GENpT4l", "F")
        self.out.branch("rapidity4l", "F")
        self.out.branch("njets_pt30_eta4p7", "I")
        self.out.branch("finalState", "I")
        self.out.branch("GENnjets_pt30_eta4p7", "I")
        self.out.branch("GENrapidity4l", "F")

        self.out.branch("eta4l", "F")
        self.out.branch("phi4l", "F")
        self.out.branch("massZ1", "F")
        self.out.branch("pTZ1", "F")
        self.out.branch("etaZ1", "F")
        self.out.branch("phiZ1", "F")
        self.out.branch("massZ2", "F")
        self.out.branch("pTZ2", "F")
        self.out.branch("etaZ2", "F")
        self.out.branch("phiZ2", "F")

        self.out.branch("massL1", "F")
        self.out.branch("pTL1", "F")
        self.out.branch("etaL1", "F")
        self.out.branch("phiL1", "F")
        self.out.branch("massL2", "F")
        self.out.branch("pTL2", "F")
        self.out.branch("etaL2", "F")
        self.out.branch("phiL2", "F")
        self.out.branch("massL3", "F")
        self.out.branch("pTL3", "F")
        self.out.branch("etaL3", "F")
        self.out.branch("phiL3", "F")
        self.out.branch("massL4", "F")
        self.out.branch("pTL4", "F")
        self.out.branch("etaL4", "F")
        self.out.branch("phiL4", "F")

        self.out.branch("mj1", "F")
        self.out.branch("pTj1", "F")
        self.out.branch("etaj1", "F")
        self.out.branch("phij1", "F")
        self.out.branch("pTj2", "F")
        self.out.branch("etaj2", "F")
        self.out.branch("phij2", "F")
        self.out.branch("mj2", "F")
        self.out.branch("btagger1_DJ", "F")
        self.out.branch("btagger1_PN", "F")
        self.out.branch("btagger1_RPT", "F")
        self.out.branch("btagger1_UPT", "F")
        self.out.branch("btagger2_DJ", "F")
        self.out.branch("btagger2_PN", "F")
        self.out.branch("btagger2_RPT", "F")
        self.out.branch("btagger2_UPT", "F")
        self.out.branch("invjj", "F")

        self.out.branch("GENmass2j", "F")
        self.out.branch("GENpTj1", "F")
        self.out.branch("GENetaj1", "F")
        self.out.branch("GENphij1", "F")
        self.out.branch("GENmj1", "F")
        self.out.branch("GENpTj2", "F")
        self.out.branch("GENetaj2", "F")
        self.out.branch("GENphij2", "F")
        self.out.branch("GENmj2", "F")
        self.out.branch("EvtNum", "I")
        self.out.branch("Weight", "F")
        
        if self.isMC and self.analysisMode in ("4l", "4l2j"):
            self.out.branch("ZZCand_dataMCWeight", "F")
            
            self.out.branch("ZZCand_dataMCWeight_ElectronRecoUp", "F")
            self.out.branch("ZZCand_dataMCWeight_ElectronRecoDown", "F")

            self.out.branch("ZZCand_dataMCWeight_ElectronHZZIDUp", "F")
            self.out.branch("ZZCand_dataMCWeight_ElectronHZZIDDown", "F")

            self.out.branch("ZZCand_dataMCWeight_MuonLowPtMVAUp", "F")
            self.out.branch("ZZCand_dataMCWeight_MuonLowPtMVADown", "F")
        
        self.out.branch("passedTrig", "O")
        self.out.branch("passedFullSelection", "O")
        
        self.out.branch("isSR", "O")
        self.out.branch("isZXCR", "O")

        self.out.branch("passedZ4lSelection", "O")
        self.out.branch("passedZ4lZ1LSelection", "O")
        self.out.branch("passedZ4lZXCRSelection", "O")
        self.out.branch("passedZXCRSelection", "O")
        self.out.branch("passedZXCR2P1FSelection", "O")
        self.out.branch("passedZXCR2P2FSelection", "O")
        self.out.branch("passedZXCR3P1FSelection", "O")
        self.out.branch("nZXCRFailedLeptons", "I")
        for leg in range(1, 5):
            self.out.branch("ZXCRPdgIdL%d" % leg, "I")
            self.out.branch("ZXCRTightL%d" % leg, "O")
        self.out.branch("passedFiducialSelection", "O")

        GENHlepNum = 4
        GENZNum = 2
        GENHjetNum = 2
        self.out.branch("GENlep_MomId", "I", lenVar="nGENLeptons")
        self.out.branch("GENlep_MomMomId", "I", lenVar="nGENLeptons")
        self.out.branch("GENZ_MomId", "I", lenVar="nVECZ")
        self.out.branch("GENZ_DaughtersId", "I", lenVar="GENZNum")
        self.out.branch("GENlep_Hindex", "I", lenVar="GENHlepNum")
        self.out.branch("lep_Hindex", "I", lenVar="GENHlepNum")
        self.out.branch("GENlep_id", "I", lenVar="nGENLeptons")
        self.out.branch("lep_genindex", "I", lenVar="Lepointer")
        self.out.branch("Electron_Fsr_pt", "F", lenVar="nElectron_Fsr")
        self.out.branch("Electron_Fsr_eta", "F", lenVar="nElectron_Fsr")
        self.out.branch("Electron_Fsr_phi", "F", lenVar="nElectron_Fsr")
        self.out.branch("Muon_Fsr_pt", "F", lenVar="nMuon_Fsr")
        self.out.branch("Muon_Fsr_eta", "F", lenVar="nMuon_Fsr")
        self.out.branch("Muon_Fsr_phi", "F", lenVar="nMuon_Fsr")
        self.out.branch("Electron_fsrPhotonIdxAnalysis", "I", lenVar="nElectron")
        self.out.branch("Muon_fsrPhotonIdxAnalysis", "I", lenVar="nMuon")
        self.out.branch("Muon_pfRelIso03FsrCorr", "F", lenVar="nMuon")

        self.out.branch("goodJet_idx", "I", lenVar="ngoodJets")
        self.out.branch("Electron_jetCleaning", "O", lenVar="nElectron")
        self.out.branch("Muon_jetCleaning", "O", lenVar="nMuon")
        self.out.branch("goodJet_pt", "F", lenVar="ngoodJets")
        self.out.branch("goodJet_eta", "F", lenVar="ngoodJets")
        self.out.branch("goodJet_phi", "F", lenVar="ngoodJets")
        self.out.branch("goodJet_mass", "F", lenVar="ngoodJets")
        self.out.branch("goodJet_btagRPT", "F", lenVar="ngoodJets")
        self.out.branch("goodJet_btagUPT", "F", lenVar="ngoodJets")
        self.out.branch("GENjet_hadronFlavour", "I", lenVar="nGENJets")
        self.out.branch("GENjet_Hindex", "I", lenVar="GENHjetNum")
        self.out.branch("nTightEle", "I")
        self.out.branch("nTightMu", "I")

#------------2l2j specific branches -- IGNORE for 4l/4l2j analysis ----
        self.out.branch("eventPassTwoTightLeps", "O")
        self.out.branch("eventPassZCand", "O")
        self.out.branch("eventPassAtLeastTwoRawJets", "O")
        self.out.branch("eventPassAtLeastTwoPtEtaJets", "O")
        self.out.branch("eventPassAtLeastTwoJetIdJets", "O")
        self.out.branch("eventPassTwoGoodJets", "O")
        self.out.branch("eventPassDijet", "O")
        self.out.branch("eventPassFinal", "O")
        self.out.branch("Z1flav","I")

        self.out.branch("nZCand", "I")

# ---------Extra recovered jets for original 1-jet events------------
        if self.analysisMode == "4l":
            
            self.out.branch("nRecoverJets", "I")
            self.out.branch("eventHasRecoverJet", "O")
            self.out.branch("njets_recovered", "I")
        
            self.out.branch("recoverJet_pt", "F", lenVar="nRecoverJets")
            self.out.branch("recoverJet_eta", "F", lenVar="nRecoverJets")
            self.out.branch("recoverJet_phi", "F", lenVar="nRecoverJets")
            self.out.branch("recoverJet_mass", "F", lenVar="nRecoverJets")

            self.out.branch("recoverJet_btagRPT", "F", lenVar="nRecoverJets")
            self.out.branch("recoverJet_btagUPT", "F", lenVar="nRecoverJets")

            self.out.branch("recoverJet_mjjWithGoodJet", "F", lenVar="nRecoverJets")
            self.out.branch("recoverJet_passBtag", "O", lenVar="nRecoverJets")
            self.out.branch("recoverJet_passMjj", "O", lenVar="nRecoverJets")
            self.out.branch("recoverJet_idx", "I", lenVar="nRecoverJets")


        with open("SyncLepton2018GGH.txt", 'w') as f:
            f.write("Sync data list:\n")

    def endFile(self, inputFile, outputFile, inputTree, wrappedOutputTree):
        outputFile.cd()
        # haddnano writes TObjString using its contents as the key name.
        # A named TTree preserves this contract through file merging.
        metadata = ROOT.TTree("SelectionViews", "Selection view schema and slot names")
        version, view_id = array("i", [1]), array("i", [0])
        name = ROOT.std.string()
        metadata.Branch("schemaVersion", version, "schemaVersion/I")
        metadata.Branch("viewId", view_id, "viewId/I")
        metadata.Branch("viewName", name)
        for index, view in enumerate(self.views):
            view_id[0] = index
            name.assign(view)
            metadata.Fill()
        metadata.Write()
        metadata.SetDirectory(0)
        if self.mlp:
            self.mlp.metadata()

    def initReaders(self, tree):
        self._ttreereaderversion = tree._ttreereaderversion

    def _branch_names(self, event):
        # The physical input schema is constant within one InputTree.
        if self._branchTree is not event._tree:
            self._branchTree = event._tree
            self._inputBranches = {b.GetName() for b in event._tree.GetListOfBranches()}
        return self._inputBranches

    def _select(self, event, worker, view="nominal", nominal_worker=None, met=None):
        """Use the identical reconstruction and region selection for every view."""
        if nominal_worker is not None:
            source, shift = view.split("_", 1)
            # Correction modules do not fill shift arrays for empty collections.
            pt = list(getattr(event, "%s_%s_pt" % (source, shift))) if getattr(event, "n" + source) else []
            mass = (list(getattr(event, "Jet_%s_mass" % shift))
                    if source == "Jet" and event.nJet else [])
            decision = worker.SelectVariation(nominal_worker, ("Electron", "Muon", "Jet").index(source), pt, mass, met)
            return bool(decision & 1), bool(decision & 2)
        electrons = Collection(event, "Electron")
        muons = Collection(event, "Muon")
        fsrPhotons = Collection(event, "FsrPhoton")
        jets = Collection(event, "Jet")

        branches = self._branch_names(event)

        hasRPT = "Jet_btagRobustParTAK4B" in branches
        hasUPT = "Jet_btagUParTAK4B" in branches

        hasHZZ = "Electron_mvaHZZIso" in branches
        hasWPHZZ = "Electron_mvaIso_WPHZZ" in branches
        hasDeltaEtaSC = "Electron_deltaEtaSC" in branches
        for xe in electrons:

            deltaEtaSC = xe.deltaEtaSC if hasDeltaEtaSC else 0.
            mvaHZZIso = xe.mvaHZZIso if hasHZZ else -999.
            mvaIso_WPHZZ = bool(xe.mvaIso_WPHZZ) if hasWPHZZ else False

            worker.SetElectrons(
                shifted_value(xe, "Electron", "pt", view), xe.eta, xe.phi, xe.mass, xe.dxy, xe.dz, xe.sip3d,
                deltaEtaSC,
                mvaHZZIso,
                mvaIso_WPHZZ,
                xe.pdgId
            )

        hasCutBased = "Muon_looseId" in branches
        hasLowPt = "Muon_mvaLowPt" in branches

        for xm in muons:
            looseId = bool(xm.looseId) if hasCutBased else False
            mvaLowPt = float(xm.mvaLowPt) if hasLowPt else -999.

            worker.SetMuons(
                shifted_value(xm, "Muon", "pt", view), xm.eta, xm.phi, xm.mass, xm.isGlobal, xm.isTracker,
                xm.dxy, xm.dz,
                xm.sip3d,looseId, mvaLowPt,
                xm.isPFcand, xm.pdgId, xm.pfRelIso03_all
            )

        for xf in fsrPhotons:
            worker.SetFsrPhotons(
                xf.eta, xf.phi, xf.pt,
                xf.relIso03, xf.electronIdx, xf.muonIdx, xf.dROverEt2
            )

        for xj in jets:
            btagDeepFlavB = xj.btagDeepFlavB if "Jet_btagDeepFlavB" in branches else -999.
            btagPNetB = xj.btagPNetB if "Jet_btagPNetB" in branches else -999.

            btagRPT = xj.btagRobustParTAK4B if hasRPT else -999.
            btagUPT = xj.btagUParTAK4B if hasUPT else -999.

            worker.SetJets(
                shifted_value(xj, "Jet", "pt", view), xj.eta, xj.phi, shifted_value(xj, "Jet", "mass", view), xj.jetId,
                btagDeepFlavB, btagPNetB, btagRPT, btagUPT
            )

        if self.isMC:
            for xe in electrons:
                worker.SetElectronsGen(xe.genPartIdx)
            for xm in muons:
                worker.SetMuonsGen(xm.genPartIdx)

        worker.BatchFsrRecovery_Run3()
        worker.LeptonSelection()

        hasTwoTightLeps = ((worker.nTightEle >= 2) or (worker.nTightMu >= 2))

        foundZZCandidate = worker.ZZSelection() if hasTwoTightLeps else False
        met = (float(event.PuppiMET_pt) if "PuppiMET_pt" in branches else
               float(event.MET_pt) if "MET_pt" in branches else float("nan"))
        foundZXCRCandidate = worker.ZXCRSelection(met) if hasTwoTightLeps else False
        return bool(foundZZCandidate), bool(foundZXCRCandidate)

    def analyze(self, event):
        self.worker.Initialize()
        self.worker.SetAnalysisMode(self.analysisMode)

        isMC = self.isMC

        if isMC:
            self.genworker.Initialize()

        keepIt = False
        Lepointer = 0
        EvtNum = 0
        Weight = 1
        passedTrig = False
        passedFullSelection = False
        passedZ4lSelection = False
        passedQCDcut = False
        passedZ1LSelection = False
        passedZ4lZ1LSelection = False
        passedZ4lZXCRSelection = False
        passedZXCRSelection = False
        passedFiducialSelection = False
        nZXCRFailedLeptons = 0
        
        ZZCand_dataMCWeight = 1
        ZZCand_dataMCWeight_ElectronRecoUp = 1.0
        ZZCand_dataMCWeight_ElectronRecoDown = 1.0
        ZZCand_dataMCWeight_ElectronHZZIDUp = 1.0
        ZZCand_dataMCWeight_ElectronHZZIDDown = 1.0
        ZZCand_dataMCWeight_MuonLowPtMVAUp = 1.0
        ZZCand_dataMCWeight_MuonLowPtMVADown = 1.0
        
        mass4e = 0
        mass2e2mu = 0
        mass4mu = 0
        finalState = -1
        GENmass4l = -99
        GENpT4l = -99
        nVECZ = 2
        GENrapidity4l = -99
        GENnjets_pt30_eta4p7 = -1
        nGENLeptons = 0
        nGenPart = 0
        nGenJet = 0
        pTZ1 = -99
        etaZ1 = -99
        phiZ1 = -99
        massZ1 = 0
        pTZ2 = -99
        etaZ2 = -99
        phiZ2 = -99
        massZ2 = -99
        pT4l = -99
        eta4l = -99
        phi4l = -99
        mass4l = 0
        rapidity4l = -99

        mj1 = -999
        pTj1 = -999
        etaj1 = -999
        phij1 = -999

        mj2 = -999
        pTj2 = -999
        etaj2 = -999
        phij2 = -999

        btagger1_DJ = -999
        btagger1_PN = -999
        btagger1_RPT = -999
        btagger1_UPT = -999

        btagger2_DJ = -999
        btagger2_PN = -999
        btagger2_RPT = -999
        btagger2_UPT = -999

        invjj = -999

        GENmass2j = -99
        GENpTj1 = -99
        GENetaj1 = -99
        GENphij1 = -99
        GENmj1 = -99
        GENpTj2 = -99
        GENetaj2 = -99
        GENphij2 = -99
        GENmj2 = -99
        nTightEle = 0
        nTightMu = 0
        Z1flav = 0
        
        pTL1 = -99
        etaL1 = -99
        phiL1 = -99
        massL1 = -99

        pTL2 = -99
        etaL2 = -99
        phiL2 = -99
        massL2 = -99

        pTL3 = -99
        etaL3 = -99
        phiL3 = -99
        massL3 = -99

        pTL4 = -99
        etaL4 = -99
        phiL4 = -99
        massL4 = -99

        passedTrig = PassTrig(event, self.cfgFile)
        if passedTrig:
            self.passtrigEvts += 1
        else:
            return keepIt
        
        if self.analysisMode == "2l2j":
            keepIt = True

        electrons = Collection(event, "Electron")
        muons = Collection(event, "Muon")
        jets = Collection(event, "Jet")
        branches = self._branch_names(event)
        hasRPT = "Jet_btagRobustParTAK4B" in branches
        hasUPT = "Jet_btagUParTAK4B" in branches
        preferUPT = (self.nanoVersion >= 15)
        useUPT = hasUPT and (preferUPT or not hasRPT)
        if isMC:
            nGenPart = event.nGenPart
            genparts = Collection(event, "GenPart")
            genjets = Collection(event, "GenJet")
            for xj in genjets:
                self.genworker.SetGenJets(xj.pt, xj.eta, xj.phi, xj.mass, xj.hadronFlavour)
            for xg in genparts:
                self.genworker.SetGenParts(
                    xg.pt, xg.eta, xg.phi, xg.mass,
                    xg.pdgId, xg.status, xg.genPartIdxMother
                )

        validate_inputs(event, self.views)
        foundZZCandidate, foundZXCRCandidate = self._select(event, self.worker)
        isSR = bool(foundZZCandidate)
        isZXCR = bool(foundZXCRCandidate)
        
        passedZ1LSelection = bool(self.worker.passedZXCR2P1FSelection)
        passedZXCRSelection = bool(self.worker.passedZXCR2P2FSelection or
                                   self.worker.passedZXCR3P1FSelection)
        if foundZXCRCandidate:
            keepIt = True
        
        if isMC:
            self.genworker.SetGenVariables()
            GENmass4l = self.genworker.GENmass4l
            GENpT4l = self.genworker.GENpT4l
            GENrapidity4l = self.genworker.GENrapidity4l
            GENnjets_pt30_eta4p7 = self.genworker.GENnjets_pt30_eta4p7
            nGENLeptons = self.genworker.nGENLeptons

            GENmass2j = self.genworker.GENmass2j
            GENpTj1 = self.genworker.GENpTj1
            GENetaj1 = self.genworker.GENetaj1
            GENphij1 = self.genworker.GENphij1
            GENmj1 = self.genworker.GENmj1
            GENpTj2 = self.genworker.GENpTj2
            GENetaj2 = self.genworker.GENetaj2
            GENphij2 = self.genworker.GENphij2
            GENmj2 = self.genworker.GENmj2

            passedFiducialSelection = self.genworker.passedFiducialSelection

        Electron_Fsr_pt_vec = self.worker.ElectronFsrPt()
        Electron_Fsr_eta_vec = self.worker.ElectronFsrEta()
        Electron_Fsr_phi_vec = self.worker.ElectronFsrPhi()
        Muon_Fsr_pt_vec = self.worker.MuonFsrPt()
        Muon_Fsr_eta_vec = self.worker.MuonFsrEta()
        Muon_Fsr_phi_vec = self.worker.MuonFsrPhi()

        Electron_Fsr_pt = []
        Electron_Fsr_eta = []
        Electron_Fsr_phi = []
        Muon_Fsr_pt = []
        Muon_Fsr_eta = []
        Muon_Fsr_phi = []

        if len(Electron_Fsr_pt_vec) > 0:
            for i in range(len(Electron_Fsr_pt_vec)):
                Electron_Fsr_pt.append(Electron_Fsr_pt_vec[i])
                Electron_Fsr_eta.append(Electron_Fsr_eta_vec[i])
                Electron_Fsr_phi.append(Electron_Fsr_phi_vec[i])

        if len(Muon_Fsr_pt_vec) > 0:
            for i in range(len(Muon_Fsr_pt_vec)):
                Muon_Fsr_pt.append(Muon_Fsr_pt_vec[i])
                Muon_Fsr_eta.append(Muon_Fsr_eta_vec[i])
                Muon_Fsr_phi.append(Muon_Fsr_phi_vec[i])

        goodJet_idxs = self.worker.jetidx
        goodJet_pt = []
        goodJet_eta = []
        goodJet_phi = []
        goodJet_mass = []
        goodJet_btagRPT = []
        goodJet_btagUPT = []
        for idx in goodJet_idxs:
            goodJet_pt.append(jets[idx].pt)
            goodJet_eta.append(jets[idx].eta)
            goodJet_phi.append(jets[idx].phi)
            goodJet_mass.append(jets[idx].mass)
            
            if hasRPT:
                goodJet_btagRPT.append(jets[idx].btagRobustParTAK4B)
            else:
                goodJet_btagRPT.append(-999.)

            if hasUPT:
                goodJet_btagUPT.append(jets[idx].btagUParTAK4B)
            else:
                goodJet_btagUPT.append(-999.)
                
        recoverJet_pt = []
        recoverJet_eta = []
        recoverJet_phi = []
        recoverJet_mass = []

        recoverJet_btagRPT = []
        recoverJet_btagUPT = []

        recoverJet_mjjWithGoodJet = []
        recoverJet_passBtag = []
        recoverJet_passMjj = []
        recoverJet_idx = []

        nRecoverJets = 0
        eventHasRecoverJet = False
        njets_recovered = -1

        GENlep_id = []
        GENlep_Hindex = []
        GENZ_DaughtersId = []
        GENZ_MomId = []
        GENlep_MomId = []
        GENlep_MomMomId = []
        GENjet_hadronFlavour = []
        GENjet_Hindex = []

        if isMC:
            GENlep_id_vec = self.genworker.GENlep_id
            if len(GENlep_id_vec) > 0:
                for i in range(len(GENlep_id_vec)):
                    GENlep_id.append(GENlep_id_vec[i])

            GENlep_Hindex_vec = self.genworker.GENlep_Hindex
            if len(GENlep_Hindex_vec) > 0:
                for i in range(len(GENlep_Hindex_vec)):
                    GENlep_Hindex.append(GENlep_Hindex_vec[i])

            GENZ_DaughtersId_vec = self.genworker.GENZ_DaughtersId
            if len(GENZ_DaughtersId_vec) > 0:
                for i in range(len(GENZ_DaughtersId_vec)):
                    GENZ_DaughtersId.append(GENZ_DaughtersId_vec[i])

            nVECZ = self.genworker.nVECZ

            GENZ_MomId_vec = self.genworker.GENZ_MomId
            if len(GENZ_MomId_vec) > 0:
                for i in range(len(GENZ_MomId_vec)):
                    GENZ_MomId.append(GENZ_MomId_vec[i])

            GENlep_MomId_vec = self.genworker.GENlep_MomId
            if len(GENlep_MomId_vec) > 0:
                for i in range(len(GENlep_MomId_vec)):
                    GENlep_MomId.append(GENlep_MomId_vec[i])

            GENlep_MomMomId_vec = self.genworker.GENlep_MomMomId
            if len(GENlep_MomMomId_vec) > 0:
                for i in range(len(GENlep_MomMomId_vec)):
                    GENlep_MomMomId.append(GENlep_MomMomId_vec[i])

            GENjet_hadronFlavour_vec = self.genworker.GENjet_hadronFlavour
            if len(GENjet_hadronFlavour_vec) > 0:
                for i in range(len(GENjet_hadronFlavour_vec)):
                    GENjet_hadronFlavour.append(GENjet_hadronFlavour_vec[i])

            GENjet_Hindex_vec = self.genworker.GENjet_Hindex
            if len(GENjet_Hindex_vec) > 0:
                for i in range(len(GENjet_Hindex_vec)):
                    GENjet_Hindex.append(GENjet_Hindex_vec[i])
        
        # ============================================================
        # Extra jet recovery for original 1-jet events
        #
        # goodJet_idxs:
        #   framework-selected jets from self.worker.jetidx
        #
        # recoverJet_*:
        #   extra jets scanned directly from all raw Jet objects
        #
        # Candidate:
        #   - not already in goodJet_idxs
        #   - pass btag condition OR mjj condition
        #   - not overlapping with any of the four final selected leptons
        # ============================================================

        UPART_LOOSE_WP = 0.0246
        RPT_LOOSE_REF = 0.0246

        MJJ_RECOVER_LOW = 50.0
        MJJ_RECOVER_HIGH = 180.0


        def pass_framework_jet_id(jetId):
            # Match current H4LTools::SelectedJets logic:
            # if (Jet_jetId[i] > 0)
            return int(jetId) > 0

        def pass_tight_lepton_cleaning(jet):

            jetvec = ROOT.TLorentzVector()
            jetvec.SetPtEtaPhiM(
                jet.pt,
                jet.eta,
                jet.phi,
                jet.mass
            )

            # =========================================================
            # Use final selected H->ZZ->4l leptons only
            #
            # self.worker.pTL1-4 etc. are filled after ZZSelection()
            #
            # These are the four leptons entering final 4l candidate.
            # =========================================================

            final_leptons = [
                (
                    self.worker.pTL1,
                    self.worker.etaL1,
                    self.worker.phiL1,
                    self.worker.massL1
                ),
                (
                    self.worker.pTL2,
                    self.worker.etaL2,
                    self.worker.phiL2,
                    self.worker.massL2
                ),
                (
                    self.worker.pTL3,
                    self.worker.etaL3,
                    self.worker.phiL3,
                    self.worker.massL3
                ),
                (
                    self.worker.pTL4,
                    self.worker.etaL4,
                    self.worker.phiL4,
                    self.worker.massL4
                ),
            ]


            for pt, eta, phi, mass in final_leptons:

                # protect unfilled values
                if pt < 0:
                    continue


                lepvec = ROOT.TLorentzVector()

                lepvec.SetPtEtaPhiM(
                    pt,
                    eta,
                    phi,
                    mass
                )


                if jetvec.DeltaR(lepvec) < 0.4:
                    return False


            return True

        def dijet_mass(j1, j2):
            v1 = ROOT.TLorentzVector()
            v2 = ROOT.TLorentzVector()

            v1.SetPtEtaPhiM(j1.pt, j1.eta, j1.phi, j1.mass)
            v2.SetPtEtaPhiM(j2.pt, j2.eta, j2.phi, j2.mass)

            return (v1 + v2).M()


        goodJet_idx_set = set([int(x) for x in goodJet_idxs])

        # Only recover current original 1-jet events after 4l selection
        if (self.analysisMode == "4l" and foundZZCandidate and len(goodJet_idxs) == 1):

            kept_idx = int(goodJet_idxs[0])
            kept_jet = jets[kept_idx]

            for ij, xj in enumerate(jets):

                # Do not recover the jet already selected by framework
                if ij in goodJet_idx_set:
                    continue

                if not pass_tight_lepton_cleaning(xj):
                    continue

                if not pass_framework_jet_id(xj.jetId):
                    continue


                # btag values
                btagRPT = xj.btagRobustParTAK4B if hasRPT else -999.
                btagUPT = xj.btagUParTAK4B if hasUPT else -999.

                # ----------------------------------------------------
                # btag recovery condition
                #
                # useUPT was already defined earlier:
                #   2024 / NanoAODv15 -> UParT
                #   2022/2023         -> RobustParT
                # ----------------------------------------------------
                if useUPT:
                    pass_btag = btagUPT > UPART_LOOSE_WP
                elif hasRPT:
                    pass_btag = btagRPT > RPT_LOOSE_REF
                else:
                    pass_btag = False

                # ----------------------------------------------------
                # mjj recovery condition
                # ----------------------------------------------------
                mjj = dijet_mass(kept_jet, xj)

                pass_mjj = (
                    mjj > MJJ_RECOVER_LOW
                    and mjj < MJJ_RECOVER_HIGH
                )

                # Save recovered jet if either condition is satisfied
                if not (pass_btag or pass_mjj):
                    continue

                recoverJet_pt.append(xj.pt)
                recoverJet_eta.append(xj.eta)
                recoverJet_phi.append(xj.phi)
                recoverJet_mass.append(xj.mass)

                recoverJet_btagRPT.append(btagRPT)
                recoverJet_btagUPT.append(btagUPT)

                recoverJet_mjjWithGoodJet.append(mjj)
                recoverJet_passBtag.append(pass_btag)
                recoverJet_passMjj.append(pass_mjj)
                recoverJet_idx.append(ij)


        nRecoverJets = len(recoverJet_pt)
        eventHasRecoverJet = nRecoverJets > 0
        njets_recovered = len(goodJet_idxs) + nRecoverJets
        
        eventPassTwoTightLeps = bool(self.worker.eventPassTwoTightLeps)
        eventPassZCand = bool(self.worker.eventPassZCand)
        eventPassAtLeastTwoRawJets = bool(self.worker.eventPassAtLeastTwoRawJets)
        eventPassAtLeastTwoPtEtaJets = bool(self.worker.eventPassAtLeastTwoPtEtaJets)
        eventPassAtLeastTwoJetIdJets = bool(self.worker.eventPassAtLeastTwoJetIdJets)
        eventPassTwoGoodJets = bool(self.worker.eventPassTwoGoodJets)
        eventPassDijet = bool(self.worker.eventPassDijet)
        eventPassFinal = bool(self.worker.eventPassFinal)

        nZCand = int(self.worker.Zsize)
        ngoodJets = int(len(self.worker.jetidx))
        
        passedFullSelection = foundZZCandidate

        Lepointer = self.worker.Lepointer
        lep_Hindex = []
        lep_Hindex_vec = self.worker.lep_Hindex
        if len(lep_Hindex_vec) > 0:
            for i in range(len(lep_Hindex_vec)):
                lep_Hindex.append(lep_Hindex_vec[i])

        lep_genindex = []
        if isMC:
            lep_genindex_vec = self.worker.lep_genindex
            if len(lep_genindex_vec) > 0:
                for i in range(len(lep_genindex_vec)):
                    lep_genindex.append(lep_genindex_vec[i])

        if foundZZCandidate:
            self.passZZEvts += 1
            EvtNum += 1
            keepIt = True

        if self.worker.RecoFourMuEvent:
            finalState = 1
        if self.worker.RecoFourEEvent:
            finalState = 2
        if self.worker.RecoTwoETwoMuEvent:
            finalState = 3
        if self.worker.RecoTwoMuTwoEEvent:
            finalState = 4
            
        if foundZXCRCandidate:
            first_flavor = abs(int(self.worker.ZXCRPdgId[0]))
            second_flavor = abs(int(self.worker.ZXCRPdgId[2]))
            finalState = {(13, 13): 1, (11, 11): 2,
                          (11, 13): 3, (13, 11): 4}[(first_flavor, second_flavor)]

        if (foundZZCandidate or foundZXCRCandidate) and self.analysisMode in ["4l", "4l2j"]:
            pTZ1 = self.worker.Z1.Pt()
            etaZ1 = self.worker.Z1.Eta()
            phiZ1 = self.worker.Z1.Phi()
            massZ1 = self.worker.Z1.M()

            if not passedZ1LSelection:
                pTZ2 = self.worker.Z2.Pt()
                etaZ2 = self.worker.Z2.Eta()
                phiZ2 = self.worker.Z2.Phi()
                massZ2 = self.worker.Z2.M()

        if self.analysisMode == "2l2j" and eventPassZCand:
            pTZ1 = self.worker.Z1.Pt()
            etaZ1 = self.worker.Z1.Eta()
            phiZ1 = self.worker.Z1.Phi()
            massZ1 = self.worker.Z1.M()
            Z1flav = int(self.worker.Z1flav)

            # no second Z / no 4l discriminants in 2l2j
            pTZ2 = -99.
            etaZ2 = -99.
            phiZ2 = -99.
            massZ2 = -99.
            
        if self.analysisMode in ["4l", "4l2j"] and (foundZZCandidate or foundZXCRCandidate):
            pTL1 = self.worker.pTL1
            etaL1 = self.worker.etaL1
            phiL1 = self.worker.phiL1
            massL1 = self.worker.massL1

            pTL2 = self.worker.pTL2
            etaL2 = self.worker.etaL2
            phiL2 = self.worker.phiL2
            massL2 = self.worker.massL2

            pTL3 = self.worker.pTL3
            etaL3 = self.worker.etaL3
            phiL3 = self.worker.phiL3
            massL3 = self.worker.massL3

            pTL4 = self.worker.pTL4
            etaL4 = self.worker.etaL4
            phiL4 = self.worker.phiL4
            massL4 = self.worker.massL4
            
            if foundZZCandidate and pTL2 > pTL1:
                pTL1, pTL2 = pTL2, pTL1
                etaL1, etaL2 = etaL2, etaL1
                phiL1, phiL2 = phiL2, phiL1
                massL1, massL2 = massL2, massL1
                lep_Hindex[0], lep_Hindex[1] = lep_Hindex[1], lep_Hindex[0]

            if foundZZCandidate and pTL4 > pTL3:
                pTL3, pTL4 = pTL4, pTL3
                etaL3, etaL4 = etaL4, etaL3
                phiL3, phiL4 = phiL4, phiL3
                massL3, massL4 = massL4, massL3
                lep_Hindex[2], lep_Hindex[3] = lep_Hindex[3], lep_Hindex[2]

        if (self.analysisMode in ["2l2j", "4l2j"] and foundZZCandidate) or foundZXCRCandidate:
            pTj1 = self.worker.pTj1
            etaj1 = self.worker.etaj1
            phij1 = self.worker.phij1
            mj1 = self.worker.mj1

            pTj2 = self.worker.pTj2
            etaj2 = self.worker.etaj2
            phij2 = self.worker.phij2
            mj2 = self.worker.mj2

            btagger1_DJ = self.worker.btagger1_DJ
            btagger1_PN = self.worker.btagger1_PN
            btagger1_RPT = self.worker.btagger1_RPT
            btagger1_UPT = self.worker.btagger1_UPT
            
            btagger2_DJ = self.worker.btagger2_DJ
            btagger2_PN = self.worker.btagger2_PN
            btagger2_RPT = self.worker.btagger2_RPT
            btagger2_UPT = self.worker.btagger2_UPT

            invjj = self.worker.invjj

        if self.analysisMode in ["4l", "4l2j"] and (passedFullSelection or passedZXCRSelection):
            pT4l = self.worker.ZZsystem.Pt()
            eta4l = self.worker.ZZsystem.Eta()
            phi4l = self.worker.ZZsystem.Phi()
            mass4l = self.worker.ZZsystem.M()
            rapidity4l = self.worker.ZZsystem.Rapidity()

        njets_pt30_eta4p7 = self.worker.njets_pt30_eta4p7

        if self.analysisMode in ["4l", "4l2j"] and (self.worker.isFSR == False and (passedFullSelection or passedZXCRSelection)):
            pT4l = self.worker.ZZsystemnofsr.Pt()
            eta4l = self.worker.ZZsystemnofsr.Eta()
            phi4l = self.worker.ZZsystemnofsr.Phi()
            mass4l = self.worker.ZZsystemnofsr.M()
            rapidity4l = self.worker.ZZsystemnofsr.Rapidity()
            
        if (finalState == 2 if passedZXCRSelection else self.worker.flag4e):
            mass4e = mass4l
        if (finalState in (3, 4) if passedZXCRSelection else self.worker.flag2e2mu):
            mass2e2mu = mass4l
        if (finalState == 1 if passedZXCRSelection else self.worker.flag4mu):
            mass4mu = mass4l


        # ============================================================
        # Per-lepton source SF arrays
        # NanoAOD Electron/Muon indices. Out-of-range leptons keep SF=1.
        # ============================================================

        ElectronHZZIDSFs = [1.0] * len(electrons)
        ElectronHZZIDSFUps = [1.0] * len(electrons)
        ElectronHZZIDSFDowns = [1.0] * len(electrons)
        
        ElectronDataMCSFs = [1.0] * len(electrons)
        ElectronDataMCUncs = [0.5] * len(electrons)

        MuonLowPtMVASFs = [1.0] * len(muons)
        MuonLowPtMVASFUps = [1.0] * len(muons)
        MuonLowPtMVASFDowns = [1.0] * len(muons)
        
        MuonDataMCSFs = [1.0] * len(muons)
        MuonDataMCUncs = [0.5] * len(muons)

        if (
            self.isMC
            and self.analysisMode in ("4l", "4l2j")
            and self.hzzElectronIDSF is not None
        ):
            for electron_idx, ele in enumerate(electrons):

                (
                    ElectronHZZIDSFs[electron_idx],
                    ElectronHZZIDSFUps[electron_idx],
                    ElectronHZZIDSFDowns[electron_idx],
                ) = self.hzzElectronIDSF.evaluate(
                    ele.pt,
                    ele.eta,
                    ele.deltaEtaSC,
                    ele.phi,
                )
                reco_sf = ele.Reco_sf
                reco_sf_up = ele.Reco_sfUp
                reco_sf_down = ele.Reco_sfDown

                id_sf = ElectronHZZIDSFs[electron_idx]
                id_sf_up = ElectronHZZIDSFUps[electron_idx]
                id_sf_down = ElectronHZZIDSFDowns[electron_idx]

                if reco_sf != 0.0 and id_sf != 0.0:
                    reco_error = max(
                        abs(reco_sf_up - reco_sf),
                        abs(reco_sf - reco_sf_down),
                    )
                    id_error = max(
                        abs(id_sf_up - id_sf),
                        abs(id_sf - id_sf_down),
                    )

                    ElectronDataMCSFs[electron_idx] = reco_sf * id_sf
                    ElectronDataMCUncs[electron_idx] = math.sqrt(
                        (reco_error / reco_sf) ** 2
                        + (id_error / id_sf) ** 2
                    )

        if (
            self.isMC
            and self.analysisMode in ("4l", "4l2j")
            and self.LowptMVAMuonIDSF is not None
        ):
            for muon_idx, mu in enumerate(muons):

                (
                    MuonLowPtMVASFs[muon_idx],
                    MuonLowPtMVASFUps[muon_idx],
                    MuonLowPtMVASFDowns[muon_idx],
                ) = self.LowptMVAMuonIDSF.evaluate(
                    mu.pt,
                    mu.eta,
                )

                muon_sf = MuonLowPtMVASFs[muon_idx]
                muon_sf_up = MuonLowPtMVASFUps[muon_idx]
                muon_sf_down = MuonLowPtMVASFDowns[muon_idx]

                if muon_sf != 0.0:
                    muon_error = max(
                        abs(muon_sf_up - muon_sf),
                        abs(muon_sf - muon_sf_down),
                    )

                    MuonDataMCSFs[muon_idx] = muon_sf
                    MuonDataMCUncs[muon_idx] = muon_error / muon_sf
                    
        # ============================================================
        # Event-level SF products for the four leptons belonging to the final selected ZZ candidate
        # ============================================================

        selectedElectronRecoSF = 1.0
        selectedElectronRecoSFUp = 1.0
        selectedElectronRecoSFDown = 1.0

        selectedElectronHZZIDSF = 1.0
        selectedElectronHZZIDSFUp = 1.0
        selectedElectronHZZIDSFDown = 1.0

        selectedMuonLowPtMVASF = 1.0
        selectedMuonLowPtMVASFUp = 1.0
        selectedMuonLowPtMVASFDown = 1.0

        if (
            self.isMC
            and foundZZCandidate
            and self.analysisMode in ("4l", "4l2j")
        ):
            for leg in range(4):
                idx = int(self.worker.candidateLepIdx[leg])
                pdgid = abs(int(self.worker.candidateLepPdgId[leg]))

                # Electron leg
                if pdgid == 11 and self.hzzElectronIDSF is not None:
                    ele = electrons[idx]

                    selectedElectronRecoSF *= ele.Reco_sf
                    selectedElectronRecoSFUp *= ele.Reco_sfUp
                    selectedElectronRecoSFDown *= ele.Reco_sfDown

                    selectedElectronHZZIDSF *= ElectronHZZIDSFs[idx]
                    selectedElectronHZZIDSFUp *= ElectronHZZIDSFUps[idx]
                    selectedElectronHZZIDSFDown *= ElectronHZZIDSFDowns[idx]

                # Muon leg
                elif pdgid == 13 and self.LowptMVAMuonIDSF is not None:
                    mu = muons[idx]

                    selectedMuonLowPtMVASF *= MuonLowPtMVASFs[idx]
                    selectedMuonLowPtMVASFUp *= MuonLowPtMVASFUps[idx]
                    selectedMuonLowPtMVASFDown *= MuonLowPtMVASFDowns[idx]

        if (
            self.isMC
            and foundZZCandidate
            and self.analysisMode in ("4l", "4l2j")
        ):
            # Nominal:
            ZZCand_dataMCWeight = (selectedElectronRecoSF * selectedElectronHZZIDSF * selectedMuonLowPtMVASF)
        
            # Electron reconstruction SF systematic: vary only electron reco SF.
            ZZCand_dataMCWeight_ElectronRecoUp = (selectedElectronRecoSFUp * selectedElectronHZZIDSF * selectedMuonLowPtMVASF)
            ZZCand_dataMCWeight_ElectronRecoDown = (selectedElectronRecoSFDown * selectedElectronHZZIDSF * selectedMuonLowPtMVASF)

            # Electron HZZ ID SF systematic: vary only electron HZZ ID SF.
            ZZCand_dataMCWeight_ElectronHZZIDUp = (selectedElectronRecoSF * selectedElectronHZZIDSFUp * selectedMuonLowPtMVASF)
            ZZCand_dataMCWeight_ElectronHZZIDDown = (selectedElectronRecoSF * selectedElectronHZZIDSFDown * selectedMuonLowPtMVASF)

            # Muon Low-pT-MVA SF systematic: vary only muon Low-pT-MVA SF.
            ZZCand_dataMCWeight_MuonLowPtMVAUp = (selectedElectronRecoSF * selectedElectronHZZIDSF * selectedMuonLowPtMVASFUp)
            ZZCand_dataMCWeight_MuonLowPtMVADown = (selectedElectronRecoSF * selectedElectronHZZIDSF * selectedMuonLowPtMVASFDown)

        if self.isMC:
            Weight = event.genWeight * ZZCand_dataMCWeight
        else:
            Weight = 1.0

        self.out.fillBranch("mass4l", mass4l)
        self.out.fillBranch("GENmass4l", GENmass4l)
        self.out.fillBranch("mass4e", mass4e)
        self.out.fillBranch("mass2e2mu", mass2e2mu)
        self.out.fillBranch("mass4mu", mass4mu)
        self.out.fillBranch("pT4l", pT4l)
        self.out.fillBranch("GENpT4l", GENpT4l)
        self.out.fillBranch("rapidity4l", rapidity4l)
        self.out.fillBranch("GENrapidity4l", GENrapidity4l)
        self.out.fillBranch("njets_pt30_eta4p7", njets_pt30_eta4p7)
        self.out.fillBranch("finalState", finalState)
        self.out.fillBranch("GENnjets_pt30_eta4p7", GENnjets_pt30_eta4p7)
        self.out.fillBranch("eta4l", eta4l)
        self.out.fillBranch("phi4l", phi4l)
        self.out.fillBranch("massZ1", massZ1)
        self.out.fillBranch("pTZ1", pTZ1)
        self.out.fillBranch("etaZ1", etaZ1)
        self.out.fillBranch("phiZ1", phiZ1)
        self.out.fillBranch("massZ2", massZ2)
        self.out.fillBranch("pTZ2", pTZ2)
        self.out.fillBranch("etaZ2", etaZ2)
        self.out.fillBranch("phiZ2", phiZ2)
        
        self.out.fillBranch("passedTrig", passedTrig)
        self.out.fillBranch("passedFullSelection", passedFullSelection)
        
        self.out.fillBranch("isSR", isSR)
        self.out.fillBranch("isZXCR", isZXCR)
        
        self.out.fillBranch("passedZ4lSelection", passedZ4lSelection)
        self.out.fillBranch("passedZ4lZ1LSelection", passedZ4lZ1LSelection)
        self.out.fillBranch("passedZ4lZXCRSelection", passedZ4lZXCRSelection)
        self.out.fillBranch("passedZXCRSelection", passedZXCRSelection)
        self.out.fillBranch("passedZXCR2P1FSelection", bool(self.worker.passedZXCR2P1FSelection))
        self.out.fillBranch("passedZXCR2P2FSelection", bool(self.worker.passedZXCR2P2FSelection))
        self.out.fillBranch("passedZXCR3P1FSelection", bool(self.worker.passedZXCR3P1FSelection))
        self.out.fillBranch("nZXCRFailedLeptons", int(self.worker.nZXCRFailedLeptons))
        for leg in range(1, 5):
            self.out.fillBranch("ZXCRPdgIdL%d" % leg, int(self.worker.ZXCRPdgId[leg - 1]))
            self.out.fillBranch("ZXCRTightL%d" % leg, bool(self.worker.ZXCRTight[leg - 1]))
        self.out.fillBranch("passedFiducialSelection", passedFiducialSelection)
        self.out.fillBranch("EvtNum", EvtNum)

        self.out.fillBranch("massL1", massL1)
        self.out.fillBranch("pTL1", pTL1)
        self.out.fillBranch("etaL1", etaL1)
        self.out.fillBranch("phiL1", phiL1)
        self.out.fillBranch("massL2", massL2)
        self.out.fillBranch("pTL2", pTL2)
        self.out.fillBranch("etaL2", etaL2)
        self.out.fillBranch("phiL2", phiL2)
        self.out.fillBranch("massL3", massL3)
        self.out.fillBranch("pTL3", pTL3)
        self.out.fillBranch("etaL3", etaL3)
        self.out.fillBranch("phiL3", phiL3)
        self.out.fillBranch("massL4", massL4)
        self.out.fillBranch("pTL4", pTL4)
        self.out.fillBranch("etaL4", etaL4)
        self.out.fillBranch("phiL4", phiL4)

        self.out.fillBranch("mj1", mj1)
        self.out.fillBranch("pTj1", pTj1)
        self.out.fillBranch("etaj1", etaj1)
        self.out.fillBranch("phij1", phij1)
        self.out.fillBranch("mj2", mj2)
        self.out.fillBranch("pTj2", pTj2)
        self.out.fillBranch("etaj2", etaj2)
        self.out.fillBranch("phij2", phij2)
        self.out.fillBranch("btagger1_DJ", btagger1_DJ)
        self.out.fillBranch("btagger1_PN", btagger1_PN)
        self.out.fillBranch("btagger1_RPT", btagger1_RPT)
        self.out.fillBranch("btagger1_UPT", btagger1_UPT)
        self.out.fillBranch("btagger2_DJ", btagger2_DJ)
        self.out.fillBranch("btagger2_PN", btagger2_PN)
        self.out.fillBranch("btagger2_RPT", btagger2_RPT)
        self.out.fillBranch("btagger2_UPT", btagger2_UPT)
        self.out.fillBranch("invjj", invjj)
        self.out.fillBranch("GENmass2j", GENmass2j)
        self.out.fillBranch("GENpTj1", GENpTj1)
        self.out.fillBranch("GENetaj1", GENetaj1)
        self.out.fillBranch("GENphij1", GENphij1)
        self.out.fillBranch("GENmj1", GENmj1)
        self.out.fillBranch("GENpTj2", GENpTj2)
        self.out.fillBranch("GENetaj2", GENetaj2)
        self.out.fillBranch("GENphij2", GENphij2)
        self.out.fillBranch("GENmj2", GENmj2)
        self.out.fillBranch("Weight", Weight)
        
        if self.isMC and self.analysisMode in ("4l", "4l2j"):
            self.out.fillBranch("ZZCand_dataMCWeight", ZZCand_dataMCWeight)
            
            self.out.fillBranch("ZZCand_dataMCWeight_ElectronRecoUp", ZZCand_dataMCWeight_ElectronRecoUp)
            self.out.fillBranch("ZZCand_dataMCWeight_ElectronRecoDown", ZZCand_dataMCWeight_ElectronRecoDown)

            self.out.fillBranch("ZZCand_dataMCWeight_ElectronHZZIDUp", ZZCand_dataMCWeight_ElectronHZZIDUp)
            self.out.fillBranch("ZZCand_dataMCWeight_ElectronHZZIDDown", ZZCand_dataMCWeight_ElectronHZZIDDown)

            self.out.fillBranch("ZZCand_dataMCWeight_MuonLowPtMVAUp", ZZCand_dataMCWeight_MuonLowPtMVAUp)
            self.out.fillBranch("ZZCand_dataMCWeight_MuonLowPtMVADown", ZZCand_dataMCWeight_MuonLowPtMVADown)

        fill_hzz_ele_sf_branches(
            self.out,
            selectedElectronRecoSF,
            selectedElectronRecoSFUp,
            selectedElectronRecoSFDown,
            selectedElectronHZZIDSF,
            selectedElectronHZZIDSFUp,
            selectedElectronHZZIDSFDown,
        )
        fill_lowptmva_mu_sf_branches(
            self.out,
            selectedMuonLowPtMVASF,
            selectedMuonLowPtMVASFUp,
            selectedMuonLowPtMVASFDown,
        )
        if self.isMC and self.analysisMode in ("4l", "4l2j"):
            fill_per_lepton_source_sf_branches(
                self.out,
                ElectronHZZIDSFs,
                ElectronHZZIDSFUps,
                ElectronHZZIDSFDowns,
                MuonLowPtMVASFs,
                MuonLowPtMVASFUps,
                MuonLowPtMVASFDowns,
            )
            fill_lepton_datamc_branches(
                self.out,
                ElectronDataMCSFs,
                ElectronDataMCUncs,
                MuonDataMCSFs,
                MuonDataMCUncs,
            )

        self.out.fillBranch("GENlep_id", GENlep_id)
        self.out.fillBranch("GENlep_Hindex", GENlep_Hindex)
        self.out.fillBranch("GENZ_DaughtersId", GENZ_DaughtersId)
        self.out.fillBranch("GENZ_MomId", GENZ_MomId)
        self.out.fillBranch("GENlep_MomId", GENlep_MomId)
        self.out.fillBranch("GENlep_MomMomId", GENlep_MomMomId)
        self.out.fillBranch("Electron_Fsr_pt", Electron_Fsr_pt)
        self.out.fillBranch("Electron_Fsr_eta", Electron_Fsr_eta)
        self.out.fillBranch("Electron_Fsr_phi", Electron_Fsr_phi)

        self.out.fillBranch("lep_Hindex", lep_Hindex)
        self.out.fillBranch("lep_genindex", lep_genindex)
        self.out.fillBranch("Muon_Fsr_pt", Muon_Fsr_pt)
        self.out.fillBranch("Muon_Fsr_eta", Muon_Fsr_eta)
        self.out.fillBranch("Muon_Fsr_phi", Muon_Fsr_phi)
        self.out.fillBranch("Electron_fsrPhotonIdxAnalysis", list(self.worker.ElectronFsrPhotonIdx))
        self.out.fillBranch("Muon_fsrPhotonIdxAnalysis", list(self.worker.MuonFsrPhotonIdx))
        self.out.fillBranch("Muon_pfRelIso03FsrCorr", list(self.worker.MuonFsrRelIso03))
        self.out.fillBranch("goodJet_idx", [int(i) for i in goodJet_idxs])
        clean_e = set(self.worker.jetCleaningElectronIdx)
        clean_mu = set(self.worker.jetCleaningMuonIdx)
        self.out.fillBranch("Electron_jetCleaning", [i in clean_e for i in range(len(electrons))])
        self.out.fillBranch("Muon_jetCleaning", [i in clean_mu for i in range(len(muons))])
        self.out.fillBranch("goodJet_pt", goodJet_pt)
        self.out.fillBranch("goodJet_eta", goodJet_eta)
        self.out.fillBranch("goodJet_phi", goodJet_phi)
        self.out.fillBranch("goodJet_mass", goodJet_mass)
        self.out.fillBranch("goodJet_btagRPT", goodJet_btagRPT)
        self.out.fillBranch("goodJet_btagUPT", goodJet_btagUPT)
        self.out.fillBranch("GENjet_hadronFlavour", GENjet_hadronFlavour)
        self.out.fillBranch("GENjet_Hindex", GENjet_Hindex)
        self.out.fillBranch("nTightEle", self.worker.nTightEle)
        self.out.fillBranch("nTightMu", self.worker.nTightMu)
        self.out.fillBranch("Z1flav",Z1flav)
        
#------------2l2j specific branches -- IGNORE for 4l/4l2j analysis ----
        self.out.fillBranch("eventPassTwoTightLeps", eventPassTwoTightLeps)
        self.out.fillBranch("eventPassZCand", eventPassZCand)
        self.out.fillBranch("eventPassAtLeastTwoRawJets", eventPassAtLeastTwoRawJets)
        self.out.fillBranch("eventPassAtLeastTwoPtEtaJets", eventPassAtLeastTwoPtEtaJets)
        self.out.fillBranch("eventPassAtLeastTwoJetIdJets", eventPassAtLeastTwoJetIdJets)
        self.out.fillBranch("eventPassTwoGoodJets", eventPassTwoGoodJets)
        self.out.fillBranch("eventPassDijet", eventPassDijet)
        self.out.fillBranch("eventPassFinal", eventPassFinal)

        self.out.fillBranch("nZCand", nZCand)
# ---------Extra recovered jets for original 1-jet events------------
        if self.analysisMode == "4l":
            self.out.fillBranch("nRecoverJets", nRecoverJets)
            self.out.fillBranch("eventHasRecoverJet", eventHasRecoverJet)
            self.out.fillBranch("njets_recovered", njets_recovered)

            self.out.fillBranch("recoverJet_pt", recoverJet_pt)
            self.out.fillBranch("recoverJet_eta", recoverJet_eta)
            self.out.fillBranch("recoverJet_phi", recoverJet_phi)
            self.out.fillBranch("recoverJet_mass", recoverJet_mass)

            self.out.fillBranch("recoverJet_btagRPT", recoverJet_btagRPT)
            self.out.fillBranch("recoverJet_btagUPT", recoverJet_btagUPT)

            self.out.fillBranch("recoverJet_mjjWithGoodJet", recoverJet_mjjWithGoodJet)
            self.out.fillBranch("recoverJet_passBtag", recoverJet_passBtag)
            self.out.fillBranch("recoverJet_passMjj", recoverJet_passMjj)
            self.out.fillBranch("recoverJet_idx", recoverJet_idx)

        results = [snapshot(self.worker, foundZZCandidate, foundZXCRCandidate, self.analysisMode)]
        met = (float(event.PuppiMET_pt) if "PuppiMET_pt" in branches else
               float(event.MET_pt) if "MET_pt" in branches else float("nan"))
        if self.mlp:
            self.mlp.begin_event(event)
            self.mlp.add_view(event, self.worker, results[0])
        for view in self.views[1:]:
            sr, cr = self._select(event, self.variationWorker, view, self.worker, met)
            results.append(snapshot(self.variationWorker, sr, cr, self.analysisMode))
            if self.mlp:
                self.mlp.add_view(event, self.variationWorker, results[-1])
        if self.mlp:
            self.mlp.fill_branches(self.out)
        keepIt = fill_results(self.out, results) or keepIt

        # Run 3 event-level b-tagging shape SF
        if keepIt and self.btagShapeSF is not None:
            self.btagShapeSF.fill(
                self.out,
                jets,
                results,
                shifted_value
            )

        return keepIt

# define modules using the syntax 'name = lambda : constructor' to avoid
# having them loaded when not needed

# H4LCppModule = lambda: HZZAnalysisCppProducer(year, cfgFile, isMC, isFSR, analysisMode)
