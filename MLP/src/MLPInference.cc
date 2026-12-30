#include "../interface/Discriminant.h"
#include "../interface/MLPInference.h"
#include "PhysicsTools/MLPInference/interface/Skim/H4LTools.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
thread_local std::string lastError;

double deltaPhi(double phi1, double phi2) {
    return std::abs(std::atan2(std::sin(phi1 - phi2), std::cos(phi1 - phi2)));
}

TLorentzVector makeP4(float pt, float eta, float phi, float mass) {
    TLorentzVector p;
    p.SetPtEtaPhiM(pt, eta, phi, mass);
    return p;
}
} // namespace

class MLPEngine {
    MLPDiscriminant& mela;
    std::vector<float> rows;

public:
    MLPEngine(const std::string& base, MLPDiscriminant& discriminant) : mela(discriminant) {
        if (const char* err = mlp_load((base + "/data/MLP").c_str()))
            throw std::runtime_error(err);
    }

    void evaluate(const H4LTools& worker, int era, bool isSR, float met, float metPhi, float sumEt,
                  float* out) {
        // Leave the caller's -1 sentinel outside the MLP domain.
        // Truncate TLorentzVector components to float first to match the float32
        // TTree branches read during model training.
        const auto& zz = worker.ZZsystem;
        const double mass4l = float(zz.M());
        const double pt4l = float(zz.Pt());
        const double eta4l = float(zz.Eta());
        const double phi4l = float(zz.Phi());
        if (!(mass4l > 115 && mass4l < 135) || worker.jetidx.size() < 2)
            return;

        // Use UParT for 2024 and RobustParT for 2022 and 2023.
        const auto& btag = era == 4 ? worker.Jet_btagUParTAK4B : worker.Jet_btagRobustParTAK4B;
        auto jets = worker.jetidx;
        for (const auto idx : jets) {
            if (!std::isfinite(btag.at(idx)) || btag[idx] == -999)
                throw std::runtime_error("invalid era-specific b tag");
        }
        std::stable_sort(jets.begin(), jets.end(),
                         [&](unsigned int lhs, unsigned int rhs) { return btag[lhs] > btag[rhs]; });

        const unsigned int jet1Idx = jets[0];
        const unsigned int jet2Idx = jets[1];
        const auto jetP4 = [&](unsigned int k) {
            return makeP4(worker.Jet_pt[k], worker.Jet_eta[k], worker.Jet_phi[k], worker.Jet_mass[k]);
        };
        const TLorentzVector jet1 = jetP4(jet1Idx);
        const TLorentzVector jet2 = jetP4(jet2Idx);
        const double mjj = (jet1 + jet2).M();
        const double ptZ1 = float(worker.Z1.Pt());
        const double ptZ2 = float(worker.Z2.Pt());
        const double etaZ1 = float(worker.Z1.Eta());
        const double etaZ2 = float(worker.Z2.Eta());
        const double etaJet1 = worker.Jet_eta[jet1Idx];
        const double etaJet2 = worker.Jet_eta[jet2Idx];

        // Apply the training ranges only to the score, leaving the skim selection unchanged.
        if (pt4l < 10 || pt4l > 1000 || ptZ1 < 20 || ptZ1 > 1000 || ptZ2 < 10 || ptZ2 > 1000 ||
            std::abs(eta4l) > 7 || std::abs(etaZ1) > 7 || std::abs(etaZ2) > 7 || std::abs(etaJet1) > 2.4 ||
            std::abs(etaJet2) > 2.4 || mjj < 0 || mjj > 5000 || worker.Jet_pt[jet1Idx] < 20 ||
            worker.Jet_pt[jet1Idx] > 1000 || worker.Jet_pt[jet2Idx] < 20 || worker.Jet_pt[jet2Idx] > 1000)
            return;

        const double dPhiZZ = deltaPhi(float(worker.Z1.Phi()), float(worker.Z2.Phi()));
        const double dEtaZZ = std::abs(etaZ1 - etaZ2);
        const double dPhi4lJet1 = deltaPhi(phi4l, worker.Jet_phi[jet1Idx]);
        const double dEta4lJet1 = std::abs(eta4l - etaJet1);
        const double mt4lMet = std::sqrt(2 * pt4l * met * (1 - std::cos(phi4l - metPhi)));
        const float kd = mela.discriminant(worker, mass4l, isSR);

        // Match the input order and float precision used for training.
        const float row[] = {
            // Four-lepton system and Z candidates
            float(pt4l),
            float(eta4l),
            float(ptZ1),
            float(etaZ1),
            float(ptZ2),
            float(etaZ2),
            // Jets ordered by b tag and invariant masses
            worker.Jet_pt[jet1Idx],
            float(etaJet1),
            worker.Jet_pt[jet2Idx],
            float(etaJet2),
            float(mjj),
            float(mass4l),
            float(worker.Z1.M()),
            float(worker.Z2.M()),
            // Jet multiplicity, angular separation and b tags
            float(worker.njets_pt30_eta4p7),
            float(deltaPhi(worker.Jet_phi[jet1Idx], worker.Jet_phi[jet2Idx])),
            float(std::abs(etaJet1 - etaJet2)),
            btag[jet1Idx],
            btag[jet2Idx],
            // Z1-Z2 and 4l-jet1 angular variables
            float(std::hypot(dEtaZZ, dPhiZZ)),
            float(dPhiZZ),
            float(dEtaZZ),
            float(std::hypot(dPhi4lJet1, dEta4lJet1)),
            float(dPhi4lJet1),
            float(dEta4lJet1),
            // MET, jet masses and D_bkg_kin
            float(mt4lMet),
            met,
            sumEt,
            worker.Jet_mass[jet1Idx],
            worker.Jet_mass[jet2Idx],
            kd,
            // Additional inputs for the MLP preprocessing
            float((makeP4(pt4l, eta4l, phi4l, mass4l) + jet1 + jet2).M()),
            float(era),
        };
        static_assert(std::size(row) == nMLPInputs, "Wrong number of MLP inputs");
        for (float value : row) {
            if (!std::isfinite(value))
                throw std::runtime_error("nonfinite MLP feature");
        }

        rows.insert(rows.end(), row, row + nMLPInputs);
        out[0] = kd;
        // NATModules stores shifted Jet_mass with limitedPrecision=12.
        out[1] = worker.Jet_mass[jet1Idx];
        out[2] = worker.Jet_mass[jet2Idx];
    }

    void reset() {
        mela.reset();
        rows.clear();
    }

    const char* finish(int fold, int count, float* scores) {
        if (count < 0 || rows.size() != static_cast<std::size_t>(count) * nMLPInputs)
            return "inconsistent MLP batch";
        return count ? mlp_predict(fold, rows.data(), count, scores) : nullptr;
    }
};

extern "C" const char* mlp_create(const char* base, MLPDiscriminant* mela, MLPEngine** engine) noexcept {
    try {
        if (!base || !mela || !engine)
            throw std::invalid_argument("null argument in mlp_create");
        *engine = nullptr;
        *engine = new MLPEngine(base, *mela);
        return nullptr;
    } catch (const std::exception& err) {
        lastError = err.what();
        return lastError.c_str();
    } catch (...) {
        lastError = "unknown C++ exception in mlp_create";
        return lastError.c_str();
    }
}

extern "C" void mlp_destroy(MLPEngine* engine) noexcept { delete engine; }

extern "C" void mlp_reset(MLPEngine* engine) noexcept {
    if (engine)
        engine->reset();
}

extern "C" const char* mlp_eval(MLPEngine* engine, const H4LTools* worker, int era, bool isSR, float met,
                                float metPhi, float sumEt, float* out) noexcept {
    try {
        if (!engine || !worker || !out)
            throw std::invalid_argument("null argument in mlp_eval");
        engine->evaluate(*worker, era, isSR, met, metPhi, sumEt, out);
        return nullptr;
    } catch (const std::exception& err) {
        lastError = err.what();
        return lastError.c_str();
    } catch (...) {
        lastError = "unknown C++ exception in mlp_eval";
        return lastError.c_str();
    }
}

extern "C" const char* mlp_finish(MLPEngine* engine, int fold, int count, float* scores) noexcept {
    try {
        if (!engine)
            throw std::invalid_argument("null engine in mlp_finish");
        return engine->finish(fold, count, scores);
    } catch (const std::exception& err) {
        lastError = err.what();
        return lastError.c_str();
    } catch (...) {
        lastError = "unknown C++ exception in mlp_finish";
        return lastError.c_str();
    }
}
