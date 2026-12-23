#include "../MLP/interface/Discriminant.h"
#include "../interface/H4LTools.h"
#include "Mela.h"
#include <TDirectory.h>
#include <TFile.h>
#include <TSpline.h>
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>

class BackgroundMela : public MLPDiscriminant {
public:
    struct CacheKey {
        std::array<float, 17> kinematics;
        std::array<int, 4> pdgIds;
        bool isSR;

        bool operator<(const CacheKey& other) const {
            return std::tie(kinematics, pdgIds, isSR) < std::tie(other.kinematics, other.pdgIds, other.isSR);
        }
    };

    explicit BackgroundMela(const std::string& base) {
        TDirectory::TContext context;
        // Product of the four |PDG ID|s: 11^4 (4e), 13^4 (4mu), 11^2 * 13^2 (2e2mu).
        const std::array<std::pair<int, const char*>, 3> channels = {{
            {14641, "4e"},
            {28561, "4mu"},
            {20449, "2e2mu"},
        }};
        for (const auto& [product, label] : channels) {
            const std::string path =
                base + "/CoupleConstantsForMELA/SmoothKDConstant_m4l_Dbkgkin_" + label + "13TeV.root";
            TFile file(path.c_str(), "READ");
            if (file.IsZombie())
                throw std::runtime_error("cannot open CJLST constant file: " + path);
            auto* spline = dynamic_cast<TSpline*>(file.Get("sp_gr_varReco_Constant_Smooth"));
            if (!spline)
                throw std::runtime_error(std::string("missing CJLST spline for ") + label);
            constants[product].reset(static_cast<TSpline*>(spline->Clone()));
        }
    }

    void reset() override { cache.clear(); }

    // Jet shifts can share the MELA result for the same four leptons.
    float discriminant(const H4LTools& worker, float mass, bool isSR) override {
        const CacheKey key = {
            {
                worker.pTL1,
                worker.etaL1,
                worker.phiL1,
                worker.massL1,
                worker.pTL2,
                worker.etaL2,
                worker.phiL2,
                worker.massL2,
                worker.pTL3,
                worker.etaL3,
                worker.phiL3,
                worker.massL3,
                worker.pTL4,
                worker.etaL4,
                worker.phiL4,
                worker.massL4,
                mass,
            },
            {
                worker.candidateLepPdgId[0],
                worker.candidateLepPdgId[1],
                worker.candidateLepPdgId[2],
                worker.candidateLepPdgId[3],
            },
            isSR,
        };
        for (float x : key.kinematics) {
            if (!std::isfinite(x))
                throw std::runtime_error("nonfinite MELA input");
        }
        const auto cached = cache.find(key);
        if (cached != cache.end())
            return cached->second;

        SimpleParticleCollection_t daughters;
        SimpleParticleCollection_t associated;
        int product = 1;
        // Keep the signed PDG ID with its lepton when ordering each SR Z by pT.
        for (int first = 0; first < 4; first += 2) {
            const int second = first + 1;
            const bool swap = isSR && key.kinematics[4 * second] > key.kinematics[4 * first];
            for (int leg : {swap ? second : first, swap ? first : second}) {
                const int id = key.pdgIds[leg];
                const int partner = leg == first ? second : first;
                if ((std::abs(id) != 11 && std::abs(id) != 13) || id != -key.pdgIds[partner])
                    throw std::runtime_error("expected OSSF Z pair");
                product *= std::abs(id);
                TLorentzVector lepton;
                lepton.SetPtEtaPhiM(key.kinematics[4 * leg], key.kinematics[4 * leg + 1],
                                    key.kinematics[4 * leg + 2], key.kinematics[4 * leg + 3]);
                daughters.emplace_back(id, lepton);
            }
        }

        const auto splineIt = constants.find(product);
        if (splineIt == constants.end())
            throw std::runtime_error("unexpected four-lepton final state");

        struct EventResetGuard {
            Mela& target;
            ~EventResetGuard() { target.resetInputEvent(); }
        };
        mela.setInputEvent(&daughters, &associated, nullptr, false);
        EventResetGuard resetGuard{mela};
        mela.setCurrentCandidateFromIndex(0);
        float sm = 0;
        float bg = 0;
        mela.setProcess(TVar::HSMHiggs, TVar::JHUGen, TVar::ZZGG);
        mela.computeP(sm, true);
        mela.setProcess(TVar::bkgZZ, TVar::MCFM, TVar::ZZQQB);
        mela.computeP(bg, true);

        const double c = splineIt->second->Eval(mass);
        const double value = sm / (sm + c * bg);
        if (!(sm > 0 && bg >= 0 && c > 0 && value >= 0 && value <= 1))
            throw std::runtime_error("invalid MELA probabilities");
        return cache.emplace(key, float(value)).first->second;
    }

private:
    Mela mela{13.6, 125., TVar::SILENT};
    std::map<int, std::unique_ptr<TSpline>> constants;
    std::map<CacheKey, float> cache;
};
