#include "../interface/MLPInference.h"
#include <ATen/Parallel.h>
#include <torch/script.h>
#include <array>
#include <cmath>
#include <mutex>
#include <stdexcept>
#include <string>

namespace {
std::array<torch::jit::Module, 5> models;
std::once_flag initFlag;
bool isLoaded = false;
std::string loadedDirectory;
thread_local std::string lastError;
} // namespace

extern "C" const char* mlp_load(const char* directory) noexcept {
    try {
        if (!directory || directory[0] == '\0')
            throw std::invalid_argument("empty MLP model directory");
        std::call_once(initFlag, [directory] {
            // Each Condor job processes one event at a time.
            at::set_num_threads(1);
            at::set_num_interop_threads(1);
            for (int fold = 0; fold < static_cast<int>(models.size()); ++fold) {
                const std::string path = std::string(directory) + "/fold" + std::to_string(fold) + ".pt";
                models[fold] = torch::jit::load(path, torch::kCPU);
                models[fold].eval();
            }
            loadedDirectory = directory;
            isLoaded = true;
        });
        if (loadedDirectory != directory)
            throw std::runtime_error("MLP models already loaded from a different directory");
        return nullptr;
    } catch (const std::exception& err) {
        lastError = err.what();
        return lastError.c_str();
    } catch (...) {
        lastError = "unknown C++ exception in mlp_load";
        return lastError.c_str();
    }
}

extern "C" const char* mlp_predict(int fold, const float* inputs, int nViews, float* scores) noexcept {
    try {
        if (!isLoaded)
            throw std::runtime_error("MLP models are not loaded");
        if (fold < 0 || fold >= static_cast<int>(models.size()))
            throw std::out_of_range("invalid MLP fold index");
        if (nViews < 0)
            throw std::invalid_argument("negative MLP view count");
        if (nViews == 0)
            return nullptr;
        if (!inputs || !scores)
            throw std::invalid_argument("null buffer in mlp_predict");

        c10::InferenceMode guard;
        auto x = torch::from_blob(const_cast<float*>(inputs), {nViews, nMLPInputs}, torch::kFloat32);
        auto result = models[fold].forward({x}).toTensor().contiguous();
        if (result.scalar_type() != torch::kFloat32)
            throw std::runtime_error("unexpected MLP output dtype");
        if (result.numel() != nViews)
            throw std::runtime_error("unexpected MLP output size");
        const float* data = result.data_ptr<float>();
        for (int i = 0; i < nViews; ++i) {
            scores[i] = data[i];
            if (!std::isfinite(scores[i]) || scores[i] < 0.0f || scores[i] > 1.0f)
                throw std::runtime_error("invalid MLP probability");
        }
        return nullptr;
    } catch (const std::exception& err) {
        lastError = err.what();
        return lastError.c_str();
    } catch (...) {
        lastError = "unknown C++ exception in mlp_predict";
        return lastError.c_str();
    }
}
