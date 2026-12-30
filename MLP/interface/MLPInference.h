#ifndef MLP_INFERENCE_H
#define MLP_INFERENCE_H

// Input order is defined in data/MLP/manifest.json (31 features, mHH, and era).
constexpr int nMLPInputs = 33;

// Keep the LibTorch headers out of the ROOT dictionary.
extern "C" const char* mlp_load(const char* directory) noexcept;
extern "C" const char* mlp_predict(int fold, const float* inputs, int nViews, float* scores) noexcept;

#endif
