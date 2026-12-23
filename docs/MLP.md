# MLP inference for Run 3

## Running the skim

Follow the [CMSSW and JHUGenMELA setup](../README.md#manual-code-setup).
In step 3, the relative link exposes the MLP package to SCRAM. The usual
`scram b` builds `libPhysicsToolsMLPInference.so` with the CMSSW PyTorch
dependency. JHUGenMELA is installed separately in step 4.
From the analysis directory, run step 5 on a small input before submitting jobs.

```bash
source setup_mela_env.sh
python3 post_proc.py -i "$NANOAOD_FILE" --mode 4l2j --mlp
```

Use the original dataset path so that the skim can identify the era.
The option works with FSR in both `4l` and `4l2j`. Omit `--mlp` to run the
standard skim. For MC, `--NOsyst` restricts the output to the nominal view.

On the first interactive run, ROOT builds the `BackgroundMela` dictionary
alongside `GenAnalysis` and `H4LTools`. Pass `--mlp` to `condor_setup_lxplus.py`
to check and package the existing libraries. With `--DontCreateTarFile`
the check verifies the existing tarball. Workers load the packaged libraries.

## Output branches

* `MLP_score` is the nominal HH probability. `D_bkg_kin` is the corresponding
  four-lepton kinematic discriminant.
* `MLP_fold` is the test fold (0 to 4). All views of the event use this fold.
* `Sel_MLP_score` and `Sel_D_bkg_kin` follow the order in `SelectionViews`.
  Index 0 is nominal. Apply the selection and require a nonnegative score
  for the view being used. A shifted candidate can pass when the nominal
  candidate fails.
* `Sel_MLP_jet1Mass` and `Sel_MLP_jet2Mass` store the masses in GeV of the two
  jets with the highest b tags before the precision reduction of shifted
  jet masses in NATModules.

The score is evaluated for SR and OS 3P1F/2P2F candidates with
115 < m4l < 135 GeV, at least two good jets, and inputs within the training
ranges. Both the score and discriminant are set to -1 outside this region.
Scoring does not change which events the skim keeps.

The `MLPMetadata` tree has one entry per input file. Check the model version,
manifest SHA-256, and era before merging. The era codes 0 to 4 correspond to
2022 preEE, 2022 postEE, 2023 preBPix, 2023 postBPix, and 2024, respectively.

## Inputs and fold assignment

[BackgroundMela.cc](../src/BackgroundMela.cc) uses the selected dressed leptons
and signed PDG IDs to calculate the normalized JHUGen signal and MCFM
background probabilities. The discriminant is Ps / (Ps + c Pb), where c
comes from the [CJLST spline](../CoupleConstantsForMELA/provenance.json)
for the corresponding final state. [MLPInference.cc](../MLP/src/MLPInference.cc)
ranks the good jets and selects the two highest-scoring jets by RobustParT
in 2022 and 2023 and by UParT in 2024. Each jet variation uses its own
pT and mass. The selection views use nominal PuppiMET.

The [manifest](../data/MLP/manifest.json) lists the 31 inputs followed by
mHH and the era code. Each TorchScript module constructs the 44 training
features, applies the preprocessing and logit corrections for each seed,
and averages the HH probabilities for seeds 42, 137, and 314.
The valid views of one event are evaluated together. Only
[MLPTorch.cc](../MLP/src/MLPTorch.cc) includes LibTorch headers. Both LibTorch
thread counts are set to one.

Use the five models and the alias table from the same training.
[MLPInference.py](../MLPInference.py) assigns the test fold using
`mix(mix((run << 32) | luminosityBlock) ^ event) % 5` with unsigned
64-bit SplitMix64 arithmetic. The alias table contains the exceptions
needed to keep known copies of the same simulated event in one fold.
The smallest event key in each group fixes the fold. The model for test
fold k used (k + 1) % 5 for validation and the other three folds for training.
Apply the same routing to MC, control regions, and data.

## Checks

Run the lightweight unit tests locally without CMSSW:

```bash
python3 -m unittest discover -s tests -p 'test_mlp*.py' -v
```
