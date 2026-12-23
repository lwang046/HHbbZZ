#!/bin/bash
# Runs inside the cmssw/el9 container. Follows README steps 1-5 twice, once for the
# base-branch code and once for the PR code, each in its own CMSSW area.
# Mounts: /src/{base,pr} = code, /inputs = test files, /out = skim outputs.
set -eo pipefail

: "${CMSSW_RELEASE:?}" "${SCRAM_ARCH:?}"
export SCRAM_ARCH
source /cvmfs/cms.cern.ch/cmsset_default.sh

PKG=PhysicsTools/NanoAODTools/python/postprocessing/analysis/nanoAOD_skim
WORK=/tmp/work
mkdir -p "$WORK"

# Step 2 dependencies, cloned once so both areas use identical versions.
git clone -q https://github.com/cms-nanoAOD/nanoAOD-tools.git "$WORK/deps/NanoAODTools"
git clone -q https://github.com/cms-cat/nanoAOD-tools-modules.git "$WORK/deps/NATModules"

# Keep MELA v2.4.2 and backport only its COLLIER bootstrap from upstream PR #83.
# HepForge can return an HTML response with HTTP 200 for the tarball URL.
MELA_SOURCE="$WORK/deps/JHUGenMELA"
COLLIER_ARCHIVE="MELA/COLLIER/collier-1.2.0.tar.gz"
git clone -q https://github.com/JHUGen/JHUGenMELA.git "$MELA_SOURCE"
git -C "$MELA_SOURCE" checkout -q --detach v2.4.2
git -C "$MELA_SOURCE" checkout 632df75ab1dea14809e6e060886d23738e44bd54 -- \
  MELA/COLLIER/setup.sh "$COLLIER_ARCHIVE"
# COLLIER 1.2.0 source checksum from the Spack COLLIER package.
(
  cd "$MELA_SOURCE"
  printf '%s  %s\n' e5b2def953d7f9f4f2cacd4616aa65c77e2b9adf7eed2ca3531b993e529fbafd \
    "$COLLIER_ARCHIVE" | sha256sum --check
)

# NATModules includes Boost headers without declaring boost in its BuildFile, and
# MuonScaRe.cc uses cout without <iostream>; lxplus hides both with system headers,
# the container does not.
grep -q '<use name="boost"/>' "$WORK/deps/NATModules/BuildFile.xml" ||
  sed -i '1i <use name="boost"/>' "$WORK/deps/NATModules/BuildFile.xml"
grep -q '^#include <iostream>' "$WORK/deps/NATModules/src/MuonScaRe.cc" ||
  sed -i '0,/^#include/s//#include <iostream>\n#include/' "$WORK/deps/NATModules/src/MuonScaRe.cc"
# haddnano.py calls "python", which EL9 lacks; post_proc.py needs it for skimmed_nano.root.
sed -i '1s|.*|#!/usr/bin/env python3|' "$WORK/deps/NanoAODTools/scripts/haddnano.py"

mapfile -t inputs < <(find /inputs -name '*.root' | sort)
[ "${#inputs[@]}" -gt 0 ] || { echo "no .root files under /inputs"; exit 1; }

for side in base pr; do
  # Step 1: CMSSW release
  cd "$WORK"
  scram project -n "$side" CMSSW "$CMSSW_RELEASE"
  cd "$WORK/$side/src"
  eval "$(scram runtime -sh)"

  # Step 2: nanoAOD-tools and NAT modules
  mkdir -p PhysicsTools
  cp -r "$WORK/deps/NanoAODTools" PhysicsTools/NanoAODTools
  cp -r "$WORK/deps/NATModules" PhysicsTools/NATModules

  # Step 3: this repository (base or PR version), then build
  mkdir -p "$PKG"
  cp -r "/src/$side/." "$PKG/"
  if [ -d "$PKG/MLP" ]; then
    ln -sfn NanoAODTools/python/postprocessing/analysis/nanoAOD_skim/MLP PhysicsTools/MLPInference
  fi
  scram b -j "$(nproc)"
  eval "$(scram runtime -sh)"

  # Step 4: MELA package
  cd "$CMSSW_BASE/src/$PKG"
  cp -r "$MELA_SOURCE" JHUGenMELA
  (cd JHUGenMELA && ./setup.sh)

  # Step 5: run the skim on each test input, with the MELA environment if the code provides it
  mkdir -p "/out/$side"
  if [ -f setup_mela_env.sh ]; then
    source setup_mela_env.sh
  fi
  for f in "${inputs[@]}"; do
    python3 post_proc.py -i "$f" $SKIM_ARGS
    mv skimmed_nano.root "/out/$side/$(basename "$f")"
    rm -f ./*_Skim.root
  done

  # Check the optional MLP path separately so the base/PR comparison stays unchanged.
  if [ "$side" = pr ]; then
    python3 -B -m unittest discover -s tests -p 'test_mlp*.py'
    signal=/inputs/GluGlutoHHto2B2Zto4L_Summer22EE_NanoAODv12.root
    python3 post_proc.py -i "$signal" -n 0 --mode 4l2j --mlp
    mv skimmed_nano.root /out/mlp.root
    rm -f ./*_Skim.root
  fi
done
