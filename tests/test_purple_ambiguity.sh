#!/usr/bin/env bash
# Check the per-region BAF ambiguity threshold of the PURPLE purity grid (purple/PurpleFitting.h).
# Links tests/purple_ambiguity_test.cpp against the object files of a configured build.
# Usage: tests/test_purple_ambiguity.sh   (after `make`)
set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
build="$(mktemp -d)"
trap 'rm -rf "$build"' EXIT

objs=()
for o in Haplotag.o ParsingBam.o Util.o HaplotagProcess.o PhasingProcess.o Phasing.o PhasingGraph.o \
         MethylXgbModel.o MethylXgbFeatureExtraction.o ModCall.o ModCallParsingBam.o ModCallProcess.o; do
    [ -f "$root/$o" ] || { echo "FAIL: $o not found; run make first"; exit 1; }
    objs+=("$root/$o")
done
# the AMBER/COBALT/PURPLE/common objects PhasingProcess.o links against ($(AMBER_OBJ) in the Makefile,
# which also lists the COBALT, PURPLE and common objects)
for o in $(cd "$root" && make -s --no-print-directory -f Makefile -f - print-acp-objs <<'MK'
print-acp-objs: ; @echo $(AMBER_OBJ)
MK
); do
    [ -f "$root/$o" ] || { echo "FAIL: $o not found; run make first"; exit 1; }
    objs+=("$root/$o")
done
# the libraries the longphase-to link uses (HTSLIB_LIB from config.mk, JEMLIB from the Makefile)
libs="$(cd "$root" && make -s --no-print-directory -f Makefile -f - print-link-libs <<'MK'
print-link-libs: ; @echo $(HTSLIB_LIB) $(JEMLIB)
MK
)"

cd "$root"
"${CXX:-g++}" -std=c++11 -Wall -fopenmp -I. -Ihtslib -o "$build/purple_ambiguity_test" \
    tests/purple_ambiguity_test.cpp "${objs[@]}" $libs
"$build/purple_ambiguity_test"
