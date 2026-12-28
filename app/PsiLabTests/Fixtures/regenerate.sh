#!/usr/bin/env bash
# 28.0 (review of 27.0, R-14, WP6): regenerates the JSON fixtures of the Swift unit tests
# (app/PsiLabTests) with the backend's command-line programs:
#   - build/psilab-json --input <file> --json   electronic-structure results, errors and estimates
#                                              (the JSON of psilab_run_job, which the app decodes);
#   - build/psilab <nuclear input> <out>       a nuclear-motion run; its archive (the JSON between
#                                              @@PSILAB-ARCHIVE-BEGIN and -END) is the fixture;
#   - a small helper linked against build/libpsilab_core.a, written and compiled below, for the H2+
#     results of psilab_h2plus, the internal-error fallback of psilab_run_job (R-25) and the error
#     JSON of psilab_nuclear_run_job (OI-13), which no command-line program prints.
#
# Run from anywhere:   bash app/PsiLabTests/Fixtures/regenerate.sh [--out DIR]
# It configures and builds the backend in build/ (Release) when the programs are missing, and
# rewrites every *.json file of this folder, or writes them to DIR (28.0, OI-14: the CI check
# writes to a temporary folder and compares with compare_fixtures.py). The inputs are the heredocs below; the basis-set
# directory is given relative to the repository root ("basis"), so that no local path ends up in
# the fixtures. Timings ("seconds") differ from run to run; the tests do not read them.
set -euo pipefail

FIXTURES="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$FIXTURES/../../.." && pwd)"
if [[ $# -eq 2 && "$1" == "--out" ]]; then
  mkdir -p "$2"
  FIXTURES="$(cd "$2" && pwd)"
elif [[ $# -ne 0 ]]; then
  echo "usage: $0 [--out DIR]" >&2
  exit 2
fi
cd "$ROOT"

# PSILAB_BUILD_DIR: the build folder of the programs (default build; e.g. a clang build, to see what
# a different compiler changes in the fixtures)
B="${PSILAB_BUILD_DIR:-build}"
if [[ ! -x $B/psilab-json || ! -x $B/psilab || ! -f $B/libpsilab_core.a ]]; then
  cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release
  cmake --build "$B" --parallel --target psilab_json_cli psilab
fi

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

# psilab_json NAME: runs $WORK/NAME.in.json and writes NAME.json (an error exits with status 1,
# which is expected for the error fixtures; the JSON is written either way).
psilab_json() {
  local name="$1"
  set +e
  "$B/psilab-json" --input "$WORK/$name.in.json" --json > "$FIXTURES/$name.json"
  local status=$?
  set -e
  if [[ $status -gt 1 ]]; then
    echo "psilab-json failed for $name (exit status $status)" >&2
    exit 1
  fi
  echo "$name.json (exit status $status)"
}

# 1. HeH+ in STO-3G, the Szabo–Ostlund calculation (Appendix B of Szabo & Ostlund)
cat > "$WORK/heh-szabo-ostlund-sto3g.in.json" <<'EOF'
{"molecule":"HeH+","basis":"STO-3G","R":1.4632,"zeta1":2.0925,"zeta2":1.24,"nGaussians":3,"printLevel":2}
EOF
psilab_json heh-szabo-ostlund-sto3g

# 2. H2O RHF/cc-pVDZ single point at the default geometry (the CI anchor -76.02679 E_h)
cat > "$WORK/h2o-rhf-ccpvdz.in.json" <<'EOF'
{"molecule":"H2O","R":1.8088,"angle":104.52,"basis":"cc-pVDZ","method":"HF","basisDirectory":"basis",
 "job":"energy","printLevel":2,"threads":1}
EOF
psilab_json h2o-rhf-ccpvdz

# 3. H2O HF/STO-3G opt+freq, then an MP2/cc-pVDZ single point
cat > "$WORK/h2o-optfreqsp-mp2-ccpvdz-hf-sto3g.in.json" <<'EOF'
{"molecule":"H2O","R":1.8088,"angle":104.52,"basis":"STO-3G","method":"HF","basisDirectory":"basis",
 "job":"opt+freq+sp","spMethod":"MP2","spBasis":"cc-pVDZ","printLevel":2,"threads":1}
EOF
psilab_json h2o-optfreqsp-mp2-ccpvdz-hf-sto3g

# 4. O2 (triplet, a molecule of the menu) UMP2/STO-3G on a UHF reference
cat > "$WORK/o2-ump2-sto3g.in.json" <<'EOF'
{"molecule":"O2","R":0,"basis":"STO-3G","method":"MP2","reference":"UHF","basisDirectory":"basis",
 "job":"energy","printLevel":2,"threads":1}
EOF
psilab_json o2-ump2-sto3g

# 4a. 29.0: the string-based methods: H2O MP6/STO-3G and NH2 (doublet, UHF) CCSDTQ56/STO-3G, a molecule with
#     five-fold, but no six-fold excitations
cat > "$WORK/h2o-mp6-sto3g.in.json" <<'EOF'
{"molecule":"H2O","basis":"STO-3G","method":"MP6","basisDirectory":"basis","job":"energy","printLevel":2,"threads":1}
EOF
psilab_json h2o-mp6-sto3g
cat > "$WORK/nh2-uccsdtq56-sto3g.in.json" <<'EOF'
{"molecule":"custom","atoms":[{"symbol":"N","x":0,"y":0,"z":0},{"symbol":"H","x":0.95,"y":0,"z":0.62},
 {"symbol":"H","x":-0.95,"y":0,"z":0.62}],"charge":0,"multiplicity":2,"basis":"STO-3G","method":"CCSDTQ56",
 "reference":"UHF","basisDirectory":"basis","job":"energy","printLevel":2,"threads":1}
EOF
psilab_json nh2-uccsdtq56-sto3g

# 4c. 29.0: an MP2 energy with a memory limit of 100 MB
cat > "$WORK/h2o-mp2-ccpvtz-100mb.in.json" <<'EOF'
{"molecule":"H2O","basis":"cc-pVTZ","method":"MP2","basisDirectory":"basis","job":"energy","printLevel":2,"threads":1,
 "fciMemoryMB":100}
EOF
psilab_json h2o-mp2-ccpvtz-100mb

#     29.0: DIIS with the switch to the quadratically convergent SCF, and EDIIS for a stretched molecule. The switch is forced after 4 iterations (scfMaxIter): the
#     iterations of a DIIS that does not converge depend on the last bits of the arithmetic
cat > "$WORK/h2o-rhf-switch-ccpvdz.in.json" <<'EOF'
{"molecule":"H2O","R":1.8088,"angle":104.52,"basis":"cc-pVDZ","method":"HF","scfAlgorithm":"diis","scfMaxIter":4,"basisDirectory":"basis",
 "job":"energy","printLevel":2,"threads":1}
EOF
psilab_json h2o-rhf-switch-ccpvdz
cat > "$WORK/co-rhf-ediis-sto3g.in.json" <<'EOF'
{"molecule":"custom","atoms":[{"symbol":"C","x":0,"y":0,"z":0},{"symbol":"O","x":0,"y":0,"z":2.26}],"charge":0,
 "multiplicity":1,"basis":"STO-3G","method":"HF","scfAlgorithm":"ediis","scfFallback":"none","basisDirectory":"basis",
 "job":"energy","printLevel":2,"threads":1}
EOF
psilab_json co-rhf-ediis-sto3g

#     29.0: Full-CI in configuration state functions: NH2 (doublet, UHF natural orbitals), the lowest state of all representations
cat > "$WORK/nh2-fci-uhf-sto3g.in.json" <<'EOF'
{"molecule":"custom","atoms":[{"symbol":"N","x":0,"y":0,"z":0},{"symbol":"H","x":0.95,"y":0,"z":0.62},
 {"symbol":"H","x":-0.95,"y":0,"z":0.62}],"charge":0,"multiplicity":2,"basis":"STO-3G","method":"FCI",
 "reference":"UHF","basisDirectory":"basis","job":"energy","printLevel":2,"threads":1}
EOF
psilab_json nh2-fci-uhf-sto3g

# 4b. 28.0 (OI-01): O2 ROHF/STO-3G, the canonical ROHF orbitals (occupations 2/1/0 and the note)
cat > "$WORK/o2-rohf-sto3g.in.json" <<'EOF'
{"molecule":"O2","R":0,"basis":"STO-3G","method":"HF","reference":"ROHF","basisDirectory":"basis",
 "job":"energy","printLevel":2,"threads":1}
EOF
psilab_json o2-rohf-sto3g

# 5. H2O2 HF/STO-3G relaxed scan of the dihedral angle, 60 ... 180 degrees in steps of 30
cat > "$WORK/h2o2-scan-dihedral-hf-sto3g.in.json" <<'EOF'
{"molecule":"H2O2","R":1.8274,"angle":102.32,"ROO":2.7507,"dihedral":113.7,"basis":"STO-3G","method":"HF",
 "basisDirectory":"basis","job":"scan","scan":"D 3 1 2 4 S 4 30.0","scanStart":60.0,"printLevel":2,"threads":1}
EOF
psilab_json h2o2-scan-dihedral-hf-sto3g

# 6. NH3 HF/STO-3G transition state of the inversion (planar, D3h) and its frequencies
cat > "$WORK/nh3-tsfreq-hf-sto3g.in.json" <<'EOF'
{"molecule":"NH3","R":1.9124,"angle":119.0,"basis":"STO-3G","method":"HF","basisDirectory":"basis",
 "job":"ts+freq","tsHessian":"calcfc","eigenTest":true,"printLevel":2,"threads":1}
EOF
psilab_json nh3-tsfreq-hf-sto3g

# 7. HI (a custom molecule) HF/def2-SVP: iodine with the effective core potential ECP28
cat > "$WORK/hi-hf-def2svp-ecp.in.json" <<'EOF'
{"molecule":"custom","R":0,"atoms":[{"symbol":"H","Z":1,"x":0,"y":0,"z":0},{"symbol":"I","Z":53,"x":0,"y":0,"z":1.609}],
 "charge":0,"multiplicity":1,"title":"HI","basis":"def2-SVP","method":"HF","basisDirectory":"basis",
 "job":"energy","printLevel":2,"threads":1}
EOF
psilab_json hi-hf-def2svp-ecp

# 8. The backend's error JSON: RHF for the triplet O2
cat > "$WORK/error-o2-rhf.in.json" <<'EOF'
{"molecule":"O2","R":0,"basis":"STO-3G","method":"HF","reference":"RHF","basisDirectory":"basis",
 "job":"energy","printLevel":2,"threads":1}
EOF
psilab_json error-o2-rhf

# 8b. 28.0 (OI-13): the non-finite-result error of R-25. HeH+ in STO-3G with the Slater exponents
#     1e-300 and 1e300: the SCF orbitals become NaN, and output_to_json returns the error instead
#     of the numbers. The report keeps the text, which glibc writes "-nan" and macOS "nan"; the
#     fixture comes from Linux, as in the CI check (backend.yml).
cat > "$WORK/error-non-finite.in.json" <<'EOF'
{"molecule":"HeH+","basis":"STO-3G","R":1.4632,"zeta1":1e-300,"zeta2":1e300,"nGaussians":3,"printLevel":1}
EOF
psilab_json error-non-finite

# 9. Estimates (estimateOnly) that the app turns into refusals: Full-CI of H2O in aug-cc-pVTZ (too
#    large), RHF for the Li atom (three electrons), H2O as a doublet (ten electrons)
cat > "$WORK/estimate-h2o-fci-augccpvtz.in.json" <<'EOF'
{"molecule":"H2O","R":1.8088,"angle":104.52,"basis":"aug-cc-pVTZ","method":"FCI","basisDirectory":"basis",
 "job":"energy","estimateOnly":true,"printLevel":0,"threads":1}
EOF
psilab_json estimate-h2o-fci-augccpvtz
cat > "$WORK/estimate-li-rhf.in.json" <<'EOF'
{"molecule":"Li","R":0,"basis":"STO-3G","method":"HF","reference":"RHF","basisDirectory":"basis",
 "job":"energy","estimateOnly":true,"printLevel":0,"threads":1}
EOF
psilab_json estimate-li-rhf
cat > "$WORK/estimate-h2o-doublet.in.json" <<'EOF'
{"molecule":"H2O","R":1.8088,"angle":104.52,"multiplicity":2,"basis":"STO-3G","method":"HF","basisDirectory":"basis",
 "job":"energy","estimateOnly":true,"printLevel":0,"threads":1}
EOF
psilab_json estimate-h2o-doublet

# 10. The helper for psilab_h2plus and the internal-error fallback
cat > "$WORK/fixture_tool.cpp" <<'EOF'
#include <cstdio>
#include <cstring>
#include "psilab/calculation.h"
#include "psilab/psilab_api.h"
int main(int argc, char** argv) {
    if (argc >= 2 && !std::strcmp(argv[1], "internal-error")) {
        std::puts(psilab::internal_error_output_json());
        return 0;
    }
    if (argc >= 3 && !std::strcmp(argv[1], "nuclear")) {
        char* r = psilab_nuclear_run_job(argv[2], nullptr);
        if (!r) return 1;
        std::puts(r);
        psilab_free(r);
        return 0;
    }
    if (argc >= 3 && !std::strcmp(argv[1], "h2plus")) {
        char* r = psilab_h2plus(argv[2]);
        if (!r) return 1;
        std::puts(r);
        psilab_free(r);
        return 0;
    }
    std::fprintf(stderr, "usage: %s internal-error | h2plus <json> | nuclear <json>\n", argv[0]);
    return 2;
}
EOF
LIBS="-lpthread"
if [[ "$(uname)" == "Darwin" ]]; then LIBS="$LIBS -framework Accelerate"; else LIBS="$LIBS -ldl"; fi
# shellcheck disable=SC2086
c++ -std=c++17 -O2 -Ibackend/include -Ithird_party "$WORK/fixture_tool.cpp" "$B/libpsilab_core.a" $LIBS -o "$WORK/fixture_tool"

"$WORK/fixture_tool" internal-error > "$FIXTURES/internal-error.json"
echo "internal-error.json"
"$WORK/fixture_tool" h2plus '{"task":"states","R":2.0,"maxN":2}' > "$FIXTURES/h2plus-states-r2.json"
echo "h2plus-states-r2.json"
"$WORK/fixture_tool" h2plus '{"task":"curves","states":[{"m":0,"q":0,"k":0},{"m":0,"q":1,"k":0}],"Rmin":1.0,"Rmax":4.0,"points":13,"minima":true}' \
  > "$FIXTURES/h2plus-curves.json"
echo "h2plus-curves.json"

# 10b. 28.0 (OI-13): the error JSON of psilab_nuclear_run_job, {"error": …, "levels": []}, for an
#      input the backend refuses: a grid that reaches r(O-H) > 3.5 bohr, beyond the range of the
#      CVRQD surface (R-04; Re + Rmax = 2.5 + 1.5 bohr)
"$WORK/fixture_tool" nuclear '{"radialPoints":8,"angularPoints":10,"levels":3,"rCentre":2.5,"rHalfWidth":1.5,"threads":1}' \
  > "$FIXTURES/nuclear-error-grid-range.json"
echo "nuclear-error-grid-range.json"

# 11. Nuclear motion: H2(16)O on the CVRQD surface, Radau coordinates, a small grid; the archive
#     of the output file (what File > Open Output File... of the app decodes)
cat > "$WORK/h2o-nuclear-radau.inp" <<'EOF'
calculation    = nuclear
molecule       = H2(16)O
coordinates    = radau
ns1            = 8
np             = 10
levels         = 5
eigenvectors   = no
eigensolver    = lanczos
linear_solver  = cg
preconditioner = ilu
gaussian_start = yes
threads        = 1
EOF
"$B/psilab" "$WORK/h2o-nuclear-radau.inp" "$WORK/h2o-nuclear-radau.out" > /dev/null
python3 - "$WORK/h2o-nuclear-radau.out" "$FIXTURES/h2o-nuclear-radau.json" <<'PY'
import json, sys
text = open(sys.argv[1], encoding="utf-8").read()
begin = text.rfind("@@PSILAB-ARCHIVE-BEGIN")
assert begin >= 0, "no archive in the nuclear-motion output"
data = ""
for line in text[begin:].splitlines()[1:]:
    if line.startswith("@@PSILAB-ARCHIVE-END"):
        break
    data += line
json.loads(data)   # complete and valid
open(sys.argv[2], "w", encoding="utf-8").write(data + "\n")
PY
echo "h2o-nuclear-radau.json"

echo "Fixtures written to $FIXTURES"
