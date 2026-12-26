// The orbital Hessian of Hartree-Fock determinants: the second derivative of the energy with respect to real
// orbital rotations C' = C exp(kappa), kappa antisymmetric. Only its products with trial vectors are formed (one
// J/K build for a block of vectors), never the matrix itself.
//
// 29.0: moved unchanged out of scf_stability.cpp (28.0), because the quadratically convergent SCF (scf_qc.cpp) needs
// the same products. They are exact for every set of orthonormal orbitals, also away from an SCF solution.
#pragma once

#include <array>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "psilab/linalg.h"
#include "psilab/rhf.h"

namespace psilab {

using TrialVectors = std::vector<std::vector<double>>;

// One spin block of the orbital rotations: occupied and virtual orbitals, MO Fock blocks. A trial
// vector of the block is a vir x occ matrix stored row by row, x[a * no + i].
struct OrbitalSpace {
    Matrix Co, Cv, Foo, Fvv;
    Matrix F;  // the whole MO Fock matrix (ROHF -> ROHF)
    std::size_t no = 0, nv = 0;
};
OrbitalSpace orbital_space(const Matrix& C, std::size_t nocc, const Matrix& F_ao, int threads);

struct OrbitalRotations {
    // A rotation parameter of a kind is a combination of alpha (spin 0) and beta (spin 1) vir-occ elements.
    struct Entry {
        int spin = 0;
        std::size_t index = 0;
        double sign = 1.0;
    };
    std::string name;
    bool internal = true;
    // RHF kinds: the beta trial density is restricted_sign times the alpha one (+1 singlet, -1
    // triplet), so that only the alpha density is built.
    int restricted_sign = 0;
    bool rotate_beta = true;  // following: also rotate the beta orbitals (RHF -> UHF: alpha only, as PySCF)
    std::vector<std::vector<Entry>> params;
    // ROHF -> ROHF: one rotation kappa of the one set of orbitals for both spins. Parameter p is the
    // element pairs[p] = (row, column) of kappa (row > column). The Hessian contains the Fock
    // commutators [F_s, kappa] of the whole kappa (its closed-open part is an occupied-occupied
    // rotation for alpha, its open-virtual part a virtual-virtual one for beta, and both couple to
    // the nonzero alpha and beta gradients) and the transport term (kappa g - g kappa)/2 of the
    // ROHF gradient g (zero at convergence), as in PySCF 2.15 (newton_ah.gen_g_hop_rohf).
    bool shared = false;
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    Matrix gradient;  // antisymmetric ROHF gradient matrix g
};

// The kinds: sign = 1: RHF -> RHF (one spatial rotation for both spins), -1: RHF -> UHF (opposite rotations);
// UHF -> UHF (independent alpha and beta rotations); ROHF -> ROHF (closed-virtual, open-virtual and closed-open
// rotations of the one set of orbitals; `a` has the closed and open orbitals occupied, `b` the closed ones).
OrbitalRotations rhf_rotations(const OrbitalSpace& a, int sign);
OrbitalRotations uhf_rotations(const OrbitalSpace& a, const OrbitalSpace& b);
OrbitalRotations rohf_rotations(const OrbitalSpace& a, const OrbitalSpace& b);

// The Hessian-vector products of the two-spin (UHF) form,
//   y_s = 2 [F_vv x_s - x_s F_oo + C_v' (J(D_a) + J(D_b) - K(D_s)) C_o],  D_s = C_v x_s C_o' + transpose,
// for a block of trial vectors at once (one pass over the integrals).
class OrbitalHessian {
public:
    OrbitalHessian(const FockBuilder& fock, const OrbitalSpace& a, const OrbitalSpace& b, int threads)
        : fock_(fock), sp_{&a, &b}, threads_(threads) {}

    // Products for several kinds at once: one integral pass (build_jk) for all their trial vectors.
    std::vector<TrialVectors> apply_many(const std::vector<const OrbitalRotations*>& kinds, const std::vector<TrialVectors>& X);
    TrialVectors apply(const OrbitalRotations& kind, const TrialVectors& X) { return apply_many({&kind}, {X})[0]; }
    // The diagonal without the two-electron part: 2 (F_aa - F_ii), summed over the entries of each parameter.
    std::vector<double> diagonal(const OrbitalRotations& kind) const;
    int products() const { return products_; }

private:
    std::vector<std::array<Matrix, 2>> densities(const OrbitalRotations& kind, const TrialVectors& X, std::vector<Matrix>& D) const;
    TrialVectors finish(const OrbitalRotations& kind, const TrialVectors& X, const std::vector<std::array<Matrix, 2>>& x,
                        const std::vector<Matrix>& J, const std::vector<Matrix>& K, std::size_t first) const;

    const FockBuilder& fock_;
    std::array<const OrbitalSpace*, 2> sp_;
    int threads_ = 1;
    int products_ = 0;
};

// op(A) op(B) through the blocked GEMM.
Matrix mul(const Matrix& a, bool ta, const Matrix& b, bool tb, int threads);
// `count` columns of C from `first` on.
Matrix columns(const Matrix& C, std::size_t first, std::size_t count);
// The antisymmetric rotation of a trial vector of rohf_rotations.
Matrix shared_kappa(const OrbitalRotations& kind, const std::vector<double>& x, std::size_t nmo);
// exp(K) of an antisymmetric matrix: with K'K = V diag(t^2) V', exp(K) = V cos(t) V' + V (sin t / t) V' K.
Matrix exp_antisymmetric(const Matrix& K);

}  // namespace psilab
