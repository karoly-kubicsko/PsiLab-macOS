// ΨLab 29.0: Full-CI in a basis of configuration state functions (CSFs), separately for every irreducible representation of
// the largest Abelian point group.
//
// The CI vector holds the coefficients of the CSFs of one representation. A CSF is an orbital configuration (doubly occupied
// and singly occupied orbitals) with a spin function of the open shells, built by genealogical coupling
// (T. Helgaker, P. Jorgensen, J. Olsen, Molecular Electronic-Structure Theory, Wiley 2000, section 2.6): one small matrix for
// every number of open shells, the same for all configurations.
//
// sigma = H c (the route of J. Olsen, J. Chem. Phys. 141, 034112 (2014) and B. S. Fales, T. J. Martinez, J. Chem. Phys. 152,
// 164111 (2020)): the vector is expanded in determinants of M_S = S, multiplied by H there, and transformed back. The product is
// that of ci.cpp (one-spin string Hamiltonians and the (N-1)-electron resolution of the identity), but strings and orbital
// pairs are sorted by representation. In a group of h operations the matrix products of one representation then cost about
// 1/h^2 of those of the whole determinant space.
//
// The determinant code (ci.h) remains as an independent check (fci_algorithm = determinants).
#pragma once

#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "psilab/ci.h"
#include "psilab/mo_integrals.h"
#include "psilab/so_methods.h"

namespace psilab {

// ---- counts (additions only, so that huge spaces give large numbers, not errors)

// Strings of `electrons` electrons in orbitals of the given numbers per representation, for every representation.
std::vector<double> strings_per_irrep(const std::vector<int>& orbitals, int electrons);
struct CSFCounts {
    std::vector<double> determinants, csfs;  // of every representation, M_S = S = (n_alpha - n_beta) / 2
    double all_determinants = 0.0, all_csfs = 0.0;
};
CSFCounts csf_counts(const std::vector<int>& orbitals, int n_alpha, int n_beta);

// Size, memory and time as estimate_fci(), per representation: the limit kMaxFCIDeterminants counts the determinants of one
// representation. `orbitals`: numbers per representation. `names`: for the text of a refusal. `irrep`: a chosen one, or -1.
FCISize estimate_csf(const std::vector<int>& orbitals, const std::vector<std::string>& names, int n_basis, int n_alpha,
                     int n_beta, int threads, double memory_limit_mb, double eri_pass_seconds, int irrep = -1);

// "Full-CI: no configuration state function of this spin ... in the representation B1g ...": for a chosen representation
std::string no_state_text(const std::string& irrep, int n_alpha, int n_beta);
// The minors of the occupied SCF orbitals: det U(I, :) for the rows of the occupied orbitals of every string I; <SCF|Full-CI> is
// the sum of C(I, J) times the minors of both spins.
std::vector<double> string_minors(const StringSpace& strings, const Matrix& occupied, int threads);

// ---- spin functions

// The spin functions of `open` electrons with S = M_S = twice_s / 2 by genealogical coupling: rows are the choices of the alpha
// electrons (`patterns`, bit k: open shell k has alpha spin), columns the functions, which are orthonormal.
struct SpinFunctions {
    int open = 0, twice_s = 0;
    std::vector<std::uint32_t> patterns;
    std::size_t functions = 0;
    std::vector<double> T;         // patterns x functions
    std::vector<double> exchange;  // functions x open (open - 1) / 2: <t| P_kl |t>, P_kl exchanges the spins k > l
};
SpinFunctions spin_functions(int open, int twice_s);

// ---- strings and CSFs

// Occupation strings sorted by representation, with creation operators: shared by all representations of the CI vector.
class SymmetricStrings;
std::shared_ptr<const SymmetricStrings> symmetric_strings(const std::vector<int>& orbital_irreps, int order, int n_alpha, int n_beta);

// The CSFs of one representation: configurations and their determinants.
class CSFBasis {
public:
    CSFBasis(std::shared_ptr<const SymmetricStrings> strings, int irrep, int threads);
    ~CSFBasis();
    CSFBasis(CSFBasis&&) noexcept;
    std::size_t size() const;          // number of CSFs
    std::size_t determinants() const;  // of this representation
    int irrep() const;
    const SymmetricStrings& strings() const;
    // d = sum_i c_i |CSF i>, and c_i = <CSF i|d>
    void to_determinants(const std::vector<double>& c, std::vector<double>& d) const;
    void from_determinants(const std::vector<double>& d, std::vector<double>& c) const;
    // <CSF i| H |CSF i> (electronic)
    std::vector<double> diagonal(const MOIntegrals& mo) const;
    // occupation numbers of the orbitals, sum_i c_i^2 n_p(i)
    std::vector<double> occupations(const std::vector<double>& c) const;
    // the determinant vector of this representation in the order of the determinant code (ci.h): C(I_alpha, I_beta)
    std::vector<double> full_vector(const std::vector<double>& d) const;
    struct Data;
    const Data& data() const { return *data_; }

private:
    std::unique_ptr<Data> data_;
};

// An operator (one- and two-electron integrals of one representation, the Hamiltonian: 0) in the space of determinants:
// out (of representation in ^ operator) = O in.
class SymmetricOperator {
public:
    // `parity`: labels of the orbitals (orbital_parities); integrals that connect different labels are left out.
    SymmetricOperator(std::shared_ptr<const SymmetricStrings> strings, const MOIntegrals& mo, int irrep, bool singlet, int threads,
                      double memory_limit_bytes, const std::vector<std::uint64_t>& parity = {});
    ~SymmetricOperator();
    // `singlet` vectors (n_alpha = n_beta, C = C^T) need half the work.
    void apply(int irrep, const std::vector<double>& in, std::vector<double>& out) const;
    bool dense() const;  // integrals stored in blocks for matrix products

private:
    struct Data;
    std::unique_ptr<Data> data_;
};

// ---- Full-CI

// The representations of the orbitals (orbital p: irrep[p] < order) and, for a molecule that is symmetric only approximately,
// those of the group that holds exactly.
struct CSFSymmetry {
    std::vector<int> irrep;
    std::vector<std::string> names = {"A"};
    std::vector<int> exact;                  // representation of the exact group for every one of `names` (empty: the group is exact)
    std::vector<std::string> exact_names;
    int reference = 0;                       // representation of the SCF determinant (preferred if degenerate), -1: none
    int chosen = -1;                         // the representation asked for, -1: the lowest state of all
    bool all_integrals = false;              // derivatives follow: an approximate group is not enough
};

// A CI vector: the CSF coefficients of one representation.
struct CSFState {
    std::shared_ptr<const SymmetricStrings> strings;
    std::vector<std::string> names;          // of the representations of `strings`
    int irrep = 0;
    std::vector<double> c;                   // normalised
    double electronic_energy = 0.0;
    bool chosen = false;                     // a representation asked for: the state need not be the lowest
};

struct CSFResult {
    FCIResultGeneral fci;  // with everything that ci.h reports
    CSFState state;
};

// `occupied`: the occupied alpha and beta SCF orbitals in the orbitals of `mo` (columns), for the weight of the SCF determinant.
CSFResult run_fci_csf(const MOIntegrals& mo, const CSFSymmetry& symmetry, int n_alpha, int n_beta, double nuclear_repulsion,
                      double scf_energy, const Matrix* occupied, const FCIOptions& options, const FCIProgress& progress = FCIProgress());

// ---- densities and responses

// A vector with parts in several representations (the response to a perturbation).
struct CSFVector {
    std::vector<std::pair<int, std::vector<double>>> parts;  // representation, CSF coefficients
};
CSFVector csf_vector(const CSFState& state);
// alpha and beta one-particle densities of 1/2 (<x|O|y> + <y|O|x>)
void csf_one_particle_densities(const CSFState& state, const CSFVector& x, const CSFVector& y, int threads, Matrix D[2]);

// As fci_densities() (closed shells) and fci_spin_densities() of ci.h, of 1/2 (<x|O|y> + <y|O|x>).
CorrelatedDensity csf_densities(const CSFState& state, const CSFVector& x, const CSFVector& y, int threads);
SODensities csf_spin_densities(const CSFState& state, const CSFVector& x, const CSFVector& y, int threads);

struct CSFResponse {
    std::vector<CSFVector> vectors;          // c^x
    std::vector<double> energy_derivatives;  // E^(x) (electronic)
    bool converged = true;
    bool degenerate = false;                 // a partner of the same energy is coupled: no second derivatives exist
    int iterations = 0;
    double residual = 0.0;
};
// (H - E) c^x = -(H^(x) - E^(x)) c, each representation of the perturbation by itself: conjugate gradients for the lowest
// state, MINRES (C. C. Paige, M. A. Saunders, SIAM J. Numer. Anal. 12, 617 (1975)) for a chosen one.
CSFResponse csf_responses(const MOIntegrals& mo, const CSFState& state, std::size_t count,
                          const std::function<MOIntegrals(std::size_t)>& perturbation, int threads, double memory_limit_mb,
                          double tolerance, int max_iter);

// What gradients and Hessians need of a Full-CI vector c, in the orbitals of its integrals: from this code (csf_derivatives) or
// from the determinant code (determinant_derivatives; both refer to their arguments).
struct FCIDerivatives {
    struct Solution {
        bool converged = true, degenerate = false, higher = false;  // higher: FCIResponse::higher
        int iterations = 0;
        double residual = 0.0;
    };
    // solves (H - E) c^k = -(H^(k) - E^(k)) c for k = 0 ... count - 1
    std::function<Solution(std::size_t count, const std::function<MOIntegrals(std::size_t)>& perturbation, double tolerance,
                           int max_iter)> solve;
    // closed shells: the densities of c, and their responses D(c, c^k) + D(c^k, c)
    std::function<CorrelatedDensity()> density;
    std::function<CorrelatedDensity(std::size_t k)> density_response;
    // for every spin: the densities of c, and D(c, c^k) (symmetrised)
    std::function<SODensities()> spin_density;
    std::function<SODensities(std::size_t k)> spin_density_response;
};
FCIDerivatives csf_derivatives(const MOIntegrals& mo, const CSFState& state, int threads, double memory_limit_mb);
FCIDerivatives determinant_derivatives(const MOIntegrals& mo, int n_alpha, int n_beta, const std::vector<double>& c,
                                       double electronic_energy, int threads, double memory_limit_mb);
// The same in other orbitals phi'_q = sum_p phi_p U(p, q) (closed shells): perturbations are given and densities returned there.
FCIDerivatives in_other_orbitals(FCIDerivatives derivatives, const Matrix& U, int threads);

// Memory (bytes) of the densities, and of the analytic Hessian's CI part with `perturbations` perturbations.
double csf_density_bytes(const std::vector<int>& orbitals, int n_alpha, int n_beta, bool spin_resolved);
double csf_response_bytes(const std::vector<int>& orbitals, int n_alpha, int n_beta, int perturbations);

}  // namespace psilab
