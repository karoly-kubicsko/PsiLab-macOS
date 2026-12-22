// ΨLab 27.0: the exact solution of the electronic Schrödinger equation of the hydrogen molecule ion
// H₂⁺ (and of any one-electron two-centre system Z_A, Z_B) in prolate spheroidal ("elliptic")
// coordinates, within the Born–Oppenheimer approximation (clamped nuclei), atomic units.
//
//   H = -1/2 Δ - Z_A/r_A - Z_B/r_B (+ Z_A Z_B/R),   nucleus A at z = -R/2, B at z = +R/2,
//   ξ = (r_A + r_B)/R ∈ [1, ∞),   η = (r_A - r_B)/R ∈ [-1, 1],   φ ∈ [0, 2π),
//   x = (R/2) √((ξ²-1)(1-η²)) cos φ,  y = … sin φ,  z = (R/2) ξ η,
//   dV = (R/2)³ (ξ² - η²) dξ dη dφ.
// The equation separates (Wilson 1928; Burrau 1927; Hylleraas 1931; Jaffé 1934; Baber & Hassé 1935;
// Bates, Ledsham & Stewart 1953): ψ = X(ξ) Y(η) Φ_m(φ) with p² = -E R²/2 (E the electronic energy),
//   d/dξ[(ξ²-1) dX/dξ] + [-λ + a ξ - p² ξ² - m²/(ξ²-1)] X = 0,   a = R (Z_A + Z_B),
//   d/dη[(1-η²) dY/dη] + [ λ + b η + p² η² - m²/(1-η²)] Y = 0,   b = R (Z_B - Z_A),
// coupled through the separation constant λ (λ → l(l+1) as R → 0; Scott, Aubert-Frécon and
// Grotendorst, Chem. Phys. 324, 323 (2006) write A = -λ and Q₁ = -b, Q₂ = a).
//
// Method (as Hunter and Pritchard, J. Chem. Phys. 46, 2146 (1967), and Scott et al. 2006): for a
// given p each equation is a Sturm–Liouville eigenvalue problem for λ,
//   η: ν(p) eigenvalues of  -d/dη (1-η²) d/dη + m²/(1-η²) - p²η² - bη     (= λ),
//   ξ: μ(p) eigenvalues of  -d/dξ (ξ²-1) d/dξ + m²/(ξ²-1) + p²ξ² - aξ      (= -λ),
// expanded in normalised associated Legendre functions P̄_l^m(η) (the matrix elements of η and η²
// are exact) and in Hylleraas functions (ξ²-1)^{m/2} e^{-p(ξ-1)} L_n^{(m)}(2p(ξ-1)) (the integrals
// by generalised Gauss–Laguerre quadrature, exact for these polynomial integrands). The state with
// k nodes in ξ and q nodes in η solves  f(p) = μ_k(p) + ν_q(p) = 0;  f grows monotonically with p
// (Hellmann–Feynman: f'(p) = 2p(⟨ξ²⟩ - ⟨η²⟩) > 0, since ξ ≥ 1 ≥ η²), so the root is unique and is
// found by bracketing and Brent's method to machine precision. E = -2p²/R².
//
// States are labelled by (m, q, k): |m| (σ, π, δ, φ), the nodes of Y(η) and of X(ξ). They correlate
// with the united atom (R → 0, nuclear charge Z_A + Z_B) n = k + q + m + 1, l = q + m (e.g. 1sσ_g,
// 2pσ_u, 2pπ_u, 3dσ_g), with g/u = (-1)^l for Z_A = Z_B, and with the separated atoms (R → ∞,
// Z_A = Z_B) n = k + ⌊q/2⌋ + m + 1.
#pragma once

#include <string>
#include <vector>

#include "psilab/orbitals.h"

namespace psilab {
namespace h2plus {

struct StateId {
    int m = 0;  // |m| (0 σ, 1 π, 2 δ, 3 φ)
    int q = 0;  // nodes of Y(η) in (-1, 1)
    int k = 0;  // nodes of X(ξ) in (1, ∞)
    bool operator==(const StateId& o) const { return m == o.m && q == o.q && k == o.k; }
};

constexpr int kMaxM = 4;
constexpr int kMaxNodes = 12;

// Throws std::invalid_argument for a negative or too large m, q, k, a non-positive R or charge.
void check_input(double R, const StateId& s, double ZA, double ZB);

// The φ part: m = 0: 1/√(2π); m ≠ 0: cos mφ/√π, sin mφ/√π, or e^{imφ}/√(2π) (complex: values are
// the modulus with the sign of X Y, as for the hydrogen atom).
enum class Phi { cosine = 0, sine = 1, complex = 2 };

struct Solution {
    StateId id;
    double R = 0, ZA = 1, ZB = 1;
    double p = 0;          // p = R √(-E/2)
    double lambda = 0;     // separation constant λ (→ l(l+1) as R → 0)
    double energy = 0;     // electronic energy E (E_h)
    double total = 0;      // E + Z_A Z_B / R
    double xi2 = 0;        // ⟨ξ²⟩ of X (∫X² dξ = 1)
    double eta2 = 0;       // ⟨η²⟩ of Y (∫Y² dη = 1)
    double norm = 0;       // N: ψ = N X Y Φ, ∫|ψ|² dV = 1  (N² (R/2)³ (⟨ξ²⟩ - ⟨η²⟩) = 1)
    double residual = 0;   // |μ_k + ν_q| at the root
    std::vector<double> xi_coefficients;   // of the normalised Laguerre functions
    std::vector<double> eta_coefficients;  // of P̄_l^m, l = m, m+1, …
};

// The state (m, q, k) at the internuclear distance R (bohr). Basis sizes 0: automatic.
Solution solve(double R, const StateId& s, double ZA = 1.0, double ZB = 1.0, int n_xi = 0, int n_eta = 0);

// X(ξ) (∫X² dξ = 1, X > 0 near ξ = 1) and Y(η) (∫Y² dη = 1, Y > 0 near η = +1, the nucleus B).
double xi_function(const Solution& s, double xi);
double eta_function(const Solution& s, double eta);

// ψ at the Cartesian point (bohr), normalised.
double value(const Solution& s, Phi phi, double x, double y, double z);

// Labels: "1\\mathrm{s}\\upsigma_\\mathrm{g}" style (LaTeX) and plain "1sσg", the united-atom n and l, the term symbol
// ("{}^2\\Sigma_\\mathrm{g}^+"), the separated-atom n (homonuclear) and its energy limit -Z²/(2n²).
struct Labels {
    int united_n = 1, united_l = 0;
    std::string latex;        // e.g. 2\mathrm{p}\upsigma_\mathrm{u}
    std::string plain;        // e.g. 2pσu
    std::string term_latex;   // e.g. {}^2\Sigma_\mathrm{u}^+
    std::string term_plain;   // e.g. ²Σu+
    std::string symmetry;     // D∞h irrep (homonuclear) or C∞v
    bool gerade = true;       // homonuclear only
    int separated_n = 1;      // homonuclear: H(n) + H⁺
    double dissociation = -0.5;  // E_total(R → ∞) (homonuclear: -Z²/(2n²))
};
Labels labels(const StateId& s, double ZA = 1.0, double ZB = 1.0);

// All states with united-atom n ≤ max_n (and m ≤ kMaxM), sorted by energy at R.
std::vector<Solution> lowest_states(double R, int max_n, double ZA = 1.0, double ZB = 1.0, int threads = 0);

// The minimal-basis LCAO-MO energies of H₂⁺: 1s orbitals with exponent ζ
// on both nuclei, E± = (α ± β)/(1 ± S) (total energies, 1/R included).
struct Lcao {
    double S = 0, alpha = 0, beta = 0, bonding = 0, antibonding = 0;
};
Lcao lcao(double R, double zeta = 1.0);

// Potential energy curves E_total(R) of states (threads over R).
std::vector<std::vector<double>> curves(const std::vector<StateId>& states, const std::vector<double>& R,
                                        double ZA = 1.0, double ZB = 1.0, int threads = 0);

// The minimum of E_total(R) of a state near R0 (Brent's method on the exact energies); returns false
// if E_total has no minimum in [r_lo, r_hi].
bool minimum(const StateId& s, double r_lo, double r_hi, double& R_e, double& E_e, double ZA = 1.0, double ZB = 1.0);

struct Surfaces {
    Mesh positive;
    Mesh negative;
    GridSpec grid;
    double half_width = 0;   // the largest half width of the box (bohr)
    double max_density = 0;  // largest |ψ|² on the grid
};

// The surface |ψ|² = density in its parts ψ > 0 and ψ < 0, on a box grid (equal steps) around the
// region where |ψ|² ≥ density, at most max_points points.
Surfaces surfaces(const Solution& s, Phi phi, double density, int max_points = 1000000, int threads = 0);

// ψ on the plane through the axis at the angle where |Φ| is largest (xz for σ and cos, yz for sin
// m = 1): u from -u_max to u_max (nu points, perpendicular to the axis), z from -z_max to z_max (nz).
std::vector<double> plane(const Solution& s, Phi phi, double u_max, double z_max, int nu, int nz, int threads = 0);

// The JSON interface of the C API (psilab_h2plus): tasks "states", "curves", "functions", "plane".
std::string run_json(const std::string& input);

}  // namespace h2plus
}  // namespace psilab
