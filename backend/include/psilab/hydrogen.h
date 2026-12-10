// ΨLab 25.0: the analytic solution of the Schrödinger equation of the hydrogen atom.
//
// Atomic units (bohr, hartree), the nucleus fixed (infinite mass), Z = 1:
//   H = -1/2 Δ - 1/r,   E_n = -1/(2 n²) E_h,
//   ψ_nlm(r, θ, φ) = R_nl(r) Y_l^m(θ, φ),   n = 1, 2, …;  l = 0 … n-1;  m = -l … l,
//   R_nl(r) = sqrt((2/n)³ (n-l-1)! / (2n (n+l)!)) e^{-ρ/2} ρ^l L_{n-l-1}^{(2l+1)}(ρ),   ρ = 2r/n,
// with the generalised Laguerre polynomials L_k^{(α)} (L_k^{(α)}(0) = C(k+α, k) > 0, as Mathematica's
// LaguerreL), so that R_nl > 0 near the nucleus. The angular functions (no Condon–Shortley phase,
// as in the lecture notes: Θ_l^{|m|}(θ) ∝ P_l^{|m|}(cos θ) = (1-x²)^{|m|/2} d^{|m|}P_l/dx^{|m|} ≥ 0
// for small θ):
//   complex  Y_l^m = N_l^{|m|} P_l^{|m|}(cos θ) e^{imφ},  N_l^{|m|} = sqrt((2l+1)/(4π) (l-|m|)!/(l+|m|)!);
//   real     S_l^m = sqrt(2) N_l^{|m|} P_l^{|m|}(cos θ) cos(mφ) (m > 0),  sin(|m|φ) (m < 0),  Y_l^0 (m = 0),
// i.e. S_l^{+|m|} = (Y_l^{|m|} + Y_l^{-|m|})/√2 and S_l^{-|m|} = (Y_l^{|m|} - Y_l^{-|m|})/(i√2): for l = 1 the
// p_x, p_y and p_z functions, for l = 2 d_xz, d_yz, d_x²-y², d_xy and d_z² (see the lecture notes).
//
// The functions below give real numbers: for the complex functions the modulus with the sign of
// R_nl(r) P_l^{|m|}(cos θ) (the phase e^{imφ} has modulus one), so |ψ|² is the square either way.
#pragma once

#include <vector>

#include "psilab/orbitals.h"

namespace psilab {
namespace hydrogen {

// ΨLab 27.0: the hydrogen-like ions (one electron, nuclear charge Z: He⁺, Li²⁺, …, Ar¹⁷⁺). Every
// function below takes the nuclear charge Z (default 1, the H atom). With H = -1/2 Δ - Z/r the
// solutions follow from those of hydrogen by the scaling r → Zr (exact, fixed nucleus):
//   E_n(Z) = -Z²/(2n²) E_h,   R_nl(Z; r) = Z^{3/2} R_nl(1; Zr),   Y_l^m unchanged,
// so |ψ_Z|² = c is the hydrogen surface |ψ_1|² = c/Z³ shrunk by 1/Z.
constexpr int kMaxZ = 118;

// Throws std::invalid_argument unless 1 ≤ Z ≤ kMaxZ.
void check_nuclear_charge(double Z);

// The largest principal quantum number accepted (the app shows n ≤ 10).
constexpr int kMaxN = 30;

// Throws std::invalid_argument unless 1 ≤ n ≤ kMaxN, 0 ≤ l < n, |m| ≤ l.
void check_quantum_numbers(int n, int l, int m);

// E_n = -Z²/(2n²) E_h
double energy(int n, double Z = 1.0);

// R_nl(r) (bohr^{-3/2}); ∫ R_nl² r² dr = 1.
double radial(int n, int l, double r, double Z = 1.0);

// P_l^m(x) for 0 ≤ m ≤ l without the Condon–Shortley phase.
double legendre(int l, int m, double x);

// The angular function (bohr^0): real == true: S_l^m(θ, φ); false: N_l^{|m|} P_l^{|m|}(cos θ)/… (the
// complex Y_l^m without its phase e^{imφ}). ∫ |.|² sin θ dθ dφ = 1.
double angular(int l, int m, bool real, double theta, double phi);

// ψ at the Cartesian point (x, y, z) (bohr), the nucleus at the origin; real-valued as above.
double value(int n, int l, int m, bool real, double x, double y, double z, double Z = 1.0);

// The radius beyond which |ψ|² < density for every direction (bound |Y|² ≤ (2l+1)/(4π)); 0 if
// |ψ|² never reaches it.
double extent(int n, int l, double density, double Z = 1.0);

struct Surfaces {
    Mesh positive;          // ψ = +sqrt(density) (complex functions: R P ≥ 0, phase e^{imφ})
    Mesh negative;          // ψ = -sqrt(density) (complex functions: phase e^{imφ} + π)
    GridSpec grid;          // the grid of the surfaces (a cube around the nucleus)
    double half_width = 0;  // of the cube (bohr)
    double max_density = 0; // largest |ψ|² on the grid
};

// The surface |ψ|² = density (in two parts by the sign) on a cube grid of at most max_points points
// (spacing equal in x, y and z) reaching a little beyond extent(n, l, density). Empty meshes if
// |ψ|² stays below `density`. threads = 0: all hardware threads.
Surfaces surfaces(int n, int l, int m, bool real, double density, int max_points = 1000000, int threads = 0,
                  double Z = 1.0);

}  // namespace hydrogen
}  // namespace psilab
