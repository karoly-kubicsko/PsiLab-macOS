// ΨLab 29.0: the largest Abelian subgroup of a molecule's point group (D2h, D2, C2v, C2h, C2, Cs, Ci or C1), its
// irreducible representations, and symmetry-adapted orbitals for Full-CI.
//
// All operations are diagonal in one frame of axes x, y, z: they change the signs of some coordinates. A representation is
// a set of functions with the same signs under all of them, and the product of two representations is the bitwise "exclusive or" of
// their numbers.
//
// Axes and names follow Mulliken, J. Chem. Phys. 23, 1997 (1955): planar C2v: x perpendicular to the plane; D2h: x
// perpendicular to the plane of a planar molecule, z through the most atoms, then through the most bonds. Where these rules
// leave a tie, the heavier atoms and then the larger extension decide, and for equivalent axes the input axes. The species of
// normal modes (symmetry.cpp) use the same rules.
#pragma once

#include <array>
#include <string>
#include <vector>

#include "psilab/basis.h"
#include "psilab/linalg.h"
#include "psilab/molecule.h"
#include "psilab/rhf.h"

namespace psilab {

using Axis3 = std::array<double, 3>;

struct AbelianOperation {
    std::string name;                               // "E", "C2(z)", "i", "sigma(xz)", ...
    int flips = 0;                                  // bit 0, 1, 2: the operation changes the sign of x, y, z
    std::array<std::array<double, 3>, 3> R{};       // in the input axes, about the centre of mass
    std::vector<int> permutation;                   // atom a is moved onto atom permutation[a]
    double deviation = 0.0;                         // largest distance (bohr) between an image and its atom
};

struct AbelianGroup {
    std::string name = "C1";
    std::string point_group = "C1";                 // of the molecule: "D*h" (linear), "Td", "K_h" (an atom), ...
    std::array<Axis3, 3> axes{{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
    Axis3 centre{};                                 // centre of mass (bohr)
    std::vector<AbelianOperation> operations;       // the first is E
    std::vector<std::string> irreps;                // names; the product of i and j is i ^ j
    std::vector<int> parity;                        // of a function x^a y^b z^c in the representation: a + 2 b + 4 c
    bool linear = false, atom = false;

    int order() const { return static_cast<int>(irreps.size()); }
    double character(int irrep, std::size_t operation) const;
    double deviation() const;                       // the largest of the operations
    // number of the representation (-1: no such name); any case, A" and A'' for A''
    int index(const std::string& irrep) const;
    // for the reader: "Sigma_g^- or Delta_g" for B1g of a linear molecule in D2h, "" otherwise
    std::string linear_species(int irrep) const;
    // "x = (1, 0, 0), y = ..., z = ..." in the input axes
    std::string describe_axes() const;
};

// The largest Abelian group whose operations move no atom by more than `tolerance` (bohr) from another atom of the same
// element. `field`: an electric field (atomic units); operations that change it are left out. Atoms get D2h, T_d gets D2.
constexpr double kApproximateSymmetry = 1.0e-3;  // bohr
constexpr double kExactSymmetry = 1.0e-8;
AbelianGroup abelian_group(const Molecule& mol, double tolerance = kApproximateSymmetry, const Axis3* field = nullptr);

// The subgroup of the operations of `group` that hold within `tolerance` at the geometry of `mol` (with `field`). The axes of a
// smaller group follow Mulliken's rules for it, as those of abelian_group(); those of the whole group stay.
AbelianGroup subgroup(const AbelianGroup& group, const Molecule& mol, double tolerance, const Axis3* field = nullptr);
// The subgroup of the listed operations (indices; E may be missing) at the same geometry.
AbelianGroup subgroup(const AbelianGroup& group, const Molecule& mol, const std::vector<std::size_t>& operations);
// For every representation of `group` that of its subgroup `sub` (from subgroup()) to which it belongs.
std::vector<int> restriction(const AbelianGroup& group, const AbelianGroup& sub);

// The operations of `parent` at another geometry of the same molecule (a step of an optimisation), whose axes may have turned
// a little. An empty name if they do not hold within `tolerance`.
AbelianGroup same_group(const AbelianGroup& parent, const Molecule& mol, double tolerance);

// Linear molecules and atoms: the axes that the geometry leaves free are turned so that the reflections change the density of
// the SCF as little as possible (an electron in one of two pi orbitals then belongs to one representation). Other molecules,
// densities that are symmetric already and groups lowered by a field are returned unchanged.
AbelianGroup aligned_with_density(const AbelianGroup& group, const Molecule& mol, const BasisSet& basis, const RHFResult& scf);

// The molecule with exact symmetry: every atom at the average of its images. `shift`: the largest displacement (bohr).
Molecule symmetrised(const Molecule& mol, const AbelianGroup& group, double* shift = nullptr);
// The totally symmetric part of a gradient (3 numbers per atom).
void symmetrise_gradient(const AbelianGroup& group, std::vector<double>& gradient);

// The number of basis functions (combinations) in every representation.
std::vector<int> functions_per_irrep(const AbelianGroup& group, const Molecule& mol, const BasisSet& basis);
// operation applied to the orbitals: (P C)(mu, p), P phi_nu = sum_mu phi_mu P(mu, nu)
Matrix apply_operation(const AbelianOperation& op, const BasisSet& basis, const Matrix& C);

// One set of orthonormal, symmetry-adapted orbitals for both spins, from the orbitals of an SCF:
//   RHF, ROHF   the SCF orbitals. Only sets that the operations mix (degenerate orbitals turned arbitrarily, broken
//               symmetry) are replaced: by the eigenvectors of the projected orbital energies.
//   UHF         the natural orbitals of the total density, projected onto the representations; within equal occupations
//               the averaged Fock matrix is diagonal. If the alpha and beta densities are equal, as RHF.
struct AdaptedOrbitals {
    Matrix C;                          // basis functions x orbitals
    std::vector<int> irrep;
    std::vector<double> energies;      // expectation values of the (averaged) Fock matrix
    std::vector<double> occupations;   // of the SCF density
    std::vector<int> scf_orbital;      // number (0, 1, ...) of the SCF orbital that it equals (overlap > 0.99), or -1
    Matrix occupied[2];                // the occupied alpha and beta SCF orbitals in these orbitals (columns)
    bool natural = false;              // UHF natural orbitals
    bool turned = false;               // some orbitals differ from the SCF orbitals
};
AdaptedOrbitals adapted_orbitals(const AbelianGroup& group, const BasisSet& basis, const RHFResult& scf);

// ---- rules for the axes, shared with symmetry.cpp

// Compares two axes through the centre (positions relative to it) as z axis of D2 or D2h: > 0 if `a` comes first, 0 for a tie:
// most atoms on the axis, most bonds cut by it, heavier atoms on it, larger extension along it.
int compare_z_axes(const Molecule& mol, const std::vector<Axis3>& positions, const Axis3& a, const Axis3& b, double tolerance);
// Compares two planes (normals) as sigma_v'(yz) of C2v: most atoms in the plane, heavier atoms, larger extension in it.
int compare_yz_planes(const Molecule& mol, const std::vector<Axis3>& positions, const Axis3& a, const Axis3& b, double tolerance);
// Ties: > 0 if the axis `a` is closer to the z axis of the input than `b`, then to y.
int compare_with_input(const Axis3& a, const Axis3& b);

}  // namespace psilab
