// Physical constants (CODATA 2018) and isotopic masses for harmonic frequencies, IR intensities
// and thermochemistry (ΨLab 5.0).
//
// 28.0 (review of 27.0, R-33): every physical constant of the backend is CODATA 2018 and is
// defined here, once (the app has its own copy in Units, app/PsiLab/Formatting.swift). 3.0-27.0
// converted geometries with the CODATA 2022 bohr (0.529177210544 angstrom) and the nuclear-motion
// module used m_u/m_e = 1822.8883 of the original program; both are CODATA 2018 since 28.0.
// The constants of the fitted CVRQD surfaces (cvrqd.cpp) are part of the published surface code
// and stay as they are.
#pragma once

namespace psilab {
namespace codata2018 {

constexpr double kSpeedOfLight = 299792458.0;          // m/s (exact)
constexpr double kPlanck = 6.62607015e-34;             // J s (exact)
constexpr double kBoltzmann = 1.380649e-23;            // J/K (exact)
constexpr double kAvogadro = 6.02214076e23;            // 1/mol (exact)
constexpr double kElementaryCharge = 1.602176634e-19;  // C (exact)
constexpr double kHartree = 4.3597447222071e-18;       // J
constexpr double kBohr = 5.29177210903e-11;            // m
constexpr double kAtomicMassUnit = 1.66053906660e-27;  // kg
constexpr double kVacuumPermittivity = 8.8541878128e-12;  // F/m
constexpr double kCalorie = 4.184;                     // J (thermochemical calorie)
// 28.0 (R-33): the conversion factors of the output, CODATA 2018 (2022 values in parentheses where
// the printed digits differ)
constexpr double kBohrRadiusInAngstrom = 0.529177210903;      // a_0 in angstrom (2022: 0.529177210544)
constexpr double kHartreeInWavenumbers = 219474.6313632;      // E_h/(h c) in cm^-1
constexpr double kHartreeInElectronvolts = 27.211386245988;   // E_h in eV (2022: 27.211386245981)
constexpr double kAtomicMassUnitInElectronMasses = 1822.888486209;  // m_u/m_e = 1/(5.48579909065e-4)
constexpr double kGasConstant = kAvogadro * kBoltzmann;  // J/(mol K)
constexpr double kPi = 3.14159265358979323846;

// 1 E_h in kJ/mol and kcal/mol.
constexpr double kHartreeKJPerMol = kHartree * kAvogadro / 1000.0;
constexpr double kHartreeKcalPerMol = kHartreeKJPerMol / kCalorie;
// Debye in e bohr: 1 D = 1e-21 / c  C m.
constexpr double kDebyeInAtomicUnits = 1.0e-21 / kSpeedOfLight / (kElementaryCharge * kBohr);

}  // namespace codata2018

// Atomic mass (u) of the most abundant (radioactive elements: a long-lived) isotope of element
// Z = 1 .. 118 (28.0, R-29: 9.0-27.0 said Z = 1 .. 36 here). Z = 1 .. 36: AME 2020 (Wang, Huang,
// Kondev, Audi & Naimi, Chin. Phys. C 45, 030003 (2021)); ¹H, ⁴He, ⁷Li, …, ³⁵Cl, ⁴⁰Ar, …, ⁷⁹Br,
// ⁸⁴Kr. Z = 37 .. 118: PySCF's table (pyscf.data.elements, 6 decimals; integers for Z >= 104).
double isotope_mass(int Z);
// Its label, the mass number of that mass and the symbol, e.g. "1H", "7Li", "16O".
const char* isotope_label(int Z);

// Nuclear masses (u), not atomic masses: the masses of the nuclei of the water isotopologues in the
// kinetic energy of the nuclear-motion module (nuclear_motion.cpp). 28.0 (review of 27.0, R-30): moved
// here from nuclear_motion.cpp, every value unchanged. They are stored as given, not derived from the
// atomic masses above (atomic mass - Z m_e differs in the last digits and would change the levels).
// Provenance: kH, kD, k16O and k17O are the values of the original nuclear-motion program
// (reference/nuclear_motion/cpp_DOPI_expval_array.cpp, the masses xmass); kH is the CODATA 2018
// proton mass 1.007276466621 u to 8 decimals; kD is the deuteron mass 2.013553214 u (CODATA 2018:
// 2.013553212745 u); k16O is the AME atomic mass 15.99491462 u less 8 m_e (15.990526 u). k18O
// (28.0, R-18) is the AME 2020 atomic mass of 18O, 17.999159612 u, less 8 m_e (8 x 0.000548579909 u),
// 17.9947710 u, the electron binding energy (about 2e-6 u) neglected as for 16O and 17O; 20.0-27.0 used
// the atomic mass 17.999161 u of the original program. The CVRQD surfaces' own adiabatic correction
// keeps its own masses (cvrqd.cpp, 17.9947714 u for 18O), part of the published surface code.
namespace nuclear_mass {
constexpr double kH = 1.00727647;     // proton
constexpr double kD = 2.013553214;    // deuteron
constexpr double k16O = 15.990526;    // 16O nucleus
constexpr double k17O = 16.9947425;   // 17O nucleus
constexpr double k18O = 17.9947710;   // 18O nucleus
}  // namespace nuclear_mass

}  // namespace psilab
