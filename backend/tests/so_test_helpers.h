// Shared by test_so_methods.cpp and test_string_methods.cpp (29.0; moved unchanged from test_so_methods.cpp): the
// checks, an SCF reference with its MO integrals, and the reading of the reference files.
#pragma once

#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

#include "psilab/basis.h"
#include "psilab/gto_derivatives.h"
#include "psilab/molecule.h"
#include "psilab/mo_integrals.h"
#include "psilab/rhf.h"
#include "psilab/so_derivatives.h"
#include "psilab/so_methods.h"
#include "nlohmann/json.hpp"

using nlohmann::json;
using namespace psilab;

inline int g_checks = 0, g_failures = 0;

inline void check_near(const std::string& name, double got, double want, double tol) {
    ++g_checks;
    const bool ok = std::fabs(got - want) <= tol;
    if (!ok) ++g_failures;
    std::printf("%s %-44s got %.12f expected %.12f (diff %.1e)\n", ok ? "ok  " : "FAIL", name.c_str(), got, want,
                got - want);
}

inline void check_small(const std::string& name, double value, double tol) {
    ++g_checks;
    const bool ok = std::isfinite(value) && std::fabs(value) <= tol;
    if (!ok) ++g_failures;
    std::printf("%s %-44s %.2e (tolerance %.0e)\n", ok ? "ok  " : "FAIL", name.c_str(), value, tol);
}

inline std::string read_file(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    return std::string(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
}

inline std::string basis_name(const std::string& file) {
    if (file == "sto-3g.gbs") return "STO-3G";
    if (file == "6-31g.gbs") return "6-31G";
    throw std::runtime_error("unexpected basis file " + file);
}

// One SCF reference with its MO integrals and the engine's Hamiltonian.
struct Reference {
    RHFResult scf;
    MOIntegrals aa, bb, ab;
    SpatialHamiltonian H;
};

inline void build_reference(Reference& r, const Molecule& mol, const BasisSet& b0, const std::string& ref, int mult,
                            const RHFResult* guess) {
    const BasisSet b = basis_at_geometry(b0, mol);
    RHFOptions o;
    o.reference = ref;
    o.multiplicity = mult;
    o.energy_tol = 1e-13;
    o.gradient_tol = 1e-11;
    o.max_iter = 400;
    if (guess) {
        o.guess_orbitals = &guess->C;
        if (ref == "UHF") o.guess_orbitals_b = &guess->Cb;
    }
    r.scf = run_scf(mol, b, o);
    r.aa = transform_to_mo(b, r.scf.H, r.scf.C, 0);
    if (ref == "UHF") {
        r.bb = transform_to_mo(b, r.scf.H, r.scf.Cb, 0);
        r.ab = transform_to_mo_mixed(b, r.scf.C, r.scf.Cb, 0);
        SpatialHamiltonian& H = r.H;
        H.n[0] = H.n[1] = r.aa.n;
        H.nocc[0] = r.scf.n_alpha;
        H.nocc[1] = r.scf.n_beta;
        H.h[0] = r.aa.h;
        H.h[1] = r.bb.h;
        H.aa = &r.aa;
        H.bb = &r.bb;
        H.ab = &r.ab;
        H.nuclear_repulsion = r.scf.nuclear_repulsion;
        H.restricted = false;
    } else {
        r.H = closed_shell_hamiltonian(r.aa, r.scf.n_occupied, r.scf.nuclear_repulsion);
        if (ref == "ROHF") {  // one set of orbitals, alpha and beta occupations
            r.H.nocc[0] = r.scf.n_alpha;
            r.H.nocc[1] = r.scf.n_beta;
        }
    }
}

inline SOOptions tight() {
    SOOptions so;
    so.amplitude_tol = 1e-11;
    so.energy_tol = 1e-13;
    so.max_iter = 300;
    return so;
}

inline Molecule molecule_from(const json& atoms, int charge) {
    std::vector<Atom> list;
    for (const auto& a : atoms) {
        Atom at;
        at.Z = atomic_number(a[0].get<std::string>());
        for (int k = 0; k < 3; ++k) at.position[static_cast<std::size_t>(k)] = a[1][static_cast<std::size_t>(k)].get<double>();
        list.push_back(at);
    }
    return make_custom_molecule(list, charge, "test");
}

// test_string_methods.cpp; `run`: whether a group was asked for
void run_string_tests(const std::function<bool(const char*)>& run);
