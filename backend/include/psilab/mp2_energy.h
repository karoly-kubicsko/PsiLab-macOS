// ΨLab 29.0: MP2 energies without iterations and with little memory.
//
// The codes for MPn (so_methods.h, string_methods.h), which compute the gradients and Hessians of MP2, keep all molecular
// integrals (pq|rs); H2O in cc-pV6Z would need about 100 GB. The MP2 energy needs only (ia|jb), i, j occupied, a, b virtual. Here (ia|mu nu) is computed for a batch of occupied
// orbitals i from the AO integrals (one pass over the shell quartets), and transformed to (ia|jb). If one batch of all
// occupied orbitals does not fit into the memory limit, there are several batches, each with a pass of its own.
//
// The energies are those of the other two codes (so_methods.h: H0 = f_oo + f_vv of each spin):
//   E(2) = sum_ia |f_ia|^2 / D_ia + 1/4 sum_ijab |<ij||ab>|^2 / D_ijab,  D = sum of occupied - sum of virtual energies,
// in semicanonical orbitals, which diagonalise f_oo and f_vv. The first term vanishes for RHF and UHF; with ROHF orbitals it
// is the contribution of the single excitations (ROMP2). The energy is linear in the remaining error of the orbitals: the default
// convergence of the SCF (1e-7) leaves 1e-10 to 2e-9 E_h, in this code as in the other two.
#pragma once

#include "psilab/basis.h"
#include "psilab/rhf.h"
#include "psilab/so_methods.h"

namespace psilab {

struct MP2Size {
    double memory_bytes = 0.0;
    int passes = 1;         // over the two-electron integrals
    double seconds = 0.0;   // on `threads` threads, without the integrals (passes times 2 integral-direct Fock builds)
};
// occupied, virtual orbitals per spin; `closed`: RHF; `largest_pair`: functions of the largest shell pair.
MP2Size estimate_mp2_energy(const int occ[2], const int vir[2], bool closed, int n_basis, int largest_pair, int threads,
                            double limit_mb);
// Functions of the two largest shells: 13 x 13 with i functions.
int largest_shell_pair(const BasisSet& basis);

// The MP2 energy with the orbitals of a converged SCF (RHF, UHF or ROHF). No amplitudes are kept, so there are no
// analytic derivatives. SOResult::occupied_integrals is set.
SOResult run_mp2_energy(const BasisSet& basis, const RHFResult& scf, const SOOptions& options);

}  // namespace psilab
