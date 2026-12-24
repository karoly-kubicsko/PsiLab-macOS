// ΨLab 29.0: the occupation strings of the CSF code (csf_ci.h), sorted by representation. Used by csf_ci.cpp and
// csf_densities.cpp only.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

#include "psilab/ci.h"
#include "psilab/csf_ci.h"

namespace psilab {

// One operator in second quantisation between two string spaces, for a string K: orbital, position of the target string
// in the block of its representation, sign.
struct StringStep {
    std::uint32_t target;
    std::uint16_t orbital;
    std::int16_t sign;
};

// The strings of N electrons in the order of StringSpace, with their representation and their position in its block.
struct StringBlocks {
    StringBlocks(const std::vector<int>& orbital_irreps, int order, int electrons);
    StringSpace space;
    std::vector<std::uint8_t> irrep;
    std::vector<std::uint32_t> position;
    std::vector<std::vector<std::uint32_t>> strings;  // of every representation, ascending
    std::size_t count(int g) const { return strings[static_cast<std::size_t>(g)].size(); }
};

// a+_p |K> = sign |J> for every string K (minus) and orbital p not in K, sorted by the representation of p: the steps of K
// with p in the representation g are items[offset[K h + g]] ... items[offset[K h + g + 1] - 1].
struct Creations {
    std::vector<std::uint32_t> offset;
    std::vector<StringStep> items;
};
Creations string_creations(const StringBlocks& minus, const StringBlocks& full, const std::vector<int>& orbital_irreps, int order);
// The reverse steps: for every target string J all (orbital, K, sign), the same number for every J.
std::vector<StringStep> reverse_steps(const Creations& steps, const StringBlocks& from, const StringBlocks& to);
// a_p |K> = sign |J> for every string K (plus) and occupied orbital p, sorted as Creations.
Creations string_annihilations(const StringBlocks& plus, const StringBlocks& full, const std::vector<int>& orbital_irreps, int order);

// The opposite-spin part needs the resolution of the identity with N - 1 electrons of each spin, a+_i a_j = sum_K a+_i |K><K| a_j,
// or with N + 1, a+_i a_j = delta_ij - sum_K a_j |K><K| a+_i. The second one is chosen if it has fewer states (spaces that are more
// than half filled, e.g. N2 or H2O2 in STO-3G). Strings per representation of the linking states of both spins.
struct LinkingStates {
    bool holes = false;            // N + 1 electrons
    std::vector<double> alpha, beta;
};
LinkingStates linking_states(const std::vector<int>& orbitals, int n_alpha, int n_beta);

class SymmetricStrings {
public:
    SymmetricStrings(const std::vector<int>& orbital_irreps, int order, int n_alpha, int n_beta);
    int n = 0, order = 1, na = 0, nb = 0;
    std::vector<int> irrep;                         // of the orbitals
    std::vector<std::vector<std::uint16_t>> orbitals;  // of every representation
    std::vector<std::uint16_t> local;               // position of an orbital in its representation
    std::array<std::shared_ptr<const StringBlocks>, 2> full, minus;  // N and N - 1 electrons (minus: null for N = 0)
    std::array<std::shared_ptr<const Creations>, 2> creations;       // minus -> full
    // the linking states of the opposite-spin part (n_beta > 0): minus, or the strings with N + 1 electrons (holes)
    bool holes = false;
    std::array<std::shared_ptr<const StringBlocks>, 2> link;
    std::array<std::shared_ptr<const Creations>, 2> from_link;       // link -> full
    std::array<std::shared_ptr<const std::vector<StringStep>>, 2> to_link;  // the reverse, links(s) steps per string
    std::size_t links(int s) const { return static_cast<std::size_t>(holes ? n - (s ? nb : na) : (s ? nb : na)); }
    bool same() const { return na == nb; }

    // The determinants of the representation g: blocks a = 0 ... order - 1 of alpha strings of a and beta strings of g ^ a.
    std::size_t block(int g, int a) const { return offsets[static_cast<std::size_t>(g * (order + 1) + a)]; }
    std::size_t determinants(int g) const { return block(g, order); }
    std::size_t rows(int a) const { return full[0]->count(a); }
    std::size_t columns(int b) const { return full[1]->count(b); }

    // Pairs of orbitals (j, l) with irrep[j] ^ irrep[l] = x in the order j, then l: number, and position of (j, l).
    std::size_t pairs(int x) const { return pair_count[static_cast<std::size_t>(x)]; }
    std::size_t pair_row(int x, std::size_t j) const { return pair_base[static_cast<std::size_t>(x) * static_cast<std::size_t>(n) + j]; }

private:
    std::vector<std::size_t> offsets, pair_count, pair_base;
};

// The intermediate of the opposite-spin part for the linking strings a0 ... a1 - 1 of the alpha representation ka and all those of
// the beta representation kb (triangle: those not before a):
//   D[column][(j, l)] = <K_a| a_j |J_a> <K_b| a_l |J_b> C(J_a, J_b),  column = column[a - a0] + b (- a for a triangle),
// with a+_j and a+_l instead of a_j and a_l for holes,
// (j, l) in the pairs of in ^ ka ^ kb. C: vector of the representation `in`. D must be zero before.
void opposite_columns(const SymmetricStrings& strings, int in, const double* C, int ka, int kb, std::size_t a0, std::size_t a1,
                      bool triangle, const std::vector<std::size_t>& column, double* D, int threads);

}  // namespace psilab
