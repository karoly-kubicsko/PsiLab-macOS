// ΨLab 29.0: vectors over determinants sorted by excitation level (strings), the building blocks of the
// string-based correlated methods (string_methods.h).
//
// A string of one spin is a pair (H, P) of a set H of a holes in the N occupied orbitals and a set P of a
// particles in the V virtual orbitals; a is its level. X_(H,P) = prod_k (a+_(p_k) a_(h_k)), with p_1 < p_2 < ...
// and h_1 < h_2 < ..., creates it from the reference |0>. A vector consists of the blocks C[a][b] (rows: alpha
// strings of level a, columns: beta strings of level b) with lo <= a + b <= hi:
//   |C> = sum C[a][b](I, J) X_I X_J |0>.
// The same numbers are the amplitudes of the excitation operator C = sum C(I, J) X_I X_J (each unique amplitude
// once), so that products of commuting excitation operators are products of vectors.
//
// Operations (all bilinear, so that derivatives of any order are combinations of the same operations):
//   product      z = x y       z(I) = sum over I = K u L of sign x(K) y(L)
//   contraction  x = y+ z      the transpose of the product: <z | x y> = <y+ z | x>
//   apply        y = H x       one-electron, same-spin and opposite-spin two-electron parts; the two-electron
//                              parts insert the states with two electrons less (N - 2 of one spin, or N - 1 of
//                              each spin), as the Full-CI of ci.h, so that the work is done in matrix products
//   density      <x| d H |y>   the one- and two-electron densities of the same expression
// J. Olsen, J. Chem. Phys. 113 (2000) 7140; M. Kallay and P. R. Surjan, J. Chem. Phys. 113 (2000) 1359.
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <utility>
#include <vector>

#include "psilab/linalg.h"
#include "psilab/so_methods.h"

namespace psilab {
namespace strings {

// All subsets of {0 ... m-1} with at most kmax elements, sorted by size, and the tables that connect them.
class SetFamily {
public:
    SetFamily(int m, int kmax);
    int m() const { return m_; }
    int kmax() const { return kmax_; }
    std::size_t count(int k) const { return k < 0 || k > kmax_ ? 0 : count_[static_cast<std::size_t>(k)]; }
    const std::uint16_t* elements(int k, std::size_t set) const {
        return elem_[static_cast<std::size_t>(k)].data() + set * static_cast<std::size_t>(k);
    }
    // the set without its x-th element
    std::size_t without(int k, std::size_t set, int x) const {
        return rem_[static_cast<std::size_t>(k)][set * static_cast<std::size_t>(k) + static_cast<std::size_t>(x)];
    }
    // the sets with one element more: element e, its position in the new set; ascending e, m - k entries
    struct Added {
        std::uint32_t set;
        std::uint16_t e, pos;
    };
    const Added* with(int k, std::size_t set) const {
        return add_[static_cast<std::size_t>(k)].data() + set * static_cast<std::size_t>(m_ - k);
    }
    // S = X u Y with the sign that sorts the elements of X followed by those of Y
    struct Triple {
        std::uint32_t x, y;
        double sign;
    };
    struct Table {
        std::size_t per_set = 0;  // entries of every set
        std::vector<Triple> t;
    };
    // for every S with a elements: all (X, Y) with |X| = ax
    const Table& splits(int a, int ax) const;
    // for every X with ax elements: all (S, Y) with S = X u Y, |Y| = ay (Triple::x = S)
    const Table& unions(int ax, int ay) const;

private:
    std::size_t index(const std::uint16_t* sorted, int k) const;
    int m_, kmax_;
    std::vector<std::size_t> count_;
    std::vector<std::vector<std::size_t>> binom_;
    std::vector<std::vector<std::uint16_t>> elem_;
    std::vector<std::vector<std::uint32_t>> rem_;
    std::vector<std::vector<Added>> add_;
    mutable std::map<std::pair<int, int>, Table> splits_, unions_;
};

// The strings of one spin: N occupied and V virtual orbitals, levels 0 ... levels().
class SpinStrings {
public:
    SpinStrings(int n_occupied, int n_virtual, int highest_level);
    int occupied() const { return N_; }
    int virtuals() const { return V_; }
    int levels() const { return A_; }
    std::size_t size(int a) const { return a < 0 || a > A_ ? 0 : holes.count(a) * parts.count(a); }
    // X_(H,P)|0> = eta(H) |sorted determinant>
    double eta(int a, std::size_t H) const { return eta_[static_cast<std::size_t>(a)][H]; }

    // Annihilation of one electron: states with c holes and c - 1 particles, c = 1 ... classes1()
    int classes1() const { return N_ < A_ + 1 ? N_ : A_ + 1; }
    std::size_t states1(int c) const { return c < 1 ? 0 : holes.count(c) * parts.count(c - 1); }
    // Annihilation of two electrons: e holes and e - 2 particles, e = 2 ... classes2()
    int classes2() const { return N_ < A_ + 2 ? N_ : A_ + 2; }
    std::size_t states2(int e) const { return e < 2 ? 0 : holes.count(e) * parts.count(e - 2); }

    // <K| a_l |X_J|0>> of one orbital, sorted by the state K: occupied l (level c - 1 -> class c) or
    // virtual l (level c -> class c)
    struct Link {
        std::uint32_t state, string;
        double sign;
    };
    const std::vector<Link>& links(bool virt, int c, int orbital) const {
        return links_[virt ? 1 : 0][static_cast<std::size_t>(c)][static_cast<std::size_t>(orbital)];
    }

    SetFamily holes, parts;

private:
    int N_, V_, A_;
    std::vector<std::vector<double>> eta_;
    std::vector<std::vector<std::vector<Link>>> links_[2];
};

// Both spins. `symmetric`: closed shell, C(I, J) = C(J, I) for every vector.
struct StringSpaces {
    StringSpaces(const int nocc[2], const int nvir[2], int highest_rank, bool symmetric, int threads);
    SpinStrings a, b;
    int highest_rank;  // of the vectors: no more than the number of electrons that can be excited
    bool symmetric;
    int threads;
    int max_rank() const { return a.levels() + b.levels() < highest_rank ? a.levels() + b.levels() : highest_rank; }
};

// A vector with the ranks lo ... hi (cut at the highest possible rank).
class StringVector {
public:
    StringVector() = default;
    StringVector(const StringSpaces& sp, int lo, int hi);
    bool allocated() const { return sp_ != nullptr; }
    const StringSpaces& spaces() const { return *sp_; }
    int lo() const { return lo_; }
    int hi() const { return hi_; }
    bool has(int a, int b) const {
        return a >= 0 && b >= 0 && a <= na_ && b <= nb_ && a + b >= lo_ && a + b <= hi_;
    }
    double* block(int a, int b) { return data_.data() + offset_[index(a, b)]; }
    const double* block(int a, int b) const { return data_.data() + offset_[index(a, b)]; }
    std::size_t size() const { return data_.size(); }
    std::vector<double>& data() { return data_; }
    const std::vector<double>& data() const { return data_; }
    double scalar() const { return has(0, 0) ? data_[offset_[0]] : 0.0; }
    void set_scalar(double v) { data_[offset_[0]] = v; }
    void zero();
    void add(double f, const StringVector& x);  // the ranks that both have
    double dot(const StringVector& x) const;    // the ranks that both have
    double rank_norm(int rank) const;           // sqrt of the sum of squares of the unique amplitudes
    void mirror();                              // symmetric spaces: the blocks a < b from the blocks a > b

private:
    std::size_t index(int a, int b) const { return static_cast<std::size_t>(a * (nb_ + 1) + b); }
    const StringSpaces* sp_ = nullptr;
    int lo_ = 0, hi_ = -1, na_ = 0, nb_ = 0;
    std::vector<std::size_t> offset_;
    std::vector<double> data_;
};

// z += w(rank of z, rank of x) x y for the blocks of z with rank in [zlo, zhi]
using RankWeight = std::function<double(int, int)>;
void add_product(StringVector& z, const StringVector& x, const StringVector& y, const RankWeight& w, int zlo, int zhi);
// x += w(rank of z, rank of x) y+ z for the blocks of x with rank in [xlo, xhi]
void add_contraction(StringVector& x, const StringVector& y, const StringVector& z, const RankWeight& w, int xlo, int xhi);

// The integrals of a Hamiltonian (or of its derivative), sorted for apply() and density().
struct StringIntegrals {
    Matrix h[2];               // core Hamiltonian
    Matrix f[2];               // Fock matrix of the reference
    double reference = 0.0;    // <0|H|0> without the nuclear repulsion
    bool two_electron = false; // a derivative may have the one-electron part only
    // <ik||jl> of one spin, pairs i < k: types oo, ov, vv; [type of (i,k)][type of (j,l)]
    std::vector<double> same[2][3][3];
    // (ij|kl), i, j alpha, k, l beta: types oo, ov, vo, vv of (i,k) and of (j,l)
    std::vector<double> opposite[4][4];
};
using IntegralFunction = std::function<double(int, int, std::size_t, std::size_t, std::size_t, std::size_t)>;
StringIntegrals string_integrals(const StringSpaces& sp, const Matrix h[2], const IntegralFunction& g);
double string_integral_bytes(const int nocc[2], const int nvir[2], bool symmetric);

// The parts of the Hamiltonian in the methods. All are normal ordered (<0|.|0> = 0).
enum class Part {
    Full,          // H - <0|H|0>
    Fock,          // F_oo + F_vv: H0 of Moller-Plesset perturbation theory
    Fluctuation,   // Full - Fock
    Lowering,      // the part of H that lowers the excitation level by two: integrals <oo||vv>
    Raising        // its transpose
};
Part transposed(Part p);

// y += part(H) x for the ranks of y
void add_apply(StringVector& y, Part part, const StringIntegrals& H, const StringVector& x);

// Accumulated densities d<x|part(H)|y>/dH.
class StringDensity {
public:
    explicit StringDensity(const StringSpaces& sp);
    void add(Part part, const StringVector& x, const StringVector& y, double factor = 1.0);
    void add_reference(double factor) { reference_ += factor; }
    // D and G of so_methods.h: E = sum D h + sum G (pq|rs)
    void collect(SODensities& d) const;

private:
    const StringSpaces* sp_;
    double reference_ = 0.0;        // coefficient of <0|H|0>
    Matrix d1_[2];                  // of h
    Matrix f1_[2];                  // of the Fock matrix (oo and vv blocks)
    std::vector<double> same_[2][3][3];
    std::vector<double> opposite_[4][4];
};

// Work of the operations (for the estimates before a calculation).
double vector_length(const int nocc[2], const int nvir[2], int lo, int hi);
double apply_flops(const int nocc[2], const int nvir[2], int xlo, int xhi, int ylo, int yhi, bool symmetric);
double product_operations(const int nocc[2], const int nvir[2], int xlo, int xhi, int zlo, int zhi, bool symmetric);

}  // namespace strings
}  // namespace psilab
