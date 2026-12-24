// ΨLab 29.0: Abelian point groups and symmetry-adapted orbitals (see abelian_symmetry.h).
#include "psilab/abelian_symmetry.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <numeric>
#include <stdexcept>

#include "psilab/constants.h"
#include "psilab/gto_integrals.h"
#include "psilab/helpers.h"
#include "psilab/internal_coordinates.h"
#include "psilab/symmetry.h"

namespace psilab {

namespace {

using Mat3 = std::array<std::array<double, 3>, 3>;

double dot3(const Axis3& a, const Axis3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
Axis3 cross3(const Axis3& a, const Axis3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double norm3(const Axis3& a) { return std::sqrt(dot3(a, a)); }
Axis3 scaled(const Axis3& a, double f) { return {f * a[0], f * a[1], f * a[2]}; }
Axis3 unit(const Axis3& a) { return scaled(a, 1.0 / norm3(a)); }
Axis3 without(const Axis3& a, const Axis3& u) {  // the part of a perpendicular to the unit vector u
    const double s = dot3(a, u);
    return {a[0] - s * u[0], a[1] - s * u[1], a[2] - s * u[2]};
}
Axis3 apply3(const Mat3& R, const Axis3& v) { return {dot3(R[0], v), dot3(R[1], v), dot3(R[2], v)}; }

// the operation that changes the signs `flips` along the axes: R = sum_k s_k a_k a_k^T
Mat3 operation_matrix(const std::array<Axis3, 3>& axes, int flips) {
    Mat3 R{};
    for (std::size_t k = 0; k < 3; ++k) {
        const double s = (flips >> k) & 1 ? -1.0 : 1.0;
        for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t j = 0; j < 3; ++j) R[i][j] += s * axes[k][i] * axes[k][j];
    }
    return R;
}

int bits(int v) { return (v & 1) + ((v >> 1) & 1) + ((v >> 2) & 1); }

const char* operation_name(int flips) {
    static const char* const names[8] = {"E", "sigma(yz)", "sigma(xz)", "C2(z)", "sigma(xy)", "C2(y)", "C2(x)", "i"};
    return names[flips];
}

struct Centred {
    Axis3 centre{};
    std::vector<Axis3> x;
};

Centred centred(const Molecule& mol) {
    Centred c;
    double M = 0.0;
    for (const Atom& a : mol.atoms) {
        const double m = isotope_mass(a.Z);
        for (std::size_t k = 0; k < 3; ++k) c.centre[k] += m * a.position[k];
        M += m;
    }
    for (double& v : c.centre) v /= M;
    for (const Atom& a : mol.atoms) c.x.push_back({a.position[0] - c.centre[0], a.position[1] - c.centre[1], a.position[2] - c.centre[2]});
    return c;
}

// The operation `flips` in the frame `axes`: permutation and largest deviation; false if an atom has no image within `tol`
// or if the field changes.
bool test_operation(const Molecule& mol, const std::vector<Axis3>& x, const std::array<Axis3, 3>& axes, int flips, double tol,
                    const Axis3* field, AbelianOperation& op) {
    op.name = operation_name(flips);
    op.flips = flips;
    op.R = operation_matrix(axes, flips);
    op.permutation.assign(x.size(), -1);
    op.deviation = 0.0;
    if (flips == 0) {  // the identity, whatever the rounding errors of the axes
        op.R = {{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
        std::iota(op.permutation.begin(), op.permutation.end(), 0);
        return true;
    }
    std::vector<char> taken(x.size(), 0);
    for (std::size_t a = 0; a < x.size(); ++a) {
        const Axis3 y = apply3(op.R, x[a]);
        double best = tol;
        for (std::size_t b = 0; b < x.size(); ++b) {
            if (mol.atoms[b].Z != mol.atoms[a].Z || taken[b]) continue;
            const double d = norm3({y[0] - x[b][0], y[1] - x[b][1], y[2] - x[b][2]});
            if (d < best) {
                best = d;
                op.permutation[a] = static_cast<int>(b);
            }
        }
        if (op.permutation[a] < 0) return false;
        taken[static_cast<std::size_t>(op.permutation[a])] = 1;
        op.deviation = std::max(op.deviation, best);
    }
    if (field) {
        const Axis3 f = apply3(op.R, *field);
        if (norm3({f[0] - (*field)[0], f[1] - (*field)[1], f[2] - (*field)[2]}) > 1.0e-10 * std::max(1.0e-6, norm3(*field))) return false;
    }
    return true;
}

// The representations of the group of the operations `flips`: names and parities of a function (a + 2 b + 4 c for x^a y^b z^c)
// in the order in which products are the exclusive or.
void name_group(AbelianGroup& g) {
    std::vector<int> f;
    for (const auto& op : g.operations) f.push_back(op.flips);
    auto has = [&](int v) { return std::find(f.begin(), f.end(), v) != f.end(); };
    constexpr int x = 1, y = 2, z = 4;
    if (f.size() == 8) {
        g.name = "D2h";
        g.irreps = {"Ag", "B1g", "B2g", "B3g", "Au", "B1u", "B2u", "B3u"};
        g.parity = {0, x | y, x | z, y | z, x | y | z, z, y, x};
    } else if (f.size() == 4 && has(7)) {  // E, C2(z), i, sigma(xy)
        g.name = "C2h";
        g.irreps = {"Ag", "Bg", "Au", "Bu"};
        g.parity = {0, x | z, z, x};
    } else if (f.size() == 4 && has(3) && has(5)) {
        g.name = "D2";
        g.irreps = {"A", "B1", "B2", "B3"};
        g.parity = {0, z, y, x};
    } else if (f.size() == 4) {  // E, C2(z), sigma(xz), sigma(yz)
        g.name = "C2v";
        g.irreps = {"A1", "A2", "B1", "B2"};
        g.parity = {0, x | y, x, y};
    } else if (f.size() == 2 && has(7)) {
        g.name = "Ci";
        g.irreps = {"Ag", "Au"};
        g.parity = {0, z};
    } else if (f.size() == 2 && has(3)) {
        g.name = "C2";
        g.irreps = {"A", "B"};
        g.parity = {0, x};
    } else if (f.size() == 2) {  // sigma(xy)
        g.name = "Cs";
        g.irreps = {"A'", "A''"};
        g.parity = {0, z};
    } else {
        g.name = "C1";
        g.irreps = {"A"};
        g.parity = {0};
    }
}

int on_axis(const std::vector<Axis3>& x, const Axis3& a, double tol, const Molecule* weight) {
    int n = 0;
    for (std::size_t i = 0; i < x.size(); ++i)
        if (norm3(without(x[i], a)) < tol) n += weight ? weight->atoms[i].Z : 1;
    return n;
}

int in_plane(const std::vector<Axis3>& x, const Axis3& normal, double tol, const Molecule* weight) {
    int n = 0;
    for (std::size_t i = 0; i < x.size(); ++i)
        if (std::fabs(dot3(x[i], normal)) < tol) n += weight ? weight->atoms[i].Z : 1;
    return n;
}

// Bonds that the axis through the centre cuts: the distance of the line from the segment is below `tol`.
int bonds_cut(const Molecule& mol, const std::vector<Axis3>& x, const Axis3& a, double tol) {
    int n = 0;
    for (std::size_t i = 0; i < x.size(); ++i)
        for (std::size_t j = i + 1; j < x.size(); ++j) {
            const Axis3 d{x[j][0] - x[i][0], x[j][1] - x[i][1], x[j][2] - x[i][2]};
            if (norm3(d) > 1.3 * (covalent_radius(mol.atoms[i].Z) + covalent_radius(mol.atoms[j].Z))) continue;
            const Axis3 p = without(x[i], a), q = without(d, a);  // |p + t q| for 0 <= t <= 1
            const double qq = dot3(q, q), t = qq > 0.0 ? std::clamp(-dot3(p, q) / qq, 0.0, 1.0) : 0.0;
            if (norm3({p[0] + t * q[0], p[1] + t * q[1], p[2] + t * q[2]}) < tol) ++n;
        }
    return n;
}

double extension(const Molecule& mol, const std::vector<Axis3>& x, const Axis3& a) {
    double s = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) s += mol.atoms[i].Z * dot3(x[i], a) * dot3(x[i], a);
    return s;
}

int sign_of(double difference, double scale) { return std::fabs(difference) < 1.0e-3 * std::max(scale, 1.0) ? 0 : (difference > 0.0 ? 1 : -1); }

// The axes in the order of the rules, with a definite sense: right-handed, the largest component of z and y positive.
std::array<Axis3, 3> oriented(const Axis3& y, const Axis3& z) {
    auto sense = [](Axis3 a) {
        std::size_t k = 0;
        for (std::size_t i = 1; i < 3; ++i)
            if (std::fabs(a[i]) > std::fabs(a[k]) + 1.0e-6) k = i;
        return a[k] < 0.0 ? scaled(a, -1.0) : a;
    };
    const Axis3 zz = sense(z), yy = sense(y);
    return {cross3(yy, zz), yy, zz};
}

// The frame `axes` with its operations `flips` (E not listed), the axes exchanged so that they follow the rules.
std::array<Axis3, 3> mulliken_frame(const Molecule& mol, const std::vector<Axis3>& x, const std::array<Axis3, 3>& axes,
                                    const std::vector<int>& flips, double tol) {
    const bool full = flips.size() == 7;
    auto better_z = [&](std::size_t a, std::size_t b) {
        int c = compare_z_axes(mol, x, axes[a], axes[b], tol);
        if (c == 0) c = compare_with_input(axes[a], axes[b]);
        return c > 0;
    };
    std::vector<std::size_t> c2, planes;
    for (int f : flips) {
        if (bits(f) == 2) c2.push_back(f == 3 ? 2 : f == 5 ? 1 : 0);
        if (bits(f) == 1) planes.push_back(f == 1 ? 0 : f == 2 ? 1 : 2);
    }
    if (full || c2.size() == 3) {  // D2h, D2
        std::vector<std::size_t> order = {0, 1, 2};
        std::sort(order.begin(), order.end(), better_z);
        const bool linear = on_axis(x, axes[order[0]], tol, nullptr) == static_cast<int>(x.size()) && x.size() > 1;
        if (!linear && x.size() > 1)
            for (std::size_t k = 0; k < 3; ++k)
                if (in_plane(x, axes[order[k]], tol, nullptr) == static_cast<int>(x.size())) {  // x perpendicular to the molecular plane
                    const std::size_t normal = order[k];
                    order.erase(order.begin() + static_cast<std::ptrdiff_t>(k));
                    order.push_back(normal);
                    break;
                }
        return oriented(axes[order[1]], axes[order[0]]);
    }
    if (c2.size() == 1 && planes.size() == 2) {  // C2v: x is the normal of the better plane yz
        const std::size_t z = c2[0], p = planes[0], q = planes[1];
        int c = compare_yz_planes(mol, x, axes[p], axes[q], tol);
        if (c == 0) c = compare_with_input(axes[q], axes[p]);  // y close to an input axis
        return oriented(axes[c >= 0 ? q : p], axes[z]);
    }
    if (c2.size() == 1 || planes.size() == 1) {  // C2, C2h, Cs: z is the axis or the normal of the plane
        const std::size_t z = c2.size() == 1 ? c2[0] : planes[0], p = (z + 1) % 3, q = (z + 2) % 3;
        return oriented(axes[compare_with_input(axes[p], axes[q]) >= 0 ? p : q], axes[z]);
    }
    return {{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
}

AbelianGroup group_in_frame(const Molecule& mol, const Centred& c, const std::array<Axis3, 3>& axes, double tol, const Axis3* field) {
    AbelianGroup g;
    g.axes = axes;
    g.centre = c.centre;
    AbelianOperation op;
    for (int f = 0; f < 8; ++f)
        if (test_operation(mol, c.x, axes, f, tol, field, op)) g.operations.push_back(op);
    // the products of two operations must hold too (their deviations add up near the tolerance)
    for (bool closed = false; !closed;) {
        closed = true;
        auto contains = [&](int f) {
            return std::any_of(g.operations.begin(), g.operations.end(), [&](const AbelianOperation& o) { return o.flips == f; });
        };
        for (std::size_t i = 0; i < g.operations.size() && closed; ++i)
            for (std::size_t j = 0; j < i && closed; ++j)
                if (!contains(g.operations[i].flips ^ g.operations[j].flips)) {
                    // the operation with the larger deviation is given up
                    const std::size_t worst = g.operations[i].deviation >= g.operations[j].deviation ? i : j;
                    g.operations.erase(g.operations.begin() + static_cast<std::ptrdiff_t>(worst));
                    closed = false;
                }
    }
    return g;
}

std::vector<int> flips_of(const AbelianGroup& g) {
    std::vector<int> f;
    for (const auto& op : g.operations)
        if (op.flips) f.push_back(op.flips);
    return f;
}

// Order and kind for the choice among frames: 8; D2 before C2v before C2h; 2; 1.
int rank_of(const std::vector<int>& f) {
    if (f.size() == 7) return 100;
    if (f.size() == 3) {
        const int c2 = static_cast<int>(std::count_if(f.begin(), f.end(), [](int v) { return bits(v) == 2; }));
        const bool i = std::find(f.begin(), f.end(), 7) != f.end();
        return c2 == 3 ? 43 : (i ? 41 : 42);
    }
    if (f.size() == 1) return bits(f[0]) == 2 ? 22 : (bits(f[0]) == 1 ? 21 : 20);
    return 10;
}

}  // namespace

int compare_z_axes(const Molecule& mol, const std::vector<Axis3>& x, const Axis3& a, const Axis3& b, double tol) {
    if (const int d = on_axis(x, a, tol, nullptr) - on_axis(x, b, tol, nullptr)) return d;
    if (const int d = bonds_cut(mol, x, a, tol) - bonds_cut(mol, x, b, tol)) return d;
    if (const int d = on_axis(x, a, tol, &mol) - on_axis(x, b, tol, &mol)) return d;
    const double ea = extension(mol, x, a), eb = extension(mol, x, b);
    return sign_of(ea - eb, std::max(ea, eb));
}

int compare_with_input(const Axis3& a, const Axis3& b) {
    for (std::size_t k : {2u, 1u, 0u})
        if (const int c = sign_of(std::fabs(a[k]) - std::fabs(b[k]), 1.0)) return c;
    return 0;
}

int compare_yz_planes(const Molecule& mol, const std::vector<Axis3>& x, const Axis3& a, const Axis3& b, double tol) {
    if (const int d = in_plane(x, a, tol, nullptr) - in_plane(x, b, tol, nullptr)) return d;
    if (const int d = in_plane(x, a, tol, &mol) - in_plane(x, b, tol, &mol)) return d;
    const double ea = extension(mol, x, b), eb = extension(mol, x, a);  // the extension along the other normal
    return sign_of(ea - eb, std::max(ea, eb));
}

double AbelianGroup::character(int irrep, std::size_t operation) const {
    return bits(parity[static_cast<std::size_t>(irrep)] & operations[operation].flips) % 2 ? -1.0 : 1.0;
}

double AbelianGroup::deviation() const {
    double d = 0.0;
    for (const auto& op : operations) d = std::max(d, op.deviation);
    return d;
}

int AbelianGroup::index(const std::string& irrep) const {
    auto plain = [](const std::string& s) {
        std::string t;
        for (char c : s) {
            if (std::isspace(static_cast<unsigned char>(c))) continue;
            if (c == '"') t += "''";
            else t += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
        }
        return t;
    };
    for (std::size_t i = 0; i < irreps.size(); ++i)
        if (plain(irreps[i]) == plain(irrep)) return static_cast<int>(i);
    return -1;
}

std::string AbelianGroup::linear_species(int irrep) const {
    if (!linear) return "";
    static const char* const d2h[8] = {"Σg⁺ or Δg", "Σg⁻ or Δg", "Πg or Φg", "Πg or Φg", "Σu⁻ or Δu", "Σu⁺ or Δu", "Πu or Φu", "Πu or Φu"};
    static const char* const c2v[4] = {"Σ⁺ or Δ", "Σ⁻ or Δ", "Π or Φ", "Π or Φ"};
    if (name == "D2h") return d2h[irrep];
    if (name == "C2v") return c2v[irrep];
    return "";
}

std::string AbelianGroup::describe_axes() const {
    std::string s;
    for (std::size_t k = 0; k < 3; ++k) {
        auto number = [](double v) { return std::fabs(v) < 5.0e-5 ? std::string("0") : (std::fabs(std::fabs(v) - 1.0) < 5.0e-9 ? std::string(v > 0 ? "1" : "-1") : strprintf("%.4f", v)); };
        s += strprintf("%s%c = (%s, %s, %s)", k ? ", " : "", "xyz"[k], number(axes[k][0]).c_str(), number(axes[k][1]).c_str(), number(axes[k][2]).c_str());
    }
    return s;
}

AbelianGroup abelian_group(const Molecule& mol, double tol, const Axis3* field) {
    const Centred c = centred(mol);
    const std::size_t n = mol.atoms.size();
    AbelianGroup best;
    const Axis3 ex{1.0, 0.0, 0.0}, ey{0.0, 1.0, 0.0}, ez{0.0, 0.0, 1.0};
    auto finish = [&](AbelianGroup g, const std::string& point, bool linear, bool atom) {
        name_group(g);
        g.point_group = point;
        g.linear = linear;
        g.atom = atom;
        return g;
    };
    const bool in_field = field && norm3(*field) > 0.0;
    if (n == 1) {
        const Axis3 z = in_field ? unit(*field) : ez, x = in_field ? unit(without(std::fabs(z[0]) < 0.6 ? ex : ey, z)) : ex;
        return finish(group_in_frame(mol, c, {x, cross3(z, x), z}, tol, field), "K_h", false, true);
    }

    // the frames: pairs of perpendicular axes that carry a rotation C2 or a reflection
    std::vector<std::array<Axis3, 3>> frames;
    std::size_t a0 = 0, a1 = 1;
    double far = -1.0;
    for (std::size_t a = 0; a < n; ++a)
        for (std::size_t b = a + 1; b < n; ++b) {
            const double d = norm3({c.x[a][0] - c.x[b][0], c.x[a][1] - c.x[b][1], c.x[a][2] - c.x[b][2]});
            if (d > far) {
                far = d;
                a0 = a;
                a1 = b;
            }
        }
    const Axis3 line = unit({c.x[a1][0] - c.x[a0][0], c.x[a1][1] - c.x[a0][1], c.x[a1][2] - c.x[a0][2]});
    Axis3 bend{};
    for (const Axis3& p : c.x)
        if (norm3(without(p, line)) > norm3(bend)) bend = without(p, line);
    const bool linear = norm3(bend) < tol;
    if (linear) {
        // z along the molecule; a tiny bend defines y, so that the plane of the atoms is an exact symmetry
        Axis3 y = norm3(bend) > 1.0e-10 ? bend : without(std::fabs(line[1]) < 0.9 ? ey : ez, line);
        if (in_field && norm3(bend) <= 1.0e-10 && norm3(without(*field, line)) > 1.0e-6 * norm3(*field)) y = without(*field, line);
        y = unit(without(unit(y), line));  // twice: a bend of 1e-9 bohr is perpendicular to the line only within 1e-7
        frames.push_back({cross3(y, line), y, line});
    } else {
        std::vector<Axis3> valid;
        AbelianOperation op;
        for (const Axis3& a : symmetry_axis_candidates(mol, tol)) {
            const Axis3 p = unit(without(std::fabs(a[0]) < 0.6 ? ex : ey, a));
            const std::array<Axis3, 3> f{p, cross3(a, p), a};
            if (test_operation(mol, c.x, f, 3, tol, nullptr, op) || test_operation(mol, c.x, f, 4, tol, nullptr, op)) valid.push_back(a);
        }
        for (const Axis3& a : valid) {
            bool partner = false;
            for (const Axis3& b : valid) {
                if (std::fabs(dot3(a, b)) > 0.01) continue;
                const Axis3 p = unit(without(b, a));
                frames.push_back({p, cross3(a, p), a});
                partner = true;
            }
            if (!partner) {
                const Axis3 p = unit(without(std::fabs(a[0]) < 0.6 ? ex : ey, a));
                frames.push_back({p, cross3(a, p), a});
            }
        }
        if (frames.empty()) frames.push_back({ex, ey, ez});
    }
    int best_rank = -1, best_exact = -1;
    for (const auto& frame : frames) {
        AbelianGroup g = group_in_frame(mol, c, frame, tol, field);
        const std::vector<int> f = flips_of(g);
        const int rank = rank_of(f);
        if (rank < best_rank) continue;
        g = group_in_frame(mol, c, mulliken_frame(mol, c.x, frame, f, tol), tol, field);
        const int exact = static_cast<int>(std::count_if(g.operations.begin(), g.operations.end(), [](const AbelianOperation& o) { return o.deviation < kExactSymmetry; }));
        bool take = rank > best_rank || exact > best_exact;
        if (!take && exact == best_exact) {  // several frames of the same kind: the rules for z, then for the plane yz
            int d = compare_z_axes(mol, c.x, g.axes[2], best.axes[2], tol);
            if (d == 0) d = compare_yz_planes(mol, c.x, g.axes[0], best.axes[0], tol);
            if (d == 0) d = compare_with_input(g.axes[2], best.axes[2]);
            if (d == 0) d = compare_with_input(g.axes[1], best.axes[1]);
            take = d > 0;
        }
        if (!take) continue;
        best = g;
        best_rank = rank;
        best_exact = exact;
    }
    return finish(best, point_group(mol).name, linear, false);
}

namespace {

// the group of some operations of a frame; the axes follow the rules for the smaller group (x: positions about the centre),
// unless they stay (`keep`: the smaller group is the whole one)
AbelianGroup reduced(const AbelianGroup& g, const std::vector<int>& flips, bool keep, const Molecule& mol, const std::vector<Axis3>& x, double tol) {
    AbelianGroup s;
    s.point_group = g.point_group;
    s.linear = g.linear;
    s.atom = g.atom;
    s.centre = g.centre;
    s.axes = keep ? g.axes : mulliken_frame(mol, x, g.axes, flips, tol);
    std::array<std::size_t, 3> order{};  // axis k of s is, up to its sense, the axis order[k] of g
    for (std::size_t k = 0; k < 3; ++k)
        for (std::size_t l = 1; l < 3; ++l)
            if (std::fabs(dot3(s.axes[k], g.axes[l])) > std::fabs(dot3(s.axes[k], g.axes[order[k]]))) order[k] = l;
    for (const auto& op : g.operations) {
        if (op.flips && std::find(flips.begin(), flips.end(), op.flips) == flips.end()) continue;
        AbelianOperation o = op;
        o.flips = 0;
        for (std::size_t k = 0; k < 3; ++k)
            if ((op.flips >> order[k]) & 1) o.flips |= 1 << k;
        o.name = operation_name(o.flips);
        s.operations.push_back(o);
    }
    name_group(s);
    return s;
}

}  // namespace

AbelianGroup subgroup(const AbelianGroup& group, const Molecule& mol, double tol, const Axis3* field) {
    const Centred c = centred(mol);
    AbelianGroup g = group_in_frame(mol, c, group.axes, tol, field);
    std::vector<int> flips;
    for (const auto& op : g.operations)
        for (const auto& p : group.operations)
            if (op.flips && op.flips == p.flips) flips.push_back(op.flips);
    g.point_group = group.point_group;
    g.linear = group.linear;
    g.atom = group.atom;
    return reduced(g, flips, flips.size() + 1 == group.operations.size(), mol, c.x, tol);
}

AbelianGroup subgroup(const AbelianGroup& group, const Molecule& mol, const std::vector<std::size_t>& operations) {
    std::vector<int> flips;
    for (std::size_t k : operations)
        if (group.operations[k].flips) flips.push_back(group.operations[k].flips);
    return reduced(group, flips, flips.size() + 1 == group.operations.size(), mol, centred(mol).x, kApproximateSymmetry);
}

std::vector<int> restriction(const AbelianGroup& group, const AbelianGroup& sub) {
    std::vector<int> map(group.irreps.size(), -1);
    // the operations of the subgroup in the larger group (the same matrices)
    std::vector<std::size_t> same;
    for (const auto& op : sub.operations) {
        std::size_t best = 0;
        double d = 1.0e300;
        for (std::size_t k = 0; k < group.operations.size(); ++k) {
            double e = 0.0;
            for (std::size_t i = 0; i < 3; ++i)
                for (std::size_t j = 0; j < 3; ++j) e += std::fabs(op.R[i][j] - group.operations[k].R[i][j]);
            if (e < d) {
                d = e;
                best = k;
            }
        }
        if (d > 0.1) throw std::logic_error("restriction: not a subgroup");
        same.push_back(best);
    }
    for (std::size_t i = 0; i < map.size(); ++i)
        for (std::size_t j = 0; j < sub.irreps.size() && map[i] < 0; ++j) {
            bool equal = true;
            for (std::size_t k = 0; k < same.size() && equal; ++k)
                equal = group.character(static_cast<int>(i), same[k]) == sub.character(static_cast<int>(j), k);
            if (equal) map[i] = static_cast<int>(j);
        }
    return map;
}

AbelianGroup same_group(const AbelianGroup& parent, const Molecule& mol, double tol) {
    const Centred c = centred(mol);
    const std::vector<int> wanted = flips_of(parent);
    auto complete = [&](const AbelianGroup& g) {
        const std::vector<int> f = flips_of(g);
        return std::all_of(wanted.begin(), wanted.end(), [&](int w) { return std::find(f.begin(), f.end(), w) != f.end(); });
    };
    // operations beyond the parent's (a geometry close to a higher symmetry) do not count
    auto deviation_of = [&](const AbelianGroup& g) {
        double d = complete(g) ? 0.0 : 1.0e300;
        for (const auto& op : g.operations)
            if (std::find(wanted.begin(), wanted.end(), op.flips) != wanted.end()) d = std::max(d, op.deviation);
        return d;
    };
    AbelianGroup best = group_in_frame(mol, c, parent.axes, tol, nullptr);
    double deviation = deviation_of(best);
    if (deviation > kExactSymmetry && mol.atoms.size() > 1) {
        // slightly turned axes
        std::vector<Axis3> near[3];
        for (const Axis3& a : symmetry_axis_candidates(mol, tol))
            for (std::size_t k = 0; k < 3; ++k)
                if (std::fabs(dot3(a, parent.axes[k])) > 0.95) near[k].push_back(dot3(a, parent.axes[k]) > 0.0 ? a : scaled(a, -1.0));
        for (std::size_t k = 0; k < 3; ++k) {
            const std::size_t l = (k + 1) % 3, m = (k + 2) % 3;
            std::vector<Axis3> second = near[l];
            second.push_back(parent.axes[l]);
            for (const Axis3& a : near[k])
                for (const Axis3& b : second) {
                    std::array<Axis3, 3> f;
                    f[k] = a;
                    f[l] = unit(without(b, a));
                    f[m] = cross3(f[k], f[l]);
                    const AbelianGroup g = group_in_frame(mol, c, f, tol, nullptr);
                    if (const double d = deviation_of(g); d < deviation) {
                        best = g;
                        deviation = d;
                    }
                }
        }
    }
    AbelianGroup none;
    none.name = "";
    if (deviation > tol) return none;
    best.point_group = parent.point_group;
    best.linear = parent.linear;
    best.atom = parent.atom;
    AbelianGroup g = best;
    g.operations.clear();
    for (const auto& op : best.operations)
        if (op.flips == 0 || std::find(wanted.begin(), wanted.end(), op.flips) != wanted.end()) g.operations.push_back(op);
    name_group(g);
    return g;
}

Molecule symmetrised(const Molecule& mol, const AbelianGroup& group, double* shift) {
    const Centred c = centred(mol);
    Molecule m = mol;
    double largest = 0.0;
    for (std::size_t a = 0; a < mol.atoms.size(); ++a) {
        Axis3 mean{};
        for (const auto& op : group.operations) {  // R = R^T: the operation is its own inverse
            const Axis3 y = apply3(op.R, c.x[static_cast<std::size_t>(op.permutation[a])]);
            for (std::size_t k = 0; k < 3; ++k) mean[k] += y[k] / static_cast<double>(group.operations.size());
        }
        largest = std::max(largest, norm3({mean[0] - c.x[a][0], mean[1] - c.x[a][1], mean[2] - c.x[a][2]}));
        for (std::size_t k = 0; k < 3; ++k) m.atoms[a].position[k] = c.centre[k] + mean[k];
    }
    if (shift) *shift = largest;
    return m;
}

void symmetrise_gradient(const AbelianGroup& group, std::vector<double>& g) {
    std::vector<double> s(g.size(), 0.0);
    for (std::size_t a = 0; a < g.size() / 3; ++a)
        for (const auto& op : group.operations) {
            const std::size_t b = static_cast<std::size_t>(op.permutation[a]);
            const Axis3 y = apply3(op.R, {g[3 * b], g[3 * b + 1], g[3 * b + 2]});
            for (std::size_t k = 0; k < 3; ++k) s[3 * a + k] += y[k] / static_cast<double>(group.operations.size());
        }
    g = std::move(s);
}

// ---- basis functions and orbitals

namespace {

// The matrix D of a shell under r -> R r (R = R^T = R^-1): phi_m(R r) = sum_m' D(m', m) phi_m'(r), from the values of
// the angular functions at more points than functions (normal equations; exact, because the set is closed under R).
std::vector<double> shell_matrix(const ShellTransform& T, const Mat3& R) {
    const std::size_t size = static_cast<std::size_t>(T.size());
    const int l = T.l;
    auto values = [&](const Axis3& r) {
        std::vector<double> mono;
        auto power = [](double v, int k) {
            double p = 1.0;
            while (k-- > 0) p *= v;
            return p;
        };
        for (int i = 0; i <= l; ++i)
            for (int j = 0; j <= i; ++j) mono.push_back(power(r[0], l - i) * power(r[1], i - j) * power(r[2], j));
        std::vector<double> v(size, 0.0);
        for (std::size_t m = 0; m < size; ++m)
            for (const auto& [k, f] : T.rows[m]) v[m] += f * mono[static_cast<std::size_t>(k)];
        return v;
    };
    Matrix A(size, size), B(size, size);
    const std::size_t points = 6 * size + 7;
    for (std::size_t i = 0; i < points; ++i) {  // points spread over the sphere (golden angle)
        const double z = 1.0 - (2.0 * static_cast<double>(i) + 1.0) / static_cast<double>(points), phi = 2.399963229728653 * static_cast<double>(i);
        const double s = std::sqrt(std::max(0.0, 1.0 - z * z));
        const Axis3 r{s * std::cos(phi), s * std::sin(phi), z};
        const std::vector<double> v = values(r), w = values(apply3(R, r));
        for (std::size_t a = 0; a < size; ++a)
            for (std::size_t b = 0; b < size; ++b) {
                A(a, b) += v[a] * v[b];
                B(a, b) += v[a] * w[b];
            }
    }
    const EigenResult e = symmetric_eigen(A);
    std::vector<double> D(size * size, 0.0);
    for (std::size_t a = 0; a < size; ++a)
        for (std::size_t b = 0; b < size; ++b)
            for (std::size_t k = 0; k < size; ++k) {
                double p = 0.0;
                for (std::size_t q = 0; q < size; ++q) p += e.vectors(q, k) * B(q, b);
                D[a * size + b] += e.vectors(a, k) * p / e.values[k];
            }
    for (double& v : D)
        if (std::fabs(v) < 1.0e-14) v = 0.0;
    return D;
}

// for every shell the shell of the same kind on the image atom
std::vector<std::size_t> shell_images(const AbelianOperation& op, const BasisSet& basis) {
    std::vector<std::vector<std::size_t>> of_atom(op.permutation.size());
    for (std::size_t s = 0; s < basis.shells.size(); ++s) of_atom.at(static_cast<std::size_t>(basis.shells[s].atom)).push_back(s);
    std::vector<std::size_t> image(basis.shells.size());
    for (std::size_t a = 0; a < of_atom.size(); ++a) {
        const auto& to = of_atom[static_cast<std::size_t>(op.permutation[a])];
        if (to.size() != of_atom[a].size()) throw std::logic_error("symmetry: equivalent atoms with different basis functions");
        for (std::size_t k = 0; k < to.size(); ++k) {
            if (basis.shells[to[k]].l != basis.shells[of_atom[a][k]].l || basis.shells[to[k]].size() != basis.shells[of_atom[a][k]].size())
                throw std::logic_error("symmetry: equivalent atoms with different basis functions");
            image[of_atom[a][k]] = to[k];
        }
    }
    return image;
}

struct ShellMatrices {  // by angular momentum and kind
    const Mat3& R;
    std::vector<std::pair<std::pair<int, bool>, std::vector<double>>> known;
    const std::vector<double>& of(const Shell& s) {
        for (const auto& k : known)
            if (k.first == std::make_pair(s.l, s.pure)) return k.second;
        known.push_back({{s.l, s.pure}, shell_matrix(shell_transform(s), R)});
        return known.back().second;
    }
};

}  // namespace

Matrix apply_operation(const AbelianOperation& op, const BasisSet& basis, const Matrix& C) {
    const std::vector<std::size_t> image = shell_images(op, basis);
    ShellMatrices D{op.R, {}};
    Matrix out(C.rows(), C.cols());
    for (std::size_t s = 0; s < basis.shells.size(); ++s) {
        const Shell& from = basis.shells[s];
        const std::vector<double> d = D.of(from);
        const std::size_t size = static_cast<std::size_t>(from.size()), f = static_cast<std::size_t>(from.first_function);
        const std::size_t t = static_cast<std::size_t>(basis.shells[image[s]].first_function);
        for (std::size_t a = 0; a < size; ++a)
            for (std::size_t b = 0; b < size; ++b)
                if (const double v = d[a * size + b]; v != 0.0)
                    for (std::size_t p = 0; p < C.cols(); ++p) out(t + a, p) += v * C(f + b, p);
    }
    return out;
}

std::vector<int> functions_per_irrep(const AbelianGroup& group, const Molecule& mol, const BasisSet& basis) {
    (void)mol;
    std::vector<double> trace;
    for (const auto& op : group.operations) {
        const std::vector<std::size_t> image = shell_images(op, basis);
        ShellMatrices D{op.R, {}};
        double t = 0.0;
        for (std::size_t s = 0; s < basis.shells.size(); ++s) {
            if (image[s] != s) continue;
            const std::vector<double>& d = D.of(basis.shells[s]);
            const std::size_t size = static_cast<std::size_t>(basis.shells[s].size());
            for (std::size_t a = 0; a < size; ++a) t += d[a * size + a];
        }
        trace.push_back(t);
    }
    std::vector<int> count;
    for (int i = 0; i < group.order(); ++i) {
        double n = 0.0;
        for (std::size_t k = 0; k < trace.size(); ++k) n += group.character(i, k) * trace[k];
        count.push_back(static_cast<int>(std::lround(n / static_cast<double>(trace.size()))));
    }
    return count;
}

// The matrix of an operation in orbitals C: C^T S P C, and (below) products of matrices.
namespace {

Matrix product(const Matrix& A, bool ta, const Matrix& B, bool tb) {
    const std::size_t m = ta ? A.cols() : A.rows(), k = ta ? A.rows() : A.cols(), n = tb ? B.rows() : B.cols();
    Matrix C(m, n);
    if (m && n && k) gemm(ta, tb, m, n, k, 1.0, A.data(), A.cols(), B.data(), B.cols(), 0.0, C.data(), n);
    return C;
}

Matrix columns(const Matrix& A, const std::vector<std::size_t>& which) {
    Matrix B(A.rows(), which.size());
    for (std::size_t i = 0; i < A.rows(); ++i)
        for (std::size_t j = 0; j < which.size(); ++j) B(i, j) = A(i, which[j]);
    return B;
}

// U (U^T U)^(-1/2)
Matrix orthonormalised(const Matrix& U) {
    const Matrix S = product(U, true, U, false);
    const EigenResult e = symmetric_eigen(S);
    Matrix X(S.rows(), S.cols());
    for (std::size_t i = 0; i < S.rows(); ++i)
        for (std::size_t j = 0; j < S.cols(); ++j)
            for (std::size_t k = 0; k < S.cols(); ++k) {
                if (!(e.values[k] > 1.0e-6)) throw std::runtime_error("symmetry-adapted orbitals: linearly dependent");
                X(i, j) += e.vectors(i, k) * e.vectors(j, k) / std::sqrt(e.values[k]);
            }
    return product(U, false, X, false);
}

}  // namespace

AbelianGroup aligned_with_density(const AbelianGroup& group, const Molecule& mol, const BasisSet& basis, const RHFResult& scf) {
    if (!(group.linear || group.atom) || group.order() != (group.atom || group.name == "D2h" ? 8 : 4)) return group;
    const Matrix SC = product(scf.S, false, scf.C, false);
    const Matrix density = product(SC, true, product(scf.P, false, SC, false), false);
    double whole = 0.0;
    for (std::size_t i = 0; i < density.rows(); ++i)
        for (std::size_t j = 0; j < density.cols(); ++j) whole += density(i, j) * density(i, j);
    // 1 - <density | its mirror image> / <density | density> for the plane with this normal
    auto asymmetry = [&](const Axis3& normal) {
        AbelianOperation op;
        for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t j = 0; j < 3; ++j) op.R[i][j] = (i == j ? 1.0 : 0.0) - 2.0 * normal[i] * normal[j];
        op.permutation.resize(mol.atoms.size());
        std::iota(op.permutation.begin(), op.permutation.end(), 0);  // the plane contains the axis of the molecule
        const Matrix D = product(SC, true, apply_operation(op, basis, scf.C), false);
        const Matrix image = product(D, true, product(density, false, D, false), false);
        double s = 0.0;
        for (std::size_t i = 0; i < density.rows(); ++i)
            for (std::size_t j = 0; j < density.cols(); ++j) s += density(i, j) * image(i, j);
        return 1.0 - s / whole;
    };
    auto combine = [](const Axis3& a, const Axis3& b, double t) {
        const double c = std::cos(t), s = std::sin(t);
        return Axis3{c * a[0] + s * b[0], c * a[1] + s * b[1], c * a[2] + s * b[2]};
    };
    // the best normal on the circle through a and b: samples, then golden sections
    auto on_circle = [&](const Axis3& a, const Axis3& b, double from, double to, int samples) {
        const double step = (to - from) / samples;
        double best = from, value = asymmetry(combine(a, b, from));
        for (int i = 1; i < samples; ++i)
            if (const double v = asymmetry(combine(a, b, from + i * step)); v < value - 1.0e-9) {
                value = v;
                best = from + i * step;
            }
        double lo = best - step, hi = best + step;
        const double golden = 0.6180339887498949;
        double x1 = hi - golden * (hi - lo), x2 = lo + golden * (hi - lo), f1 = asymmetry(combine(a, b, x1)), f2 = asymmetry(combine(a, b, x2));
        while (hi - lo > 1.0e-8) {
            if (f1 < f2) {
                hi = x2;
                x2 = x1;
                f2 = f1;
                f1 = asymmetry(combine(a, b, x1 = hi - golden * (hi - lo)));
            } else {
                lo = x1;
                x1 = x2;
                f1 = f2;
                f2 = asymmetry(combine(a, b, x2 = lo + golden * (hi - lo)));
            }
        }
        return combine(a, b, 0.5 * (lo + hi));
    };
    constexpr double kSymmetric = 1.0e-8, kHalfPi = 1.5707963267948966;
    std::array<Axis3, 3> axes = group.axes;
    if (std::max({asymmetry(axes[0]), asymmetry(axes[1]), group.atom ? asymmetry(axes[2]) : 0.0}) < kSymmetric) return group;
    if (group.linear) {
        axes[0] = on_circle(axes[0], axes[1], 0.0, kHalfPi, 18);
        axes[1] = cross3(axes[2], axes[0]);
    } else {
        // an atom: the best plane of all directions, then the best one perpendicular to it
        Axis3 z = axes[2];
        double value = asymmetry(z);
        for (int i = 0; i < 100; ++i) {
            const double c = (i + 0.5) / 100.0, s = std::sqrt(1.0 - c * c), phi = 2.399963229728653 * i;
            const Axis3 a{s * std::cos(phi), s * std::sin(phi), c};
            if (const double v = asymmetry(a); v < value - 1.0e-9) {
                value = v;
                z = a;
            }
        }
        for (int pass = 0; pass < 12 && asymmetry(z) > kSymmetric; ++pass) {
            const Axis3 p = unit(without(std::fabs(z[0]) < 0.6 ? Axis3{1, 0, 0} : Axis3{0, 1, 0}, z)), q = cross3(z, p);
            z = unit(on_circle(z, pass % 2 ? p : q, -0.35, 0.35, 8));
        }
        const Axis3 p = unit(without(std::fabs(z[0]) < 0.6 ? Axis3{1, 0, 0} : Axis3{0, 1, 0}, z));
        axes[0] = on_circle(p, cross3(z, p), 0.0, kHalfPi, 18);
        axes[2] = z;
        axes[1] = cross3(axes[2], axes[0]);
    }
    AbelianGroup g = group_in_frame(mol, centred(mol), axes, std::max(kExactSymmetry, 2.0 * group.deviation() + 1.0e-9), nullptr);
    if (g.operations.size() != group.operations.size()) return group;
    g.point_group = group.point_group;
    g.linear = group.linear;
    g.atom = group.atom;
    name_group(g);
    return g;
}

AdaptedOrbitals adapted_orbitals(const AbelianGroup& group, const BasisSet& basis, const RHFResult& scf) {
    const std::size_t n = scf.C.cols(), h = group.irreps.size();
    const Matrix& C0 = scf.C;
    const Matrix SC = product(scf.S, false, C0, false);
    const auto in_mo = [&](const Matrix& M) { return product(C0, true, product(M, false, C0, false), false); };
    // the density and the Fock matrix in the basis of the SCF orbitals
    bool natural = scf.reference == "UHF";
    if (natural) {
        double d = 0.0;
        for (std::size_t i = 0; i < scf.Pa.rows(); ++i)
            for (std::size_t j = 0; j < scf.Pa.cols(); ++j) d = std::max(d, std::fabs(scf.Pa(i, j) - scf.Pb(i, j)));
        if (d < 1.0e-5) natural = false;  // the UHF solution is the RHF one
    }
    const Matrix density = product(SC, true, product(scf.P, false, SC, false), false);
    Matrix fock(n, n);
    if (natural) {
        Matrix F = scf.Fa;
        for (std::size_t i = 0; i < F.rows(); ++i)
            for (std::size_t j = 0; j < F.cols(); ++j) F(i, j) = 0.5 * (F(i, j) + scf.Fb(i, j));
        fock = in_mo(F);
    } else {
        for (std::size_t p = 0; p < n; ++p) fock(p, p) = scf.orbital_energies[p];
    }

    // D(R) in the SCF orbitals and the projectors on the representations
    std::vector<Matrix> D;
    for (const auto& op : group.operations) D.push_back(op.flips ? product(SC, true, apply_operation(op, basis, C0), false) : Matrix());
    auto projector = [&](std::size_t g) {
        Matrix P(n, n);
        for (std::size_t k = 0; k < D.size(); ++k) {
            const double f = group.character(static_cast<int>(g), k) / static_cast<double>(D.size());
            for (std::size_t p = 0; p < n; ++p) {
                if (group.operations[k].flips == 0) P(p, p) += f;
                else
                    for (std::size_t q = 0; q < n; ++q) P(p, q) += 0.5 * f * (D[k](p, q) + D[k](q, p));
            }
        }
        return P;
    };
    std::vector<Matrix> P;
    std::vector<int> dimension;
    int sum = 0;
    for (std::size_t g = 0; g < h; ++g) {
        P.push_back(projector(g));
        double t = 0.0;
        for (std::size_t p = 0; p < n; ++p) t += P.back()(p, p);
        dimension.push_back(static_cast<int>(std::lround(t)));
        sum += dimension.back();
    }
    if (sum != static_cast<int>(n)) throw std::runtime_error("symmetry-adapted orbitals: the orbital space is not symmetric");

    Matrix U(n, n);
    std::vector<int> irrep(n, -1);
    if (!natural) {
        // sets of orbitals that the operations mix (union-find); an orbital alone in its set keeps its number
        std::vector<std::size_t> root(n);
        std::iota(root.begin(), root.end(), std::size_t{0});
        auto find = [&](std::size_t p) {
            while (root[p] != p) p = root[p] = root[root[p]];
            return p;
        };
        for (const Matrix& M : D)
            if (M.rows())
                for (std::size_t p = 0; p < n; ++p)
                    for (std::size_t q = 0; q < p; ++q)
                        if (std::fabs(M(p, q)) > 0.1 || std::fabs(M(q, p)) > 0.1) root[find(p)] = find(q);
        std::vector<std::vector<std::size_t>> sets(n);
        for (std::size_t p = 0; p < n; ++p) sets[find(p)].push_back(p);
        const double top = 1000.0;  // the occupied orbitals stay before the others
        auto key = [&](std::size_t p) {
            const int occupation = static_cast<int>(p) < scf.n_beta ? 2 : (static_cast<int>(p) < scf.n_alpha ? 1 : 0);
            return scf.orbital_energies[p] - top * occupation;
        };
        auto adapt = [&](const std::vector<std::vector<std::size_t>>& groups) {
            U = Matrix(n, n);
            std::vector<int> count(h, 0);
            for (const auto& set : groups) {
                if (set.empty()) continue;
                const std::size_t m = set.size();
                std::vector<std::pair<double, std::pair<int, std::vector<double>>>> found;  // key, representation, coefficients
                for (std::size_t g = 0; g < h; ++g) {
                    Matrix p(m, m);
                    for (std::size_t i = 0; i < m; ++i)
                        for (std::size_t j = 0; j < m; ++j) p(i, j) = P[g](set[i], set[j]);
                    const EigenResult e = symmetric_eigen(p);
                    std::vector<std::size_t> which;
                    for (std::size_t k = 0; k < m; ++k)
                        if (e.values[k] > 0.5) which.push_back(k);
                    if (which.empty()) continue;
                    const Matrix Q = columns(e.vectors, which);
                    Matrix K(which.size(), which.size());
                    for (std::size_t a = 0; a < which.size(); ++a)
                        for (std::size_t b = 0; b < which.size(); ++b)
                            for (std::size_t i = 0; i < m; ++i) K(a, b) += Q(i, a) * key(set[i]) * Q(i, b);
                    const EigenResult k = symmetric_eigen(K);
                    const Matrix V = product(Q, false, k.vectors, false);
                    for (std::size_t a = 0; a < which.size(); ++a) {
                        std::vector<double> v(m);
                        for (std::size_t i = 0; i < m; ++i) v[i] = V(i, a);
                        found.push_back({k.values[a], {static_cast<int>(g), v}});
                    }
                }
                if (found.size() != m) return false;
                std::stable_sort(found.begin(), found.end(), [](const auto& a, const auto& b) { return a.first < b.first - 1.0e-7; });
                for (std::size_t a = 0; a < m; ++a) {
                    std::vector<double>& v = found[a].second.second;
                    std::size_t big = 0;  // sign: the largest coefficient positive
                    for (std::size_t i = 1; i < m; ++i)
                        if (std::fabs(v[i]) > std::fabs(v[big]) + 1.0e-6) big = i;
                    const double s = v[big] < 0.0 ? -1.0 : 1.0;
                    irrep[set[a]] = found[a].second.first;
                    ++count[static_cast<std::size_t>(found[a].second.first)];
                    for (std::size_t i = 0; i < m; ++i) U(set[i], set[a]) = s * v[i];
                }
            }
            return count == dimension;
        };
        if (!adapt(sets)) {
            std::vector<std::vector<std::size_t>> all(1);
            for (std::size_t p = 0; p < n; ++p) all[0].push_back(p);
            if (!adapt(all)) throw std::runtime_error("symmetry-adapted orbitals: the orbital space is not symmetric");
        }
    } else {
        struct Natural {
            double occupation, energy;
            int irrep;
            std::vector<double> v;
        };
        std::vector<Natural> found;
        for (std::size_t g = 0; g < h; ++g) {
            if (dimension[g] == 0) continue;
            const EigenResult e = symmetric_eigen(P[g]);
            std::vector<std::size_t> which;
            for (std::size_t k = n - static_cast<std::size_t>(dimension[g]); k < n; ++k) which.push_back(k);
            const Matrix Q = columns(e.vectors, which);
            const EigenResult o = symmetric_eigen(product(Q, true, product(density, false, Q, false), false));
            Matrix V = product(Q, false, o.vectors, false);
            const std::size_t m = which.size();
            for (std::size_t a = 0; a < m;) {  // equal occupations: the averaged Fock matrix
                std::size_t b = a + 1;
                while (b < m && o.values[b] - o.values[a] < 1.0e-6) ++b;
                std::vector<std::size_t> range(b - a);
                std::iota(range.begin(), range.end(), a);
                const Matrix W = columns(V, range);
                const EigenResult f = symmetric_eigen(product(W, true, product(fock, false, W, false), false));
                const Matrix X = product(W, false, f.vectors, false);
                for (std::size_t k = 0; k < range.size(); ++k) {
                    Natural orbital{o.values[a + k], f.values[k], static_cast<int>(g), std::vector<double>(n)};
                    for (std::size_t p = 0; p < n; ++p) orbital.v[p] = X(p, k);
                    found.push_back(std::move(orbital));
                }
                a = b;
            }
        }
        // occupied classes first (occupation above 1.5, 0.5, below), within a class by the energy for occupations 2, 1, 0
        std::stable_sort(found.begin(), found.end(), [](const Natural& a, const Natural& b) {
            if (std::fabs(a.occupation - b.occupation) > 1.0e-6) return a.occupation > b.occupation;
            return a.energy < b.energy - 1.0e-7;
        });
        for (std::size_t a = 0; a < n; ++a) {
            std::size_t big = 0;
            for (std::size_t p = 1; p < n; ++p)
                if (std::fabs(found[a].v[p]) > std::fabs(found[a].v[big]) + 1.0e-6) big = p;
            const double s = found[a].v[big] < 0.0 ? -1.0 : 1.0;
            irrep[a] = found[a].irrep;
            for (std::size_t p = 0; p < n; ++p) U(p, a) = s * found[a].v[p];
        }
    }
    // Remove what is left of other representations (noise of the SCF, small asymmetries), then orthonormalise.
    Matrix clean(n, n);
    for (std::size_t g = 0; g < h; ++g) {
        std::vector<std::size_t> which;
        for (std::size_t p = 0; p < n; ++p)
            if (irrep[p] == static_cast<int>(g)) which.push_back(p);
        if (which.empty()) continue;
        const Matrix V = orthonormalised(product(P[g], false, columns(U, which), false));
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t a = 0; a < which.size(); ++a) clean(p, which[a]) = V(p, a);
    }
    U = orthonormalised(clean);

    AdaptedOrbitals r;
    r.natural = natural;
    r.irrep = irrep;
    r.C = product(C0, false, U, false);
    const Matrix FU = product(U, true, product(fock, false, U, false), false), NU = product(U, true, product(density, false, U, false), false);
    r.scf_orbital.assign(n, -1);
    for (std::size_t p = 0; p < n; ++p) {
        r.energies.push_back(FU(p, p));
        r.occupations.push_back(NU(p, p));
        for (std::size_t q = 0; q < n; ++q)
            if (std::fabs(U(q, p)) > 0.99) r.scf_orbital[p] = static_cast<int>(q);
        if (r.scf_orbital[p] != static_cast<int>(p)) r.turned = true;
    }
    for (int s = 0; s < 2; ++s) {
        const Matrix& Cs = s ? scf.beta_orbitals() : scf.C;
        std::vector<std::size_t> occupied(static_cast<std::size_t>(s ? scf.n_beta : scf.n_alpha));
        std::iota(occupied.begin(), occupied.end(), std::size_t{0});
        r.occupied[s] = product(r.C, true, product(scf.S, false, columns(Cs, occupied), false), false);
    }
    return r;
}

}  // namespace psilab
