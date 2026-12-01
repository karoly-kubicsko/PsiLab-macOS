//
//  HydrogenSummaryView.swift
//  MacQC
//
//  ΨLab 25.0: the Summary tab of the opening window: the Schrödinger equation of the hydrogen atom
//  and its analytic solution (after the lecture notes Theoretical Chemistry, sections 1.5–1.6):
//  the Hamiltonian (SI and atomic units), the whole equation in spherical coordinates, the
//  separation ψ = R(r) Y_l^m(ϑ, φ), the radial equation, the energy levels E_n = −1/(2n²) E_h, the
//  quantum numbers and the degeneracy, the eigenfunctions in general and in closed form up to
//  n = 3 (complex and real), and the real combinations of the complex functions.
//

import SwiftUI

struct HydrogenSummaryView: View {
    var model: AppModel

    var body: some View {
        ScrollView {
            VStack(alignment: .leading, spacing: 18) {
                VStack(alignment: .leading, spacing: 4) {
                    Text("Hydrogen atom · analytic solution of the Schrödinger equation")
                        .font(.title2.weight(.semibold))
                    Text("Job: Exact solution of the Schrödinger equation · Method: Analytical solution. Atomic units (bohr, hartree), the nucleus fixed (infinite mass), Z = 1. Methods ▸ Analytic shows the spectrum, the radial functions, the directional diagrams and the |ψ|² surfaces up to n = 10. Another job and method of the sidebar (e.g. Energy with HF) compute the H atom numerically in a basis set.")
                        .font(.callout)
                        .foregroundStyle(.secondary)
                        .fixedSize(horizontal: false, vertical: true)
                }

                numericalComparison

                GlassGroup(spacing: 14) {
                    HStack(spacing: 14) {
                        EnergyCard(title: "Ground state E₁ (1s)", value: -0.5)
                        EnergyCard(title: "Ionisation energy", value: 0.5)
                        EnergyCard(title: "First excitation 1s → 2p", value: 0.375)
                        EnergyCard(title: "Ground state (eV)", value: -0.5 * HydrogenSpectrum.hartreeToEV, decimals: 4, unit: "eV")
                    }
                }

                section("Hamiltonian") {
                    note("The electron moves in the Coulomb field of the proton. In SI units:")
                    equation(#"\hat{H} = \hat{T} + \hat{V} = -\frac{\hbar^2}{2m_\mathrm{e}}\Delta - \frac{e^2}{4\pi\varepsilon_0 r}"#)
                    note("In atomic units (ℏ = mₑ = e = 4πε₀ = 1; lengths in bohr a₀ = 0.529177 Å, energies in hartree E_h = 27.2114 eV):")
                    equation(#"\hat{H} = -\frac{1}{2}\Delta - \frac{1}{r}"#)
                }

                section("The Schrödinger equation") {
                    equation(#"\hat{H}\Psi(r,\vartheta,\varphi) = E\,\Psi(r,\vartheta,\varphi)"#)
                    note("In spherical coordinates (x = r sin ϑ cos φ, y = r sin ϑ sin φ, z = r cos ϑ) the whole equation reads")
                    equation(#"-\frac{1}{2}\left[\frac{1}{r^2}\frac{\partial}{\partial r}\left(r^2\frac{\partial\Psi}{\partial r}\right) + \frac{1}{r^2\,\mathrm{sin}\,\vartheta}\frac{\partial}{\partial\vartheta}\left(\mathrm{sin}\,\vartheta\frac{\partial\Psi}{\partial\vartheta}\right) + \frac{1}{r^2\,\mathrm{sin}^2\vartheta}\frac{\partial^2\Psi}{\partial\varphi^2}\right] - \frac{1}{r}\Psi = E\,\Psi"#)
                    note("With the operator of the square of the angular momentum")
                    equation(#"\hat{l}^2 = -\hbar^2\left[\frac{1}{\mathrm{sin}\,\vartheta}\frac{\partial}{\partial\vartheta}\left(\mathrm{sin}\,\vartheta\frac{\partial}{\partial\vartheta}\right) + \frac{1}{\mathrm{sin}^2\vartheta}\frac{\partial^2}{\partial\varphi^2}\right],\qquad \hat{l}_z = -i\hbar\frac{\partial}{\partial\varphi}"#)
                    note("the Hamiltonian is")
                    equation(#"\hat{H} = -\frac{1}{2}\left[\frac{\partial^2}{\partial r^2} + \frac{2}{r}\frac{\partial}{\partial r} - \frac{\hat{l}^2}{r^2}\right] - \frac{1}{r}"#)
                }

                section("Separation of the variables") {
                    note("Ĥ commutes with l̂² and l̂_z, which act on ϑ and φ only, so the three operators have common eigenfunctions:")
                    equation(#"\left[\hat{H},\hat{l}^2\right] = 0,\qquad \left[\hat{H},\hat{l}_z\right] = 0\qquad \Rightarrow \qquad \Psi(r,\vartheta,\varphi) = R(r)\,Y_l^m(\vartheta,\varphi)"#)
                    equation(#"\hat{l}^2\,Y_l^m = l(l+1)\hbar^2\,Y_l^m,\qquad \hat{l}_z\,Y_l^m = m\hbar\,Y_l^m"#)
                    note("What is left is an equation for the radial function, with the effective potential V_{eff} (Coulomb attraction and, for l ≠ 0, the centrifugal term):")
                    equation(#"\left[-\frac{1}{2}\frac{d^2}{dr^2} - \frac{1}{r}\frac{d}{dr} + \frac{l(l+1)}{2r^2} - \frac{1}{r}\right]R(r) = E\,R(r),\qquad V_{\mathrm{eff}}(r) = -\frac{1}{r} + \frac{l(l+1)}{2r^2}"#)
                }

                section("Energy levels and quantum numbers") {
                    equation(#"E_n = -\frac{1}{2n^2}\,E_\mathrm{h}"#)
                        .padding(10)
                        .overlay(RoundedRectangle(cornerRadius: 6).strokeBorder(Color.secondary.opacity(0.5)))
                    HStack(alignment: .top, spacing: 40) {
                        VStack(alignment: .leading, spacing: 8) {
                            equation(#"n = 1, 2, 3, \ldots"#)
                            equation(#"l = 0, 1, 2, \ldots, n-1"#)
                            equation(#"m = -l, -l+1, \ldots, 0, \ldots, l-1, l"#)
                        }
                        VStack(alignment: .leading, spacing: 8) {
                            Text("principal quantum number: the energy")
                            Text("angular-momentum quantum number: |l| = √(l(l+1)) ℏ")
                            LaTeX.text("magnetic quantum number: l_z = mℏ", size: 12)
                        }
                        .font(.callout)
                        .foregroundStyle(.secondary)
                        .padding(.top, 2)
                    }
                    note("The energy depends on n only: every level is n²-fold degenerate (m: spherical symmetry, as in every atom; l: the symmetry of the 1/r potential, only in hydrogen):")
                    equation(#"\sum_{l=0}^{n-1}(2l+1) = n^2"#)
                    energyTable
                    note("Spectral lines: ΔE = E(n₂) − E(n₁) = ½(1/n₁² − 1/n₂²) E_h, the Bohr (Rydberg) formula 1/λ = R_H (1/n₁² − 1/n₂²): Lyman (n₁ = 1, UV), Balmer (n₁ = 2, visible), Paschen (n₁ = 3, IR), … (Methods ▸ Analytic).")
                }

                section("Eigenfunctions") {
                    // 26.0: as the lecture notes (p. 31): R_nl and Y_l^m unnormalised, N the normalisation
                    equation(#"\Psi_{nlm}(r,\vartheta,\varphi) = N\,R_{nl}(r)\,Y_l^m(\vartheta,\varphi) = N\,r^l L_{nl}(r)\,e^{-r/n}\,P_l^{|m|}(\mathrm{cos}\,\vartheta)\,e^{im\varphi}"#)
                    equation(#"R_{nl}(r) = \left(\frac{2r}{n}\right)^l e^{-r/n}\,L_{n-l-1}^{2l+1}\left(\frac{2r}{n}\right),\qquad Y_l^m(\vartheta,\varphi) = P_l^{|m|}(\mathrm{cos}\,\vartheta)\,e^{im\varphi}"#)
                    note("N, the normalisation factor, follows from ∫|Ψ|² dV = ∫∫∫ |Ψ|² r² sin ϑ dr dϑ dφ = 1; it is the product of the radial and the angular factor:")
                    equation(#"N = N_{nl}\,N_{lm},\qquad N_{nl} = \sqrt{\left(\frac{2}{n}\right)^3\frac{(n-l-1)!}{2n\,(n+l)!}},\qquad N_{lm} = \sqrt{\frac{2l+1}{4\pi}\,\frac{(l-|m|)!}{(l+|m|)!}}"#)
                    note("N_{nl}R_{nl}(r) is the normalised radial function (∫ N_{nl}²R_{nl}² r² dr = 1; Methods ▸ Analytic plots it) and N_{lm}Y_l^m the normalised spherical harmonic (∫ |N_{lm}Y_l^m|² sin ϑ dϑ dφ = 1).")
                    note("with the associated Laguerre polynomials (degree n − l − 1: n − l − 1 radial nodes) and the associated Legendre functions (l angular nodes):")
                    equation(#"L_k^{\alpha}(\rho) = \sum_{j=0}^{k}(-1)^j\frac{(k+\alpha)!}{(k-j)!\,(\alpha+j)!\,j!}\,\rho^j,\qquad P_l^{|m|}(x) = \left(1-x^2\right)^{|m|/2}\frac{d^{|m|}}{dx^{|m|}}P_l(x)"#)
                    note("e^{−r/n}: orbitals of larger n fall off more slowly; r^l: for l ≠ 0 the function vanishes at the nucleus. The phase convention of the lecture notes (no Condon–Shortley factor (−1)^m) is used throughout.")
                    Text("The eigenfunctions up to n = 3 (cf. the lecture notes, p. 32)")
                        .font(.headline)
                        .padding(.top, 6)
                    formulaTable(n: 3, real: false)
                    Text("Ψ₃₀₀ is normalised with 1/(81√(3π)); the lecture notes print 2/(81√(3π)), whose square integrates to 4.")
                        .font(.caption)
                        .foregroundStyle(.secondary)
                }

                section("Real functions") {
                    note("The functions with m ≠ 0 are complex (e^{imφ}); their directional diagrams cannot be drawn. Degenerate functions can be combined: the real combinations have the same energy and point along the axes (p. 38):")
                    equation(#"np_z = np_0,\qquad np_x = \frac{1}{\sqrt{2}}\left(np_{+1} + np_{-1}\right),\qquad np_y = \frac{1}{i\sqrt{2}}\left(np_{+1} - np_{-1}\right)"#)
                    equation(#"nd_{xz} = \frac{1}{\sqrt{2}}\left(nd_{+1} + nd_{-1}\right),\quad nd_{yz} = \frac{1}{i\sqrt{2}}\left(nd_{+1} - nd_{-1}\right),\quad nd_{x^2-y^2} = \frac{1}{\sqrt{2}}\left(nd_{+2} + nd_{-2}\right),\quad nd_{xy} = \frac{1}{i\sqrt{2}}\left(nd_{+2} - nd_{-2}\right)"#)
                    note("In general (m > 0: cos mφ, m < 0: sin |m|φ):")
                    equation(#"S_l^{+|m|} = \frac{1}{\sqrt{2}}\left(Y_l^{|m|} + Y_l^{-|m|}\right),\qquad S_l^{-|m|} = \frac{1}{i\sqrt{2}}\left(Y_l^{|m|} - Y_l^{-|m|}\right)"#)
                    formulaTable(n: 3, real: true)
                }

                section("Angular momentum") {
                    note("The eigenfunctions are also eigenfunctions of l̂² (eigenvalue l(l+1)ℏ²) and of l̂_z (mℏ). For s functions the angular momentum is zero: the electron does not “orbit” the nucleus.")
                    angularMomentumTable
                }
            }
            .padding(20)
            .frame(maxWidth: .infinity, alignment: .leading)
        }
    }

    // MARK: Pieces

    /// 25.0: the H atom computed numerically (the launch run, or any later H-atom calculation)
    /// against the exact ground-state energy.
    @ViewBuilder
    private var numericalComparison: some View {
        if let out = model.result, out.isGeneral, out.input.molecule == "H", let hf = out.rhf {
            let error = hf.totalEnergy - (-0.5)
            Label {
                LaTeX.text(String(format: "Numerical %@/%@ (the last numerical calculation of the H atom): E = %.10f E_h; exact E_1 = −0.5 E_h; basis-set error %+.3e E_h (%.4f kcal/mol).",
                                  out.referenceLabel, out.input.basis, hf.totalEnergy, error, error * 627.5094740631), size: 12)
                    .textSelection(.enabled)
                    .fixedSize(horizontal: false, vertical: true)
            } icon: {
                Image(systemName: "equal.circle")
                    .foregroundStyle(Color.accentColor)
            }
            .padding(10)
            .background(Color.accentColor.opacity(0.08), in: RoundedRectangle(cornerRadius: 8))
        }
    }

    private func section<Content: View>(_ title: String, @ViewBuilder content: () -> Content) -> some View {
        VStack(alignment: .leading, spacing: 10) {
            SectionTitle(title)
            VStack(alignment: .leading, spacing: 10) {
                content()
            }
            .frame(maxWidth: .infinity, alignment: .leading)
            .dataPanel()
        }
    }

    /// A remark; "_x", "_{…}", "^x", "^{…}" are drawn as sub- and superscripts (26.0: they showed as
    /// written).
    private func note(_ text: String) -> some View {
        LaTeX.text(text, size: 12)
            .foregroundStyle(.secondary)
            .fixedSize(horizontal: false, vertical: true)
            .textSelection(.enabled)
    }

    /// A displayed equation; a wide one scrolls sideways in a narrow window.
    /// 26.0: one size for every equation of the page (the 10-pt LaTeX document scaled to the screen)
    static let equationSize: CGFloat = 17

    private func equation(_ latex: String, size: CGFloat = HydrogenSummaryView.equationSize) -> some View {
        ScrollView(.horizontal, showsIndicators: false) {
            MathView(latex, size: size)
                .padding(.vertical, 4)
                .padding(.horizontal, 8)
        }
        .accessibilityLabel(latex)
    }

    private var energyTable: some View {
        Grid(alignment: .trailing, horizontalSpacing: 22, verticalSpacing: 4) {
            GridRow {
                Text("n")
                LaTeX.text("E_n (E_h)", size: 10, weight: .semibold)
                LaTeX.text("E_n (eV)", size: 10, weight: .semibold)
                LaTeX.text("E_n (cm⁻¹)", size: 10, weight: .semibold)
                Text("degeneracy n²")
                Text("functions").gridColumnAlignment(.leading)
            }
            .font(.caption.weight(.semibold))
            .foregroundStyle(.secondary)
            Divider().gridCellUnsizedAxes(.horizontal)
            ForEach(1...HydrogenOrbital.maxN, id: \.self) { n in
                let e = -0.5 / Double(n * n)
                GridRow {
                    Text("\(n)")
                    Text(String(format: "%.6f", e))
                    Text(String(format: "%.4f", e * HydrogenSpectrum.hartreeToEV))
                    Text(String(format: "%.2f", e * HydrogenSpectrum.hartreeToCm))
                    Text("\(n * n)")
                    Text((0..<n).map { "\(n)" + HydrogenOrbital.letter($0) }.joined(separator: " "))
                        .gridColumnAlignment(.leading)
                        .foregroundStyle(.secondary)
                }
                .monospacedDigit()
            }
        }
        .font(.callout)
        .textSelection(.enabled)
    }

    private func formulaTable(n: Int, real: Bool) -> some View {
        let functions = (1...n).flatMap { HydrogenOrbital.shell($0, real: real) }
        return Grid(alignment: .leading, horizontalSpacing: 24, verticalSpacing: 8) {
            ForEach(functions) { o in
                GridRow {
                    LaTeX.text(o.latexName, size: 15)
                        .frame(minWidth: 70, alignment: .leading)
                    ScrollView(.horizontal, showsIndicators: false) {
                        MathView(HydrogenFormula.latex(o), size: HydrogenSummaryView.equationSize)
                    }
                }
            }
        }
    }

    private var angularMomentumTable: some View {
        let functions = (1...3).flatMap { HydrogenOrbital.shell($0, real: false) }
        return Grid(alignment: .center, horizontalSpacing: 26, verticalSpacing: 3) {
            GridRow {
                Text("orbital")
                Text("l")
                Text("m")
                Text("λ = l(l+1) (ℏ²)")
                LaTeX.text("l_z = m (ℏ)", size: 10, weight: .semibold)
            }
            .font(.caption.weight(.semibold))
            .foregroundStyle(.secondary)
            Divider().gridCellUnsizedAxes(.horizontal)
            ForEach(functions) { o in
                GridRow {
                    LaTeX.text(o.latexName, size: 13)
                    Text("\(o.l)")
                    Text("\(o.m)")
                    Text("\(o.l * (o.l + 1))")
                    Text("\(o.m)")
                }
                .monospacedDigit()
            }
        }
        .font(.callout)
    }
}
