//
//  HydrogenSummaryView.swift
//  PsiLab
//
//  ΨLab 25.0: the Summary tab of the opening window: the Schrödinger equation of the hydrogen atom
//  and its analytic solution:
//  the Hamiltonian (SI and atomic units), the whole equation in spherical coordinates, the
//  separation ψ = R(r) Y_l^m(ϑ, φ), the radial equation, the energy levels E_n = −1/(2n²) E_h, the
//  quantum numbers and the degeneracy, the eigenfunctions in general and in closed form up to
//  n = 3 (complex and real), and the real combinations of the complex functions.
//  27.0: the hydrogen-like ions He⁺ … Ar¹⁷⁺ (nuclear charge Z of the sidebar): every equation with Z,
//  the closed forms of the ion, the scaling r → Zr, the reduced mass and the Dirac energy of the ion.
//

import SwiftUI

struct HydrogenSummaryView: View {
    var model: AppModel

    /// 27.0: the nuclear charge (1: H; 2: He⁺; …)
    private var Z: Int { model.hydrogenZ }
    /// "Z" written in the equations: nothing for hydrogen ("1/r"), else the number ("2/r")
    private var zNum: String { Z == 1 ? "1" : "\(Z)" }
    private var ion: String { IonData.title(Z: Z) }

    var body: some View {
        ScrollView {
            VStack(alignment: .leading, spacing: 18) {
                VStack(alignment: .leading, spacing: 4) {
                    Text(Z == 1 ? "Hydrogen atom · analytic solution of the Schrödinger equation"
                         : "\(ion) ion (hydrogen-like, Z = \(Z)) · analytic solution of the Schrödinger equation")
                        .font(.title2.weight(.semibold))
                    Text(Z == 1
                         ? "Job: Exact solution of the Schrödinger equation · Method: Analytic Solution. Atomic units (bohr, hartree), the nucleus fixed (infinite mass), Z = 1. Methods ▸ Analytic shows the spectrum, the radial functions, the directional diagrams and the |ψ|² surfaces up to n = 10. Another job and method of the sidebar (e.g. Energy with HF) compute the H atom numerically in a basis set."
                         : "Job: Exact solution of the Schrödinger equation · Method: Analytic Solution. \(IonData.name(Z: Z).capitalized) with charge +\(Z - 1) has one electron: a hydrogen-like ion, solved exactly as the H atom with the nuclear charge Z = \(Z). Atomic units (bohr, hartree), the nucleus fixed (infinite mass), non-relativistic. Methods ▸ Analytic shows the spectrum, the radial functions, the directional diagrams and the |ψ|² surfaces up to n = 10. Another job and method of the sidebar (e.g. Energy with HF) compute \(ion) numerically in a basis set.")
                        .font(.callout)
                        .foregroundStyle(.secondary)
                        .fixedSize(horizontal: false, vertical: true)
                }

                numericalComparison

                GlassGroup(spacing: 14) {
                    HStack(spacing: 14) {
                        let z2 = Double(Z * Z)
                        EnergyCard(title: "Ground state E₁ (1s)", value: -0.5 * z2)
                        EnergyCard(title: "Ionisation energy", value: 0.5 * z2)
                        EnergyCard(title: "First excitation 1s → 2p", value: 0.375 * z2)
                        EnergyCard(title: "Ground state (eV)", value: -0.5 * z2 * HydrogenSpectrum.hartreeToEV, decimals: Z > 9 ? 2 : 4, unit: "eV")
                    }
                }

                section("Hamiltonian") {
                    if Z == 1 {
                        note("The electron moves in the Coulomb field of the proton. In SI units:")
                        equation(#"\hat{H} = \hat{T} + \hat{V} = -\frac{\hbar^2}{2m_\mathrm{e}}\Delta - \frac{e^2}{4\pi\varepsilon_0 r}"#)
                    } else {
                        note("The electron moves in the Coulomb field of the nucleus of charge Ze (Z = \(Z)). In SI units:")
                        equation(#"\hat{H} = \hat{T} + \hat{V} = -\frac{\hbar^2}{2m_\mathrm{e}}\Delta - \frac{Ze^2}{4\pi\varepsilon_0 r}"#)
                    }
                    note("In atomic units (ℏ = mₑ = e = 4πε₀ = 1; lengths in bohr a₀ = 0.529177 Å, energies in hartree E_h = 27.2114 eV):")
                    equation(Z == 1 ? #"\hat{H} = -\frac{1}{2}\Delta - \frac{1}{r}"#
                             : #"\hat{H} = -\frac{1}{2}\Delta - \frac{Z}{r} = -\frac{1}{2}\Delta - \frac{"# + zNum + "}{r}")
                }

                section("The Schrödinger equation") {
                    equation(#"\hat{H}\Psi(r,\vartheta,\varphi) = E\,\Psi(r,\vartheta,\varphi)"#)
                    note("In spherical coordinates (x = r sin ϑ cos φ, y = r sin ϑ sin φ, z = r cos ϑ) the whole equation reads")
                    equation(#"-\frac{1}{2}\left[\frac{1}{r^2}\frac{\partial}{\partial r}\left(r^2\frac{\partial\Psi}{\partial r}\right) + \frac{1}{r^2\sin\vartheta}\frac{\partial}{\partial\vartheta}\left(\sin\vartheta\frac{\partial\Psi}{\partial\vartheta}\right) + \frac{1}{r^2\sin^2\vartheta}\frac{\partial^2\Psi}{\partial\varphi^2}\right] - \frac{"# + zSymbol + #"}{r}\Psi = E\,\Psi"#)
                    note("With the operator of the square of the angular momentum")
                    equation(#"\hat{l}^2 = -\hbar^2\left[\frac{1}{\sin\vartheta}\frac{\partial}{\partial\vartheta}\left(\sin\vartheta\frac{\partial}{\partial\vartheta}\right) + \frac{1}{\sin^2\vartheta}\frac{\partial^2}{\partial\varphi^2}\right],\qquad \hat{l}_z = -\mathrm{i}\hbar\frac{\partial}{\partial\varphi}"#)
                    note("the Hamiltonian is")
                    equation(#"\hat{H} = -\frac{1}{2}\left[\frac{\partial^2}{\partial r^2} + \frac{2}{r}\frac{\partial}{\partial r} - \frac{\hat{l}^2}{r^2}\right] - \frac{"# + zSymbol + "}{r}")
                }

                section("Separation of the variables") {
                    note("Ĥ commutes with l̂² and l̂_z, which act on ϑ and φ only, so the three operators have common eigenfunctions:")
                    equation(#"\left[\hat{H},\hat{l}^2\right] = 0,\qquad \left[\hat{H},\hat{l}_z\right] = 0\qquad \Rightarrow \qquad \Psi(r,\vartheta,\varphi) = R(r)\,Y_\mathrm{l}^\mathrm{m}(\vartheta,\varphi)"#)
                    equation(#"\hat{l}^2\,Y_\mathrm{l}^\mathrm{m} = \mathrm{l}(\mathrm{l}+1)\hbar^2\,Y_\mathrm{l}^\mathrm{m},\qquad \hat{l}_z\,Y_\mathrm{l}^\mathrm{m} = \mathrm{m}\hbar\,Y_\mathrm{l}^\mathrm{m}"#)
                    note("What is left is an equation for the radial function, with the effective potential V_{eff} (Coulomb attraction and, for l ≠ 0, the centrifugal term):")
                    equation(#"\left[-\frac{1}{2}\frac{\mathrm{d}^2}{\mathrm{d}r^2} - \frac{1}{r}\frac{\mathrm{d}}{\mathrm{d}r} + \frac{\mathrm{l}(\mathrm{l}+1)}{2r^2} - \frac{"# + zSymbol + #"}{r}\right]R(r) = E\,R(r),\qquad V_{\mathrm{eff}}(r) = -\frac{"# + zSymbol + #"}{r} + \frac{\mathrm{l}(\mathrm{l}+1)}{2r^2}"#)
                }

                section("Energy levels and quantum numbers") {
                    equation(Z == 1 ? #"E_\mathrm{n} = -\frac{1}{2\mathrm{n}^2}\,E_\mathrm{h}"#
                             : #"E_\mathrm{n} = -\frac{Z^2}{2\mathrm{n}^2}\,E_\mathrm{h} = -\frac{"# + "\(Z * Z)" + #"}{2\mathrm{n}^2}\,E_\mathrm{h}"#)
                        .padding(10)
                        .overlay(RoundedRectangle(cornerRadius: 6).strokeBorder(Color.secondary.opacity(0.5)))
                    HStack(alignment: .top, spacing: 40) {
                        VStack(alignment: .leading, spacing: 8) {
                            equation(#"\mathrm{n} = 1, 2, 3, \ldots"#)
                            equation(#"\mathrm{l} = 0, 1, 2, \ldots, \mathrm{n}-1"#)
                            equation(#"\mathrm{m} = -\mathrm{l}, -\mathrm{l}+1, \ldots, 0, \ldots, \mathrm{l}-1, \mathrm{l}"#)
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
                    note(Z == 1
                         ? "The energy depends on n only: every level is n²-fold degenerate (m: spherical symmetry, as in every atom; l: the symmetry of the 1/r potential, only in hydrogen):"
                         : "The energy depends on n only: every level is n²-fold degenerate (m: spherical symmetry, as in every atom; l: the symmetry of the pure −Z/r potential, only with one electron — in many-electron atoms the other electrons screen the nucleus and the levels of one n split by l):")
                    equation(#"\sum_{\mathrm{l}=0}^{\mathrm{n}-1}(2\mathrm{l}+1) = \mathrm{n}^2"#)
                    energyTable
                    note(Z == 1 ? "Spectral lines: ΔE = E(n₂) − E(n₁) = ½(1/n₁² − 1/n₂²) E_h, the Bohr (Rydberg) formula 1/λ = R_H (1/n₁² − 1/n₂²): Lyman (n₁ = 1, UV), Balmer (n₁ = 2, visible), Paschen (n₁ = 3, IR), … (Methods ▸ Analytic)." : ionSpectralNote)
                }

                section("Eigenfunctions") {
                    // 26.0: R_nl and Y_l^m unnormalised, N the normalisation
                    // 29.0: e^{−Zr/n} for the ions (this line printed e^{−r/n} for every Z)
                    equation(#"\Psi_{\mathrm{nlm}}(r,\vartheta,\varphi) = N\,R_{\mathrm{nl}}(r)\,Y_\mathrm{l}^\mathrm{m}(\vartheta,\varphi) = N\,r^\mathrm{l} L_{\mathrm{nl}}(r)\,e^{-"# + (Z == 1 ? "" : "Z") + #"r/\mathrm{n}}\,P_\mathrm{l}^{|\mathrm{m}|}(\cos\vartheta)\,e^{\mathrm{im}\varphi}"#)
                    if Z == 1 {
                        equation(#"R_{\mathrm{nl}}(r) = \left(\frac{2r}{\mathrm{n}}\right)^\mathrm{l} e^{-r/\mathrm{n}}\,L_{\mathrm{n}-\mathrm{l}-1}^{2\mathrm{l}+1}\left(\frac{2r}{\mathrm{n}}\right),\qquad Y_\mathrm{l}^\mathrm{m}(\vartheta,\varphi) = P_\mathrm{l}^{|\mathrm{m}|}(\cos\vartheta)\,e^{\mathrm{im}\varphi}"#)
                    } else {
                        equation(#"R_{\mathrm{nl}}(r) = \left(\frac{2Zr}{\mathrm{n}}\right)^\mathrm{l} e^{-Zr/\mathrm{n}}\,L_{\mathrm{n}-\mathrm{l}-1}^{2\mathrm{l}+1}\left(\frac{2Zr}{\mathrm{n}}\right),\qquad Y_\mathrm{l}^\mathrm{m}(\vartheta,\varphi) = P_\mathrm{l}^{|\mathrm{m}|}(\cos\vartheta)\,e^{\mathrm{im}\varphi}"#)
                    }
                    note("N, the normalisation factor, follows from ∫|Ψ|² dV = ∫∫∫ |Ψ|² r² sin ϑ dr dϑ dφ = 1; it is the product of the radial and the angular factor:")
                    equation(#"N = N_{\mathrm{nl}}\,N_{\mathrm{lm}},\qquad N_{\mathrm{nl}} = \sqrt{\left(\frac{2"# + (Z == 1 ? "" : "Z") + #"}{\mathrm{n}}\right)^3\frac{(\mathrm{n}-\mathrm{l}-1)!}{2\mathrm{n}\,(\mathrm{n}+\mathrm{l})!}},\qquad N_{\mathrm{lm}} = \sqrt{\frac{2\mathrm{l}+1}{4\pi}\,\frac{(\mathrm{l}-|\mathrm{m}|)!}{(\mathrm{l}+|\mathrm{m}|)!}}"#)
                    note("N_{nl}R_{nl}(r) is the normalised radial function (∫ N_{nl}²R_{nl}² r² dr = 1; Methods ▸ Analytic plots it) and N_{lm}Y_l^m the normalised spherical harmonic (∫ |N_{lm}Y_l^m|² sin ϑ dϑ dφ = 1).")
                    note("with the associated Laguerre polynomials (degree n − l − 1: n − l − 1 radial nodes) and the associated Legendre functions (l angular nodes):")
                    equation(#"L_k^{\alpha}(\rho) = \sum_{j=0}^{k}(-1)^j\frac{(k+\alpha)!}{(k-j)!\,(\alpha+j)!\,j!}\,\rho^j,\qquad P_\mathrm{l}^{|\mathrm{m}|}(x) = (1-x^2)^{|\mathrm{m}|/2}\,\frac{\mathrm{d}^{|\mathrm{m}|}}{\mathrm{d}x^{|\mathrm{m}|}}P_\mathrm{l}(x)"#)
                    note(Z == 1
                         ? "e^{−r/n}: orbitals of larger n fall off more slowly; r^l: for l ≠ 0 the function vanishes at the nucleus. The functions are written without the Condon–Shortley phase factor (−1)^m throughout."
                         : "e^{−Zr/n}: orbitals of larger n fall off more slowly, those of larger Z faster; r^l: for l ≠ 0 the function vanishes at the nucleus. The functions are written without the Condon–Shortley phase factor (−1)^m throughout.")
                    Text(Z == 1 ? "The eigenfunctions up to n = 3" : "The eigenfunctions of \(ion) up to n = 3 (Z = \(Z) inserted)")
                        .font(.headline)
                        .padding(.top, 6)
                    formulaTable(n: 3, real: false)
                    if Z > 1 {
                        // 29.0: with real sub- and superscripts (a plain Text showed "Z^{3/2}", "ψ_{nlm}")
                        note("Every function is that of hydrogen with r → Zr and the factor Z^{3/2} = \(String(format: "%.4g", pow(Double(Z), 1.5))) (normalisation): Ψ_{nlm}(Z; r) = Z^{3/2} Ψ_{nlm}(1; Zr).")
                    }
                }

                section("Real functions") {
                    note("The functions with m ≠ 0 are complex (e^{imφ}); their directional diagrams cannot be drawn. Degenerate functions can be combined: the real combinations have the same energy and point along the axes:")
                    equation(#"\mathrm{np}_z = \mathrm{np}_0,\qquad \mathrm{np}_x = \frac{1}{\sqrt{2}}\left(\mathrm{np}_{+1} + \mathrm{np}_{-1}\right),\qquad \mathrm{np}_y = \frac{1}{\mathrm{i}\sqrt{2}}\left(\mathrm{np}_{+1} - \mathrm{np}_{-1}\right)"#)
                    equation(#"\mathrm{nd}_{xz} = \frac{1}{\sqrt{2}}\left(\mathrm{nd}_{+1} + \mathrm{nd}_{-1}\right),\qquad \mathrm{nd}_{yz} = \frac{1}{\mathrm{i}\sqrt{2}}\left(\mathrm{nd}_{+1} - \mathrm{nd}_{-1}\right),\qquad \mathrm{nd}_{x^2-y^2} = \frac{1}{\sqrt{2}}\left(\mathrm{nd}_{+2} + \mathrm{nd}_{-2}\right),\qquad \mathrm{nd}_{xy} = \frac{1}{\mathrm{i}\sqrt{2}}\left(\mathrm{nd}_{+2} - \mathrm{nd}_{-2}\right)"#)
                    note("In general (m > 0: cos mφ, m < 0: sin |m|φ):")
                    equation(#"S_\mathrm{l}^{+|\mathrm{m}|} = \frac{1}{\sqrt{2}}\left(Y_\mathrm{l}^{|\mathrm{m}|} + Y_\mathrm{l}^{-|\mathrm{m}|}\right),\qquad S_\mathrm{l}^{-|\mathrm{m}|} = \frac{1}{\mathrm{i}\sqrt{2}}\left(Y_\mathrm{l}^{|\mathrm{m}|} - Y_\mathrm{l}^{-|\mathrm{m}|}\right)"#)
                    formulaTable(n: 3, real: true)
                }

                if Z > 1 {
                    ionSection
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
        // 27.0: the last numerical calculation of this one-electron atom (H, He⁺, …)
        if let out = model.result, out.isGeneral, let mol = out.molecule, mol.electrons == 1, mol.atoms.count == 1,
           mol.atoms[0].Z == Z, let hf = out.rhf {
            let exact = -0.5 * Double(Z * Z)
            let error = hf.totalEnergy - exact
            Label {
                LaTeX.text(String(format: "Numerical %@/%@ (the last numerical calculation of %@): E = %.10f E_h; exact E_1 = %@ E_h; basis-set error %+.3e E_h (%.4f kcal/mol).",
                                  out.referenceLabel, out.input.basis, Z == 1 ? "the H atom" : ion, hf.totalEnergy,
                                  IonData.minus(String(format: "%.1f", exact)), error, error * Units.kcalPerMolPerHartree), size: 12)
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

    /// 27.0: the spectral lines of the ion (He⁺: the Pickering series)
    private var ionSpectralNote: String {
        let lyman: Double = 1e7 / (0.375 * Double(Z * Z) * HydrogenSpectrum.hartreeToCm)
        var text = "Spectral lines: ΔE = E(n₂) − E(n₁) = ½Z²(1/n₁² − 1/n₂²) E_h, 1/λ = Z²R_M (1/n₁² − 1/n₂²): the series of hydrogen with \(Z * Z) times the wavenumbers (\(ion) n₂ = 2 → 1: λ = "
        text += String(format: "%.4g", lyman) + " nm"
        if Z == 2 {
            text += "; the Pickering series n₂ → 4 of He⁺, whose every other line lies near a Balmer line of H, was first ascribed to hydrogen"
        }
        return text + "). Methods ▸ Analytic."
    }

    /// "1" for hydrogen ("1/r"), "Z" for the ions (the general formula above the numbers)
    private var zSymbol: String { Z == 1 ? "1" : "Z" }

    /// 27.0: the hydrogen-like ion: the scaling, the reduced mass and the relativistic energy
    private var ionSection: some View {
        let mu = IonData.reducedMassFactor(Z: Z)
        let e1 = -0.5 * Double(Z * Z)
        let dirac = IonData.diracEnergy(Z: Z, n: 1, j: 0.5)
        return section("Hydrogen-like ion: scaling, reduced mass, relativity") {
            note("With r = ρ/Z the Hamiltonian −½Δ − Z/r becomes Z²(−½Δ_ρ − 1/ρ): the solutions of hydrogen in ρ = Zr, every energy multiplied by Z² and every length divided by Z:")
            equation(#"E_\mathrm{n}(Z) = Z^2\,E_\mathrm{n}(1),\qquad \Psi_{\mathrm{nlm}}(Z;\,\mathbf{r}) = Z^{3/2}\,\Psi_{\mathrm{nlm}}(1;\,Z\mathbf{r}),\qquad \langle r\rangle_{\mathrm{nl}} = \frac{3\mathrm{n}^2 - \mathrm{l}(\mathrm{l}+1)}{2Z}"#)
            note(String(format: "%@: E_1 = −%d²/2 E_h = %@ E_h = %@ eV; ⟨r⟩_{1s} = 3/(2Z) = %.4f bohr (H: 1.5 bohr). The ionisation energy of %@ is the %@ ionisation energy of %@.",
                        ion, Z, IonData.minus(String(format: "%.1f", e1)), IonData.minus(String(format: "%.4f", e1 * HydrogenSpectrum.hartreeToEV)),
                        1.5 / Double(Z), ion, ordinal(Z), IonData.name(Z: Z)))
            note(String(format: "Beyond the model (not in the exact solution above): the finite mass of the nucleus (%@, M = %.2f mₑ) multiplies every level by μ/mₑ = M/(M + mₑ) = %.8f (Methods ▸ Analytic: Reduced mass); relativity — the Dirac equation of a point nucleus gives E(1s_{1/2}) = %@ E_h, %.3g %% below −Z²/2 (∝ (Zα)², α = 1/137.036), and splits the levels of one n by j (fine structure).",
                        IonData.isotopeNames[min(Z, IonData.maxZ) - 1], IonData.nuclearMass(Z: Z), mu,
                        IonData.minus(String(format: "%.8f", dirac)), 100 * (e1 - dirac) / -e1))
        }
    }

    private func ordinal(_ k: Int) -> String {
        let names = ["first", "second", "third", "fourth", "fifth", "sixth", "seventh", "eighth", "ninth", "tenth",
                     "eleventh", "twelfth", "thirteenth", "fourteenth", "fifteenth", "sixteenth", "seventeenth", "eighteenth"]
        return k >= 1 && k <= names.count ? names[k - 1] : "\(k)th"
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

    /// A displayed equation; in a narrow window its parts take lines of their own (29.0).
    /// 26.0: one size for every equation of the page (the 10-pt LaTeX document scaled to the screen)
    static let equationSize: CGFloat = 17

    private func equation(_ latex: String, size: CGFloat = HydrogenSummaryView.equationSize) -> some View {
        MathEquation(latex, size: size)
            .padding(.vertical, 4)
            .padding(.horizontal, 8)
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
                let e = -0.5 * Double(Z * Z) / Double(n * n)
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
        let functions = (1...n).flatMap { HydrogenOrbital.shell($0, real: real, Z: Z) }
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
