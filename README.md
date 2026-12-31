# ΨLab — a native macOS quantum-chemistry app: electronic structure and nuclear motion

**Version 29.0, in development** — see [Versions](#versions). The newest version to download is
[28.0](https://github.com/karoly-kubicsko/PsiLab-macOS/releases/tag/v28.0).

ΨLab does two kinds of calculation, chosen at the top of the sidebar (23.0: one in each window or
tab): the **electronic structure** of atoms and small molecules and (20.0) the **nuclear motion** of
water — the vibrational and rovibrational energy levels of H₂¹⁶O, H₂¹⁷O, H₂¹⁸O and D₂¹⁶O on the CVRQD
potential energy surfaces (discrete variable representation in Jacobi or Radau coordinates,
shift-invert Lánczos, Davidson and other eigensolvers; see below).

For the electronic structure, ΨLab computes atoms and small molecules — closed and (15.0) open
shells, with RHF, UHF and ROHF references — with Hartree–Fock, Møller–Plesset perturbation theory
(MP2–MP6), Configuration Interaction (CISD, CISDT, CISDTQ, CISDTQ5, CISDTQ56, spin-adapted Full-CI),
quadratic CI (QCISD, QCISD(T), QCISDT, QCISDTQ, QCISDTQ5, QCISDTQ56) and Coupled Cluster (CCSD, CCSD(T),
CCSDT, CCSDTQ, CCSDTQ5, CCSDTQ56); 5 and 6 stand for all five-fold and all six-fold excitations:

- **The atoms H–Ar, twenty molecules** (H₂⁺, H₂, HeH⁺, H₃⁺, H₅⁺, LiH, H₂O, CH₄, NH₃, CO, N₂, NO, O₂,
  H₂CO, H₂O₂, F₂, CO₂, N₂O, NO₂, Cl₂) **and custom molecules** of H–Rn and Th–Lr, with any charge and
  spin multiplicity, in 48 Gaussian basis sets, almost all from basissetexchange.org: the correlation-consistent
  sets cc-pVXZ, aug-cc-pVXZ, cc-pCVXZ and aug-cc-pCVXZ (X = D, T, Q, 5, 6; spherical Gaussians up to
  i functions; 16.0: cc-pVXZ and cc-pCVXZ; 29.0: X = 6), the minimal STO-1G, STO-2G and STO-3G (15.0) and (14.0)
  the Pople sets 6-31G … 6-31++G** (Cartesian d functions, 6D, as in Gaussian) and
  6-311G … 6-311++G(3df,3pd) and the Karlsruhe sets def2-SVP … def2-QZVPPD for every element the Basis
  Set Exchange defines them for, with the **effective core potentials** of the def2 sets beyond Kr.
  All electrons are correlated (beyond Kr all but those of the core potentials). The methods with
  triple to six-fold excitations run where they fit into memory, Full-CI where it is feasible (e.g.
  H₂, HeH⁺, LiH). Before a calculation ΨLab shows its size (basis functions, two-electron integrals,
  amplitudes, determinants), memory and estimated time; it warns about long calculations and refuses
  impossible ones with an explanation (e.g. Full-CI for H₂O: 5.6·10¹¹ determinants already in
  aug-cc-pVDZ).
- **One-electron systems solved analytically** (25.0, 27.0; in the app): the hydrogen atom, the
  hydrogen-like ions He⁺ … Ar¹⁷⁺ and, with clamped nuclei, the hydrogen molecule ion H₂⁺ — the equations,
  the energy levels and spectra, the eigenfunctions in closed form up to n = 10, their radial functions,
  directional diagrams and surfaces |ψ|² in 3D, the potential-energy curves of H₂⁺.
- **HeH⁺** also in a minimal STO-nG basis (n = 1, 2, 3), the Szabo–Ostlund calculation:
  Hartree–Fock identical to the book's program, Full-CI with all states and their spin.

For these molecules it **optimises geometries** (redundant internal coordinates, analytic gradients
for every method and reference since 29.0), finds **transition states** (Gaussian's Opt=TS:
partitioned RFO with a computed Hessian, CalcFC, CalcAll or RecalcFC), runs **relaxed potential-energy
scans** of a bond, an angle or a dihedral angle (Gaussian's Opt=ModRedundant), computes **harmonic
frequencies, IR intensities and thermochemistry** (analytic Hessians and dipole derivatives for every
method and reference; numerical ones where the analytic calculation does not fit into memory; point
groups from C₁ to Oₕ, C∞ᵥ and D∞ₕ) and runs nine job types,
from *energy* to *TS optimisation + frequencies + single-point energy*, each with a complete
output file that is written while the job runs.

It shows energies, orbital energies, SCF, correlation and Davidson iterations, the contribution of
every order of MPn, the number, norm and largest of the cluster amplitudes, the leading CI determinants
and natural-orbital occupations, the **molecular orbitals** (canonical RHF orbitals, and 28.0 for open
shells the UHF alpha and beta or the ROHF orbitals, and Full-CI natural orbitals as rotatable
isosurfaces or as contour plots), a **3D molecule viewer** in the manner of PyMOL (ball and stick,
sticks, spheres or lines; rotate and zoom with the mouse, depth cueing, labels, bond lengths, click
atoms to measure distances, angles and dihedral angles) for the molecule, every optimisation step
(played step by step), every point of a relaxed scan and every normal mode (animated in 3D),
thermochemical tables and the output file, and scans potential-energy curves with the minima marked.

**Nuclear motion (20.0, 21.0, 22.0).** A second kind of calculation, chosen at the top of the sidebar, computes
the **vibrational (J = 0) and rovibrational energy levels of H₂¹⁶O, H₂¹⁷O, H₂¹⁸O and D₂¹⁶O** on the
CVRQD potential energy surfaces, following the DOPI procedure of Császár et al. (**D**VR – Hamiltonian in
**O**rthogonal coordinates – direct **P**roduct basis – **I**terative diagonalisation; theory:
[Czakó 2004](https://doi.org/10.1080/0026897042000274991), [Czakó 2005](https://doi.org/10.1063/1.1827594),
[Furtenbacher 2006](https://doi.org/10.1016/j.molstruc.2005.06.052),
[Szidarovszky 2010](https://doi.org/10.1039/c001124j); applications:
[Császár 2005](https://doi.org/10.1063/1.1924506), [Tarczay 2005](https://doi.org/10.1039/b506790a),
[Czakó 2009](https://doi.org/10.1021/jp902690k); the full references are at [20.0](#200)): a discrete variable representation in Jacobi or (21.0) Radau
coordinates (ns1 Hermite points in R₁ and in R₂, np Legendre points in cos θ, parity-adapted K
blocks up to J = jmax), the lowest eigenvalues (and optionally the eigenvectors) by shift-invert
Lánczos, Jacobi–Davidson, Davidson, (21.0) inverse power iteration, Rayleigh quotient iteration
or dense diagonalisation, the linear systems of every iterative method by preconditioned conjugate
gradients, MINRES, Chebyshev iteration or BiCG, the Gaussian start vector (Algorithm 5 of the MSc thesis
cited at [20.0](#200)), the expectation values of the O–H bond lengths and of the H–O–H angle for every
level, (28.0) the quantum numbers of the levels and (21.0) pictures of the eigenvectors. (22.0)
Nuclear-motion output files open again in the app with every tab, and the terminal version `psilab`
runs nuclear-motion input files. (23.0) The whole calculation runs on every processor core — the
preconditioned linear solves too — and the interface opens with the results of H₂¹⁶O for J = 10
(1 250 000 basis functions, 100 levels).

SwiftUI with Liquid Glass on macOS 26; runs on macOS 14 and later, on Apple Silicon and Intel Macs. The
same calculations run in the terminal on Linux and macOS
([`psilab`](#terminal-version-linux-and-macos)).

![App icon](app/icon/AppIcon-1024.png)

## Using the app

- **Download**: the repository's **Releases** page has every published version from 1.0 on
  (`PsiLab-<version>.app.zip`, built by CI from `main`); the newest build of a pull request is
  under *Actions* ▸ *app* ▸ the run ▸ *Artifacts* ▸ **ΨLab-app** (kept 90 days; it
  contains `ΨLab.app.zip`). Unzip it; the app is not notarized: right-click `ΨLab.app` ▸ *Open*
  once, or run `xattr -dr com.apple.quarantine` on it.
- **Opening window**: the hydrogen atom with its analytic solution (25.0); the nuclear-motion interface
  opens with the results of H₂¹⁶O for J = 10 (23.0). Nothing is calculated at launch.
- **Kind of calculation** (20.0): the switch at the top of the sidebar, *Electronic structure* or
  *Nuclear motion* (also *View ▸ Electronic Structure Calculation* ⌃⌘E and *Nuclear-Motion Calculation*
  ⌃⌘N). Each has its own sidebar and tabs.

### Electronic structure: the sidebar

- **Atom/Molecule**: the atoms H–Ar; the molecules H₂⁺, H₂, HeH⁺, H₃⁺, H₅⁺, LiH, H₂O, CH₄, NH₃, CO, N₂,
  NO, O₂, H₂CO, H₂O₂, F₂, CO₂, N₂O, NO₂ and Cl₂; the kept custom molecules by name; and *Custom
  molecule…* (9.0; also *File ▸ Open Structure File…*, ⌘O), which opens an .xyz or Gaussian input file
  and keeps the molecule in the menu, with its editable name and its coordinates in Å. A note gives the
  number of electrons, the ground state, the point group and the reference geometry.
  - **Charge and multiplicity** (15.0) can be set for every molecule; the numbers of α and β electrons
    are shown, and a combination that does not exist is refused at once.
  - *HeH⁺* in STO-1G, STO-2G or STO-3G also has the switch **Szabo–Ostlund calculation** (off by default):
    the book's Hartree–Fock and Full-CI program, with R in Å, the Slater exponents ζ(He) and ζ(H) and the
    exact-erf option; *Reset to Szabo–Ostlund defaults* restores R = 0.7743 Å (1.4632 bohr),
    ζ = 2.0925 / 1.24, STO-3G.
- **Job** (a menu, in this order):
  - 0 *Exact solution of the Schrödinger equation* (25.0, 27.0), offered when the system has one electron
    and can be solved analytically: H, an atom with the charge that leaves one electron (He⁺ … Ar¹⁷⁺), and
    H₂⁺ (also H₂ with the charge +1). The method then reads *Analytic Solution*, the inputs it does not use are faded, and nothing has
    to be run;
  - 1 *Energy*, 2 *Geometry optimisation*, 3 *Frequencies* (at the input geometry; a warning if it is not a
    stationary point), 4 *Optimisation + frequencies* (frequencies at the optimised geometry),
    5 *Optimisation + frequencies + single-point energy* (the single point with its own method and basis
    set, by default the same; the final energies add the thermal corrections);
  - (7.0) 6 *Relaxed potential-energy scan*, 7 *Transition-state optimisation*, 8 *TS optimisation +
    frequencies* (exactly one imaginary frequency required), 9 *TS optimisation + frequencies +
    single-point energy*. Jobs 4, 5, 8 and 9 stop with a message if the optimisation does not converge.
- **Geometry** — the *starting* geometry of an optimisation: the bond lengths in Å and the angles that the
  symmetry leaves free, e.g. R(O–H) and the H–O–H angle of H₂O, or R(O–O), R(O–H), the O–O–H angle and the
  H–O–O–H dihedral angle of H₂O₂ (0° cis, 180° trans); the lengths and angles fixed by the symmetry are
  listed below them in grey (18.0). A button restores the default geometry (experimental for H₂, LiH and
  H₂O: 0.74144 Å, 1.5949 Å, 0.9572 Å and 104.52°). After an optimisation the optimised values (or the
  transition state) are shown with **Use optimised geometry**, which copies them into the inputs;
  *Save in Molecule Menu*, *Save as XYZ…* and *Save as GJF…* (13.0: Gaussian input) keep the optimised
  coordinates with their level.
- **Method** (a menu by family): HF; MP2 … MP6; CISD, CISDT, CISDTQ, CISDTQ5, CISDTQ56; QCISD, QCISD(T),
  QCISDT, QCISDTQ, QCISDTQ5, QCISDTQ56; CCSD, CCSD(T), CCSDT, CCSDTQ, CCSDTQ5, CCSDTQ56; Full-CI (29.0: MP6,
  and 5 and 6 for all five-fold and all six-fold excitations). **Reference** (15.0): *Automatic* (RHF for closed-shell
  singlets, UHF for open shells, ROHF for open-shell Full-CI), RHF, UHF or ROHF. For **Full-CI** (29.0) also the *State*: the lowest
  of all irreducible representations, or the lowest one of a chosen representation (the menu lists those of the molecule), and the
  *Vectors* (CSFs, or the determinants of earlier versions).
- **SCF** (29.0): the algorithm (*EDIIS and DIIS*, the default, *DIIS*, *Quadratically convergent*) and what happens if it fails (*Switch to QC*, *Stop*).
- **Basis set** (a menu by family, 48 sets): STO-nG, 6-31G, 6-311G, the Dunning sets cc-pVXZ, aug-cc-pVXZ,
  cc-pCVXZ and aug-cc-pCVXZ, and the def2 sets.
- **Settings of the job**:
  - job 6, the **scanned coordinate**: suggested scans of the molecule (H₂O₂ torsion 0–180°, NH₃
    umbrella to the planar molecule, H₂O bend to 180°, bonds), or the type (bond, angle, dihedral)
    and its atoms, the start (the input value or a given one, Å or degrees), the number of steps and
    the step size; the sidebar shows the coordinate's value at the input geometry, the range and
    the equivalent Gaussian input line (e.g. `D 3 1 2 4 S 18 10`);
  - jobs 7–9, the **transition-state search**: the Hessian computed at the first step (CalcFC), at every
    step (CalcAll) or at every N-th step (RecalcFC, 15.0), and the eigenvalue test (exactly one negative
    eigenvalue; off = Gaussian's NoEigenTest);
  - optimisations, TS searches and the points of a scan: normal or tight convergence and the maximum number
    of steps; for minimisations (15.0) also the Hessian (*Initial*, *CalcFC*, *CalcAll*, *RecalcFC*) and the
    step (*RFO* or the hybrid *GEDIIS*);
  - jobs 5 and 9: the method and basis set of the single point; frequency jobs: temperature (K)
    and pressure (Pa; buttons for 1 atm and 1 bar); with every correlated method
    (29.0; 10.0: CCSD, CCSD(T) and Full-CI) the choice between the analytic and the numerical Hessian.
- **Size of the calculation**, updated as you type: basis functions per atom, two-electron
  integrals (kept in memory or integral-direct), amplitudes and memory, Full-CI
  determinants, CSFs, the largest representation (29.0) and memory, and for jobs each step — how it is computed (analytic, or numerical
  with the number of energies or gradients, in orange) and its time — and the estimated time of
  the whole job. Notes (e.g. H takes aug-cc-pVXZ in the core-valence sets) in grey, warnings in orange,
  and a red explanation when the calculation is not possible (then **Run** is disabled); the run bar and,
  before the first result, the detail area repeat the refusal or the long-calculation warning.
- **Appearance**: System, Light or Dark.
- **Run** (⌘R) calculates on all processor cores. A job estimated to take longer than 30 s asks
  for confirmation first; while it runs, the sidebar shows one progress line (for example
  "Optimisation step 4 · E = -76.0418435426 E_h · max force 1.10e-04", "Hessian: displacement 3
  of 6 (S2 +)", "Lambda iteration 7 · max change 3.1e-06", SCF, coupled-cluster and Davidson
  iterations) and the elapsed time, and **Cancel** (⌘.) stops it (the output file says so).

### Electronic structure: the tabs

- *Summary*: energies, the job (final energy, optimised parameters, wavenumbers, ZPE, H, G, S),
  the molecule in the 3D viewer and its coordinates, basis set per atom, convergence, timings. With the
  exact solution: the Hamiltonian and the separated equations, the energy levels, the normalisation factors
  and the eigenfunctions in closed form up to n = 3, for H₂⁺ also the states at the chosen R and the
  potential-energy curves with the LCAO comparison.
- The **3D molecule viewer** (12.0; Summary, Optimisation, Normal modes, Relaxed scan), rendered
  with SceneKit in the manner of PyMOL: drag to turn the molecule about its centre (arcball),
  pinch or ⌥-scroll to zoom (a plain scroll scrolls the page); the display menu (palette button) chooses the
  representation — *ball and stick*, *sticks* (licorice), *spheres* (van der Waals radii, Bondi/Mantina) or
  *lines*, bonds split in the middle and coloured by their atoms (CPK) —, atom labels (element,
  or element and number), bond lengths in Å, depth cueing (the far side fades into the
  background) and the background (window, black, white); these settings are kept and shared by
  all viewers. **Click atoms** to pick up to four (pink shells, yellow dashes between them): the
  viewer gives the position of one, the distance of two (Å), the angle of three and the dihedral
  angle of four (degrees); a click beside the molecule clears the selection. *Reset view* returns
  to the starting orientation (the plane of a planar molecule, the heaviest atom on top),
  *Save image* writes a PNG.
- *Methods*, with eight pages (29.0; in a narrow window the tabs carry the usual abbreviations):
  - *Analytic* (25.0, 27.0), for the one-electron systems. H and the ions: the energy levels with the allowed
    transitions and the lines of the Lyman … Humphreys series; any eigenfunction up to n = 10, real or
    complex, in closed form; its radial function and radial density, its directional diagram, the surface
    |ψ|² = c in 3D (the density adjustable) and the surfaces of all functions of a shell, arranged by l and
    m (29.0; click a name to draw the function in the large viewer). H₂⁺: R and the state, the
    potential-energy curves, the separated functions X(ξ) and Y(η), Φ along the axis and in the plane
    of the nuclei, and the surface |Φ|²;
  - *Hartree–Fock* (energy components and virial ratio, orbital energies, SCF iterations, 29.0: with the kind of each step, and the reason of the switch to QC; for the
    Szabo–Ostlund calculation also the integrals and the S/H/F/C/P matrices);
  - (29.0) *Møller–Plesset* (the energy of each order E⁽ⁿ⁾ and the energies of MP2 up to the chosen order),
    *Configuration interaction* (energies, the weight |C₀|² of the reference determinant) and
    *Quadratic configuration interaction* (energies, (T) correction, T₁ diagnostic), each with the
    amplitude counts and norms and the iterations;
  - *Coupled cluster* (energies, (T) correction, T₁ diagnostic, amplitude counts and norms, convergence;
    for closed-shell CCSD, CCSD(T), CCSDT and CCSDTQ also the largest amplitudes);
  - *Full-CI* (energies, ⟨S²⟩, 29.0: the state with its point group and the search in every representation, leading
    determinants, the orbitals of the CI, natural-orbital occupations, Davidson iterations; for
    the Szabo–Ostlund calculation the CI vector, singlet weights and all states);
  - *Orbitals* (8.0): the canonical RHF orbitals (all occupied ones and up to ten virtual ones; 28.0:
    for open shells the UHF alpha and beta orbitals, occupied by one electron, or the ROHF orbitals,
    occupied by two or one) and, after Full-CI, its natural orbitals, as an energy-level diagram
    (occupied levels ↑↓, ↑ or ↓, degenerate
    ones side by side, HOMO and LUMO marked) and a table (ε in Eₕ and eV, occupation); the chosen
    orbital as **isosurfaces** ψ = ±c (blue positive, red negative, with the molecule; drag to
    rotate, scroll to zoom; isovalue 0.002–0.5 a.u., default 0.05) or as a **contour plot** in the
    molecular plane or a plane of two principal axes (contours at ±c·2ᵏ, the nodal line dotted,
    the nuclei projected).
- *Optimisation*: the **molecule of each step** in the 3D viewer (12.0; the steps turned onto
  each other, so that the molecule keeps its place and the atoms glide from step to step), with
  the bond lengths in Å and the starting geometry as a translucent molecule (*Starting
  geometry*), above the step's energy, ΔE, maximum force and geometry; the buttons and the slider go to the
  first, previous, next or last step, **Play steps** shows the steps one after the other (0.7 s
  each, the last held 1.6 s, then from the start); *Save Step as XYZ…*, *Save Step as GJF…* and *Save All
  Steps as XYZ…* write the structures (17.0). Then the start and optimised parameters with
  their change, whether H₂O kept C₂ᵥ, the gradient method, the steps table (energy, ΔE, maximum
  and RMS force and step, converged; a click on a step number shows that step), the energy and
  maximum-force charts (logarithmic, with the threshold; the shown step is marked) and, for the
  shown step, its Cartesian geometry, internal coordinates (value, force, step) and convergence
  table; **Use optimised geometry as input**. For a transition-state search also the number of
  negative Hessian eigenvalues of every step, the eigenvalues, the followed mode (eigenvalue,
  gradient component, overlap with the previous one, largest components) and the shifts λp, λn of
  the partitioned RFO step.
- *Frequencies*, with two pages:
  - *Normal modes* (29.0; before *Frequencies*): **the normal modes animated in the 3D viewer**
    (12.0): the atoms of the selected mode vibrate about the equilibrium geometry (translucent)
    along the mode, at a speed proportional to its wavenumber — keyframe animations played by
    SceneKit, r(t) = r₀ + a sin(2πt/T) d —, with *Play*/*Pause*, the amplitude (at 1 the largest
    atomic displacement is a quarter of the shortest bond) and arrows towards the turning points;
    the molecule can be turned and zoomed while it vibrates; a chooser lists all modes (number,
    symmetry, wavenumber, IR intensity); the table of modes with
    symmetry, wavenumber (imaginary in red), reduced mass, force constant and IR intensity; the IR
    stick spectrum, the selected mode in orange; how the Hessian was computed — analytic, or
    numerical with the displaced coordinates and the number of gradients or energies —, isotopes;
    7.0: the point group and, after a TS search, whether exactly one frequency is imaginary — its
    mode is selected and animated;
  - *Thermochemistry* (ZPE and the thermal corrections to U, H, A, G in Eₕ, kcal/mol and kJ/mol;
    E + ZPE, U, H, A, G; E, C_V and S by contribution in kcal/mol, cal/(mol K) and J/(mol K);
    moments of inertia, rotational constants and temperatures, vibrational temperatures).
- *Scan*, with two pages:
  - *Relaxed scan* (7.0: the energy along the scanned coordinate in kcal/mol
    above the lowest point, with the parabolic minima and maxima; the optimised molecule at every
    point in the 3D viewer (12.0), played point by point, and saved like the optimisation steps; the table of
    points — target and measured value, energy, steps,
    maximum force; **Start a TS search from this point** copies its geometry into the inputs and
    selects job 8, Gaussian's route from a scan maximum to Opt=TS);
  - *Potential curve* (H₂, LiH, HeH⁺, H₂O, H₂O₂ and NH₃: single-point
    energies whatever the job; a selectable step in Å — all X–H bonds stretched together at the
    other inputs — with the HF minimum and that of the selected correlated method; long scans ask
    for confirmation and can be stopped).
- *Output*: the output file, streamed while the job runs (it follows the end while *Follow
  output* is on), selectable, with a search field (Return: next match; arrows: next and
  previous); for the Szabo–Ostlund calculation the FORTRAN-style report.

### Nuclear motion

- **Sidebar**:
  - *Molecule*: H₂¹⁶O, H₂¹⁷O, H₂¹⁸O or D₂¹⁶O, each on its CVRQD surface;
  - *Basis*: Jacobi or (21.0) Radau coordinates, the radial points ns1 (in R₁ and in R₂) and the angular
    points np, and the radial grid Re ± Rmax in bohr;
  - *Rotation*: jmax = J (0: the vibrational levels) and, for J > 0, the block K = 0 … J or K = 1 … J; the
    two blocks together hold all levels of J;
  - *Levels*: their number, the eigenvalues alone or with the eigenvectors, and the expectation values;
  - *Eigensolver*: Lánczos, Jacobi–Davidson, Davidson, inverse power iteration, Rayleigh quotient iteration
    or dense diagonalisation; the linear solver (CG, MINRES, Chebyshev, BiCG), the preconditioner (ILU,
    Jacobi, none), the Gaussian start vector, the tolerances and the maximum number of iterations;
  - *Size of the calculation*: basis functions, non-zero elements of the Hamiltonian and memory, or the
    reason why it is refused. *Run* (⌘R) and *Cancel* (⌘.) as above.
- **Tabs**:
  - *Levels*: E in E_h and cm⁻¹, E − E₁, the residual ‖Hx − Ex‖ and, with the eigenvectors, the quantum
    numbers (v₁ v₂ v₃), J_KaKc and ortho or para (28.0); the level diagram;
  - *Geometry*: ⟨r⟩, ⟨r²⟩^½, ⟨r³⟩^⅓, ⟨r⁻¹⟩⁻¹, ⟨r⁻²⟩^−½ and ⟨r⁻³⟩^−⅓ of both O–H bonds and ⟨H–O–H⟩ for every
    level, and the weights of the K blocks;
  - *Matrix*: the structure of the sparse Hamiltonian, zoomable, or log₁₀ |Hᵢⱼ| in colour;
  - *Eigenvectors* (21.0): the wavefunction of every level in the planes R₁–R₂, R₁–θ and R₂–θ, and the
    densities along each coordinate;
  - *Convergence*: the history of the eigensolver and of its linear solves;
  - *Output*: the output file.

### Menus, files and windows

- ***View*** switches the kind of calculation, the tabs and the pages (29.0, in the order of the window):

  | Item | Shortcut |
  |---|---|
  | Electronic Structure Calculation, Nuclear-Motion Calculation | ⌃⌘E, ⌃⌘N |
  | Summary | ⌘1 |
  | Hydrogen Atom (Analytic) | ⌥⌘1 |
  | Hydrogen Molecule Ion H₂⁺ (Analytic) | ⌥⌘2 |
  | Methods | ⌘2 |
  | Analytic, Hartree–Fock, Møller–Plesset, Configuration interaction, Quadratic configuration interaction, Coupled cluster, Full-CI, Orbitals | ⌥⇧⌘1 … ⌥⇧⌘8 |
  | Optimisation | ⌘3 |
  | Frequencies | ⌘4 |
  | Normal modes, Thermochemistry | ⌃⌘1, ⌃⌘2 |
  | Scan | ⌘5 |
  | Relaxed scan, Potential curve | ⌃⌥⌘1, ⌃⌥⌘2 |
  | Output | ⌘6 |
  | Energy Levels, Averaged Geometry, Matrix Structure, Eigenvectors, Convergence, Nuclear-Motion Output (nuclear motion) | – |

- **Export**: *File ▸ Export Results as Text…* (⇧⌘E) saves the output file of the calculation — exactly the
  text of the *Output* tab and of `psilab` — and for the Szabo–Ostlund calculation the summary, the
  FORTRAN-style report and, after a scan, the potential-curve table; 13.0: every exported text ends
  with the archive of the results (see below). *Export Results as
  JSON…* (⌥⇧⌘E) saves the results as JSON; *Export Potential Curve as Text…* saves the scan
  table with its minima; *Export Eigenvalues and Eigenvectors…* (21.0, nuclear motion) writes the levels,
  the eigenvectors and the Gaussian start vector of the last run; *Edit ▸ Copy Summary as Text* (⇧⌘C) copies
  the short summary.
- 13.0: ***File ▸ Open Output File…*** (⇧⌘O) opens an output file — the app's text export or a
  `psilab` .out file of version 13.0 or later (22.0: also of a nuclear-motion calculation) — or a JSON export
  of any version and shows all its
  results in every tab as after the calculation: summary, the pages of *Methods*, the **orbitals** (computed
  again from the basis set and the MO coefficients of the file:
  isosurfaces, contour plots, level diagram), optimisation steps, normal modes,
  thermochemistry, scans and the output text. A banner names the file; the sidebar keeps its inputs
  (*Run* calculates them).
- ***File ▸ Save Optimised Geometry*** *in Molecule Menu*, *as XYZ…* or *as Gaussian Input…* keeps the
  optimised coordinates in the molecule menu or writes them as an .xyz file or a Gaussian input file (.gjf):
  comment lines (`!`) with
  the name, the level and the energy and what the route cannot say; the route `#p method/basis`
  for the level of the optimisation — e.g. `HF`, `CCSD(Full)`, `CCSD(T,Full)` or (15.0) `UMP2(Full)` (all
  electrons correlated, as in ΨLab; Gaussian freezes the core by default), `HF` where Gaussian has no such
  method (CCSDT, CCSDTQ, Full-CI); by name the sets Gaussian has built in, with the same default
  function types as ΨLab (14.0: the 6-31G family with 6D 7F, the 6-311G family, `Def2SVP`,
  `Def2TZVP`, `Def2TZVPP`, `Def2QZVP`, `Def2QZVPP`; aug-cc-pVXZ; 16.0: cc-pVXZ); the others (cc-pCVXZ,
  aug-cc-pCVXZ, def2-mTZVP, def2-mTZVPP, def2-TZVPPD, def2-QZVPPD) as `Gen 5D 7F` with the functions ΨLab used
  written out after the coordinates, or by name per
  element when they are not known —; the name as title (ASCII, without the characters Gaussian's
  title section must not contain: @ # ! – _ \ and the hyphen); charge and multiplicity; Cartesian
  coordinates in Å. ΨLab reads both back as custom molecules (13.0: Gaussian's `!` comments are
  skipped).
- **Windows and tabs** (23.0): *File ▸ New Window* (⌘N) and *File ▸ New Tab* (⌘T, or the + of
  the tab bar shown by *View ▸ Show Tab Bar*) open another calculation with its own sidebar,
  results and running job: one tab can show an electronic-structure calculation and another a
  nuclear-motion calculation, or two nuclear-motion calculations side by side. The title of a
  window (the label of its tab) names its kind of calculation; the menus act on the window or tab
  in front. Every new window or tab opens as the app does.
- **Build from source**: see [`app/SETUP.md`](app/SETUP.md) (Xcode 26, or XcodeGen with
  `xcode/project.yml`).

## Versions

### 29.0
**The equations of the one-electron systems typeset as LaTeX does, the functions of a shell of the hydrogen atom arranged by l and m, pages for Møller–Plesset, CI and QCI, a new View menu, a correction of Full-CI, which could return an excited state, Full-CI in configuration state functions for every irreducible representation, an SCF that
switches to a quadratically convergent algorithm where DIIS fails, EDIIS, and a list of all algorithms.**

- **Full-CI finds the lowest state of the requested spin**, whatever the reference. Until 28.0 the Davidson iteration
  started from the determinant of lowest energy and found the lowest state with the spatial symmetry of *this
  determinant*: an excited state if the ground state has another symmetry. This happened mostly with UHF
  orbitals, but with RHF and ROHF orbitals too. Examples (STO-3G, E_h; 29.0 equals PySCF):

  | Molecule | Ground state | References with a wrong state | 28.0 | 29.0 |
  |---|---|---|---|---|
  | CO⁺, 1.1283 Å | ²Σ⁺ | UHF | −110.8113629716 | −110.9677196444 |
  | CO triplet, 1.1283 Å | ³Π | UHF | −111.0280401382 | −111.1271092081 |
  | BN singlet, 1.281 Å | ¹Σ⁺ | RHF, UHF | −78.0167796388 | −78.0759075862 |
  | C₂ singlet, 1.2425 Å | ¹Σ_g⁺ | RHF, UHF | −74.5818264416 | −74.6902109396 |
  | B₂ triplet, 1.59 Å | ³Σ_g⁻ | UHF, ROHF | −48.4794634687 | −48.5172318003 |
  | N₂ triplet, 1.0977 Å | ³Π_g | UHF, ROHF | −107.3401312623 | −107.3545558703 |
  | NH₂⁺ singlet, 1.02 Å, 104° | ¹A₁ | RHF, UHF | −54.4397789355 | −54.5028810858 |

  - Gradients, Hessians, natural orbitals and optimisations belonged to the same wrong state, or the Hessian stopped with
    "H - E is not positive in the complement of the ground state". They use the same routine and are corrected with it.
    A Full-CI result of an earlier version for an open-shell molecule, or for a singlet with low-lying excited states
    (e.g. C₂, BN, CH₂), should be repeated.
  - Now all spatial symmetries are searched at the same time, at the cost of one: see
    [the C++ backend](README.md#general-molecules-h2-lih-h2o-version-30). Correct results keep their energy. Closed-shell
    molecules near their equilibrium geometry also keep their number of iterations; open shells and molecules with
    several low states often need a few more, until it is certain that no other symmetry is lower.
  - The output file says in one line when the state found has another symmetry than the determinant of lowest energy, and
    when additional iterations looked for a lower state and found none.
  - Three weaknesses of the iteration itself are corrected too. In slowly converging calculations (stretched
    molecules) the trial vectors lost their orthogonality at the restarts, so that the residual stagnated or the energy
    fell below that of the ground state; such calculations ended as "not converged". States of similar energy
    converged very slowly: from the 30th iteration on, the restarts now keep more vectors. And corrections
    shorter than 1e-8 were not projected onto the requested spin.
  - **Several broken bonds, and states of nearly the same energy.** Molecules with two or more stretched bonds, and nearly
    free atoms, have many states of similar energy that do not mix, because every bond keeps its own spin. If the state found
    has more than one broken bond (counted from the occupation numbers), or if a second state lies within 10⁻⁵ Eₕ, both Full-CI codes
    search for the lowest states together, see
    [the C++ backend](README.md#general-molecules-h2-lih-h2o-version-30). 28.0 returned a higher state for part of these molecules and mixed
    levels closer than about 10⁻⁶ Eₕ. In a survey of 2,376 calculations of stretched and dissociated molecules (H₄ to H₈, H₂O, NH₃, BH₃, …,
    radicals next to stretched H₂) every energy agrees with a complete diagonalisation within 10⁻⁹ Eₕ. Such a calculation can need
    about five times the CI time of a search for one state; ordinary molecules keep their number of iterations.
  - The output says when several states were searched together, and warns if this search did not end, or if the Full-CI energy lies above
    that of a UHF solution with the same M_S that the SCF stability analysis found (then a state of higher spin lies lower, e.g. for
    the C atom as a singlet).
  - The output file and the app name the reference of the calculation. Until 28.0 they wrote "RHF energy" and "RHF
    determinant" for UHF and ROHF too, and "ROHF orbitals" for UHF.
- **Full-CI in configuration state functions (CSFs), separately for every irreducible representation** of the largest
  Abelian point group (D₂ₕ and its subgroups), described in
  [Full-CI in configuration state functions](#full-ci-in-configuration-state-functions-version-290). The energies are the
  same (within 10⁻⁹ E_h), with much less time and memory (4 threads, 2.1 GHz x86-64):

  | Full-CI energy | Determinants | CSFs of the state | 28.0: time, memory | 29.0: time, memory |
  |---|---|---|---|---|
  | H₂O/6-31G | 1,656,369 | 109,857 | 19 s, 729 MB | 3.7 s, 103 MB |
  | LiH/aug-cc-pVTZ | 5,503,716 | 484,608 | 61 s, 1.5 GB | 11 s, 274 MB |
  | LiH/aug-cc-pCVTZ | 11,029,041 | 968,545 | 165 s, 2.8 GB | 30 s, 515 MB |
  | LiH/aug-cc-pVQZ | 62,015,625 | 5,309,145 | refused | 5.1 min, 2.5 GB |

  - The result is the lowest state of the requested spin over all representations, or, with `fci_irrep = B1`, the lowest state of a
    chosen one; energies, gradients, Hessians, IR intensities, natural orbitals and every job type work for both. Output file and
    app name the point group with its axes, the representation (for a linear molecule also what it can be, e.g. Σg⁻ or Δg),
    degenerate partners, a table of all representations and the orbitals of the CI.
  - The limit of 2·10⁷ determinants counts one representation, so some calculations are possible now that were refused, e.g.
    LiH/aug-cc-pVQZ. `psilab --estimate` and the app show the representations before the calculation.
  - With a UHF reference the CI uses the UHF natural orbitals (Pulay and Hamilton 1988) instead of the alpha orbitals. The
    weight |C₀|² is that of the real SCF determinant now, for UHF too.
  - `fci_algorithm = determinants` runs the former code, which remains as an independent check. It can be restricted to a
    representation, too, but has Hessians of the lowest state only.
  - The normal modes and the Full-CI states use one rule for the axes. The labels B₁ and B₂ of modes can be exchanged where the
    rules of Mulliken (1955) leave a choice, e.g. for CH₂F₂.
- **Corrections of Full-CI**:
  - A Hessian of a state that a displacement splits (Jahn–Teller effect, e.g. H₃ as an equilateral triangle) was a set of
    meaningless numbers (a mode of 6.8·10¹⁰ i cm⁻¹). Such a job now stops with an explanation; an optimisation starts
    with the model Hessian.
  - The output always wrote "converged when |H c − E c| < 1.0e-06", also where 10⁻⁸ or less was used, and an
    integral transformation of 0.00 s for UHF, ROHF and all jobs with derivatives. Both are the real values now.
  - The estimate of open-shell gradients used the formula of closed shells.
  - A constrained optimisation (relaxed scan) divided by a rounding error where no displacement changes the frozen coordinate (an
    angle at exactly 180°); with exactly symmetric gradients this moved atoms 10⁷ bohr apart. Such a scan still cannot leave 180°.
  - Messages, app and README called Full-CI impossible for H₂O, H₂O₂ and NH₃ "in every basis set", which is wrong for small
    ones, and possible for LiH "up to aug-cc-pCVTZ".
- **Equations** (Summary and Methods ▸ Analytic of H, the hydrogen-like ions and H₂⁺). `MathLayout.swift` sets
  them by the rules of TeX (*The TeXbook*, Appendix G) with the metrics of the font's own MATH table (Latin
  Modern Math), and `MathView.swift` draws the outlines of the glyphs; until 28.0 the views were stacked with a
  guessed line height.
  - The bar of a root stands clear of its content: in N_nl and N_lm it cut the numerators and brackets, and in
    √(2π), √(30π), … the digits, while π stayed below it. A unit test checks the clearance for the closed forms
    up to n = 5 (H and Z = 2, real and complex).
  - The digits of a denominator stand on one line (4√(2π)); ∂ is the LaTeX glyph 𝜕; the d of the differential
    quotients and of the volume elements is upright; sin and cos have the spacing of operators; ± as a sign has
    none; `\bar{P}` is drawn (it was printed as "\barP"); the subscripts of E_el, R_e, E_min, σ_g, … are
    complete.
  - An equation that is wider than the window breaks between its parts instead of being cut off.
  - One φ (LaTeX's `\varphi`) in the equations, the notes and the switch *Real | Complex*.
  - The imaginary unit i, the quantum numbers n, l, m and the orbital and state labels (2p, 3d, 1sσ_g, ²Σ_g⁺) are
    upright, in the equations as well as in the switch and in the state menu of H₂⁺. Physical quantities, the
    operators l̂² and l̂_z among them, axes and running indices stay italic.
  - Ψ_nlm of the ions has e^{−Zr/n}; the page showed e^{−r/n} (the plotted and tabulated functions were right).
- **Wording.** "Analytic Solution" instead of "Analytical solution" (as in *analytic gradient*), and H₂⁺ is solved
  *analytically* on its pages: "Hydrogen molecule ion H₂⁺ · analytic solution of the Schrödinger equation".
  The references to teaching material that was never cited are gone from the app and from this README.
- **|ψ|² of a whole shell** (Methods ▸ Analytic) arranged in columns: l = 0 … n − 1 to the right, m = −l … +l
  downwards, with m = 0 of every column on the middle line; until 28.0 a row for each l.
  - The colours of complex functions show the height: the hue is (z − z_min)/(z_max − z_min), here
    and in the large |ψ|² viewer. The directional diagram and H₂⁺ keep the colours of the phase.
  - Real functions have the blue and red of the orbital viewer; the same numbers looked paler until 28.0 because
    the colours of the vertices were passed to SceneKit as linear light.
  - The panels of the Analytic pages continue below each other where they do not fit side by side; the pages were
    wider than the default window.
  - The viewers of the Analytic pages follow the appearance of the window (white in a dark window until 28.0).
  - The pictures of a shell show the axes in the light appearance too; until 28.0 they were white on white.
- **Radial density** (Methods ▸ Analytic): the maximum of P(r) and the radial nodes are refined between the plotted
  points: 1.000 bohr for 1s, where 28.0 gave 1.005, the best plotted point. The labels *maximum* and *⟨r⟩* stand on
  either side of their lines and below the title of the axis; they overlapped each other and, from n = 5 on, the title.
- **Labels of the other diagrams**: the energy-level diagram shows "n = 4 −0.0312" and its other labels in full (their
  left end was cut off), and in the potential-energy curves of H₂⁺ the label "H(n = 2) + H⁺" stands where no curve
  crosses it.
- **Methods** has eight pages: Analytic | Hartree–Fock | **Møller–Plesset** | **Configuration interaction** |
  **Quadratic configuration interaction** | Coupled cluster | Full-CI | Orbitals. The new pages show the energies,
  for MPn the contribution of every order, for CI the weight |C₀|² of the reference determinant, the amplitudes
  (number and norm) and the iterations. In a narrow window the tabs carry the usual abbreviations. *Coupled
  cluster* also shows the results for UHF and ROHF references; it was empty for them.
- **View menu** in the order of the window, with new shortcuts (see
  [Menus, files and windows](README.md#menus-files-and-windows)). The pages of Methods have
  ⌥⇧⌘1 … ⌥⇧⌘8, because macOS takes its screenshots with ⇧⌘3, ⇧⌘4 and ⇧⌘5.
- **Sextuple-zeta basis sets**: cc-pV6Z, aug-cc-pV6Z, cc-pCV6Z and aug-cc-pCV6Z with i functions (l = 6), for H, He, B–Ne and Al–Ar
  (cc-pV6Z also Be), and Sc–Zn in cc-pV5Z and aug-cc-pV5Z; for every method and job type. The core functions of B–Ne come from the
  EMSL library and have not been printed in a journal; the output says so. No such sets are published for Li, Na and Mg. See
  [Sextuple-zeta basis sets](#sextuple-zeta-basis-sets-and-mp2-energies-version-290).
- **EDIIS combined with DIIS is the new default of the SCF**, as in Gaussian: EDIIS far from convergence, DIIS close to it. In a survey of 743
  calculations (atoms, molecules at normal geometry, stretched molecules; RHF, UHF, ROHF) it needs 13 Fock builds
  on average instead of 30 in 28.0. `scf_algorithm = diis` gives the iterations of 28.0. See [SCF algorithms](#scf-algorithms-diis-ediis-and-qc-version-290).
- **The SCF converges where it failed before.** If it stalls or needs more than 32 iterations, the program changes to the
  quadratically convergent SCF (QC) by itself and continues from the best orbitals found so far, in every job type. In the survey
  28.0 did not converge in 38 cases; now all converge. QC replaces the second attempt with a level shift of 28.0. `scf_algorithm = qc` uses
  QC from the start; `scf_fallback = none` turns the switch off.
  - *Results that change*: the number of iterations and the last digits (within the convergence limits) of most calculations. Of the 705 cases
    of the survey that converged in 28.0, 65 end in another solution: 42 in a lower and 23 in a higher one. These are stretched molecules and
    two atoms (Mn and Fe, UHF, lower); no molecule at normal geometry is among them. The stability analysis checks every solution.
  - The output, the JSON and the app show the kind of every step, where the program changed, and why.
- **A list of all numerical algorithms** of the backend with their sources: [List of algorithms](#list-of-algorithms-version-290).
- **New warnings of the SCF**: an empty orbital below an occupied one (possible with QC for RHF and ROHF; HOMO and LUMO are then the highest
  occupied and the lowest empty orbital), and displaced geometries of a numerical derivative whose SCF went to another solution.
- **MP2 energies are faster and need little memory.** They are now computed from the integrals (ia|jb) alone, without iterations, for RHF,
  UHF and ROHF: CO₂/def2-TZVP 1.0 s instead of 16 s, H₂O/cc-pV5Z, refused until 28.0 with 15.7 GB, 42 s and 229 MB. The energies
  change by at most 2.4 · 10⁻⁹ E_h (58 cases). That is the error which the default SCF convergence leaves in both codes, because MP2 is
  linear in the error of the orbitals; with a tightly converged SCF they agree within 3 · 10⁻¹¹ E_h. The gradients and Hessians of MP2 are computed as before.
- **Estimates of time and memory** count two parts that were missing until 28.0: the atomic start density of the SCF, and, for MP3 and
  higher, CI, QCI and open-shell coupled cluster, the matrix products and the memory of the integral transformation. They also no longer
  assume that the spin-orbital engine gains a factor of four from four threads (measured: 1.05 to 1.5). Until 28.0 the announced time was up to 5 times
  too short (H₂O MP3/cc-pVQZ: 2.4 s announced, 9.9 s needed; now 6.6 s announced).
- **MP6, and CI, QCI and CC with all five- and six-fold excitations**: MP6, CISDTQ5, CISDTQ56, QCISDTQ5, QCISDTQ56,
  CCSDTQ5 and CCSDTQ56, for RHF, UHF and ROHF references, in every job type, with analytic gradients, Hessians and
  IR intensities. A new [string-based code](#string-based-methods-version-290) computes them; H₂O/6-31G (1.66 × 10⁶
  determinants) takes less than 1 s with MP6 and 18 s with CCSDTQ56 on 4 threads. "5" and "6" stand for five-fold and six-fold
  excitations.
- **Closed-shell CCSDT and CCSDTQ have analytic gradients and Hessians**, so that every method has them now on every
  reference. Their optimisations and frequencies are no longer refused for custom molecules, molecules of four atoms
  and (CCSDTQ) H₂O. The energies are computed as before.
- **MP5, CISDTQ, QCISDTQ and open-shell CCSDTQ** are now computed by the string-based code, too. The energies, wavenumbers
  and intensities are the same, but a calculation takes seconds instead of minutes to hours (CH₃/STO-3G CCSDTQ: 0.2 s instead
  of an estimated quarter of an hour) and needs far less memory (H₂O/6-31G CISDTQ, refused until 28.0 with 27 GB: 0.2 GB and
  2 s). The spin-orbital engine is used only where the string-based code (at least about 130 MB) does not fit into the memory
  limit.
- **MP3, MP4, CISD, CISDT, QCISD, QCISDT and open-shell CCSD and CCSDT, and the derivatives of MP2,** use the string-based code where the spin-orbital
  engine does not fit into the memory limit, or would need more than ten minutes per energy while the string-based code is at
  least ten times faster. Until 28.0 such energies were refused, and the derivatives were numerical or not possible. All
  other calculations are computed as before.
- **The Hessian from energies** works for every molecule. It replaces the analytic one where only energies fit
  into memory; until 28.0 such a job stopped for custom molecules, four atoms and linear H₂O.
- Corrections: jobs with CCSDT or CCSDTQ for open-shell custom and four-atom molecules (e.g. NH₃⁺) and for H₂O⁺ were
  refused with "has no analytic gradient", although it existed since 15.0. The estimate of a job announced analytic
  gradients of MPn, CI and QCI also where the memory allowed only numerical ones. A frequency job with CCSDT for
  a single atom stopped with "simple_internals: two, three or four atoms" instead of the usual message.
- QCISD of the spin-orbital engine could fail for H₂/6-31G beyond 3.4 Å (e.g. at 3.5 and 8 Å, depending on the rounding of the
  processor: "the calculation gave a non-finite number"): the
  convergence acceleration stopped at linearly dependent residuals. Equations that do not converge because of them are now
  solved again without the dependent ones, and the output says so; calculations that converged are not changed.
- The time announced for MP5, CISDTQ and QCISDTQ with the spin-orbital engine was up to about 100 times too short, for
  open-shell CCSDTQ more than 500 times (BeH/STO-3G on one thread: 0.1 s announced, about 50 s needed).
- The memory announced for a job (*memory of the derivative steps*) left out the analytic Hessian and most of the methods of the
  spin-orbital engine (H₂O/aug-cc-pVTZ CCSD(T) frequencies: 0.7 GB announced, 3.5 GB for the Hessian). The limits themselves
  were checked correctly.
- The estimate of a Hessian describes what is computed: 18 gradients for the numerical one of linear H₂O, the numerical one of HF
  (announced as analytic), and no electric fields for Hessians inside optimisations and transition-state searches. The *Input* section of the output repeats `hessian = numerical` for every correlated method.
- The app shows the number of stored amplitudes and the memory of MPn, CI, QCI and open-shell coupled cluster in *Size of the
  calculation*, and *Copy Summary as Text* contains their results; both were missing.
- **Frequencies** has the pages *Normal modes* and *Thermochemistry*.
- The empty *Full-CI* page keeps its grid of circles after a calculation with another method.
- **CISD(T) is no longer offered** by the app and by `psilab`: an input that asks for it is refused with a message
  that names the alternatives. The code stays in the spin-orbital engine with its tests, and output files with
  CISD(T) still open.
- **Number of amplitudes** of the spin-orbital engine in the output file: only the unique ones are counted. Until
  28.0 amplitudes with a repeated index, which are zero, were counted as well (H₂O/STO-3G: 150 instead of 120
  doubles, 556 instead of 200 triples). A test compares the sum with the number of determinants of Full-CI. No
  energy changes.
- The two example outputs that `psilab` writes from an input of `examples/outputs` (H₂O CCSD, H₂ Full-CI) are
  recomputed with 29.0; every reported result is unchanged within the convergence limits (R(H–H) by 4·10⁻⁸ Å).
- `psilab --help` lists all basis sets; cc-pVXZ and cc-pCVXZ, available since 16.0, were missing.
- `-psilabTab` opens every page of Methods (`analytic`, `hf`, `mp`, `ci`, `qci`, `cc`, `fci`, `orbitals`).
- **This README** is revised: the electronic structure comes before the nuclear motion in the introduction, *Using
  the app* describes the interface of 29.0 with both kinds of calculation, the sections on `psilab`, the backend and
  CI are brought up to date, and the articles on the DOPI procedure are cited (at
  [20.0](README.md#200) and in the introduction).

### 28.0
Maintenance release: the work packages of the review of 27.0
([`docs/reviews/2026-12-review-v27.0.md`](docs/reviews/2026-12-review-v27.0.md)).

**Overview.** The corrections of the review's findings R-01 to R-34 in nine work packages and the SCF
stability check, the batches B1–B11 of the issues that remained after them, and the review before
28.0 ([`docs/reviews/open-issues.md`](docs/reviews/open-issues.md),
[`docs/reviews/handover/review-before-28.0.md`](docs/reviews/handover/review-before-28.0.md)):

- WP1, open shells and linear molecules: UHF restarts from the alpha *and* beta orbitals (R-01),
  3N − 5 vibrations for nearly linear molecules (R-02), q_el = 2S + 1 in the thermochemistry (R-03);
  B1: UHF and ROHF orbitals in the orbital appendix (OI-01), Full-CI without beta electrons (OI-07);
  B3: the app's thermochemistry footnote and its unit tests (OI-02, OI-12–OI-15).
- R-16, SCF stability: every reported SCF solution is checked for a lower solution (`scf_stability`
  check, follow or off); B2: PySCF confirmation of the instabilities and of large bases, and a second
  SCF attempt with a level shift when UHF or ROHF does not converge (OI-03, OI-09–OI-11); B7: the
  analysis reuses the SCF's integrals (OI-31).
- WP2, guards against silent wrong results (R-04, R-05, R-19, R-24, R-25, R-27); WP3, the QCISDTQ
  quadruples equation and an independent reference program (R-06, R-07, R-32); WP4, CI that fails
  when it should (R-08–R-11, R-31); B4, the CI workflows (OI-17–OI-21, OI-34); WP5, releases from
  a tag (R-12, R-13); WP6, Swift unit tests (R-14, R-23); B8, the UI smoke test end to end (OI-32,
  OI-33); WP7, terminology, constants, masses and nuclear-motion assignments (R-18, R-20, R-28, R-29,
  R-33, R-34); WP8, shared helpers and the thread count of the tensor products (R-26, R-30); B10, the
  rest of R-30 and one coupled-cluster threshold (OI-42–OI-45); WP9, one name for the program.
- B5, the developer documentation (OI-22–OI-29); B9, numerical coverage, calibrations and sanitizer
  builds (OI-34–OI-41); B11, archived data (OI-23, OI-27); the review before 28.0: a decision on
  every remaining item and seven corrected README sentences; B6, this release: the version, the
  release notes taken from this section, and two of the three archived example outputs recomputed
  (OI-04–OI-06, OI-30, OI-46).

**Behaviour changes.** Inputs that 27.0 accepted and 28.0 refuses, and results that change:

- **Element symbols in structure files (R-24):** two-letter element symbols are read only as written
  in the periodic table ("Br", "Ho"). All-caps "BR", which 27.0 read as bromine, is now refused, and
  so is "HO", which 27.0 read as holmium. Write the second letter in lower case.
- A bond length R for a molecule of the menu such as N₂, CO or CH₄ is refused by the JSON input
  instead of being ignored (R-05); a nuclear-motion grid that reaches r(O–H) > 3.5 bohr is refused
  (R-04).
- Results that change: UHF jobs that restart from earlier orbitals (R-01), the vibrations of nearly
  linear molecules (R-02), S and G of open-shell molecules by R ln(2S + 1) and −RT ln(2S + 1) (R-03),
  QCISDTQ energies (R-06), the last digits of values that depend on the bohr and the masses
  (CODATA 2018, R-33), and coupled-cluster single points, now converged to max |Δt| < 10⁻⁹ like the
  derivative jobs (by up to about 10⁻⁹ E_h; OI-45). UHF and ROHF calculations whose SCF did not
  converge get a second attempt (B2). Output files carry the SCF stability analysis and, where a
  lower solution exists, a warning; the reported results are unchanged unless
  `scf_stability = follow` (R-16).

**Work package WP1: open-shell and linear-molecule correctness.**

- UHF calculations restarted from earlier orbitals (optimisation steps, scan points, numerical
  gradients and Hessians, the single point of opt+freq+sp) start from the earlier alpha *and*
  beta orbitals (R-01); 27.0 took both from the alpha ones and could converge to an excited UHF
  solution (NH₂ UHF/6-31G\* opt+freq+sp: UMP2 −55.6128 instead of −55.6934 E_h).
- Frequencies of molecules that are linear only to within ~10⁻⁶ bohr (e.g. after an optimisation)
  keep both components of the degenerate bend, 3N − 5 vibrations (R-02).
- Thermochemistry uses q_el = 2S + 1: S and G of open-shell molecules change by R ln(2S + 1)
  and −RT ln(2S + 1) (R-03).
- A slightly bent symmetric linear molecule (CO₂ at 179.9°) is D∞h with symmetry number 2, as
  the harmonic analysis treats it as linear (R-17).
- Open-shell Full-CI warns when the Davidson iterations do not converge (R-22).
- Orbitals of open shells (OI-01): UHF alpha and beta orbitals (occupations 1/0) and ROHF orbitals
  (2/1/0) instead of "RHF canonical orbitals"; Full-CI also without beta electrons, e.g. the H atom (OI-07);
  the number of checks of a job test no longer depends on timing (OI-08; batch B1).
- App texts and tests (batch B3): the thermochemistry footnote states q_el = 2S + 1 and what it
  neglects (OI-02; it said "closed-shell singlet (q_el = 1)"); unit tests pin the curve labels and
  the menu-molecule reason (OI-12) and decode the non-finite-result and nuclear-motion errors
  (OI-13); CI compares the fixtures with the command-line programs (OI-14) and prints the code
  coverage of the unit tests (OI-15).
- Stability cost (batch B7, OI-31): the SCF stability analysis and the SCFs of its steps reuse the
  two-electron integrals of the SCF instead of computing them again; results unchanged, the analysis
  30–55 % faster with stored integrals (H₂CO RHF/cc-pVTZ 0.58 s → 0.26 s).

**SCF stability check (R-16).** The SCF stops at any stationary point of the energy, which need
not be a minimum: UHF from the default guess cannot break the spin symmetry of a singlet (H₂ at
4 bohr), and RHF, UHF and ROHF can converge to saddle points (NO₂ UHF/STO-3G, O₂ ROHF/6-31G,
N₂ RHF/6-31G at 4 bohr). After every SCF whose energy is reported (single point, final
geometry of an optimisation or transition-state search, the reference geometry of a frequency
job, every point of a scan, the single point of opt+freq+sp and ts+freq+sp; not the displaced
geometries of numerical derivatives), ΨLab computes the lowest eigenvalue of the orbital Hessian
with a Davidson method from Hessian-vector products (no Hessian is stored): RHF → RHF and
RHF → UHF for RHF, UHF → UHF for UHF, ROHF → ROHF and ROHF → UHF for ROHF. An eigenvalue below
−10⁻⁵ E_h means that a lower solution exists; the orbitals are then rotated along the
eigenvector and the SCF is converged again, up to four times, so that the energy lowering is
known. The input key `scf_stability` (JSON `scfStability`; also `psilab FILE scf_stability=follow`):

- `check` (default): the results are those of the SCF solution as converged, unchanged from
  27.0; the analysis is printed after the SCF results, and a warning appears in the output file,
  in its summary and in the app, e.g.
  `SCF stability: the UHF solution (E = -201.2720400041 E_h) is unstable (UHF -> UHF: -0.146599 E_h;
  lowest eigenvalues of the orbital Hessian). A lower solution exists: UHF, E = -201.2864466645 E_h,
  14.407 mE_h below the reported energy. The reported results refer to the higher solution;
  scf_stability = follow continues from the lower one.`
- `follow`: the calculation continues from the lowest solution found, and the warning gives the
  energies before and after. An RHF or ROHF calculation with an RHF → UHF or ROHF → UHF
  instability continues as UHF (the warning says "The reference changed from RHF to UHF"). In
  optimisations, frequency jobs and scans the solution is followed at the starting geometry and
  the job continues from it; the final geometry and every scan point are checked.
- `off`: no analysis.

The eigenvalues are second derivatives of the energy with respect to real orbital rotations
C' = C exp(κ), in E_h; they agree with PySCF's `stability()` for RHF → RHF, UHF → UHF and
ROHF → ROHF, and are 4 times PySCF's value for RHF → UHF. ROHF → UHF is the UHF Hessian at the
ROHF determinant (PySCF has no such analysis). Cost (Intel Xeon 2.1 GHz, 4 threads, whole run
with `off` → `check`): the analysis reuses the two-electron integrals of the SCF, so with stored
integrals it costs 0.5–1 times the SCF (H₂O RHF/aug-cc-pVTZ 0.38 s → 0.77 s, H₂CO RHF/cc-pVTZ
0.50 s → 0.76 s, NH₂ UHF/aug-cc-pVTZ 0.72 s → 1.17 s); integral-direct it takes about as long as
30 SCF iterations (H₂CO RHF/aug-cc-pVTZ 10.8 s → 29 s); in correlated calculations and
optimisation or frequency jobs it is a few per cent (H₂O CCSD(T)/aug-cc-pVTZ +5 %, CO₂
HF/aug-cc-pVDZ opt+freq +2 %). An instability adds the SCF iterations of the search
(O₂ ROHF/cc-pVTZ, `follow`, 0.20 s → 0.94 s); since every step converges the SCF from both signs of the
eigenvector (below), the search costs about 40 % more than with one sign (time of the analysis
before the integrals were reused, Linux, 4 threads: O₂ ROHF/cc-pVTZ 0.94 s → 1.32 s, N₂ RHF/cc-pVTZ
at 4 bohr 1.10 s → 1.57 s; stable solutions unchanged).
`psilab --estimate` includes the analyses.

The analysis finds saddle points (a negative eigenvalue), not higher local minima: a solution
whose orbital Hessian is positive definite is reported as stable even if a lower solution exists
elsewhere, and a solution reached by `follow` is lower, not necessarily the lowest. The sign of an
eigenvector is arbitrary, and the two signs can lead to different lower solutions, so every step
converges the SCF from C exp(+κ) and from C exp(−κ) and keeps the lower one; the output file gives
both energies (NO₂ at its ROMP2/STO-3G minimum, ROHF → UHF: −201.3360269152 or
−201.3302909584 E_h; with one sign the path changed from run to run, ending at −201.3360269152 or
−201.3316999193 E_h). An SCF that does not converge is not analysed.

**SCF convergence (batch B2).** If the UHF or ROHF iterations with DIIS do not converge in the
maximum number of iterations, a second attempt starts from the same guess with a level shift of
1.0 E_h on the virtual orbitals (no DIIS) until the largest orbital-gradient element falls below
10⁻³, then continues with DIIS, again up to the maximum; the output file says so, and the
iterations of both attempts are counted. OH UHF/6-31G at 1.37 Å from the SAD guess, whose DIIS
oscillates, now converges in 100 + 68–70 iterations at 1–4 threads to −75.3034312991 E_h, the
only UHF solution found there (a minimum; PySCF). An SCF that converges with DIIS is unchanged.
(29.0: the quadratically convergent SCF replaces this second attempt; see
[SCF algorithms](#scf-algorithms-diis-ediis-and-qc-version-290).)

Verification (OI-03, OI-09–OI-11): PySCF confirms the instabilities that CI reports (O₂ UHF/6-31G
and O₂ UHF/6-31G\* at the UMP2 minima, NO₂ ROHF/STO-3G at the ROMP2 minimum; eigenvalues to
≤ 5.3 × 10⁻⁷ E_h) and that the Davidson finds the lowest root where it lies in a small symmetry
block of a large basis (O₂ ROHF/cc-pVTZ, N₂ RHF/cc-pVDZ and cc-pVTZ at 4 bohr, NO₂ UHF/cc-pVDZ,
UHF and ROHF/cc-pVTZ, O₂ UHF/cc-pVTZ). These ten cases and OH are PySCF references, checked at
1–4 threads.

**Work package WP2: guards against silent wrong results.**

- Nuclear motion: a grid that reaches r(O–H) > 3.5 bohr is refused (R-04). The CVRQD code evaluates
  part of its terms at min(r, 3.5 bohr), and beyond 3.5 bohr the surface falls with r(O–H) (below its
  minimum beyond 7.1 bohr); 27.0 reported spurious "converged" levels on such grids (Radau, ns1 = 40,
  np = 16, Re = 4.0, Rmax = 2.8 bohr: 547 cm⁻¹ instead of ν₂ ≈ 1595 cm⁻¹). The default grids
  (Re ± Rmax = 2.0 ± 0.8 bohr) reach 2.97 bohr (Jacobi and Radau). ⟨r⟩ of every level is in the
  table of the expectation values (Geometry tab; "Expectation values" in the output file); a run
  with the eigenvalues only has no eigenvectors and so no ⟨r⟩. The level table gets no ⟨r⟩ column
  (maintainer decision, December 2026).
- Nuclear motion (R-19): Lanczos needs max_iterations ≥ levels, (Jacobi-)Davidson subspace_size = 0
  or ≥ levels + 1; Rayleigh-quotient iteration ends with a Rayleigh–Ritz step over all levels; the
  dense diagonalisation (up to 4000 functions, about 10 min on one thread) can be cancelled; the
  memory estimates of Lanczos, Davidson and the dense diagonalisation follow the measured peaks.
  The dense limit stays at 4000 functions (maintainer decision, December 2026); revisit it if the
  dense path becomes multithreaded. 28.0 (B9, OI-36): `backend/tools/nuclear_memory_check.py`
  compares the estimates with the measured peak at 1, 2 and 4 threads in both backend CI jobs and
  fails if a measurement exceeds its estimate or an estimate is more than twice its measurement
  (maintainer decision). Linux: peak resident memory. macOS: peak footprint with the allocator's
  cache of freed large blocks off (`MallocLargeCache=0`); with the cache, macOS keeps 15 … 47 MB of
  freed blocks, which a normal run's footprint includes (maintainer decision, December 2026). The
  estimates gained 4 MB for the allocator and grid-sized work arrays, and the Rayleigh-quotient
  iteration counts its final Rayleigh–Ritz step (4 × levels vectors; until B9 levels + 14).
  The Rayleigh–Ritz step of the Rayleigh-quotient iteration is tested on four grids (until B9: one);
  on Radau ns1 = 12, np = 14 level 40 does not converge (residual 3.6 × 10⁻⁸ E_h), and the
  Rayleigh–Ritz step still gives the dense levels (open item).
- Nuclear motion (R-21, B9 OI-41): the isotopologues D₂¹⁶O, H₂¹⁷O and H₂¹⁸O are tested with J = 1:
  against the original program (D₂¹⁶O, H₂¹⁷O; 2 × 10⁻⁵ cm⁻¹), against the laboratory rotational
  levels 1₀₁, 1₁₁ and 1₁₀ of the JPL catalogue (1.5 × 10⁻³ cm⁻¹; D₂O 2.5 × 10⁻³; largest deviation
  1.9 × 10⁻³ cm⁻¹) and by their assignments, nuclear-spin species and isotope order; ΨLab's own
  levels are stored as regression values. HDO is not a surface of the module.
- Sanitizers (B9, OI-38, OI-39): `-DPSILAB_SANITIZE=address,undefined` or `=thread` builds every
  target with AddressSanitizer and UndefinedBehaviorSanitizer (no recovery: a report fails its test) or
  ThreadSanitizer; under a sanitizer every test may take 6 h. Two jobs of `backend.yml` run weekly with
  rhf-full and by hand (Run workflow, input `sanitizers`), not on every push: the whole ctest suite
  (without the label long) under ASan + UBSan, in two parallel parts, and the multithreaded tests under
  TSan. The concurrent-jobs test now also runs RHF + MP2, a scan, nuclear motion with its export and
  H₂⁺ curves at the same time. TSan found a data race the static review had missed: `std::lgamma`
  writes the global `signgam`, raced on by the threads of H₂⁺ curves (`h2plus.cpp`) and the hydrogen
  factorials (`hydrogen.cpp`); `log_gamma` (`lgamma_r`) replaces it, with the same values (glibc: bit
  for bit). UBSan reports the `l = INT_MAX` overflow of `psilab_hydrogen_angular` when its range check
  is removed, and none with it.
- Reproducibility with several threads (B9, OI-37): with one thread repeated runs are bit-identical;
  with more, the two-electron sums are handed to the threads in the order they become free, so the
  order of the floating-point additions, and the last bit, varies from run to run (NO₂ ROMP2 opt+freq:
  final energies up to 7.7 × 10⁻¹¹ E_h apart). A fixed hand-out made the runs bit-identical but cost
  4.5–7 % at 2 and 4 threads, so it was not adopted (maintainer decision); the app's smoke test
  compares this energy to 10⁻⁸ E_h.
- A bond length R for a molecule of the menu (N₂, CO, CH₄, …) is refused by the JSON input instead
  of ignored, and the app offers no potential curve for these molecules (R-05). The curve's labels
  name the reference of its points (RHF, UHF or ROHF) and the method (R-27).
- Terminal version (R-24): a directory or an unreadable file as input gives a message and exit
  status 2; the output file is checked before the calculation; in structure files charge and
  multiplicity outside the range of int are refused, two-letter element symbols are read only as
  written in the periodic table ("Br", "Ho"; all-caps "BR" was accepted before 28.0 and is now
  refused, like "HO", which was read as holmium), and a method or basis set in a
  Gaussian route is named in a note with the method and basis set used instead.
- C interface (R-25): a NaN or infinity in a result (outside the estimates) returns an error.

**Work package WP3: the definitions of the QCI methods and their verification.**

- QCISDTQ (R-06): the quadruples equation no longer contains ½(H T₂²)_C. Its quadratic term is
  (H T₂T₄)_C alone, as in Cremer and He, Theor. Chim. Acta 88, 47 (1994), Eq. (83), and Chem.
  Phys. Lett. 222, 40 (1994), Eq. (13); 15.0–27.0 had both terms. H₂O/STO-3G (O 0 0 0;
  H 0.77 0.05 0.59; H −0.72 −0.03 0.64 Å; RHF, all electrons): QCISDTQ −75.016203683701 (27.0) →
  −75.016166414010 E_h (the term was −3.727 × 10⁻⁵ E_h); Full-CI −75.016182853264 E_h, so
  QCISDTQ lies 1.64 × 10⁻⁵ E_h above Full-CI instead of 2.08 × 10⁻⁵ E_h below. The 28.0 values are
  those stored in `backend/tests/data/so_reference.json` with the CODATA 2018 bohr (WP7); with
  27.0's bohr every energy of this case was 1.2–1.5 × 10⁻¹⁰ E_h lower, which leaves the term and
  both differences unchanged in the digits given. The same comparison for H₂O at the
  QCISDTQ/6-31G level of theory (1.66 × 10⁶ determinants) needs about 26.8 GB in the dense
  spin-orbital engine and was not run; `backend/tools/qcisdtq_h2o_631g_before_after.sh` builds
  9a4d316 and main, runs it on a machine with at least 32 GB and prints the table (B11, OI-23). 29.0 computes
  the corrected value with its string-based code in 0.2 GB: −76.1204864533 E_h, 3.51 × 10⁻⁴ E_h above Full-CI
  (R = 0.9572 Å, 104.52°; see [String-based methods](#string-based-methods-version-290)).
  No other energy
  changes: QCISD and QCISD(T) (Pople, Head-Gordon and Raghavachari 1987), QCISDT (Cremer and He,
  Eqs. (79)–(82)) and CISD(T) are as in 27.0.
- Reference program (R-07): `reference/so_brute_force.py` evaluates MPn (Rayleigh–Schrödinger
  perturbation theory to fifth order), CI-n, CC-n, QCI-n (Cremer and He, Eqs. (79)–(83); QCISD
  also in the unlinked form of Pople et al.) and the (T) corrections from their published
  definitions with matrices over all determinants, independently of the generated equations, for
  RHF, UHF and ROHF references (ROHF: semicanonical orbitals, H₀ = f_oo + f_vv; ROMPn, ROHF-CI-n,
  ROHF-CC-n, ROHF-QCI-n). It checks itself against PySCF (Full-CI, MP2/UMP2/ROMP2, CISD, CCSD,
  UCCSD on the ROHF orbitals, CCSD(T)) to 10⁻¹² E_h. Its 16 cases (`so_reference.json`) cover
  every family with RHF, UHF and ROHF references; CI runs `so_brute_force.py --check`.
- New tests (R-07): CI-n = CC-n = Full-CI for n electrons (2, 3 and 4 electrons; RHF, UHF and
  ROHF), against ΨLab's determinant Full-CI and the reference's; QCI-n is not exact (its deviation
  from Full-CI is printed). Size consistency at 100 Å (H₂O⋯H₂ RHF, OH⋯H₂ UHF and ROHF; STO-3G;
  until B9 FH⋯H₂ in place of H₂O⋯H₂):
  QCISD, QCISD(T), QCISDT and QCISDTQ to 1 × 10⁻¹⁰ E_h (largest error 1.7 × 10⁻¹¹ E_h, that of the
  SCF); the errors of CISD and CISD(T) are printed.
- Tolerances (R-32): the spin-orbital methods agree with the reference within 1 × 10⁻¹¹ E_h
  (largest deviation 2.2 × 10⁻¹² E_h; 27.0 tested 2 × 10⁻⁸ and claimed 10⁻¹²). B9 (OI-34): the
  2.2 × 10⁻¹² E_h (Linux and macOS, every CI run) is LiH/6-31G MP2 and an error of the stored
  reference: MP2 is not stationary in the orbital rotations, and `so_brute_force.py` stops PySCF's
  SCF at an orbital gradient of 10⁻¹⁰; with PySCF at 10⁻¹² ΨLab's MP2 agrees within 2.4 × 10⁻¹³
  E_h. Each case now prints SCF − reference and its largest deviations of E and of E − E_SCF;
  the methods with single excitations agree within 8.1 × 10⁻¹³ E_h. The RHF test
  compares the kinetic energy with PySCF (1 × 10⁻⁸ E_h; largest deviation 7.3 × 10⁻⁹ E_h) instead
  of the virial ratio (2 ± 5 × 10⁻³); the `psilab_example*` tests compare key values of their
  output files with stored values (`backend/tests/data/example_values.txt`) instead of the exit
  status alone.

**Work package WP4: CI that fails when it should (R-08, R-09, R-10, R-11, R-31).**

- UI smoke test, time limit (R-08): 27.0 ran the smoke test as one step with `continue-on-error`, so
  a test cut off by its 170-min limit reported success (runs 46890091549 and 46947613832), and the
  crash reports, collected at the end of the script, were never read. The test now runs in four
  shards (`xcode/ci/ui_smoke.sh APP OUT N`), each a step with a 60-min limit and without
  `continue-on-error`; a later shard still runs after a failed one. Each shard writes a sentinel
  file at its last line, and a check step (`xcode/ci/ui_smoke_check.sh`) fails the job if a sentinel
  is missing or an assertion failed, with a table of the shards in the job summary. Crash reports
  are collected in their own step, which runs in every case (`xcode/ci/ui_smoke_crashes.sh`); any
  report fails the job. A failing smoke test therefore fails the app run, and `releases.yml`
  publishes a tag only when the latest app run of its commit passed.
- UI smoke test, assertions (R-09): 27.0 made 144 text dumps of tabs without checking them (26 were
  killed at 90 s and left empty), several checks only printed "NOT found" to the log, and
  scroll_shot timed out in 12–13 of its 14 calls. The helper `xcode/ci/axtool.swift` now reads the
  window and presses, selects and scrolls in-process through the Accessibility API, instead of one
  System Events request per element; a control without a title or description is found by its label
  (the text in the same row or the section header above it). Every dump fails, naming its tab, when
  it is killed, empty or its tab is missing; the Summary and main result tabs are checked against
  expected strings (the `expect`, `expect_line`, `expect_re`, `expect_absent` and `frames` calls of
  `xcode/ci/ui_smoke.sh`; the job summary gives the assertions passed and failed per shard). A text
  that cannot be scrolled fully into view fails (until B8 a text partly in view as far as the pane
  scrolls was accepted); each fallback (the pane's scroll bar, scroll-wheel events) is named in the
  log. The NO₂ ROMP2 energy is compared to 10⁻⁸ E_h, as its last digit differs
  between runners. Screenshot names and the UI strings the script matches are unchanged; the 17.0
  checks follow the H-atom start-up window, and the 20.0 section launches the H₃⁺ Full-CI
  opt+freq+sp job. Duration: 176.4 min in one step (run 47749305845) → 59.8 min in four shards of
  10.8, 18.5, 17.7 and 12.9 min (run 48074625021). A wrong expected He⁺ energy (−2.00000001 E_h)
  failed exactly that assertion and the run (run 48087840279).
- Manual full run of the backend tests (R-10): the job *rhf-full* (`backend.yml`, run by hand with
  *full*) built four test programs but also ran `psilab_job_tests`, which it did not build; it had
  never been run (0 manual runs among 485). It now builds `psilab_job_tests`; run 47799354329 passed
  in 102 min (RHF against PySCF 23 + 8 cases, gradients 10 + 1, correlated gradients 2, full-mode
  jobs 3: LiH CCSDT and CCSDTQ opt+freq, H₂O CCSDT freq).
- Size limits of the tests (R-11): `PSILAB_TEST_MAX_NBF` and `PSILAB_TEST_MAX_DET` must be finite
  non-negative numbers (an integer for NBF), otherwise the test exits with status 2; 27.0 read `0`
  or `abc` as a limit that skipped every case (`psilab_gradient_tests`: 31 checks instead of 81, exit
  status 0). Every limited group prints `cases: <group>: N run, M skipped (<limit>)`, and a group
  checked against an external reference (PySCF, published values) fails if the limit
  skips all of its cases. Full mode is `PSILAB_TEST_MAX_NBF > 200` in every test (`test_jobs.cpp`
  had ≥ 100); the limits are read in `backend/tests/test_limits.h`.
- Workflows (R-31): `permissions: contents: read` in `backend.yml` and `app.yml`; Python 3.12 with
  the package versions pinned in `reference/requirements-ci.txt` (NumPy 2.5.5, SciPy 1.18.1, h5py
  3.16.0, PySCF 2.15.1, geomeTRIC 1.1.1); time limits for every job (build-and-test 90 min,
  pyscf-reference 60 min, the app job 280 min, 325 min since the unit tests of WP6); `.gitignore`
  covers `Testing/`, `build-*/`, `ui-smoke/`, `.venv/`, `.vscode/` and `.idea/`.
- CI workflows (batch B4, PR #99): the actions run on Node 24 (checkout v7.0.1, setup-python v7.1.0,
  upload-artifact v7.0.2), pinned by commit SHA and updated by Dependabot (OI-17, OI-18); backend
  and app run on a push to `main`, on a pull request to `main` and by hand, no longer on a push to
  any branch (OI-19); *rhf-full* runs weekly, Monday 01:17 CET / 02:17 CEST (OI-04); the runner
  retry re-runs attempts 1 and 2 (OI-20) and names unfinished jobs (OI-21); both build-and-test
  jobs print the largest SO-engine deviation (OI-34).
- UI smoke test end to end (batch B8, OI-32, OI-33): the app's own messages are checked as the app
  shows them: the "Saved molecules" alert for a damaged `Molecules.json` (the file left as it is,
  one copy with the same bytes), the red reference message, the Run-bar line and the disabled Run
  button; also the UHF alpha and beta orbitals of O₂ and the thermochemistry footnote. A text passes
  only when it is verified fully in view (the cause of the failed scrolling on the runners is
  described in `docs/reviews/handover/B8.md`). 337 → 395 assertions.

**Work package WP5: the release pipeline (R-12, R-13).**

- **Releases from a tag** (R-12; maintainer decision of 6 December 2026): a release is published
  only from a tag `v<version>` that the maintainer pushes on a commit of `main`, and only when the
  latest backend run and the latest app run of that commit have both passed; the release holds the
  build of that app run. A push to `main` alone publishes nothing. The tag must equal
  `MARKETING_VERSION` of its commit; a tag with a suffix (`v28.0-rc1`) is published as a prerelease
  and never marked as the latest. A tag pushed before the builds of its commit have finished waits
  for them: the workflow runs again whenever a backend or app run completes. A run that did not
  pass, another version, a commit outside `main` or an expired build stops it with a message naming
  the cause, and nothing is published; one release run at a time. The procedure is described under
  "How a release is made". 23.0–27.0 published the first successful app build of `main` with a new
  `MARKETING_VERSION`, without the backend tests. On 2 December 2026 (times in GMT+1) app run 378
  lost its macOS job after 15.0 min without a runner (20:22); the two re-runs of its releases run
  were skipped, because a re-run replays the cancelled event, and v27.0 was published only at 23:32
  by a later run.
- **One version** (R-12): `MARKETING_VERSION` in `xcode/project.yml` is the version. The backend
  workflow fails when `kProgramVersion` (`backend/include/psilab/jobs.h`) differs from it, and
  compares the whole line of `psilab --version` with it (27.0: a third copy, `grep -q "27.0"` in
  `backend.yml`, which also matched 127.0).
- **Runner retry** (R-13): GitHub cancels a macOS job that finds no runner ("The job was not
  acquired by Runner of type hosted even after multiple attempts"; 35 jobs between 13 November and 2
  December 2026, after 15.0–194.6 min in the queue). A backend or app run of `main` that ends so is
  re-run 30 min later (once in WP5; since B4 up to twice, attempts 1 and 2), by `.github/workflows/runner-retry.yml`; only the cancelled jobs run
  again. The cause is read from the check-run annotations of the jobs; a run cancelled by a person
  or by a newer run, or with any other failure, is not re-run. First uses (GMT+1): app run 413 (the
  merge of WP5) found no runner at 23:43 on 8 December, was re-run at 00:13 and passed at 01:21 on
  9 December; app run 425, which failed a UI smoke assertion, was not re-run.
- **CI** (R-12): a tag push no longer starts a second backend and app run of the tagged commit. The
  workflow comment that every run of `main` is kept was wrong: GitHub keeps one waiting run per
  concurrency group and cancels it when a third push arrives. The comment is corrected; the
  configuration is unchanged.

**Work package WP6: Swift unit tests (R-14, R-23).**

- Unit tests of the app (R-14). In 27.0 the Swift code of the app (about 21,000 lines) was tested
  only through the screenshots of the UI smoke test. The XCTest bundle `app/PsiLabTests` (101
  tests in WP6, 110 in 28.0; hosted by the app) now covers:
  - the request that `currentInput` sends for every molecule, job, method and reference;
  - the checks made before a run;
  - the decoding of backend JSON fixtures written by the command-line program;
  - `MoleculeStore`;
  - the formatting of numbers, units and labels;
  - the exact energies.

  `app.yml` runs the tests before the Release build and the UI smoke test, and a failing test fails
  the job (see *Continuous integration*, **Unit tests**).
- Saved molecules (R-23). 27.0 read a `Molecules.json` that did not decode (damaged, or written in
  another format) as an empty list. The next time a molecule was kept or removed, the file was
  overwritten and every kept molecule was lost. Now:
  - The file is left as it is and copied next to it as `Molecules-unreadable-<yyyyMMdd-HHmmss>.json`.
    If an earlier launch already made a copy with the same bytes, that copy is reused.
  - The alert "Saved molecules" names the file, the reason (e.g. `missing "title" at [0]`) and the
    copy. It appears once per problem, not once per window.
  - The molecule menu starts empty. `Molecules.json` is replaced only when a molecule is kept,
    changed or removed.
  - A missing or empty file is still read as an empty list.

  The four R-23 tests were run once in CI without the fix, and exactly these four failed; with the
  fix they pass.
- Checks before a run (WP6b; defects D1 and D2, found by the new tests). In 27.0 two invalid inputs
  reached the backend, which refused them only when its estimate or the calculation reached it:
  - D1: Run and the potential curve did not check a multiplicity that does not fit the electron
    count (e.g. H₂O as a doublet).
  - D2: the app had no check of its own for RHF with an open shell (the Li atom, or O₂ as a
    triplet).

  Now the app reports both before any backend call:
  - in red under Multiplicity or under Reference, e.g. "Restricted Hartree–Fock (RHF) needs a
    closed-shell singlet; multiplicity 3 (triplet) needs UHF or ROHF.";
  - in the Run bar: "Not possible with these settings (see Charge, Multiplicity and Reference).".

  Run is disabled, and neither a calculation nor a potential curve is started. The checks of the
  charge and multiplicity come first; the reference is checked only when those fit.

**Work package WP7: terminology (R-28).**

- The method is written Full-CI (in capitals FULL-CI) everywhere: the output files of the app and
  of `psilab`, the JSON, the report of HeH⁺, the archive, the terminal messages, the JSON export of
  the app, the documentation and the comments; 27.0 wrote it with a space outside the app's
  interface. The abbreviation FCI and the keyword `method = FCI` are unchanged; the method name is
  read in any case, with or without a space or hyphen, so input files of 27.0 still run.
- The app no longer converts the backend's texts for display or back for files: it shows and
  exports them as the backend writes them. Results files of 27.0 and earlier (archives of output
  files, JSON exports) still open with their labels, notes and messages in the Full-CI form; their
  output file and report are shown as written.
- `examples/outputs`: the startup example (H₂ Full-CI/aug-cc-pCV5Z) and `h2o-ccsd-opt-freq.out`
  (written by 13.0) were edited, not recomputed: only the name changed, in the text and in the
  archive section. Batch B6 then recomputed both with 28.0 (see *The release (batch B6)* below).

**Work package WP7: constants, masses and nuclear-motion assignments (R-18, R-20, R-29, R-33, R-34).**

- **One edition of the physical constants (R-33): CODATA 2018**, defined once per language
  (`backend/include/psilab/constants.h`; the app's `Units` in `app/PsiLab/Formatting.swift`), each with
  its CODATA value in a comment: a₀ = 0.529177210903 Å, E_h = 219474.6313632 cm⁻¹ = 27.211386245988 eV,
  m_u/m_e = 1822.888486209, m_p/m_e = 1836.15267343, α = 7.2973525693·10⁻³. 27.0 converted geometries
  with the CODATA 2022 bohr (0.529177210544 Å, 6.8·10⁻¹⁰ relative smaller) and the nuclear-motion
  module used m_u/m_e = 1822.8883 of the original program (1.0·10⁻⁷ relative smaller). Effects: the
  built-in and Å-given geometries are 6.8·10⁻¹⁰ relative shorter in bohr, which moves the total
  energies of the reference cases at fixed geometries by up to 5.9·10⁻¹⁰ E_h and their nuclear
  repulsion by up to 6·10⁻⁹ E_h. Largest change of a total energy per file of `backend/tests/data`
  (27.0 → 28.0, E_h): `so_reference.json` 5.9·10⁻¹⁰ (SCF of stretched H₂O),
  `stability_reference.json` 5.3·10⁻¹⁰, `ecp_reference.json` 2.9·10⁻¹⁰, `molecules_reference.json`
  1.5·10⁻¹⁰, `orbitals_reference.json` 1.4·10⁻¹⁰, `custom_reference.json` 1.3·10⁻¹⁰,
  `basis_sets_reference.json` 8.1·10⁻¹¹, `rhf_reference.json` 4.6·10⁻¹¹,
  `cc_molecules_reference.json` 4.1·10⁻¹¹, `fci_reference.json` 1.4·10⁻¹¹. Energies at optimised
  geometries or at geometries given in bohr (`optimization`, `scan`, `ts`, `gradient`,
  `correlated_gradient`) changed by ≤ 7.1·10⁻¹² E_h, except H₂ RHF/aug-cc-pVTZ in
  `frequency_reference.json` (4.8·10⁻⁹ E_h; its optimised H positions moved by 3.8·10⁻⁷ bohr).
  The vibration–rotation levels fall by 2–6·10⁻⁴ cm⁻¹ (H₂¹⁶O zero-point level
  4638.305505 → 4638.305272 cm⁻¹; ν₂, ν₁, ν₃ 1595.075112, 3657.048242, 3755.727332 cm⁻¹). The PySCF
  reference data in `backend/tests/data` were recomputed with the CODATA 2018 bohr, all but the
  Full-CI case LiH aug-cc-pVTZ (5.50·10⁶ determinants), which is still stored at the 27.0 geometry
  (`R_bohr` 3.0139241982103218 in `fci_reference.json`; the other LiH cases 3.013924196165641). The
  test computes it at the stored R, so the comparison stays consistent. It is skipped by the default
  limit (`PSILAB_TEST_MAX_DET` = 5·10⁵) but run by the manual job *rhf-full*, which sets the limit to
  2·10⁷. Its change would be about 10⁻¹¹ E_h (the other two LiH Full-CI energies moved by 3.0 and
  5.6·10⁻¹² E_h). LiH aug-cc-pCVTZ was never stored. The nuclear-motion test references were
  recomputed with the original program's amtoau set to 1822.888486209.
- **¹⁸O (R-18)**: the H₂¹⁸O kinetic energy uses the nuclear mass of ¹⁸O, 17.9947710 u (the AME 2020
  atomic mass 17.999159612 u less 8 mₑ), like ¹⁶O and ¹⁷O; 27.0 used the atomic mass 17.999161 u. The
  levels rise by 0.029 (zero-point level) to 0.075 cm⁻¹ ((0 4 0)); band origins by 0.013 ((0 1 0)) to
  0.046 cm⁻¹ (converged grid, Radau ns1 = 20, np = 24).
- **Isotopes (R-29)**: every isotope label is the mass number of its tabulated mass (27.0: "144Nd" for
  the mass of ¹⁴²Nd, "162Dy", "162Ho", "168Er", "98Tc" for 98.907 u, "261Rf" … "266Mt" for 267–278 u,
  "0Ds" … "0Og"); the app's ion masses (H … Ar) are the backend's AME 2020 values (27.0: AME 2012,
  up to 1.9·10⁻⁷ u different); the table covers Z = 1–118, as its comment now says.
- **Assignments of the nuclear-motion levels (R-20)**: with the eigenvectors and expectation values,
  every level gets normal-mode quanta (v₁ v₂ v₃), the label J_KaKc and ortho/para: in the level
  table of the output file and the export, in `psilab`'s summary, in the JSON (`assignment` of each
  level) and in the app's level table. (v₁ v₂ v₃) come from the spreads of the wavefunction along the
  symmetric stretch, the bend and the antisymmetric stretch relative to the lowest level; for J = 0
  they are refined by the energy order of the stretching polyads and bending ladders and, in Radau
  coordinates, by the exchange symmetry of the two hydrogens (A₁: v₃ even, B₂: v₃ odd). Kc follows
  from the K block (the block K = 0 … J holds the levels with Kc ≡ J mod 2, the block K = 1 … J
  those with Kc ≡ J + 1), Ka from the energy order of the levels of one vibrational state
  (τ = Ka − Kc increasing); ortho: Ka + Kc + v₃ odd for H₂O, even for D₂O. The labels are
  approximate. Checked for H₂¹⁶O on the converged grid (Radau, ns1 = 20, np = 24): the 40 lowest J = 0
  levels (to (1 6 0), 12381 cm⁻¹ above the zero-point level) carry their known band labels,
  including the local-mode pairs of the polyad v₁ + v₃ = 3; J = 1: 1₀₁ 23.7953, 1₁₁ 37.1377,
  1₁₀ 42.3723 cm⁻¹ above the zero-point level; J = 3: 3₀₃ 3₁₃ 3₂₁ 3₃₁ and 3₁₂ 3₂₂ 3₃₀. Limits: in
  Jacobi coordinates the exchange symmetry is not available, and v₁ and v₃ of the local-mode pairs
  from v₁ + v₃ = 3 on can be interchanged; for J > 0 the quanta are the rounded spreads, reliable for
  the lower bands. Without eigenvectors (or expectation values) no assignment is made.
- **J = 1 test (Appendix A.2 of the review)**: the original program runs J = 1 as one block
  K = −1, 0, 1. Built from `reference/nuclear_motion` and run on the test grid, its levels are those of
  ΨLab's block K = 1 … J alone (24 of 24 to 1.1·10⁻⁵ cm⁻¹); the levels of the block K = 0 … J (1₀₁,
  1₁₁, …) are missing from it, so the union of ΨLab's blocks cannot equal its block. The test compares
  the block K = 1 … J with the original and the union of both blocks with the known levels.
- **Smaller items (R-34)**: the optimiser names the SCF reference of its initial analytic Hessian
  ("analytic UHF Hessian"; 27.0: "RHF" for UHF and ROHF jobs); the single point's coupled-cluster
  threshold max |Δt| < 10⁻⁸ (10⁻⁹ in derivative jobs) is documented where it is set (B10, OI-45:
  10⁻⁹ in every job); the comment on
  the Cartesian d shells of the 6-31G family names Gaussian's convention (not the Basis Set
  Exchange's markings); the app says "The H₂⁺ calculation failed: …" and "The hydrogen-like atom
  could not be computed: …" instead of "The orbital could not be drawn: …" for those errors; unused
  Swift code removed; the nuclear-motion input refuses integers beyond the range of `int`
  (`ns1 = 4294967316` became 20) and length units on tolerances; the README section "Version 5.0
  (next version)" is now "Version 5.0 in detail (historical)".
- `examples/outputs/water-radau-small.out` was recomputed (levels −2 to −6·10⁻⁴ cm⁻¹, assignments
  added); `h216o-j10-radau-ns1-50-np-50.out` (10 h on 12 threads) was not and remains the output of
  22.0 (batch B6 left it so, by the maintainer's decision; OI-46).

**Work package WP8: duplicated helpers and the thread count of the tensor products (R-26, R-30).**
No number changes.

- Jobs at the same time (R-26): the number of threads of the tensor products (coupled-cluster
  Lambda equations and densities, the spin-orbital engine) is passed with each job. 27.0 kept it in
  a global that every such job set at its start and read during its products, so a single job and a
  potential-curve scan running at the same time in the app raced on it (ThreadSanitizer reports
  the race) and could run with each other's thread count. A new test runs coupled-cluster jobs at
  the same time through the C API and compares their results with those of the same jobs run one
  after the other.
- One copy of each helper (R-30): the elapsed time (`seconds_since`: 20 copies in the backend, one
  in `api.cpp` under another name, 13 in the tests) and the printf-style formatting (7 file-local
  copies besides `strprintf`) are defined once, in `backend/include/psilab/helpers.h` and
  `backend/src/helpers.cpp`; each former copy's behaviour is kept (until B10, OI-43, also the length at
  which it cut a text, 1023 or 2047 characters; since B10 no text is cut). The nuclear masses of the nuclear-motion module are
  `nuclear_mass` in `backend/include/psilab/constants.h`, beside the atomic masses, with their
  provenance; the values are unchanged. As decided by the maintainer, the large files are not
  split.
- The rest of R-30 (batch B10, OI-42, OI-44): the remaining inline elapsed-time expressions use
  `seconds_since`, and a test-local formatter with a 64-byte buffer is gone. No number changes.

**Work package WP9: one name for the program (maintainer decision).** No number, output value or
behaviour changes. The developer names follow the program name ΨLab:

- the JSON developer program is `psilab-json` (`./build/psilab-json`, CMake target
  `psilab_json_cli`); the library target is `psilab_core`; the terminal program `psilab` and the
  library `psilab_text` keep their names;
- the C++ namespace is `psilab`; the public headers are in `backend/include/psilab/`; the C API in
  `psilab_api.h` is `psilab_run`, `psilab_run_job`, … with the types `psilab_job` and `psilab_mesh`;
- the macros are `PSILAB_USE_ACCELERATE` (also the CMake option), `PSILAB_DEFAULT_BASIS_DIR` (the
  compile-time default that the environment variable `PSILAB_BASIS_DIR` overrides),
  `PSILAB_TEST_DATA_DIR` and `PSILAB_PRINTF_FORMAT`;
- the test programs are `psilab_*_tests` (the core tests of `test_psilab_core.cpp`:
  `psilab_core_tests`);
- the app's sources are in `app/PsiLab/` (`PsiLabApp.swift`, `PsiLabEngine.swift`,
  `PsiLab-Bridging-Header.h`), and its types are `PsiLabOutput`, `PsiLabEngine`, … .

Saved data are not affected: the molecules stay in `Application Support/ΨLab/`, and no settings
key contained the old name.

**Developer documentation (batch B5).** No code or number changes:

- The H₂O/STO-3G QCISDTQ and Full-CI values in the WP3 entry are the stored CODATA 2018 values, and
  the largest change of the stored reference energies through the new bohr is given per file (OI-22).
- CISD(T) is stated as ΨLab's own definition (the QCISD(T) triples formula with CISD coefficients in
  intermediate normalisation, f = 2); the comparison with Psi4's fnocc covers QCISD(T) only (OI-23).
- The manual Xcode set-up (`app/SETUP.md`, "Adding to Xcode") names every Swift and every backend
  source instead of stale lists (OI-24); the 26.0 entry, the 5.0 chapter (now "historical") and the
  UI smoke counts are updated (OI-25); a dated note corrects the WP3 handover on macOS CI (OI-26).
- The LiH aug-cc-pVTZ Full-CI reference is stored at the 27.0 geometry and is reached by *rhf-full*
  (OI-27); the decisions on ⟨r⟩ in the level table and on the dense nuclear-motion limit are recorded
  in the WP2 entry (OI-28, OI-29).

**The release (batch B6).** The version is 28.0 (`MARKETING_VERSION`, `kProgramVersion`) with the
build number 28; the backend workflow also checks that the build number is the major number of the
version (OI-06). The notes of a GitHub Release are the section of its version in this README
(`.github/scripts/release-notes.sh`). The job *rhf-full*, with the tests of the ctest label `long`,
ran on the release commit's tree before the release (OI-04).

**The archived example outputs (OI-46).** `examples/outputs/h2o-ccsd-opt-freq.out` (13.0) and the
startup example `h2-fullci-aug-cc-pcv5z-opt-aug-cc-pcvqz-optfreqsp.out` (16.0) were recomputed with
28.0 from their inputs; the H₂ input, `h2-fullci-aug-cc-pcv5z-opt-aug-cc-pcvqz-optfreqsp.inp`, is
new (written from the input echo of the 16.0 file). Both were computed on 4 threads under Linux
with the portable matrix products: their header lines *Threads* and *Matrices* say so. The H₂O file
of 13.0 was written the same way; the H₂ file of 16.0 was written on a Mac with Accelerate on 12
threads. The results shown are unchanged: H₂O E(CCSD) = −76.2708591742 E_h, ω = 1649.84 cm⁻¹; H₂
R(H–H) = 0.741995 Å, ω = 4399.92 cm⁻¹, E = −1.1742521028 E_h. What changes: the starting distances
in bohr (CODATA 2018 bohr, R-33; H₂ 1.4011185388 → 1.4011185378 bohr) and with them the first
energies and gradients by 10⁻¹⁰–10⁻⁹; the SAD guess of 14.0 in the first SCF iterations of H₂O; the
signs of orbitals and the rotation of degenerate orbital pairs, and with these the intermediate
Davidson iterations of Full-CI (the converged energies are the same); the H₂ wavenumber by
7·10⁻⁵ cm⁻¹, inside the spread of the analytic Full-CI Hessian from one run to the next (10⁻³ cm⁻¹
between 2 and 4 threads); and the texts and sections added since (the SCF stability analysis of
R-16, the input lines, en dashes). `h216o-j10-radau-ns1-50-np-50.out` (22.0; 10 h on 12 threads) was
not recomputed (maintainer's decision).

### 27.0
**Exact solutions for every one-electron system of the menus: the hydrogen-like ions He⁺ … Ar¹⁷⁺ (an atom with the charge that leaves one electron) and the hydrogen molecule ion H₂⁺ in prolate spheroidal (elliptic) coordinates, with the job "Exact solution of the Schrödinger equation" and the method "Analytic Solution".**

- **Sidebar.** Whenever the chosen atom or molecule has one electron, the job menu offers
  **0 Exact solution of the Schrödinger equation** and the method menu **Analytic Solution**
  (section *Exact (one electron)*); 25.0 offered them for the H atom only. One electron is found
  for an atom of the menu (H–Ar) whose charge is Z − 1 (He with charge +1, Li with +2, …, Ar with +17)
  and for *Molecules ▸ H₂⁺* or H₂ with charge +1. Choosing the job switches the method to *Analytic
  Solution* (and back) and sets the multiplicity to the doublet (one electron); a note under the charge
  points to the exact solution while a numerical job is chosen. The inputs the exact solution does not
  use are faded but keep their values: the multiplicity, the reference, the basis set, the job's options
  and the size estimate. **The charge stays active** (it chooses the ion; a charge with more than one
  electron returns to the numerical job) and so does **R(H–H) of H₂⁺** (the Born–Oppenheimer energy
  depends on it). Run computes nothing. View ▸ Hydrogen Molecule Ion H₂⁺ (Exact) (⌥⌘3) chooses H₂⁺
  with the exact solution; launch argument `-psilabExact YES` (with `-psilabMolecule He -psilabCharge 1`,
  or `-psilabMolecule H2+`).
- **Hydrogen-like ions** (Summary and Methods ▸ Analytic of 25.0/26.0, with the nuclear charge Z).
  H = −½Δ − Z/r is hydrogen's Hamiltonian in ρ = Zr times Z², so E_n = −Z²/(2n²) E_h and
  ψ_nlm(Z; r) = Z^{3/2} ψ_nlm(1; Zr) exactly. Every equation of the Summary carries Z (the Hamiltonian in SI
  and atomic units, the radial equation and V_eff, R_nl in 2Zr/n, N_nl with (2Z/n)³, E_n with its table in
  E_h, eV and cm⁻¹). The closed forms up to n = 3, and on Methods ▸ Analytic up to n = 10, are those of the
  ion (e.g. He⁺: Ψ₁₀₀ = 2√2/√π e^{−2r}). A new section covers the scaling (⟨r⟩ = (3n² − l(l+1))/(2Z)), the
  reduced mass with the nucleus of the ion (⁴He … ⁴⁰Ar, AME 2020 masses) and the Dirac energy of 1s₁/₂ (Ar¹⁷⁺:
  0.43 % below −Z²/2). On Methods ▸ Analytic:
  - the spectral series ×Z² on a wavelength axis that follows Z (He⁺ 20 nm – 3 µm, Ar¹⁷⁺ 0.25 – 40 nm;
    He⁺ n₁ = 3 Fowler's series, n₁ = 4 Pickering's series), with the reduced-mass option;
  - R_nl(Zr), the |ψ|² surfaces at 0.05·Z³/n⁶ (the shapes of hydrogen, 1/Z the size) and the gallery.
  The backend has the nuclear charge in every function of `hydrogen.cpp` (C API `psilab_hydrogenic_radial`,
  `psilab_hydrogenic_surface`; the 25.0 functions remain, with Z = 1).
- **H₂⁺ solved exactly** (`backend/src/h2plus.cpp`, `backend/include/psilab/h2plus.h`, C API `psilab_h2plus`
  (JSON) and `psilab_h2plus_surface`). In the Born–Oppenheimer approximation the electronic equation of
  H₂⁺ (and of any one-electron diatomic Z_A, Z_B) separates in ξ = (r_A + r_B)/R, η = (r_A − r_B)/R, φ:
  Φ = X(ξ)Y(η)e^{imφ}, with two ordinary differential equations coupled by the separation constant λ and
  p² = −E_el R²/2.
  - **Solution.** For a given p each equation is a Sturm–Liouville eigenvalue problem for λ: the η
    equation in normalised associated Legendre functions (exact matrix elements of η and η²), the ξ
    equation in Hylleraas–Laguerre functions (ξ²−1)^{m/2} e^{−p(ξ−1)} L_n^m(2p(ξ−1)) (the integrals by
    generalised Gauss–Laguerre quadrature, exact here), as in Hunter and Pritchard (1967) and Scott,
    Aubert-Frécon and Grotendorst (2006). The state with q nodes in η and k in ξ is the root of
    f(p) = μ_k(p) + ν_q(p). By the Hellmann–Feynman theorem f′(p) = 2p(⟨ξ²⟩ − ⟨η²⟩) > 0, so the root is
    unique and Brent's method finds it to machine precision. Then E_el = −2p²/R², the normalised Φ, its
    nodes, the labels of the united atom (1sσ_g, 2pσ_u, 2pπ_u, 3dσ_g, …), the term symbols (²Σ_g⁺, …) and the
    separated atoms H(n) + H⁺.
  - **Accuracy.** Checked against the literature (`psilab_h2plus_tests`, 182 checks):

    | quantity | ΨLab 27.0 | literature |
    |---|---|---|
    | 1sσ_g, R = 2 bohr, E (E_h) | −0.6026342144949 | −0.6026342144949 (Madsen and Peek 1971) |
    | 1sσ_g minimum R_e (bohr), E (E_h) | 1.99719331, −0.6026346191066 | 1.997193320, −0.6026346191065 (Scott et al. 2006) |
    | D_e | 0.1026346 E_h = 2.7928 eV | 0.1026346 E_h (E above and −0.5 E_h of H(1s) + H⁺) |
    | 2pσ_u, 2sσ_g, 2pπ_u at R = 2: E_el (E_h) | −0.6675343922, −0.3608648753, −0.4287718199 | Bates, Ledsham and Stewart 1953 |
    | HeH²⁺ 1sσ, R = 4 bohr, E_el (E_h) | −2.2506053878 | (two-centre problem, Z_A = 2) |
    | UHF/aug-cc-pV5Z, R = 2 bohr | −0.6026222715 (1.2·10⁻⁵ E_h above) | variational upper bound |

    The tests also check that (Ĥ − E)Φ = 0 at random points (Cartesian finite differences); the
    normalisation and orthogonality (cylindrical quadrature); the united atom (He⁺ 1s, 2p and λ → l(l+1))
    and the separated atoms (H(1s) + H⁺, H(2p) + H⁺); the minima of 2pσ_u (the van der Waals well,
    R = 12.546 bohr, 6.08·10⁻⁵ E_h), 2pπ_u (7.931 bohr) and 3dσ_g (8.834 bohr); the LCAO energies; the
    isosurfaces; and the C API. 20 states take 0.03 s; 7 curves of 140 points about 0.6 s.
  - **Summary**: the Hamiltonian, the elliptic coordinates, dV and the Laplacian, the separation
    and the two equations, the method, the table of the states at R (E_el, E = E_el + 1/R, p, λ, the
    nodes, the dissociation limit), the potential-energy curves of 1sσ_g, 2pσ_u, 2sσ_g, 2pπ_u, 3dσ_g,
    3pσ_u and 3dπ_g with the minima, and the **minimal-basis LCAO-MO** for comparison:
    S, α, β and E± = (α ± β)/(1 ± S) in closed form at R; R_e = 2.4928 bohr, D_e = 1.764 eV;
    with the optimised exponent ζ = 1.238, R_e = 2.003 bohr, D_e = 2.354 eV. It also
    compares the last numerical calculation of H₂⁺ (e.g. UHF in a basis set) with the exact energy at its
    R, and lists the references.
  - **Methods ▸ Analytic** (for H₂⁺): R (slider, the sidebar's value), the state (the menu or a click in
    the table), and for m ≠ 0 cos mφ, sin mφ or e^{imφ}. It shows the curves (with the LCAO curves,
    dashed), X(ξ) and Y(η) with their nodes, Φ and |Φ|² along the axis, Φ in the plane through
    the nuclei (sign as colour, the nodal ellipses and hyperbolas) and the |Φ|² surface in 3D with both
    nuclei (the density slider, 64³ – 150³ points, the frame fixed as for the H atom).
- **UI smoke test**: He⁺, Ar¹⁷⁺ and H₂⁺ with the exact solution (Summary, Methods ▸ Analytic) first.

**About ΨLab** shows Version 27.0 (27); psilab --version prints 27.0.

### 26.0
**Equations set as TeX sets them, Ψ_nlm = N R_nl Y_l^m with the normalisation factor N, no crash in the gallery of shells n ≥ 8, the analytic page opening with 1s, a density slider that changes the surface.**

- **Equations (Summary of the exact solution, Methods ▸ Analytic) laid out as TeX lays out a displayed
  equation** (`MathView.swift`). 25.0 centred every piece of an equation vertically, so a subscript
  lifted its base letter (2mₑ, 4πε₀r), the denominator 2n² of E_n = −1/(2n²) E_h did not line up, and the
  right side of the math-italic T̂ was cut off (its glyph reaches beyond its advance width). Now:
  - one baseline for every piece; fractions in display style with the bar on the math axis (0.25 em),
    the numerator's baseline 0.42 em above it and the denominator's 0.94 em below (more if their letters
    need it); super- and subscripts placed from the baseline of their base (0.36 em up, 0.25 em down,
    70 %), a superscript at the top of a tall base ((2/n)³), a subscript under an italic overhang (V_eff);
  - ∑ with its limits below and above; the font's own ( ) [ ] around a line of text, drawn brackets around
    taller content; roots and brackets skip the 0.2 em line gap that a SwiftUI text line of Latin Modern
    Math has above its letters (measured on the app's screenshots);
  - the italic correction of the math-italic letters (T̂, V̂ complete);
  - TeX's spacing: thick spaces around relations, medium ones around binary operators, a thin space after
    a comma, no space after a unary minus (= −1/(2n²), = −0.500000); E_h and mₑ with upright subscripts;
  - one size for every equation of the Summary (25.0: 15, 16, 17 and 22 pt, fractions at 90 %);
  - Ψ_{10,l,m} with commas (25.0: Ψ_{109+9}), x²−y² as scripts (the math font has no superscript digits).
  The layout was checked with a preview renderer, a port of the parser and of the layout rules drawn with
  Latin Modern Math, on all 38 equations of the app (the closed forms up to n = 10 included).
- **Ψ_nlm = N R_nl(r) Y_l^m(ϑ, φ)** on the Summary: R_nl =
  (2r/n)^l e^{−r/n} L_{n−l−1}^{2l+1}(2r/n) and Y_l^m = P_l^{|m|}(cos ϑ) e^{imφ} unnormalised, and the
  normalisation factor N = N_nl N_lm from ∫|Ψ|² r² sin ϑ dr dϑ dφ = 1 (25.0 had put the factors into R_nl
  and Y_l^m). Methods ▸ Analytic plots the normalised radial function N_nl R_nl(r).
- **Formulas in the explanatory text** of the sidebar, the Summary and Methods ▸ Analytic (E_n, Ψ_nlm =
  N R_nl Y_l^m, l_z, V_eff, E_h) with real sub- and superscripts (25.0 showed "E_n", "ψ_nlm", "Y_l^m").
- **Methods ▸ Analytic**:
  - **no crash with the gallery of shell n ≥ 8**: 25.0 made one SceneKit view (with its own Metal
    renderer) per function of the shell, 64 and more for n ≥ 8, and a new one for every new surface.
    Each 3D viewer now keeps one SceneKit view for its whole life (a new surface replaces the scene in
    it), and the gallery shows pictures made by one shared off-screen renderer; the picture under the
    pointer turns into the 3D viewer (drag to rotate, scroll to zoom). The backend computes all 490
    surfaces of n = 8 … 10 cleanly (AddressSanitizer, UndefinedBehaviorSanitizer);
  - the page opens with **n = 1, l = 0, 1s** (the gallery with shell 1);
  - the **density slider changes the |Ψ|² surface on the screen**: the viewer keeps one frame (where
    |Ψ|² reaches the smallest density of the slider), so the 1s sphere grows and shrinks with the
    density (25.0 framed every surface anew, so a sphere looked the same at every density); the view
    keeps its rotation when the density changes;
  - the switch Real (cos mφ, sin mφ) | Complex (eⁱᵐᵠ).
- **Methods tab**: a page without a result keeps the Analytic | Hartree–Fock | … switch at the top (25.0
  moved it to the middle of the window); the Full-CI page without a result shows a 3 × 3 grid of circles
  (`circle.grid.3x3`: every determinant) instead of f(x).
- **CI** (`.github/workflows/app.yml`, `backend.yml`): one run at a time per branch and event
  (`concurrency`). A newer push to a branch cancels the run still going for its previous commit (on main
  every run is kept, as each may become a release). A pull_request run from a branch of this repository
  skips its jobs, because the push run of the same commit already checks it and its result appears on
  the pull request. Until 25.0 every push to a pull-request branch queued two macOS builds (push and
  pull_request); the macOS runner takes one at a time, and the waiting duplicates ended as cancelled
  runs (shown as failures, without a step run). Pull requests from forks are still built.
  *Note (28.0):* this entry records 26.0. Since 28.0 a release is published only from a tag
  `v<version>` (28.0, WP5), and the workflows run as described under
  [Continuous integration](#continuous-integration).

**About ΨLab** shows Version 26.0 (26); psilab --version prints 26.0.

### 25.0
**The hydrogen atom in the opening window: chosen in the sidebar with the new job "Exact solution of the Schrödinger equation" and the new method "Analytic Solution" (Summary and Methods ▸ Analytic, |ψ|² surfaces up to n = 10); one fixed grid for the three eigenvector maps of the nuclear motion.**

- **Electronic structure: the opening window shows the analytic solution of the Schrödinger
  equation of the hydrogen atom**.
  - **Sidebar**: the window opens with *Atom/Molecule ▸ H*, the job **Exact solution of the Schrödinger
    equation** and the method **Analytic Solution** — both offered for the H atom only. Choosing the job
    switches the method to *Analytic Solution* (and back: a numerical method leaves the exact solution);
    the inputs the exact solution does not use (charge, multiplicity, geometry, reference, basis set, size
    estimate) stay visible but faded, keeping their values; Run computes nothing. Any other job or method of the menus computes
    the H atom numerically in a basis set (HF/aug-cc-pV5Z energy prepared: UHF, 0.6 s, E = −0.4999947846
    E_h); the Summary of the analytic solution then compares it with E₁ = −0.5 E_h. View ▸ Hydrogen Atom
    (Analytic) (⌥⌘1) chooses H with the exact solution. This replaces the H₂ example of 17.0–24.0 at launch.
  - **Summary** of the exact solution: the Hamiltonian in SI
    and atomic units, the whole Schrödinger equation in spherical coordinates, l̂² and l̂_z, the
    separation ψ = R(r) Y_l^m(ϑ, φ) and the radial equation with V_eff, the energy levels
    **E_n = −1/(2n²) E_h**, the quantum numbers n = 1, 2, …; l = 0 … n − 1; m = −l … l and the n²-fold
    degeneracy (a table of E_n in E_h, eV and cm⁻¹ for n ≤ 10), R_nl and Y_l^m in general (associated
    Laguerre and Legendre functions), **the eigenfunctions in closed form up to n = 3**
    and their real combinations (p_x = (p₊₁ + p₋₁)/√2, p_y = (p₊₁ − p₋₁)/(i√2), d_xz, d_yz,
    d_x²−y², d_xy), and the angular momenta l(l+1)ℏ² and mℏ. The equations are typeset in LaTeX's
    fonts — **Latin Modern Math**, the OpenType math font of TeX Live (Knuth's Computer Modern design),
    variables in its math italic (𝑟, 𝜓, 𝜗, ℏ) — with fractions, roots, accents and growing brackets
    (`MathView.swift`, a small LaTeX subset), on the Summary and on Methods ▸ Analytic. The font is
    bundled unchanged with its licence (`app/PsiLab/Fonts/`, GUST Font License / LPPL) and registered
    for the app's process at first use. Ψ₃₀₀ has the normalisation
    1/(81√(3π)).
  - **Methods ▸ Analytic** (the first page of Methods; View ▸ Analytic ⌥⌘2, View ▸ Hydrogen Atom ⌥⌘1):
    - the **spectrum**: the energy levels by l (Grotrian diagram, energy or ∝ −1/n scale) with the allowed
      transitions Δl = ±1 of the chosen series; the Lyman, Balmer, Paschen, Brackett, Pfund and Humphreys
      lines on a logarithmic wavelength axis (the visible band in colour); a table of the lines of a series
      (λ in vacuum, ν̃, ΔE in E_h and eV, the series limit), optionally with the reduced mass μ/mₑ =
      m_p/(m_p + mₑ) (Hα 656.47 nm instead of 656.11 nm);
    - **any eigenfunction up to n = 10**, real (p_x, p_y, p_z, d_xy, d_x²−y², …, f_xyz, …; for l ≥ 4 cos mφ
      and sin |m|φ) or complex (e^{imφ}), **in closed form** — exact for every n ≤ 10: the coefficients of
      R_nl and of P_l^|m| are single products of factorials, binomials and powers of 2/n, kept as prime
      powers, written with integer polynomials and a prefactor (a√b)/(c√(dπ)), e.g.
      ψ₃₁₀ = √2/(81√π) r(6 − r) e^{−r/3} cos ϑ; E_n, ⟨r⟩ = (3n² − l(l+1))/2, the nodes;
    - **R_nl(r) and the radial density P(r) = r² R_nl²** (Swift Charts), with the radial nodes, the
      maximum and ⟨r⟩, optionally all l of the shell;
    - the **directional diagram** of the angular part (a vector of length |Y(ϑ, φ)| in every direction,
      the sign — or for a complex function the phase — as colour): rotatable in 3D and as a section in
      the xz, yz or xy plane;
    - **|ψ|² as in the Mathematica notebook** (RegionPlot3D of |ψ_nlm|² > 0.05/n⁶): the surface
      |ψ|² = c by marching tetrahedra on a cube grid (64³, 100³ or 150³ points; the density adjustable
      from 0.01 to 100 times 0.05/n⁶), rotatable, coloured by the sign (real functions) or by the
      phase mφ (complex functions), and a **gallery of every function of a shell n = 1 … 10** (n² viewers;
      the notebook stops at n = 4); click a name to draw it in the large viewer;
    - every 3D plot (directional diagram, |Ψ|² surface, each function of the gallery) is a **3D viewer** like
      the orbital viewer of the Orbitals page: drag to rotate, scroll or pinch to zoom, a button returns to
      the starting view (z up); **Ψ_nlm = …** in closed form (LaTeX fonts) stands above the large viewers;
  - The functions come from the backend (`backend/src/hydrogen.cpp`; C API `psilab_hydrogen_radial`,
    `psilab_hydrogen_angular`, `psilab_hydrogen_surface`): R_nl by the Laguerre recurrence, P_l^m by the
    Legendre recurrence (no Condon–Shortley phase). New test program
    `psilab_hydrogen_tests` (877 checks): the eigenfunctions up to n = 3 and their real combinations at
    points, R_nl normalised and orthogonal and ⟨r⟩ for every n ≤ 10, every Y_l^m (l ≤ 9) normalised, the
    1s maximum at 1 bohr and 32.33 % within 1 bohr, the 1s sphere and the two lobes of 2p_z, every n = 10
    surface at the notebook's density, the C API.
- **Nuclear motion ▸ Eigenvectors: one grid for R₁ – R₂, R₁ – θ and R₂ – θ, fixed through the levels,
  smaller maps.** 24.0 gave each R – θ map its own round θ step and took the θ range from the Legendre
  points of the K block of the level, so the grid lines lay elsewhere than in R₁ – R₂ and the top of the θ
  axis moved between levels. Now the R axis has the same ticks in all three planes, and the θ axis is
  laid onto it: with m intervals between the first and last R tick (t₀ … t_m), θ(R) = 180° (R − t₀)/(t_m − t₀),
  so the θ ticks 0°, 180°/m, …, 180° lie exactly on the horizontal grid lines of R₁ – R₂ (the R step is
  chosen so that 180°/m is a round angle: 60°, 45°, 30°, 20°, 15°, else 36°, 22.5°, 18°). The grid depends on
  the R grid only, so it is the same for every level, K block and plane. The maps are squares of
  420 × 420 pt (axes included; 24.0: at least 560 pt high and as wide as the panel), the tick labels of the
  vertical axis have a fixed width, so the plot area does not move when the plane changes. The 24.0, 23.0
  and 22.0 layouts stay in the context menu of a map (`defaults write org.psilab.PsiLab
  eigenvectorPlotLayout square`, `squareCells` or `v22`).

**About ΨLab** shows Version 25.0 (25); psilab --version prints 25.0.

### 24.0
**Eigenvector maps with equal axis steps in every plane, a faster switch between the two kinds of calculation and faster nuclear-motion tabs.**

- **Eigenvectors tab: the R₁ – θ and R₂ – θ maps are drawn like the R₁ – R₂ map.** In R₁ – R₂
  (both axes in Å) a step between two tick marks is as long across as up, so the grid lines form
  squares. 23.0 gave the R – θ maps square *cells*, but the grid is not uniform in either
  coordinate (Hermite points in R, Legendre points in cos θ), and Charts chose the ticks of each
  axis on its own, so a tick step of R and one of θ had different lengths on the screen. Now the
  tick values and the shape of the plot area are chosen together: a round step s_R in Å (about six
  steps across the range ΔR), a round step s_θ in degrees (1, 2, 3, 5, 10, 15, 20, 30, 45, 60 or
  90°) nearest to s_R · Δθ/ΔR, and the plot area's width : height = (ΔR/s_R) : (Δθ/s_θ), so that
  one step is exactly as long on both axes and the map is nearly square, like R₁ – R₂ (e.g. ΔR =
  1.0 Å, Δθ = 170°: steps of 0.2 Å and 30°, width : height = 5 : 5.67). The R₁ – R₂ map gets the
  same round step on both axes explicitly. The 23.0 square cells and the 22.0 panel width stay in
  the context menu of a map (*Plot Size of R₁ – θ and R₂ – θ*; `defaults write org.psilab.PsiLab
  eigenvectorPlotLayout squareCells` or `v22`).
- **Speed.**
  - *Electronic structure ⇄ Nuclear motion*: the switch at the top of the sidebar no longer
    animates the window. 23.0 changed the kind inside an animation, so the whole sidebar and
    detail column (tables, charts, 3D viewers) were animated into place; now only the capsule
    of the switch moves.
  - *Levels tab* (the first tab of Nuclear motion): lazy rows, only the rows on screen are built
    (23.0: a Grid of about 600 cells with selectable text for the 100 levels of the startup example,
    built and laid out whenever the interface was shown). The columns share the width (at most
    760 pt).
  - *Matrix tab*: the image of the Hamiltonian is made only when the picture, the colouring or the
    appearance change, the densities of the readout are decoded once (23.0: the image, up to a
    million pixels, was decoded and coloured again at every move of the pointer).
  - *Matrix and Eigenvectors tabs*: the readout of the cell under the pointer is an object of its
    own, so a move of the pointer redraws only its line (23.0: the whole tab, with every cell of
    the map).
  - The nuclear-motion estimate (size and memory) is remembered for its inputs (23.0: asked from the
    backend at every redraw of the sidebar), and the electronic-structure estimate is not asked
    again when the sidebar is shown again with unchanged inputs.
- **File ▸ New Window** (⌘N) opens a window of its own again. In 23.0 macOS added the new window as
  a tab of the front window (automatic window tabbing: the windows of ΨLab share a tabbing
  identifier, and with *Prefer tabs when opening documents* or a window that already shows tabs
  AppKit tabs the next one in). Automatic tabbing is now switched off while the window opens, and
  a window that still lands in a tab group is moved to a window of its own. Tabs stay available:
  *File ▸ New Tab* (⌘T) and the + of the tab bar.
- **Versions**: the reference of the MSc thesis behind the nuclear-motion program is given at 20.0,
  the version that built the program into ΨLab (before: at 21.0).

**About ΨLab** shows Version 24.0 (24); psilab --version prints 24.0.

### 23.0
**Every processor core for the nuclear-motion calculation, a window or tab per calculation, the nuclear-motion interface opening with the results of H₂¹⁶O for J = 10, nuclear-motion results as JSON, square R – θ eigenvector maps, one-line headers on the Geometry tab.**

- **Parallel nuclear-motion calculation.** In 22.0 only the products H x and the potential at the
  grid points ran on several threads; the run of the startup example (below: 1 250 000 basis
  functions, 297 500 000 non-zero elements, 100 levels) took 10 h 01 min on 12 threads, almost all
  of it on one core. Now on all threads (`threads = 0`, the default: every hardware thread):
  - the **ILU preconditioner** (the two triangular sweeps of the symmetric Gauss–Seidel factors,
    about two thirds of the time of a conjugate-gradient iteration): **level scheduling** — a row
    of the forward sweep needs the rows of its lower triangle, so its level is one more than
    theirs; the rows of one level are independent and are shared by the threads (in parts of
    equal numbers of non-zero elements), the levels one after the other with a spin barrier. For
    the DVR Hamiltonian the level of the row (K block b, i, j, l) is i + j + b·np + l, so there are
    about 2·ns1 + nb·np levels of thousands of rows (ns1 = np = 50, J = 10: 598 levels of 2 090 rows
    on average). Each row is computed exactly as in the serial sweep: **the same bits**;
  - the vector operations of every linear solver and eigensolver (inner products, norms, axpy, the
    updates of CG, MINRES, Chebyshev and BiCG): a vector is cut into chunks of 8192 numbers, and an
    inner product sums one partial sum per chunk in chunk order, so that the result has the same
    bits for every number of threads;
  - the **reorthogonalisation** of the Lánczos and Davidson vectors: classical Gram–Schmidt twice
    (“twice is enough”) instead of modified Gram–Schmidt twice — two parallel sweeps over the
    basis per pass instead of 2m vector operations one after the other (the same orthogonality);
  - the **Ritz vectors** (in the startup example 100 vectors from 447 Lánczos vectors at every step
    from step 403 on): one parallel pass over the Lánczos vectors for all of them, the sums in the
    order of 22.0 (the same bits);
  - the assembly of the Hamiltonian (the row lengths are known, the rows filled in parallel), the
    products H x split by non-zero elements instead of rows (the rows of K > 0 blocks are longer),
    the matrix pictures, the expectation values and eigenvector pictures (the levels in parallel).

  The parallel regions run on a **persistent thread pool** (`run_parallel`, also used by the
  electronic-structure code) instead of threads started for every call, which a solver calling
  thousands of short regions per second could not afford. The results do not depend on the number
  of threads (tested to the last bit: 70 304 basis functions, Lánczos/CG/ILU and
  Jacobi–Davidson/MINRES/ILU on 1 and on 4 threads; the level tables of 22.0 are reproduced).
  Measured on 4 cores (Xeon, 2.3 GHz; H₂¹⁶O, J = 4, K = 1 … 4, Radau, ns1 = np = 30, 108 000 basis
  functions, 30 levels): **293 s with 22.0, 131 s with 23.0** (129 Lánczos steps, 5104 CG
  iterations in both); an ILU sweep 2.7 times, H x 3.2 times faster than on one core. The sweeps
  are limited by the memory bandwidth, so more cores give more, but not proportionally more.
- **Electronic structure**: up to 256 threads (22.0: at most 64), every hardware thread by default;
  its parallel regions now run on the thread pool.
- **Windows and tabs.** 22.0 had one model for the whole app: a second window, or a new tab of
  *View ▸ Show Tab Bar*, showed the same calculation as the first. Now every window and every tab
  has its own: one tab can show an electronic-structure calculation while another shows a
  nuclear-motion calculation, or a second nuclear-motion calculation, each with its own inputs,
  results, progress and *Cancel*, and both can run at the same time (on the same cores). *File ▸
  New Window* (⌘N), *File ▸ New Tab* (⌘T; the + of the tab bar does the same; it opens the window
  and adds it as a tab of the front window); the title (the label
  of the tab) is “ΨLab · Electronic structure” or “ΨLab · Nuclear motion”; the menus act on the
  window or tab in front (all but New Window and New Tab are disabled when none is). The molecules
  kept in the molecule menu are one list in all windows (a molecule saved in one tab appears in
  the others). The launch arguments of the UI test apply to the first window only. Only the last
  nuclear-motion result of all windows keeps its eigenvectors for *Export Eigenvalues and
  Eigenvectors…* (each can be 1 GB); an older one says that it has to be run again.
- **Nuclear motion: the startup example.** The nuclear-motion interface opens with the results of
  H₂¹⁶O, J = 10, K = 1 … 10 (npar = 1), Radau coordinates, ns1 = np = 50, Re = 2 bohr, Rmax =
  0.8 bohr, the 100 lowest levels with eigenvectors and expectation values by Lánczos with
  conjugate gradients, the ILU preconditioner and the Gaussian start vector (tolerances 10⁻¹⁰ E_h,
  10⁻⁸ E_h, 10⁻¹²; 1000 iterations; 10 × 50² × 50 = 1 250 000 basis functions), in every tab —
  Levels, Geometry, Matrix, Eigenvectors, Convergence, Output — read from its output file in the
  app's resources (`examples/outputs/h216o-j10-radau-ns1-50-np-50.out`, written by ΨLab 22.0 in
  10 h 01 min; read in the background, the tabs say so meanwhile), with its inputs in the sidebar,
  so that *Run* repeats it. As the H₂ example of the electronic-structure interface (17.0) it is
  not shown with launch arguments of ΨLab. *Export Eigenvalues and Eigenvectors…* needs a run (the
  file has no eigenvectors).
- **Nuclear motion: Export Results as JSON…** (⌥⇧⌘E, also *Export JSON…* on the Levels tab):
  the complete result as JSON — the archive of its output file (format 1, `"archive": {"kind":
  "nuclear-motion"}`: levels, expectation values, K weights, eigenvector and matrix pictures, the
  eigensolver's history, the linear solves, the grids and the input; for the startup example
  about 8 MB). *File ▸ Open Output File…* opens the JSON file again and shows it in every tab, as
  an output file. 22.0 had disabled the item in the nuclear-motion interface.
- **Eigenvectors tab: the R₁ – θ and R₂ – θ maps** as large as the R₁ – R₂ map (at least 560 pt
  high, 22.0: 380 pt) and with square cells — a horizontal step of the grid as long as a vertical
  one: width : height = R points : θ points, a square for ns1 = np (22.0 stretched them to the
  width of the panel). The 22.0 size is kept: the context menu of a map, *Plot Size of R₁ – θ and
  R₂ – θ*, switches back (*Panel Width, 380 pt High (22.0)*); it is remembered
  (`defaults write org.psilab.PsiLab eigenvectorPlotLayout v22`, or `square`).
- **Geometry tab**: each header on one line with its unit — ⟨r⟩ (Å), ⟨r²⟩^1/2 (Å), ⟨r³⟩^1/3 (Å),
  ⟨r⁻¹⟩⁻¹ (Å), ⟨r⁻²⟩^−1/2 (Å), ⟨r⁻³⟩^−1/3 (Å), ⟨HOH⟩ (°) — with real superscripts, in 15 pt (the
  size of the values; 22.0: 13 pt on two lines), 12-pt column gaps so that the table fits next to
  the sidebar. The two tables (expectation values, K weights) are now **lazy rows**: only the
  levels on screen are built. 22.0 built every cell (a Grid in a ViewThatFits, laid out more than
  once); with the 100 levels of the startup example (1800 cells and 1000 K weights) the app did not
  respond for about a minute when the tab opened (found by the UI smoke test). The value columns
  share the width of the window; in a very narrow window the numbers shrink a little instead of
  scrolling sideways.

- **Fixed: the estimated number of non-zero elements** (sidebar, *Size of the calculation*, and
  `psilab --estimate`) counted np elements for two neighbouring K blocks in every row, also in the
  first and the last block, which have one neighbour only: 310 000 000 instead of the
  297 500 000 of the Hamiltonian for J = 10, K = 1 … 10, ns1 = np = 50 (the number on the Matrix and
  Convergence tabs was right). Now exactly N·(2·ns1 + np − 2) + 2·(nb − 1)·ns1²·np² (N the basis
  functions, nb the K blocks), tested against the built matrix; the memory estimate follows
  (12.8 GB for that calculation, with the 8 bytes per row of the ILU level schedule).
- **Releases on the page of the *releases* workflow**: the workflow `releases.yml` now publishes
  every new version (job *publish*, after each successful app build of `main`; 22.0: a step of the
  app workflow, so the releases of 8.0 to 22.0 appear only among the app runs, and the page of
  `releases.yml` ended with its run 10 of 16 November). 23.0 is the first release published there.
- **README title and introduction**: they now name both kinds of calculation, the electronic
  structure and the nuclear motion. The title and the introduction of 22.0, word for word:

  <details>
  <summary>Title and introduction of the README up to 22.0</summary>

  Title: **ΨLab — a native macOS quantum-chemistry app**

  ΨLab computes small molecules — closed and (15.0) open shells, with RHF, UHF and ROHF references —
  with Hartree–Fock, Møller–Plesset perturbation theory (MP2–MP5), configuration interaction (CISD …
  CISDTQ, spin-adapted Full-CI), quadratic CI (QCISD … QCISDTQ) and coupled cluster (CCSD … CCSDTQ):

  </details>

Tests: 905 checks of the nuclear-motion module (16 new: the same bits on 1 and 4 threads; the estimated
non-zero elements equal those of the Hamiltonian).

**About ΨLab** shows Version 23.0 (23); psilab --version prints 23.0.

### 22.0
**Nuclear motion: output files that open again in every tab, nuclear-motion input files for the terminal version, the expectation-value table aligned, the eigenvectors of every level, the layout of the Geometry and Eigenvectors tabs.**

- **Output file** of the nuclear-motion calculation (app and `psilab`): the header of the
  electronic-structure output files (rules of 88 columns, *ΨLab 22.0* centred, the program and the
  start time), an **Input** section with the calculation as a `psilab` input file (it runs the same
  calculation), and at the end the termination banner of the electronic-structure files:

  ```
  ========================================================================================
    Normal termination of ΨLab 22.0 at 2026-11-27 14:34:59; total time 20 min 17 s.
  ========================================================================================
  ```

  (*Termination … the eigensolver did NOT converge*, *Error termination* and *Calculation
  cancelled* otherwise). The header of the electronic-structure output files has *ΨLab 22.0* in the
  middle of the line as well (21.0: four columns left of it).
- **Expectation values**: the level number is right-aligned in a column as wide as the largest one
  (at least three characters), so that r1 and r2 stay in one column: `  1 r1`, ` 10 r1`, `100 r1`
  (21.0 moved the rows of levels 10–99 one column and those from 100 two columns to the right).
- **Archive of the results** before the termination banner, as in the electronic-structure files
  since 13.0: the complete result as JSON (format 1, `"archive": {"kind": "nuclear-motion"}`) —
  levels, expectation values, K weights, the Hamiltonian pictures (runs of zero bytes shortened,
  `rle:` and `~n.`; about a tenth of the size), the eigenvector pictures, the eigensolver history,
  the linear solves and the grids. **File ▸ Open Output File…** recognises it, switches to the
  nuclear-motion interface and shows the file in **every tab** (Levels, Geometry, Matrix,
  Eigenvectors, Convergence, Output) with the banner *Results read from …*; the inputs of the
  sidebar stay. Opening an electronic-structure file from the nuclear-motion interface switches back.
  Only *Export Eigenvalues and Eigenvectors…* needs a run (the eigenvectors themselves are not in
  the file). The output file of a calculation like that of the screenshots (ns1 = np = 50, 100
  levels) is about 10 MB.
- **Eigenvectors tab: every level.** 21.0 drew the first 60 levels only (the level menu ended at
  60 of 100). The pictures now cover every level as long as they hold at most 8 million numbers in
  all — all 500 levels up to ns1 = np = 50, about 130 levels at ns1 = np = 100.
- **Eigenvectors tab, R₁ – R₂**: both axes in Å at the same scale (the plot is square for the equal
  ranges of R₁ and R₂; 21.0 stretched it to the width of the panel, so 0.2 Å was longer across
  than up) and taller.
- **Geometry tab**: the table of the expectation values (and of the K weights) spans the whole
  width of the window, its seven value columns sharing the free width (21.0: a narrow table at the
  left); in a narrow window it scrolls sideways as before.
- **Matrix tab**: the colouring *log₁₀ |H_ij|* with the subscript *ij* as one subscript (21.0 showed
  "Hᵢ j": the system font has no subscript j, U+2C7C) — the two buttons are now drawn by SwiftUI.
- **Terminal version: nuclear-motion input files** (`psilab water.inp > water.out`, see
  [Nuclear motion in the terminal](#nuclear-motion-in-the-terminal-220)). The output file is the
  one of the app, archive included, so a calculation run on a Linux machine opens in the app.
  `psilab --example nuclear` prints a commented input, `psilab --estimate` gives the size and the
  memory.

C/C++ API: `run_nuclear_motion` takes an appendix writer (the archive); new
`nuclear_termination_text`, `is_nuclear_input_text`, `parse_nuclear_input_text`,
`nuclear_input_text`, `nuclear_example_input`, `nuclear_archive_text`, `centred_line`. Tests: 889
checks of the nuclear-motion module (18 new: the input files, the layout of the output file, the
archive and its matrix pictures, the pictures of 105 levels); a CTest runs the example input with
`psilab`.

**About ΨLab** shows Version 22.0 (22); psilab --version prints 22.0.

### 21.0
**Nuclear motion: Radau coordinates, the eigenvalues alone or with the eigenvectors, an Eigenvectors tab, inverse power and Rayleigh quotient iteration, every linear solver for every eigensolver, the Gaussian start vector of Algorithm 5.**

The nuclear-motion calculation of 20.0 gains the parts of the original program
cpp_DOPI_expval_array.cpp and of the MSc thesis behind it (see 20.0) that 20.0 did not have yet:

- **Eigenvalues, or eigenvalues and eigenvectors** (the original's `sv`): two switches under
  *Levels*, one always on. With the eigenvalues only, Lánczos forms no Ritz vectors and stops when
  the wanted levels change by less than the tolerance (no residual ‖Hx − Ex‖, shown as —); the
  other methods need the vectors internally and discard them. Expectation values, K weights and
  the Eigenvectors tab need the eigenvectors.
- **Eigenvectors tab** (between Matrix and Convergence): for every level (the first 60) the
  wavefunction ψ = c/(s√w) at the grid points (the DVR coefficient over the sign and the square
  root of the quadrature weight of its DVR function), scaled to +1 at its largest value, as a heat
  map of a cut through that point in the planes R₁–R₂, R₁–θ or R₂–θ (blue–gray–red, so the nodes
  that count the vibrational quanta are the colour changes), or the probability density integrated
  over the third coordinate; below, ρ(R₁), ρ(R₂) and ρ(θ). Hovering gives the value of a cell. The
  signs and weights of the DVR functions are computed (Hermite: (−1)ⁱ for the kinetic-energy
  formula of the original; Legendre: from the transformation matrix): the ground state comes out
  nodeless, the bending fundamental with one node along θ (both tested).
- **Inverse power iteration** (thesis §6.1, the original's `invpower`): x ← H⁻¹x, one linear
  solve per step, convergence factor E₁/E₂; for several levels a block of levels + max(2, levels/2)
  vectors with Rayleigh–Ritz (inverse subspace iteration, factor E_k/E_{p+1}), converged leading
  vectors locked. **Rayleigh quotient iteration** (the original's `RQiteration`): (H − θ)y = x with
  the Rayleigh quotient θ, cubic convergence, the levels one after the other with deflation, each
  from inverse-iteration steps until ‖r‖ < 0.01 θ (from the Gaussian start vector the first level
  directly). MINRES and BiCG solve the indefinite systems; with CG or Chebyshev the shift is
  θ − ‖r‖, below the level by the Kato–Temple bound, so the shifted matrix stays positive definite
  on the complement of the converged levels. A step that does not lower the residual is replaced by
  an inverse-iteration step (after two, the level is finished by inverse iteration): the Chebyshev
  iteration cannot resolve the nearly singular systems near convergence, so it is a poor partner of
  this method (it works, slowly; MINRES is the original's and the recommended choice).
- **Every linear solver for every iterative eigensolver**: preconditioned conjugate gradients,
  MINRES, the **Chebyshev iteration** (the original's `chebyshev`; Saad's Algorithm 12.1, its
  interval of M⁻¹A estimated by 40 Lanczos steps in the M inner product, 10 for a shifted matrix)
  and **BiCG** (the original's `BiCGM`, now preconditioned), each with the ILU (symmetric
  Gauss–Seidel), Jacobi or no preconditioner. For Davidson and Jacobi–Davidson they solve the
  correction equation with H − θ (the original's `CGMfordavidson`, `minresfordavidson`,
  `minresforjacobidavidson`, `ILUprecondfordavidson`, `ILUprecondforjacobidavidson`): Davidson
  with *Inner iterations* > 0 takes that many steps on (H − θ)t = −r (0: the classical t = −M⁻¹r;
  an exact solve would give t = −u, nothing new), Jacobi–Davidson the preconditioned one-step
  correction refined on the projected equation (I − QQᵀ)(H − σ)(I − QQᵀ)d = …, with the projected
  preconditioner. The inner shift σ is 0 (below the spectrum) while ‖r‖ ≥ 0.01 θ and θ afterwards
  (Fokkema, Sleijpen and van der Vorst 1998): accurate solves with a Ritz value far up in the
  spectrum otherwise converged to an excited level from a random start. Where a solver needs a
  positive definite preconditioner of H − θ, its diagonal is |D − θ|. For the symmetric H, BiCG
  with r̃₀ = r₀ reproduces the iterates of CG at twice the products H x (tested: the same number of
  iterations).
- **The Gaussian start vector** (thesis Algorithm 5, the original's `psikiind`), a switch below
  the preconditioner: at every grid point the bond lengths and the angle, a product of Gaussians,
  normalised; the DVR coefficient includes the sign and √w of the DVR function (the original
  alternated the sign from point to point). σ (Eq. 6.36) is the standard deviation of the harmonic
  ground state of a bond and of the angle, σ² = (G/k)^½/2 with the curvature of the surface and
  Wilson's G; μ the vibrationally averaged values the thesis prescribes, estimated from the minimum
  by the first-order shift of a cubic oscillator, −f₃σ²/(2k) (H₂¹⁶O: 1.840 bohr, cf. the original's
  hard-coded 1.8437). Two refinements over the thesis's formula: the amplitude whose square has the
  standard deviation σ is exp(−(x − μ)²/(4σ²)), i.e. Eq. 6.33 with the width √2 σ (with σ itself
  the overlap with the ground state is 0.89; with √2 σ 0.98, and with the averaged μ 0.997); for
  J > 0 the K blocks are combined by Rayleigh–Ritz. Example (10 × 10 × 12 grid, one level,
  Jacobi–Davidson, ILU, CG): Rayleigh quotient 4679 cm⁻¹ against the zero-point level 4639.6 cm⁻¹,
  5 iterations instead of 9; Rayleigh quotient iteration (MINRES, ILU) converges in 2 iterations
  instead of 13. Its Rayleigh quotient and overlap are in the output file and on the Convergence
  tab. With more than one level wanted, Lánczos mixes in 1 % of the random vector (the Gaussian has
  almost no component of the antisymmetric levels).
- **Radau coordinates** (the original's `nkoord = 2`, which it had not written out): R₁, R₂ from the
  canonical point K = α O + (1 − α)(centre of mass of H₁ and H₂), α = (m(O)/M)^½, to H₁ and H₂,
  θ = ∠H₁KH₂; orthogonal, with the reduced masses m(H₁) and m(H₂). The parameters g₁, g₂ of
  Sutcliffe and Tennyson (thesis Table 3.1) belong to the vectors H₁ − S and H₂ − P, which are
  (H₁ − K)/(1 − β + αβ) and (H₂ − K)/(α + β − αβ): the same angle and distances scaled by constants;
  the program uses the distances from K (a Radau grid around 2.0 ± 0.8 bohr then covers the bond
  lengths) and the exact transformation to bond lengths and angle for the potential and the
  expectation values. Checked: the converged levels and expectation values equal those of Jacobi
  coordinates (H₂¹⁶O, ns1 = 22, np = 26: the eight lowest levels agree to 10⁻⁴ cm⁻¹; ns1 = 16, np = 20:
  to 0.01 cm⁻¹ for the five lowest, tested, also for D₂¹⁶O).
- **Units of Re and Rmax** (a question about 20.0): bohr, as in the original program, where
  Re = 2.000 and Rmax = 0.800 enter the grid R = x/allk + Re of the kinetic energy in atomic units
  (masses in mₑ, amtoau = 1822.8883) and the CVRQD routines, which take bohr; only its printed
  expectation values were converted to Å (× 0.529177249).
- **Export of the eigenvalues, the eigenvectors and the Gaussian start vector** (File ▸ Export
  Eigenvalues and Eigenvectors…, or *Export…* on the Levels tab): a sheet chooses any combination,
  written as one text file. The eigenvalues: the level table of the output file (n, E (E_h),
  E (cm-1), E - E1 (cm-1), ||Hx-Ex|| (E_h)). The vectors: one row per basis function, n =
  ((b·ns1 + i)·ns1 + j)·np + l + 1, with K, the grid indices, R₁ and R₂ (bohr), θ (°), the sign s and
  the weight w of its DVR function (ψ = c/(s√w) at the grid point), then the start vector q₁ and the
  normalised eigenvectors c₁ … c_m (with their energies in the header). The backend keeps the last
  result's vectors for this (`psilab_nuclear_export` with the result's `exportId`); the eigenvectors
  need *Eigenvalues and Eigenvectors*, the start vector the Gaussian start vector switch.
- **Fixed: J back to 0.** After J > 0 with the block K = 1 … J, setting jmax back to 0 left that
  block chosen (its picker is hidden for J = 0); the calculation was refused with "J = 0 has only
  the block K = 0" and Run stayed disabled. J = 0 now always means the block K = 0, and the sidebar
  resets the block when J becomes 0.
- **Geometry tab**: the table in a larger type, the units in the headers (⟨r⟩ (Å), …, ⟨HOH⟩ (°)), each
  header on two lines (quantity, unit) with 12-pt column gaps, so that all nine columns fit next to
  the sidebar.
- **Convergence tab**: with Lánczos the two history charts were the same for every linear solver
  and preconditioner. That is correct: the Lánczos iteration works in the Krylov space of H⁻¹, and
  when every solve reaches its tolerance (10⁻¹²) the levels and their changes do not depend on how
  the solves were done (tested to 10⁻¹⁰ E_h). The choices differ in the linear solves, which the
  tab now shows: the linear-solver iterations of every step and the residual of the first and the
  last linear solve, iteration by iteration (e.g. 10 × 10 × 12, 8 levels: 588 iterations with ILU-CG,
  4290 with MINRES without a preconditioner), and the time of every step; also the start vector,
  the Chebyshev interval and the coordinates.
- *Tests* (`psilab_nuclear_motion_tests`, now 871 checks): Radau = Jacobi; every new eigensolver,
  linear solver and preconditioner (with and without the Gaussian start vector) gives the levels of
  the dense diagonalisation to 10⁻⁹ E_h; BiCG = CG; the eigenvalues only; the start vector; the
  eigenvector pictures (normalisation, nodes); the new JSON keys; the export (the level table, one
  row per basis function, normalised vectors, ⟨q₁|x₁⟩, the refusals).
- The UI smoke test adds the Eigenvectors tab and a run in Radau coordinates with Rayleigh quotient
  iteration and the Gaussian start vector.

C API: new input keys `coordinates` (jacobi | radau), `eigenvectors`, `gaussianStart`,
`davidsonInnerIterations`; eigensolvers `inverse-power`, `rayleigh-quotient`; linear solvers
`chebyshev`, `bicg`; in the result `hasVectors`, `g1`, `g2`, `rWeights`, `startVector`,
`chebyshevInterval`, `firstSolve`/`lastSolve`, `exportId`, per step `level`, `linearResidual`,
`seconds`, per level `wavefunction` (base64 float32 arrays) and `residual` null when unknown; the
new function `psilab_nuclear_export` writes the export file.

**About ΨLab** shows Version 21.0 (21); psilab --version prints 21.0.

### 20.0
**Nuclear motion: the rovibrational levels of the water isotopologues; H₃⁺ in the 3D viewers after another result; one form for the note under the molecule menu.**

**3D viewers.** After the start-up example (H₂), an H₃⁺ job (e.g. Full-CI/aug-cc-pVDZ OPT + FREQ + SP)
showed only the background in every viewer: the Summary, the optimisation steps and the normal
modes. The cause was the orientation of the camera, not its distance or the fog (19.0). The starting
view put the camera on the −z side of the optimised triangle (which lies in the xy plane), at the
right distance (9.09 bohr), but SceneKit's look-at (simdLook(at:up:localFront:)) left it facing −z,
away from the molecule, because it had to turn by exactly 180°. The viewers drew no pixel of the
molecule (measured in a diagnostic UI run: 0 pixels differing from the background). The camera's orientation is now
built from the view's own axes (horizontal, vertical, towards the viewer; orthonormal and
right-handed), so every direction works; the orbital viewer uses the same construction. A second
cause showed up in the same test: a viewer on a hidden tab when the result arrived kept its previous
frame (the H₂ of the start-up example under the H₃⁺ result), because SceneKit draws a static scene
only when it sees a change. After every update, camera reset and when its tab is shown, a viewer
now draws for a moment (0.6 s). The UI smoke test repeats the job: the start-up example, H₃⁺ chosen
in the sidebar's menus, ⌘R.

**The note under the Atom/Molecule menu** has the same form for every molecule, the form of H₂⁺:
electrons, ground-state term, closed or open shell, point group, the reference geometry in Å and
bohr, then what the note said before (Full-CI impossible, the STO-nG basis sets of HeH⁺, the MP2
geometry of H₅⁺). For example H₂: *2 electrons, X ¹Σ<sub>g</sub>⁺, closed shell, R = 0.7414 Å (1.40 bohr)*;
NH₃: *10 electrons, X ¹A₁, closed shell, C<sub>3v</sub>, R(N–H) = 1.012 Å (1.91 bohr), ∠HNH = 106.7° (Full-CI
impossible)*. The atoms H–Ar: electrons, ground state, closed or open shell. The notes are drawn
with real subscripts and superscripts (LaTeX): C<sub>3v</sub> is one subscript (before, the Unicode C₃ᵥ set
the v at another height), and in X ²Σ<sub>g</sub>⁺ the g is a subscript.

**Nuclear motion: rovibrational energy levels of the water isotopologues.** The switch at the top
of the sidebar, drawn like the tab bar (a glass capsule, the chosen kind on a lighter capsule),
chooses the kind of calculation: *Electronic structure* (the interface of the
earlier versions, unchanged) or *Nuclear motion*, which has its own sidebar and tabs (Levels,
Geometry, Matrix, Convergence, Output); View ▸ Electronic Structure Calculation (⌃⌘E) and
Nuclear-Motion Calculation (⌃⌘N) switch as well. It is the program cpp_DOPI_expval_array.cpp (kept in
`reference/nuclear_motion`) of the MSc thesis (Károly Kubicskó, *Nagyméretű
rezgési-forgási Hamilton-mátrixok sajátértékeinek és sajátvektorainak effektív számítása*
[Efficient computation of the eigenvalues and eigenvectors of large vibration–rotation Hamiltonian
matrices], MSc thesis in chemistry, Eötvös Loránd University (ELTE), Budapest, 2017; supervisors
Attila G. Császár and Tibor Furtenbacher) built into ΨLab. That program is based on the DOPI program
developed by Császár et al.; the seven articles [1–7] at the end of this entry are the basis of DOPI, its
theory and its applications:

- *Potential*: the CVRQD surfaces of H₂¹⁶O, H₂¹⁷O, H₂¹⁸O and D₂¹⁶O (Barletta, Shirin, Zobov,
  Polyansky, Tennyson, Valeev and Császár, J. Chem. Phys. 125, 204307 (2006)), translated from the
  Fortran 77 files by a script (`backend/tools/cvrqd`). The four files share one surface and differ
  in the adiabatic (BODC) term only. The translation keeps the arithmetic of the gfortran build:
  the default-REAL constants are rounded to single precision, and BREITB3lin clamps R₁ and R₂ to
  3.5 bohr in place, so the later terms use the clamped distances. It agrees with the gfortran
  build to the last bit at 300 000 random geometries for each isotopologue. Energies are measured
  from the minimum of each surface (H₂¹⁶O: 0.003580307136 E_h at r(OH) = 0.957854 Å, 104.500°).
- *Hamiltonian*: Jacobi coordinates R₁ = r(O–H₁), R₂ from the centre of mass of O–H₁ to H₂ and
  θ, with the body-fixed z axis along R₁; a discrete variable representation of **ns1** Hermite
  points in R₁ and in R₂ on Re ± Rmax (default 2.0 ± 0.8 bohr) and **np** associated-Legendre
  points in cos θ for each K; for **jmax** = J > 0 the centrifugal term [J(J+1) − 2K²]/(2μ₁R₁²)
  and the Coriolis coupling of K and K ± 1 in parity-adapted (Wang) blocks, K = 0 … J or
  K = 1 … J. **jmax = 0 gives the vibrational levels.** The matrix (ns1² · np · number of K
  values) is stored sparse (CSR).
- *Eigensolvers*: shift-invert Lánczos with full reorthogonalisation, where every step solves
  H x = q by preconditioned conjugate gradients (ILU, i.e. the symmetric Gauss–Seidel factors of
  the original; Jacobi; or none) or by MINRES; Jacobi–Davidson, where the correction equation gets
  a diagonal one-step approximation refined by projected MINRES; Davidson; and dense
  diagonalisation as a reference for small bases. Every eigenvector is checked by its residual
  ‖Hx − Ex‖.
- *Matrix*: the structure of the sparse Hamiltonian, as large as the tab allows and zoomable (to
  16×; pinch or the slider): the whole matrix in up to 1024 × 1024 pixels (a pixel is a block of
  elements for a larger matrix, coloured by its share of non-zero elements) or its first 1024 rows
  and columns one pixel per element, which shows the dense np × np blocks of j², the diagonals of the
  kinetic energy in R₂ (np apart) and in R₁ (ns1·np apart), and for J > 0 the Coriolis blocks of
  K and K ± 1; or every element's |Hᵢⱼ| on a logarithmic colour scale. Hovering names the rows and
  columns under the pointer.
- *Results*: the levels in E_h and cm⁻¹ with E − E₁ (for jmax = 0 the band origins above the
  zero-point level) and a level diagram; ⟨r⟩, ⟨r²⟩^½, ⟨r³⟩^⅓, ⟨r⁻¹⟩⁻¹, ⟨r⁻²⟩^−½, ⟨r⁻³⟩^−⅓ of both
  O–H bonds and ⟨H–O–H⟩ for every level; the weights of the K blocks; the solver's history; an
  output file (File ▸ Export Results as Text).
- *Checked against the original program* (built with gfortran; 10 × 10 × 12 grid): the J = 0
  levels of H₂¹⁶O, H₂¹⁷O and D₂¹⁶O and the J = 2 levels of both parity blocks agree with its
  printed digits once its potential constant is replaced by the minimum (at most 0.007 cm⁻¹ of
  difference). The expectation values agree as well, and every solver gives the same levels to
  10⁻⁹ E_h (146 checks in `psilab_nuclear_motion_tests`). Example: H₂¹⁶O with ns1 = 24, np = 36
  (20 736 functions) gives a zero-point energy of 4638.3055 cm⁻¹ and ν₂ = 1595.07 cm⁻¹ in 3 s.
- *Two differences from the original*: J = 1 uses the parity-adapted blocks like every other J.
  The original's special case (K = −1, 0, 1 without parity adaptation) multiplied the K = −1 ↔ 0
  coupling by √(J(J+1) − |K|(|K|+1)) = 0 and lost the 1₀₁ and 1₁₁ levels; its lowest J = 1 level
  was 1₁₀. Also, H₂¹⁸O is computed with its own surface (the original's call was commented out,
  so it had no H₂¹⁸O potential).

**The DOPI procedure.** DOPI stands for *discrete variable representation (DVR) – Hamiltonian in
orthogonal coordinates – direct product basis – iterative (sparse Lánczos) diagonalisation*. Theory
and applications:

1. G. Czakó, T. Furtenbacher, A. G. Császár and V. Szalay, *Variational vibrational calculations using
   high-order anharmonic force fields*, Mol. Phys. **102** (23–24), 2411–2423 (2004),
   [doi:10.1080/0026897042000274991](https://doi.org/10.1080/0026897042000274991). Defines DOPI (program DOPI3).
2. G. Czakó, V. Szalay, A. G. Császár and T. Furtenbacher, *Treating singularities present in the
   Sutcliffe–Tennyson vibrational Hamiltonian in orthogonal internal coordinates*, J. Chem. Phys. **122** (2),
   024101 (2005), [doi:10.1063/1.1827594](https://doi.org/10.1063/1.1827594). The radial singularities; H₃⁺.
3. A. G. Császár, G. Czakó, T. Furtenbacher, J. Tennyson, V. Szalay, S. V. Shirin, N. F. Zobov and
   O. L. Polyansky, *On equilibrium structures of the water molecule*, J. Chem. Phys. **122** (21), 214305 (2005),
   [doi:10.1063/1.1924506](https://doi.org/10.1063/1.1924506). Levels of the water isotopologues on the CVRQD
   surfaces.
4. G. Tarczay, T. A. Miller, G. Czakó and A. G. Császár, *Accurate ab initio determination of spectroscopic and
   thermochemical properties of mono- and dichlorocarbenes*, Phys. Chem. Chem. Phys. **7** (15), 2881–2893 (2005),
   [doi:10.1039/b506790a](https://doi.org/10.1039/b506790a). HCCl, DCCl and CCl₂.
5. T. Furtenbacher, G. Czakó, B. T. Sutcliffe, A. G. Császár and V. Szalay, *The methylene saga continues:
   Stretching fundamentals and zero-point energy of X̃ ³B₁ CH₂*, J. Mol. Struct. **780–781**, 283–294 (2006),
   [doi:10.1016/j.molstruc.2005.06.052](https://doi.org/10.1016/j.molstruc.2005.06.052). The extension to rotation
   (J > 0; DOPI3R).
6. G. Czakó, E. Mátyus and A. G. Császár, *Bridging Theory with Experiment: A Benchmark Study of Thermally Averaged
   Structural and Effective Spectroscopic Parameters of the Water Molecule*, J. Phys. Chem. A **113** (43),
   11665–11678 (2009), [doi:10.1021/jp902690k](https://doi.org/10.1021/jp902690k). Averaged structures of H₂¹⁶O and
   D₂¹⁶O.
7. T. Szidarovszky, A. G. Császár and G. Czakó, *On the efficiency of treating singularities in triatomic
   variational vibrational computations. The vibrational states of H₃⁺ up to dissociation*, Phys. Chem. Chem. Phys.
   **12** (29), 8373–8386 (2010), [doi:10.1039/c001124j](https://doi.org/10.1039/c001124j). Treatments of the
   singularities compared.

**About ΨLab** shows Version 20.0 (20); psilab --version prints 20.0.

### 19.0
**The 3D viewers after a new result; H₃⁺ drawn as a triangle; atom labels as badges; the units of
the frequency table explained; in the terminal, structure files run directly and ORCA-style
geometry blocks (`* xyz`, `* xyzfile`) in input files.**

**3D viewers.** The viewer of the Optimisation tab could stay empty (only the background) after a
new job, e.g. H₃⁺ OPT + FREQ + SP after the start-up example. SceneKit's camera control can render
through a camera other than the viewer's own after the molecule was turned or zoomed, while the
depth cueing (fog) and Reset view used the viewer's own camera: the fog, placed for that camera,
could hide the whole molecule. Now every fit of a new molecule (and Reset view) makes the viewer's
camera the point of view again and stops a turn still in motion, and the fog follows the distance
of the camera that renders.

**H₃⁺.** All three H–H bonds are drawn (hydrogen pairs are bonded up to 1.45 times the sum of their
covalent radii, 0.90 Å; before 1.25 times, 0.775 Å, which left out H2–H3 at 0.87 Å), and the
starting view puts H1 at the apex and H2–H3 horizontal, as in the sidebar: for a planar symmetric
top the two axes in the plane are degenerate, and the view before took an arbitrary pair (the
triangle turned by 30°).

**Atom labels** (display menu ▸ Element symbols / Symbols and atom numbers) are rounded badges in
front of their atoms: the symbol in semibold, the atom number as a subscript (H₁, H₂, …), a rim in
the atom's CPK colour (grey for H), drawn over the other atoms, so that a label is no longer cut by
a neighbouring atom, and rendered at three times the text size (sharp when zoomed in). Before: large
text with a heavy outline that the neighbouring atoms could hide.

**Units of the frequency table** (unchanged, now explained below the table): force constants
k = 4π²c²ν̃²μ in mdyn/Å (1 mdyn/Å = 100 N/m = 0.06423 E_h/bohr²), IR intensities in km/mol, the
integrated absorption coefficient of the fundamental in the double-harmonic approximation,
A = N_A/(12ε₀c²)·|∂μ/∂Q|² (974.88 km/mol per e²/u), both as in Gaussian. Each component of a
degenerate mode carries its own intensity: H₃⁺ Full-CI/aug-cc-pVTZ, ν₂ (E′) 2760.13 cm⁻¹,
177.9 km/mol per component, 355.9 km/mol for the band; ν₁ (A₁′) is IR-inactive (0 km/mol).

**Terminal version.** `psilab --version` prints the program version (19.0); since 15.0 it had
printed 15.0. The build needs only a C++17 compiler and CMake 3.16: checked with GCC 9 and CMake
3.16 (Ubuntu 20.04, Linux Mint 20) and GCC 13 and CMake 3.28 (Ubuntu 24.04); on macOS the CI
builds it with Xcode's clang.

**Structures of your own in the terminal.** `psilab water.xyz` runs a structure file (.xyz,
Gaussian .gjf/.com/.gau) without an input file, the settings as `key=value` on the command line;
`psilab *.xyz …` runs several, each into its own `.out`. Input files take ORCA's geometry blocks:
`* xyz <charge> <multiplicity>` with the atoms up to a line `*`, or
`* xyzfile <charge> <multiplicity> <file.xyz>` (see
[Terminal version](#terminal-version-linux-and-macos)). `psilab --help` now lists `geometry` and
`title`, which it had left out.

**About ΨLab** shows Version 19.0 (19).

### 18.0
**The complete starting geometry of the molecules of the menu; no banner on the start-up example.**

**Starting geometry.** Every bond length, angle and dihedral angle of a molecule of the menu is
listed in the sidebar; those the symmetry leaves free are inputs, those it fixes are shown below
them as derived values (grey):

| Molecule | Inputs | Derived |
|---|---|---|
| H₂⁺, N₂, O₂, F₂, Cl₂ | R(H–H), R(N–N), R(O–O), R(F–F), R(Cl–Cl) (Å; in 16.0 and 17.0 "R") | — |
| H₃⁺ | R(H1–H2) = R(H1–H3) (Å), angle H2–H1–H3 (°; 60° = D₃ₕ, the equilateral triangle) | R(H2–H3) |
| H₅⁺ | R(H1–H2) = R(H1–H3), angle H2–H1–H3, R(H4–H5), R(H1–X) | R(H2–H3), R(H1–H4) = R(H1–H5), angle H4–H1–H5, dihedral H2–H1–X–H4 (90°) |
| CO₂ | R(C–O), angle O–C–O (180° = linear) | — |
| N₂O | R(N–N), R(N–O), angle N–N–O (180° = linear) | — |
| CH₄ | R(C–H) | angle H–C–H (109.47°) |
| H₂CO | R(C–O), R(C–H), angle H–C–H | angle O–C–H |

H₂, LiH, HeH⁺, H₂O (R(O–H), angle H–O–H), H₂O₂ and NH₃ (R(N–H), angle H–N–H) keep their inputs.
H₃⁺ and the H₃⁺ unit of H₅⁺ are now given by a bond length and the angle at H1 (before: the H–H
distance(s)); an angle other than 60° gives an isosceles triangle (C₂ᵥ), an angle of CO₂ or N₂O
below 180° a bent starting geometry. Unchanged parameters still run the backend's own geometry.
The line of the optimised parameters also lists the derived values.

**No banner on the start-up example.** The results of the H₂ Full-CI example at start-up are shown
without the banner "Example: H₂, optimisation + frequencies + single point …" above the tabs; a
file the user opens still has its banner.

**About ΨLab** shows Version 18.0 (18): build number 18 (17.0 still had build 16).

### 17.0
**Start-up, the Summary viewer and saving the structures of a job.**

**The app opens with H₂ at Full-CI/aug-cc-pCV5Z//Full-CI/aug-cc-pCVQZ.** Without launch arguments
ΨLab no longer starts with the Szabo–Ostlund calculation of HeH⁺: it shows the results of an
opt+freq+sp job of H₂ — geometry optimisation and harmonic frequencies with Full-CI/aug-cc-pCVQZ
(tight convergence, hybrid GEDIIS/RFO steps), then a Full-CI/aug-cc-pCV5Z single point at the
optimised geometry (Level1//Level2: the single-point energy at Level1 on the geometry optimised at
Level2). The results are read from the output file of that job in the app's resources
(`examples/outputs/h2-fullci-aug-cc-pcv5z-opt-aug-cc-pcvqz-optfreqsp.out`, written by ΨLab 16.0 on
12 threads in 1 min 24 s; since 29.0 written by ΨLab 29.0 on 4 threads in 2 min 16 s:
R(H–H) = 0.741995 Å, ω = 4399.92 cm⁻¹, E = −1.1742521028 E_h); every tab
shows them (the Output tab the output file itself, as written), a banner says that they are the example, and the sidebar holds the inputs of the job,
so that Run repeats it. The Summary header writes such a job as Level1//Level2.

**The Szabo–Ostlund calculation is off by default.** HeH⁺ in STO-nG is a general molecule unless the
switch *Szabo–Ostlund calculation* (Atom/Molecule) is on; the switch now stays visible for HeH⁺ in
STO-nG in both states (in 15.0 and 16.0 it disappeared once switched off). Launch argument:
`-psilabSzaboOstlund YES`.

**Full-CI in the interface.** The app's interface writes the method Full-CI (menus, tabs, cards,
labels, notes and messages, also those taken from the results); the output files of the app and of
`psilab`, the Output tab (which shows the output file as written), the archive and the JSON export
kept the spelling with a space until 27.0 (28.0 writes Full-CI everywhere).

**Summary tab.** The 3D viewer is as tall as those of the optimisation steps (78 % of the visible
height, at least 560 pt, at most 1000 pt; before 60 %, 420–800 pt), and a caption under it says how
to use it, as on the Optimisation tab.

**Saving the structures of an optimisation or a relaxed scan.** Under the 3D viewer of the
Optimisation tab and of the relaxed scan: *Save Step as XYZ…* / *Save Point as XYZ…*, *Save Step as
GJF…* / *Save Point as GJF…* (the shown step or point as an .xyz file or a Gaussian input with the
route for the level of the optimisation; the comment lines give the step or point — for a scan point
also the scanned coordinate — the level and the energy), and *Save All Steps as XYZ…* / *Save All
Points as XYZ…* (every structure in one multi-structure .xyz file, the frames of a trajectory for
Molden, Avogadro, Jmol, VMD or ASE). The Gaussian input of a geometry optimised in an opt+freq+sp
job with a different single-point basis set now writes the basis set of the optimisation (before:
the functions of the single-point set could be written out under the name of the optimisation's).

### 16.0
**The changes asked for after 15.0** (the 15.0 release does not contain them): the
*Atom/Molecule* menu and the geometry parameters of the new molecules, the Dunning sets cc-pVXZ and
cc-pCVXZ before the Karlsruhe sets, the size of impossible calculations, a wider sidebar, Full-CI at
the end of the method menu, en dashes in the output files and taller 3D viewers.

**The Dunning sets cc-pVXZ and cc-pCVXZ.** The basis-set menu (and `psilab`'s `basis` key) adds
cc-pVDZ, cc-pVTZ, cc-pVQZ, cc-pV5Z and the core-valence sets cc-pCVDZ, cc-pCVTZ, cc-pCVQZ, cc-pCV5Z;
the Dunning sets stand before the Karlsruhe sets in this order: cc-pVXZ, aug-cc-pVXZ, cc-pCVXZ,
aug-cc-pCVXZ (44 basis sets in all). The files come from the Basis Set Exchange (data version 0.12,
the version of the other files; its package reproduces aug-cc-pVTZ.gbs byte for byte) with every
element up to Kr it defines: cc-pVDZ, TZ and QZ H–Ar and Ca–Kr, cc-pV5Z H–Ar, Ca and Ga–Kr (the 5Z
sets of Sc–Zn contain i functions, beyond ΨLab's integrals), cc-pCVDZ, TZ and QZ Li–Ar and Ca,
cc-pCV5Z B–Ar and Ca. As in the aug-cc-pCVXZ sets, H and He take the valence functions (cc-pVXZ) in
the core-valence sets. The Gaussian input export writes cc-pVXZ by name and cc-pCVXZ as Gen with
ΨLab's functions.
Checked: SCF energies against PySCF with the same basis files agree to 1.6·10⁻¹⁰ E_h or better
(RHF: H₂O cc-pVDZ, TZ, QZ, cc-pCVDZ, TZ; N₂ cc-pV5Z, cc-pCVQZ; CO cc-pCV5Z, 290 functions; Cl₂
cc-pVDZ; CaH₂ cc-pCVDZ; HeH⁺ cc-pCVTZ; KrH⁺ cc-pVDZ; UHF: triplet O₂ cc-pVTZ).

**Taller 3D viewers.** The height of the molecule viewers follows the height of the tab: 78 % of the
visible area for the optimisation steps, the scan points and the normal modes (at least 560 and
580 pt, before 480 and 500 pt; at most 1000 pt) and 60 % in the Summary tab (at least 420 pt, before
280 pt; at most 800 pt). With the window filling the screen of a 16-inch MacBook Pro, about 630 pt
and 490 pt (1536 × 960 pt display, Dock shown).

**Atom/Molecule menu and size of the calculation.** The first section is *Atom/Molecule*: the atoms
H–Ar, then the molecules by their number of electrons (H₂⁺, H₂, HeH⁺, H₃⁺, H₅⁺, LiH, H₂O, CH₄, NH₃,
CO, N₂, NO, O₂, H₂CO, H₂O₂, F₂, CO₂, N₂O, NO₂, Cl₂), then the kept custom molecules. The molecules
added in 15.0 have geometry parameters like H₂O (`PresetGeometry.swift`): R for the diatomics and
CO₂, R(H–H) of the equilateral H₃⁺, R(N–O) and the angle of NO₂, R(N–N) and R(N–O) of N₂O, R(C–O),
R(C–H) and the angle H–C–H of H₂CO, R(C–H) of CH₄, and four distances of the C₂ᵥ H₅⁺; unchanged, the
backend's geometry is used, changed, the app sends the Cartesian coordinates; after an optimisation
*Use optimised geometry* copies the optimised parameters. The size of the calculation names another
basis set of the menu that gives the molecule exactly the same functions (e.g. LiH: def2-QZVP and
def2-QZVPP, 65 functions each, because the Basis Set Exchange defines the two sets identically for H
and Li; among H–Ar they differ for Na and Mg only; `backend/tools/basis_identity.py` generates the
table from the basis files). Checked: the basis functions per element, their sum and the number of
unique two-electron integrals agree with an independent count from the basis files for all 36 basis
sets of 15.0 and all 38 atoms and molecules. The estimated time and memory are shown also for
impossible calculations, readably (Full-CI of Cl₂ in aug-cc-pCV5Z: 1.98·10⁶⁰ determinants, about
1.7·10⁵⁰ TB and 1.0·10⁷⁴ years; beyond 10³⁰⁰ "more than").

**Sidebar width, method menu, en dashes.** The sidebar is at least 340 pt wide, so the segmented
Hessian control of optimisations (Initial, CalcFC, CalcAll, RecalcFC) fits; the method menu ends
with Full-CI (after coupled cluster). The output files and messages write names and ranges with en
dashes: Hartree–Fock, Møller–Plesset, Szabo–Ostlund, the bonds and internal coordinates R(O1–H2),
D(H3–O1–O2–H4), and element ranges such as H–Ar (columns are padded by characters, not bytes).

### 15.0
**Open shells, many more methods, analytic derivatives for them, new molecules, optimiser options,
spin-adapted Full-CI and hardware acceleration.**

**Molecules and spin (tasks 0 and 4).** The molecule menu (and `psilab`'s `molecule` key) adds the
**atoms H, He, Li, Be, B, C, N, O, F, Ne, Na, Mg, Al, Si, P, S, Cl, Ar** in their ground-state
multiplicities (²S, ¹S, ²S, ¹S, ²P, ³P, ⁴S, ³P, ²P, ¹S, …) and the molecules **H₂⁺, H₃⁺, H₅⁺, N₂, O₂,
F₂, Cl₂, NO, NO₂, CO, CO₂, N₂O, H₂CO, CH₄** (experimental rₑ for the diatomics, NO₂ 1.1934 Å and 134.1°, H₃⁺ an equilateral
triangle of 1.65 bohr, H₅⁺ the C₂ᵥ MP2/aug-cc-pVTZ structure; CO, CO₂, N₂O, H₂CO and CH₄ with the
geometries of the structure files in `examples/`, listed by formula only). **Charge and multiplicity** can be
set for every molecule: two steppers under the molecule menu of the app (with the numbers of α and
β electrons and an immediate check that they fit), `charge` and `multiplicity` in `psilab`.
**References**: RHF, **UHF** (Pople–Nesbet, DIIS on both Fock matrices, ⟨S²⟩ and Mulliken spin
populations) and **ROHF** (Roothaan's effective Fock operator with the canonicalisation of PySCF,
a pure spin state). The default is RHF for closed-shell singlets and UHF otherwise, as in
Gaussian (ROHF for open-shell Full-CI); the app's *Reference* menu, `psilab`'s `reference` key or
Gaussian's prefixes (`UMP2`, `ROCCSD(T)`, `UHF`, `ROHF`) choose another.

**Methods (task 1)**: **MP2, MP3, MP4 (SDTQ), MP5, CISD, CISD(T), CISDT, CISDTQ, QCISD,
QCISD(T), QCISDT, QCISDTQ** next to HF, CCSD … CCSDTQ and Full-CI, all electrons correlated, on
RHF, UHF and ROHF references. They run in a new **spin-orbital tensor engine**
(`so_engine.cpp`, `so_methods.cpp`): block-sparse tensors over the α/β spin blocks, contractions
through the blocked GEMM, a computation graph with common-subexpression elimination, and
**automatic differentiation** (reverse mode, forward tangents, forward-over-reverse). The
equations are generated (`backend/tools/so_equations.py`, 188 connected and disconnected diagrams
up to quadruples with a non-diagonal Fock matrix) and every term's sign and weight is fitted and
checked against brute force. Definitions: MPn is Rayleigh–Schrödinger perturbation theory with the
Møller–Plesset H₀ (non-canonical orbitals: f_oo + f_vv), evaluated order by order (MP5 needs the
third-order quadruples); CI-n is the eigenvalue problem in the excitations up to n; QCI-n keeps the
linear connected terms of CC-n plus (T₂T_m)_C (T₁T₂ in the singles, ½T₂² in the doubles
equation), with E = ⟨0|F T₁ + V T₂|0⟩ (Pople, Head-Gordon and Raghavachari, J. Chem. Phys. 87,
5968 (1987), for QCISD and QCISD(T); Cremer and He, Theor. Chim. Acta 88, 47 (1994), Eqs.
(79)–(83), for QCISDT and QCISDTQ; before 28.0 the quadruples equation also had ½(T₂²)_C, see
28.0); (T) is E = (1/36) Σ t₃ X + f (1/36) Σ t₃ Y with f = 1 for CCSD(T) and f = 2 for QCISD(T)
(the same factors of the singles term as Psi4's fnocc, `psi4/src/psi4/fnocc/triples.cc`). CISD(T)
is ΨLab's own definition, with no primary source: the QCISD(T) triples formula (f = 2) evaluated
with the CISD coefficients in intermediate normalisation; Psi4's fnocc has no CISD(T).
**Verified** (`psilab_so_tests`, references from
`reference/so_brute_force.py`, which evaluates every method from its definition with sparse matrices
over all determinants, independently of the generated equations): all 16 methods for H₂O (RHF),
OH and CH₂ (UHF) in STO-3G and LiH/6-31G agree within 1e-11 Eₕ (28.0, B9: the quadruples of
LiH/6-31G, skipped until B9, run in the weekly test `psilab_so_long_tests`, ctest label `long`);
MP2, CISD, CCSD and CCSD(T) with RHF and UHF agree with PySCF within 1e-11 Eₕ.

**Analytic gradients and Hessians.** The engine differentiates the Lagrangian L = E + Σ λ R
(Λ equations by reverse mode), builds relaxed one- and two-particle densities, and solves the
Z-vector equations; second derivatives follow the 2n + 2 rule (amplitude responses by forward
tangents, the Lagrangian's second derivatives by forward-over-reverse). Status:

| Method | RHF reference (closed shells) | UHF reference | ROHF reference |
|---|---|---|---|
| HF (the SCF) | analytic gradient and Hessian | analytic gradient and Hessian (coupled-perturbed UHF) | analytic gradient and Hessian |
| MP2–MP5, CISD … CISDTQ, QCISD … QCISDTQ | analytic gradient and Hessian | analytic gradient and Hessian | analytic gradient and Hessian |
| CCSD, CCSD(T) | analytic (10.0) | analytic gradient and Hessian | analytic gradient and Hessian |
| CCSDT, CCSDTQ | numerical (general-order engine of 4.0) | analytic gradient and Hessian | analytic gradient and Hessian |
| Full-CI | analytic (10.0) | analytic gradient and Hessian (in the α orbitals) | analytic gradient and Hessian |

**Open-shell references** (`open_shell_correlated.cpp`). The energy is the Lagrangian L = ⟨Γ(t, λ),
H(C)⟩ + z·g(C), where g are the stationarity conditions of the SCF on its non-redundant rotations —
UHF: the occupied–virtual pairs of each spin; ROHF: the closed–open, closed–virtual and open–virtual
pairs of the common orbitals (non-canonical form, ε = Σ_σ F^σ N^σ) — and z their multipliers. z·g
is linear in the Hamiltonian, so its one- and two-particle density (Coulomb and exchange parts) joins
Γ; the Z-vector equations A z = −(Y − Yᵀ) use the UHF or ROHF orbital Hessian (applied with Fock
builds) and make the generalized Fock matrix Y of Γ_tot symmetric. Gradient: dE/dx = ⟨Γ_tot, H̃ˣ⟩ −
½⟨Y, S̃ˣ⟩ + V_nnˣ. Hessian (2n + 2 rule: first-order amplitudes tˣ and orbital responses Uˣ = −½S̃ˣ +
κˣ from the coupled-perturbed UHF or ROHF equations, zeroth-order λ and z): Eˣʸ = ⟨Γ_tot, Hˣʸ⟩ +
⟨Y[H^[x]], Uʸ⟩ + ⟨Y[H̃ʸ], Uˣ⟩ − ⟨Y, UˣᵀUʸ + S̃ˣUʸ + S̃ʸUˣ + UˣUʸ⟩ − ⟨W, Sˣʸ⟩ + ⟨dΓ[tˣ], H^[y]⟩ +
⟨dΓ[tʸ], H^[x]⟩ + tˣ L_tt tʸ + V_nnˣʸ, with H^[x] = H̃ˣ + H(Uˣ); the internal directions are
computed, translations and rotations follow from invariance, and three electric-field perturbations
give the dipole derivatives (IR intensities). **Full-CI** on an open-shell reference uses the
orbitals of one set (ROHF, or the α orbitals of UHF, 29.0: its natural orbitals; the energy is invariant to every orbital
rotation): spin-resolved densities of the CI vector, no Z-vector and no CPHF (the orbitals follow
the geometry by symmetric orthonormalisation), CI vector responses cˣ = −(H − E)⁻¹ Q H^[x] c kept
in the space of the requested spin by Löwdin's projector, and Eˣʸ = ⟨Γ, H^[xy]⟩ + 2⟨cˣ|H^[y]|c⟩.

Checked against 4-point differences (H₂O/6-31G, distorted): gradients of MP3, MP4, CISD, CISD(T),
QCISD, QCISD(T), CCSD(T), CISDT and QCISDT within 2.5e-10 Eₕ/bohr, Hessians within 2.0e-9 Eₕ/bohr²
and dipole derivatives within 5.4e-9 e. Open shells (`psilab_so_tests`): the orbital part alone (the
SCF energy as the "method") reproduces the UHF and ROHF SCF gradients and Hessians within 4e-13 and
4e-12; UHF gradients (MP3, QCISD, CISD(T)) and ROHF gradients (MP2, CCSD(T)) of OH agree with
differences of energies within 4.1e-10 Eₕ/bohr; Hessians against differences of the analytic
gradients: OH UCCSD 2.3e-9, OH ROCISD 2.1e-9, H₂O⁺ UMP3 6.2e-10, H₂O⁺ ROQCISD(T) 5.9e-10 (STO-3G),
H₂O⁺/6-31G UMP3, UMP4, UCISD, UQCISD(T), UCCSD(T), UCISDT, ROMP3, ROMP4, ROCISD, ROQCISD(T) and
ROCCSD(T) within 1.2e-9 Eₕ/bohr², dipole derivatives within 1.6e-9; open-shell Full-CI: OH gradient
4.0e-10, Hessians of OH (UHF orbitals) 2.1e-9, H₂O⁺ (ROHF) 6.5e-10 and O₂ ³Σg⁻ (UHF) 3.7e-9, dipole
derivatives within 2e-10. Examples: H₂O QCISD(T)/6-31G *opt+freq*, analytic Hessian at the first
step and for the frequencies, 1669.16, 3602.37, 3765.72 cm⁻¹, 28 s on 4 cores; NO₂ ROMP2/STO-3G
*opt+freq* (analytic ROHF-based gradients and Hessian) 681.97, 1321.81, 2230.60 cm⁻¹; NO
Full-CI/STO-3G (ROHF, 3300 CSFs) *opt+freq* with CalcFC 1709.59 cm⁻¹, 18 s.

**Optimiser (task 2).** ΨLab optimises in redundant internal coordinates with rational-function
(RFO) steps, a trust radius and BFGS updates (minima), and with Baker's partitioned RFO and Bofill
updates (transition states) — the Berny-type algorithm. New: **CalcFC, CalcAll and RecalcFC=N
for minimisations** (the app's *Hessian* control in *Optimisation*; `psilab`'s `opt_hessian =
calcfc | calcall | recalcfc=N`), and RecalcFC=N also for transition-state searches: the Hessian
of the method (analytic where available) at step 1 and every N-th step, updated (BFGS or Bofill) in
between; a computed Hessian of a minimisation has its negative eigenvalues replaced by their
magnitude. **GEDIIS** (Li and Frisch, J. Chem. Theory Comput. 2, 835 (2006), Gaussian's default
for minimisations) is available as `opt_algorithm = gediis` (app: *Step: GEDIIS*): once the RMS
force is below 0.01, the energy-represented DIIS interpolation of the last five points (the
coefficients minimise E(c) = Σ cᵢEᵢ − ½ Σ cᵢcⱼ (gᵢ − gⱼ)·(qᵢ − qⱼ) on the simplex), then the RFO
step from the interpolated point; it falls back to the RFO step when the result is longer than the
trust radius or not downhill in the quadratic model, and near convergence (RMS step < 2.5e-3). RFO
stays the default: on small molecules the two need the same number of steps or GEDIIS one fewer
(HF/6-31G, Lindh or analytic initial Hessian: H₂O₂ 11/11 and 10/9, NH₃ 8/7 and 7/7, distorted H₂O
9/9 and 8/8, trans-like H₂O₂ 13/13 and 12/11, RFO/GEDIIS); GEDIIS pays off for large, flexible
molecules with many soft modes, where the BFGS Hessian is poor.

**Basis sets (task 3).** **STO-1G, STO-2G and STO-3G for every molecule**: STO-2G and STO-3G from
the Basis Set Exchange (H–Xe), STO-1G (which the BSE does not have) generated by
`backend/tools/sto_ng.py` from the one-term least-squares fits of Hehre, Stewart and Pople (1s:
α = 0.270950 ζ², as in Szabo and Ostlund) with the ζ of STO-3G (H–Ca); the script verifies its
fits against Szabo and Ostlund's exponents and the BSE's STO-2G/STO-3G. **HeH⁺ takes every basis
set** in the general calculation; in STO-nG it remains the Szabo–Ostlund calculation unless the
app's *Szabo–Ostlund calculation* switch (or `szabo_ostlund = no`) is off.

**Spin-adapted Full-CI (task 6).** The Full-CI keeps the determinant (string) basis for σ = Hc —
the vectorised α/β-string algorithm (Knowles–Handy, Olsen) is the fastest way to apply H — and
projects every Davidson vector onto the requested total spin with Löwdin's projector built from
Ŝ² = Ŝ₋Ŝ₊ + M(M + 1). The solution therefore lies in the space of the **configuration state
functions** of that spin (their number, from the Weyl–Paldus formula, is printed), is spin-pure
for open shells, and cannot fall onto a lower state of another spin. (29.0: the vectors themselves hold CSFs, see
[Full-CI in configuration state functions](#full-ci-in-configuration-state-functions-version-290); this code is
`fci_algorithm = determinants`.) Checked against PySCF: C ³P
−37.7162644, C ¹D −37.6586414 (6-31G), O₂ ³Σg⁻ −147.7440416 Eₕ (STO-3G). The
truncated CI methods (CISD … CISDTQ) work with spin-orbital amplitudes, which are spin-adapted for
RHF references (the excitation spaces are closed under Ŝ²) and, like all UHF-based methods, not for
UHF references.

**Efficiency and acceleration (task 5).** All parts run on all cores (integrals, Fock builds,
transformations, contractions, Davidson). The matrix products — the core of coupled cluster,
CI, the transformations and the derivative code — can now also run on **NVIDIA GPUs (cuBLAS)** and
**AMD GPUs (hipBLAS, ROCm)**, and on an optimised CPU BLAS (OpenBLAS, MKL, BLIS) on Linux; all three
are loaded at run time (`accelerators.cpp`), so one binary runs everywhere and falls back to
the built-in blocked GEMM. Products of at least 2·10⁹ flop go to the GPU (`PSILAB_GPU_MIN_FLOPS`);
`PSILAB_GPU=off|cuda|hip` and `PSILAB_BLAS=off|<library>` override the choice; the output file
names the path in its header (*Matrices*). The calculations stay in double precision:
data-centre GPUs (A100/H100/B200, Instinct MI200/MI300) have full-rate FP64, consumer GPUs 1/32 to
1/64 of it. Apple GPUs have no FP64; on the Mac the products run in Accelerate on the matrix units
of Apple silicon. Not yet comparable with ORCA or Gaussian: the two-electron integrals (Rys/Obara–
Saika in double precision on the CPU, no density fitting) and the dense spin-orbital engine for
the new methods (no permutational packing of T₃/T₄: CISDTQ for LiH/6-31G takes about 2 minutes,
CCSDTQ longer, where the closed-shell CCSDTQ of 4.0 is used) are the limits.

**App (tasks 7 and 8).** The tab bar (*Summary … Output*) is again in the window's toolbar as in
12.0 (13.0 had wrapped the tab view in a stack for the opened-file banner, which moved the tabs
below a title bar; the banner is now inside each tab). The 3D viewers of the optimisation steps,
scan points (480 pt high) and normal modes (500 pt high) are larger and span the full width of their
panel: the data of the step or point and the chooser of the normal modes are below the viewer
instead of beside it. The method menu has sections (Hartree–Fock, Møller–Plesset, CI, QCI, coupled
cluster); the Gaussian input export writes `UMP2(Full)`, `QCISD(T,Full)` and so on.

**Terminal (`psilab`).** Every key above; `psilab input.inp > output.out` writes the output file
to the standard output (the summary goes to the standard error), `psilab input.inp output.out`
to a file. New keys: `charge`, `multiplicity`, `reference`, `opt_hessian`, `recalc_fc`,
`opt_algorithm`, `szabo_ostlund`; `molecule` takes the atoms and the new molecules.

### 14.0
**25 more basis sets**, 33 in all, for every molecule, method and job type: the Pople sets
**6-31G, 6-31G\*, 6-31+G, 6-31+G\*, 6-31+G\*\*, 6-31++G\*, 6-31++G\*\*** and **6-311G,
6-311G\*, 6-311+G, 6-311+G\*, 6-311+G\*\*, 6-311++G\*, 6-311++G\*\*, 6-311++G(2d,2p),
6-311++G(3df,3pd)**, and the Karlsruhe sets **def2-SVP, def2-mTZVP, def2-mTZVPP, def2-TZVP,
def2-TZVPP, def2-TZVPPD, def2-QZVP, def2-QZVPP, def2-QZVPPD** (Basis Set Exchange 0.12, every
element up to Kr for which it defines them; see [`basis/README.md`](basis/README.md)). The basis
menus of the app have one section per family (6-31G, 6-311G, def2, aug-cc-pVXZ, aug-cc-pCVXZ);
`psilab` also accepts Gaussian's spellings (`6-31G(d)`, `6-31+G(d,p)`, `def2SVP`).
**Cartesian d functions**: the 6-31G family has six Cartesian d functions per d shell (6D), as
Gaussian uses it by default (its manual lists 6-31G among the few sets with Cartesian d functions,
which holds for its polarised and diffuse versions; the Basis Set Exchange marks these shells
Cartesian), with
spherical f functions (7F; f occurs in 6-31G\* for Sc–Zn). The 6-311G family and the def2 sets are
spherical (5D, 7F), as in Gaussian. The convention matters: H₂O at the experimental geometry,
RHF/6-31G\* = −76.0105299763 Eₕ with 6D (19 functions), −76.0091323803 Eₕ with 5D (18 functions).
Integrals, derivative integrals, analytic gradients and Hessians, dipole derivatives, the orbital
plots and the output file handle Cartesian shells (each component x^i y^j z^k normalised, e.g.
⟨xx|yy⟩ = 1/3). The output names the function types (e.g. "6-31G\*: Cartesian d functions (6D),
spherical f functions (7F)"), and its appendix labels Cartesian functions by component (`O1 3dxy`).
**Verified against PySCF** with the same files (`reference/pyscf_basis_sets_reference.py`;
`psilab_basis_tests`): RHF energies of H₂O in all 25 sets and of molecules with Li, C, N, Cl, K, Ca,
Zn (6D 7F) and Br within 2.3e-12 Eₕ, CCSD(T) within 7e-11 Eₕ, analytic RHF and CCSD gradients within
3.1e-9 Eₕ/bohr, the RHF/6-31G\* Hessian within 7.9e-10 Eₕ/bohr², dipole moment and orbital values
within 3e-9; the analytic Hessians of RHF, CCSD, CCSD(T) and Full-CI with Cartesian d functions agree
with 4-point differences of analytic gradients within 1.1e-9 Eₕ/bohr². Gaussian input files name
the sets Gaussian has built in and write out the others (`Gen 5D 7F`).
**All elements**: every set covers every element for which the Basis Set Exchange defines it — the
def2 sets H–Rn (def2-TZVPPD and def2-QZVPPD without Ce–Lu; def2-mTZVP and def2-mTZVPP also
Th–Lr), 6-311G and 6-311G\* also I (all-electron). Beyond Kr the def2 sets come with their
**effective core potentials** (ECP28 for Rb–Xe and the 4f-in-valence lanthanides Ce–Lu, ECP46 for
Cs–La, ECP60 for Hf–Rn; Stuttgart–Cologne potentials), which ΨLab 14.0 implements: semi-local ECP
integrals (the local part as three-centre overlaps, the projected parts by the expansion in
modified spherical Bessel functions with exact angular integrals and Gauss–Legendre radial
quadrature), part of the nuclear attraction of their atom, so that the analytic gradients and
Hessians of all methods include them; the electrons see the nuclear charge Z less the core
electrons. The BSE gives def2-mTZVP and def2-mTZVPP without ECPs; ΨLab attaches the ECPs their
valence bases belong to (def2-ECP for Rb–Rn, the small-core ECP60MWB for Th–Lr, as ORCA does). An
HI, CsF, AuH, PbO, LuF₃ or ThO₂ calculation agrees with PySCF to 1.7e-11 Eₕ (RHF), 4e-11 Eₕ
(CCSD(T)), gradients 3e-10 Eₕ/bohr and Hessians 3.4e-10 Eₕ/bohr²
(`reference/pyscf_ecp_reference.py`). **SCF guess**: the SCF starts from the superposition of
atomic densities (SAD: one SCF of each element in its basis functions and ECP, open shells spread
evenly over degenerate orbitals) instead of the core Hamiltonian, which failed for ionic
heavy-element molecules (CsF, LuF₃, ThO₂). Output, app and Gaussian input (`GenECP` with the
potentials written out) report the ECPs. See
[Pople and def2 basis sets](#pople-and-def2-basis-sets-version-140).

### 13.0
**Output files that can be opened again.** Every output file — the app's *Output* tab and text
export and `psilab`'s .out file — now ends with the basis set in full (exponents and contraction
coefficients), the molecular orbitals of the Orbitals tab with their AO coefficients and, before
the termination banner, an archive section with the complete results as JSON. *File ▸ Open Output
File…* (⇧⌘O) reads such a file (or a JSON export) and shows every tab as after the calculation,
the orbitals included. Optimised geometries can be saved as Gaussian input (*Save as GJF…*, *File ▸
Save Optimised Geometry as Gaussian Input…*) as well as .xyz. See
[Job types and the output file](#job-types-and-the-output-file-version-50).

### 12.0
**3D molecule viewer** in the manner of PyMOL (SceneKit), in place of the 2D drawings: the
molecule of the Summary, every optimisation step, every point of a relaxed scan and the normal
modes. Ball and stick, sticks, van der Waals spheres or lines, bonds coloured by their two atoms;
drag to turn (arcball), pinch or ⌥-scroll to zoom; depth cueing, atom labels, bond lengths, black,
white or window background, *Reset view* and *Save image* (PNG); click atoms to measure distances,
angles and dihedral angles. Optimisation steps and scan points glide into each other while they
are played; the starting geometry is a translucent molecule. The normal modes vibrate in 3D
(keyframe animations played by SceneKit, the molecule can be turned while it vibrates) with
arrows towards the turning points and a chooser of all modes.
**Faster analytic Hessians and coupled cluster**: the CCSD residual forms a few large matrix products instead of many small ones (every CCSD and CCSD(T) calculation); the analytic Hessians contract the derivative integrals with all perturbed densities in one pass over the integrals, batch the products of the orbital response, take one difference for the whole CCSD(T) density, and their response iterations need one residual per Jacobian product instead of two. Analytic Hessians including the energy and gradient at the geometry (aug-cc-pVDZ, 4 threads, the same Linux machine with the portable GEMM, identical results), 11.0 → 12.0: H₂O CCSD 14.1 → 12.1 s, CCSD(T) 23.3 → 19.7 s; HOF (C1) CCSD 103 → 78 s, CCSD(T) 212 → 160 s. Whole `psilab` jobs: H₂O CCSD(T)/aug-cc-pVDZ optimisation + frequencies 40.3 → 33.1 s, NH₃ CCSD/aug-cc-pVDZ frequencies 45.2 → 35.1 s, H₂O CCSD(T)/aug-cc-pVTZ energy 8.9 → 8.4 s. The agreement with differences of analytic gradients is unchanged (47 checks, ≤ 1.1e-8 Eₕ/bohr²).

### 11.0
**Enthalpy**: the thermochemistry tables (app, output file) give the definition of the enthalpy,
H = U + pV, instead of "H = U + kT"; for the ideal gas pV = RT per mole (k_BT per molecule), so the
values are unchanged. The *Starting geometry* (*Geometry*) section of the sidebar gives the bond
length in Å only (no longer also in bohr), and so does the Geometry section of HeH⁺ in the
Szabo–Ostlund STO-nG basis (R = 0.7743 Å, the book's 1.4632 bohr). The README gives the measured timings of the analytic
Full-CI Hessian of LiH against the numerical route of earlier versions (6.0 s vs 4.1 s).

### 10.0
**Analytic Hessians of CCSD, CCSD(T) and Full-CI.** Frequency jobs and transition-state searches
(CalcFC, CalcAll) with these methods compute exact second derivatives instead of differences of
analytic gradients, with analytic dipole derivatives (IR intensities) and the relaxed dipole
moment. The sidebar of a frequency or TS job has a *Hessian* section (*Analytic* by default,
*Numerical* for the central differences of analytic gradients of earlier versions; terminal:
`hessian = analytic | numerical`); the analytic Hessian falls back to the numerical one when it
would not fit into the memory limit. Minimisations (optimisations, the first point of a relaxed
scan) start from the analytic Hessian of the method — as before for HF, now also for CCSD,
CCSD(T) and Full-CI — where it fits into the memory limit, otherwise from Lindh's model Hessian
(*Analytic initial Hessian* in the Optimisation section, on by default; terminal:
`initial_hessian = auto | analytic | model`). The analytic Hessians agree with 4-point differences of
analytic gradients within 1e-10–1e-8 Eₕ/bohr² (the accuracy of the differences), including
HOF without symmetry and NH₃ with degenerate orbitals; the central differences of earlier versions
were accurate to about 3e-5. See [Analytic Hessians](#analytic-hessians-version-100).

### 9.0
**Custom molecules** from structure files: *Custom molecule…* in the molecule menu (or *File ▸ Open
Structure File…*, ⌘O) reads an XYZ file (coordinates in Å; the comment line is the name of the
molecule, written in LaTeX, e.g. `CO$_2$`, `NH$_4^+$`, `\ce{H2SO4}`, shown as CO₂, NH₄⁺, H₂SO₄)
or a Gaussian input file (.gjf, .com: title, charge and multiplicity, Cartesian coordinates). The
app keeps every molecule it has read: the molecule menu lists them by name, like H₂ or H₂O. The
sidebar shows the name, formula, number of atoms and electrons, the editable name and charge, and the
coordinates in Å. After a converged geometry optimisation or transition-state search of any
molecule ΨLab offers to save the optimised coordinates — in the molecule menu, listed with the level
of the optimisation (e.g. "CO₂ · CCSD/aug-cc-pCVTZ"), or as an .xyz file whose comment line gives
the name, the level and the energy, or (13.0) as a Gaussian input file (.gjf). All methods and job types work for custom molecules (closed-shell
singlets); structures may contain any element (Z = 1 … 118), the basis sets cover H–Ar and Sc–Kr
(not K, Ca; heavier elements would need effective core potentials). See
[Custom molecules](#custom-molecules-version-90).

### 8.0
**Molecular orbitals** in the app (*Methods ▸ Orbitals*): the canonical RHF orbitals (all occupied
ones and up to ten virtual ones) and, after Full-CI, the natural orbitals, as an energy-level
diagram and a table, and the chosen orbital as rotatable isosurfaces ψ = ±c or as a contour plot.
The backend computes the orbitals on grids and their isosurfaces (marching tetrahedra, vertices on
the exact isovalue); basis functions up to h, the orbitals and the Full-CI natural orbitals agree
with PySCF. See [Molecular orbitals](#molecular-orbitals-version-80).

### 7.0
- **Relaxed potential-energy scans** (job 6, Gaussian's `Opt=ModRedundant` with `S`): a bond, an
  angle or a dihedral angle is frozen at start, start + step, … and everything else is optimised;
  the summary table gives the energies in kcal/mol and kJ/mol and the minima and maxima.
- **Transition states** (jobs 7–9, Gaussian's `Opt=TS`): partitioned RFO (Baker 1986) in redundant
  internal coordinates, the Hessian computed at the first step (CalcFC) or at every step
  (CalcAll), Bofill updates, trust radius 0.30, the eigenvalue test; then frequencies with exactly
  one imaginary mode and, in job 9, a single-point energy at the transition state.
- **H₂O₂ and NH₃** (nitrogen in all basis sets; improper torsions for the umbrella; point groups
  C₁ … D₃ₕ with symmetry species and symmetry numbers); **HeH⁺** in the correlation-consistent
  basis sets with every method and job type.
- The app: the scan and TS settings, the *Scan* tab with the relaxed scan, the TS steps and the
  transition-state check, drawings of non-planar molecules. See
  [Relaxed scans, transition states, H₂O₂ and NH₃](#relaxed-scans-transition-states-h2o2-and-nh3-version-70).

### 6.0
The molecule of each geometry-optimisation step is drawn in the *Optimisation* tab (bond lengths,
the H–O–H angle, the starting geometry dashed), with buttons, a slider and **Play steps**; every
normal mode is animated in the *Frequencies* tab (speed proportional to the wavenumber, adjustable
amplitude, arrows). The calculations and their results are those of 5.0; the output file and
`psilab --version` say 6.0.

### 5.0
Geometry optimisation, harmonic frequencies, IR intensities and thermochemistry, five job types,
analytic gradients (RHF, CCSD, CCSD(T), Full-CI) and the analytic RHF Hessian, and a complete
output file written while the job runs — see
[Version 5.0 in detail (historical)](#version-50-in-detail-historical) at the end of this file.

### 4.0
- **Coupled cluster**: CCSD, CCSD(T), CCSDT and CCSDTQ for H₂, LiH and H₂O, all electrons
  correlated, on the RHF orbitals; the method menu offers HF, CCSD, CCSD(T), CCSDT, CCSDTQ and
  Full-CI. CCSD and CCSD(T): closed-shell, spin-adapted equations with the (vv|vv) ladder over AO
  integrals (H₂O CCSD(T) up to aug-cc-pCV5Z); CCSDT and CCSDTQ: a general-order spin-orbital
  engine whose 183 diagrams are generated and checked by `backend/tools/cc_diagrams.py`.
- Verified: CCSD and CCSD(T) agree with PySCF within 3e-10 Eₕ (H₂, LiH and H₂O, seven cases);
  CCSD, CCSDT and CCSDTQ agree with brute-force coupled cluster in the determinant space to 1e-12;
  CCSDTQ reproduces Full-CI for LiH (four electrons) and every method reproduces Full-CI for H₂.
- Estimates of amplitudes, memory and time; refusals above the memory limit (60 % of the RAM in
  the app) or three days; a *CC* tab; potential curves with any method; Accelerate in the app.
- Terminal version: `method = HF | CCSD | CCSD(T) | CCSDT | CCSDTQ | FCI`. The energies of all
  methods for H₂, LiH and H₂O/aug-cc-pVDZ are listed under
  [Coupled cluster (version 4.0)](#coupled-cluster-version-40).

### 3.0
- **H₂, LiH and H₂O** in eight correlation-consistent basis sets (aug-cc-pVXZ, aug-cc-pCVXZ,
  X = D … 5), read from Gaussian94 files from basissetexchange.org (`basis/`): a general Gaussian
  integral engine up to h functions, restricted Hartree–Fock (DIIS, integrals in memory or
  integral-direct, multithreaded) and a determinant-based Full-CI (H₂ in all basis sets, LiH up to
  aug-cc-pCVTZ with 11 million determinants).
- Verified against PySCF (all 23 RHF energies and every Full-CI energy identical to 10 decimals),
  against dense-matrix Full-CI, and against published Hartree–Fock limits and exact energies.
- Size, memory and time estimates before running; warnings for long calculations; impossible
  ones are refused with an explanation (Full-CI for H₂O, LiH from aug-cc-pVQZ on, LiH in
  aug-cc-pCV5Z which is not defined for Li).
- App: molecule, method and basis-set pickers, geometry inputs (bond length; H₂O bond length and
  angle), live size estimate, progress and cancellation of running calculations, new Summary,
  Hartree–Fock and Full-CI views for the new molecules, a Report tab, potential curves for all
  molecules.
- Terminal version: `molecule`, `basis`, `angle`, `method = RHF | FCI`, `threads`, `memory`,
  `fci_memory`, `basis_dir` and `psilab --estimate`.

### 2.0
- **Terminal version for Linux** (`psilab`, also runs on macOS): reads a plain-text input file
  (`basis`, `R` in bohr or Å, `zeta_He`, `zeta_H`, `exact_erf`, `scan`, `scan_step`) and writes a
  plain-text output file; installs as `psilab input.inp output.txt`.
- **Bond length in Å and bohr**: the sidebar shows R (Å) and below it R (bohr), both editable;
  the summary, the minima and the exported text give both units.
- **Export Results as Text** (⇧⌘E): summary, full Hartree–Fock and Full-CI report and the
  potential-curve table; JSON export moved to ⌥⇧⌘E.
- **App icon** and the new name **ΨLab** (formerly MacQC).
- Potential curve: FCI blue circles, HF orange diamonds; the minima are listed in a readout box
  that no longer overlaps the curves.

### 1.0
- Native macOS app (SwiftUI, Liquid Glass on macOS 26, runs on macOS 14+ on Apple Silicon and Intel).
- HeH⁺ in an STO-1G/2G/3G basis: restricted Hartree–Fock (a C++ port of the Szabo & Ostlund
  program, output identical to it) and Full-CI with ⟨S²⟩ spin labels and singlet weights.
- Tabs Summary, Hartree–Fock, Full-CI and Potential curve (scan R = 0.8 … 5.0 bohr with minima).
- Light, Dark and System appearance; Export Results as JSON; Copy Summary as Text.

## Terminal version (Linux and macOS)

The same calculations — every molecule, method, basis set and job type of the electronic structure and (22.0)
the nuclear motion — run without the graphical interface as the terminal program `psilab`, on
Linux and macOS (Apple Silicon and Intel). It reads a plain-text input file and writes a
plain-text output file. The analytic solutions of the one-electron systems are shown by the app only.

Build and install once (needs a C++17 compiler and CMake; on a Mac: `xcode-select --install` for
Apple's compiler and CMake, e.g. `brew install cmake`):

```bash
cmake -S . -B build && cmake --build build
sudo cmake --install build                       # installs /usr/local/bin/psilab
```

On macOS the matrix products go through Apple's Accelerate, as in the app, which is much faster
for coupled cluster, Full-CI and the integral transformations than the portable blocked GEMM
(about 5 GFlop/s); `-DPSILAB_USE_ACCELERATE=OFF` keeps the portable code. The output file names the
code path in its header (*Matrices*). Both builds are tested in CI (Linux and macOS).

Without administrator rights, install into your home folder instead with
`cmake --install build --prefix ~/.local` (then `~/.local/bin` must be on your `PATH`). After that
`psilab` runs from any folder:

```bash
psilab input.inp > output.out     # 15.0: the output file on the standard output
psilab input.inp output.txt       # read input.inp, write the results to output.txt
psilab input.inp -o               # output name input.out
psilab --example > input.inp      # start from a commented example input
```

**Structures of your own (19.0).** Any molecule can be given in three ways:

1. **A structure file directly**, without an input file: `.xyz` (Å) or a Gaussian
   `.gjf`/`.com`/`.gau`. The settings go on the command line as `key=value`, with the keys of the
   input file. The default is HF/aug-cc-pVDZ, single-point energy, neutral closed shell.

   ```bash
   psilab water.xyz                                                  # HF energy on the terminal
   psilab water.xyz method='CCSD(T)' basis=aug-cc-pVTZ job=opt+freq -o   # -> water.out
   psilab radical.xyz multiplicity=2 method=UHF -o                   # open shell
   psilab *.xyz method=MP2 job=opt                                   # each file into its own .out
   psilab --estimate water.xyz method='CCSD(T)' basis=aug-cc-pVTZ    # size and time only
   ```

2. **The coordinates in the input file**, as in ORCA: a block `* xyz <charge> <multiplicity>`
   with one atom per line (element x y z, Å), closed by `*`
   (see [`examples/water-orca-style.inp`](examples/water-orca-style.inp)):

   ```text
   method = MP2
   basis  = aug-cc-pVDZ
   job    = opt+freq

   * xyz 0 1
   O   0.000000   0.000000   0.117300
   H   0.000000   0.757200  -0.469200
   H   0.000000  -0.757200  -0.469200
   *
   ```

3. **A structure file named in the input file**: `* xyzfile <charge> <multiplicity> water.xyz`,
   as in ORCA, or `molecule = custom` with `geometry = water.xyz` (9.0). The path is relative to
   the input file, not to the folder `psilab` is started in.

Settings on the command line also work with an input file (`psilab job.inp method=MP2`) when the
input file does not set them already; an option adds a setting, it does not replace one.

The input file has one `key = value` per line; `#` starts a comment; keys are case-insensitive:

```text
basis     = STO-3G           # STO-1G, STO-2G or STO-3G
R         = 1.4632 bohr      # bond length; unit bohr (default) or angstrom, e.g. 0.7743 angstrom
zeta_He   = 2.0925           # Slater exponent of He
zeta_H    = 1.24             # Slater exponent of H
exact_erf = no               # no: the original program's erf; yes: the exact erf
scan      = yes              # potential curve, R = 0.8 ... 5.0 bohr
scan_step = 0.1              # bohr
```

Missing keys take the values shown (the Szabo–Ostlund case, without scan unless `scan = yes`).

These keys belong to the Szabo–Ostlund calculation of HeH⁺. For every other calculation the input names the
molecule, a method and a basis set; for H₂, LiH and H₂O `R` and `angle` default to the experimental
equilibrium geometry:

```text
molecule = H2O               # H2, LiH, H2O or one of the molecules below (default HeH+)
basis    = aug-cc-pVTZ       # one of 48 sets: STO-1G ... STO-3G, 6-31G ... 6-311++G(3df,3pd), cc-pVXZ, aug-cc-pVXZ,
                             # cc-pCVXZ, aug-cc-pCVXZ (X = D, T, Q, 5, 6), def2-SVP ... def2-QZVPPD
R        = 0.9572 angstrom   # O-H (H2: H-H, LiH: Li-H); default 0.74144 / 1.5949 / 0.9572 Å
angle    = 104.52            # H-O-H in degrees (H2O only)
method   = HF                # HF, MP2 ... MP6, CISD ... CISDTQ56, QCISD ... QCISDTQ56, CCSD ... CCSDTQ56, FCI
threads  = 0                 # 0: all processor cores
memory   = 1024 MB           # two-electron integrals are kept in memory up to this size
fci_memory = 4 GB            # memory limit of Full-CI and coupled cluster
job      = energy            # energy | opt | freq | opt+freq | opt+freq+sp; scan and transition states: below
sp_method = CCSD(T)          # opt+freq+sp, ts+freq+sp: method of the final single point (default: method)
sp_basis = aug-cc-pVTZ       # opt+freq+sp, ts+freq+sp: its basis set (default: basis)
temperature = 298.15 K       # frequency jobs: thermochemistry temperature
pressure = 101325 Pa         # and pressure (Pa, kPa, MPa, bar, atm or Torr)
opt_convergence = normal     # normal | tight (optimisation criteria, see below)
scf_convergence = normal     # normal | tight (28.0: SCF orbital gradient 1e-7 or 1e-9; |dE| < 1e-10 E_h)
scf_stability = check        # 28.0: check (warns if a lower SCF solution exists) | follow (continues from it) | off
scf_algorithm = ediis        # 29.0: ediis (EDIIS far from convergence, DIIS close to it) | diis | qc (quadratically convergent)
scf_fallback = qc            # 29.0: qc (change to QC if the SCF stalls or needs more than 32 iterations) | none (never)
max_steps = 50               # optimisation steps
```

Version 7.0 adds H₂O₂ and NH₃, HeH⁺ in the correlation-consistent basis sets, relaxed scans and
transition-state searches:

```text
molecule = H2O2              # H2O2: O1, O2, H3 (on O1), H4 (on O2); NH3: N1, H2, H3, H4
R        = 0.9670 angstrom   # O-H (H2O2) or N-H (NH3); default 0.9670 / 1.012 Å
R_OO     = 1.4556 angstrom   # H2O2: O-O
angle    = 102.32            # degrees: O-O-H (H2O2) or H-N-H (NH3, 120 = planar); default 102.32 / 106.7
dihedral = 113.70            # H2O2: H-O-O-H in degrees (IUPAC sign; 0 cis, 180 trans)
job      = scan              # also: ts, ts+freq, ts+freq+sp (Opt=TS; 7, 8, 9)
scan     = D 3 1 2 4 S 18 10 # Gaussian ModRedundant: [B|A|D] N1 N2 [N3 [N4]] S nsteps stepsize (Å or degrees)
scan_start = 0               # first value (Å, bohr or degrees); default: the value of the input geometry
ts_hessian = calcfc          # ts jobs: calcfc (Hessian at the first step), calcall (every step), recalcfc=N (15.0)
eigen_test = yes             # ts jobs: stop unless the Hessian has exactly one negative eigenvalue
hessian  = analytic          # freq and ts jobs with every correlated method: analytic or numerical
initial_hessian = auto       # minimisations: auto/analytic (every method, where possible), model (Lindh)
```

Version 15.0 adds open shells, the atoms H–Ar, more molecules and methods, and optimiser options:

```text
molecule = O2                # also H2+, H3+, H5+, N2, F2, Cl2, NO, NO2, CO, CO2, N2O, H2CO, CH4, atoms H ... Ar
charge   = 0                 # every molecule (default: the molecule's own)
multiplicity = 3             # 2S+1 (default: the ground state, e.g. 3 for O2, 4 for N)
reference = UHF              # RHF | UHF | ROHF, with every method (RHF: singlets). Default: RHF for singlets, UHF for
                             # open shells, ROHF for Full-CI of open shells
fci_irrep = auto             # 29.0, Full-CI: auto (lowest state of all representations) or one: A1, B1u, A' ... (--estimate lists them)
fci_algorithm = csf          # 29.0, Full-CI: csf (configuration state functions) | determinants (the former code)
method   = QCISD             # HF, MP2 ... MP6, CISD ... CISDTQ56, QCISD ... QCISDTQ56, CCSD ... CCSDTQ56, FCI; UMP2, ROMP2, ...
basis    = 6-31G*            # 15.0 also STO-1G, STO-2G, STO-3G for every molecule
job      = opt+freq
opt_hessian = recalcfc=3     # minimisations: auto | calcfc | calcall | recalcfc=N (Gaussian Opt=RecalcFC=N)
opt_algorithm = gediis       # minimisations: rfo (default) | gediis (hybrid GEDIIS/RFO)
```

`molecule = HeH+` with a Gaussian `basis` of the library (correlation-consistent; 14.0 also Pople
and def2, except the four 6-311++G sets, which do not define He) runs the general calculation (all
methods and job types); with STO-1G, STO-2G or STO-3G it remains the Szabo–Ostlund calculation unless
the input says `szabo_ostlund = no` (15.0).

These blocks list the keys with their values; a key that belongs to certain jobs (`sp_method`, `ts_hessian`,
`scan`, …) is refused with a message when `job` is another one.

The job keys and the output file are described under
[Job types and the output file](#job-types-and-the-output-file-version-50).
`psilab` writes the output file while the job runs and flushes it after every line block, so
`tail -f water.out` follows SCF, coupled-cluster, Lambda, CPHF and optimisation iterations as they
happen; the terminal shows the final numbers (optimised energy and number of steps, wavenumbers,
G, H and ZPE, the final energy) when the job ends.

`psilab --estimate input.inp` prints the size of the calculation (basis functions, two-electron
integrals, memory) and a rough time estimate without computing; a calculation estimated to take
longer than 30 s prints a warning first. Calculations that cannot be done are refused with an
explanation (for example LiH in aug-cc-pCV5Z, which is not defined for Li, or Full-CI for H₂O in
aug-cc-pVDZ, which would need 5.6·10¹¹ determinants). The basis-set files are
found in `basis_dir` (input key), `$PSILAB_BASIS_DIR`, the installed copy
(`<prefix>/share/psilab/basis`, put there by `cmake --install`) or the source tree.
The output file contains the same text as the app's *File ▸ Export Results as Text*: for the
Szabo–Ostlund calculation of HeH⁺ the
summary, the full Hartree–Fock and Full-CI report and, with `scan = yes`, the potential-curve table
(R in bohr and Å) with the HF and FCI minima; for every other calculation the output file of the job
(see below). Mistakes in the input are reported with their line number;
the exit status is 0 on success, 1 if the calculation failed (e.g. no SCF convergence, an
optimisation that did not converge or a refused job) and 2 for input or file errors.

### Nuclear motion in the terminal (22.0)

An input file with `calculation = nuclear` (or simply `molecule = H2(16)O`, `H2(17)O`, `H2(18)O`
or `D2(16)O`) runs the nuclear-motion calculation of the app; the output file is the app's, with
the archive that File ▸ Open Output File… reads:

```bash
psilab --example nuclear > water.inp     # a commented example (H2(16)O, Radau, ns1 = 20, np = 24)
psilab --estimate water.inp              # basis functions, non-zero elements, memory
psilab water.inp > water.out             # run it (the summary goes to the standard error)
psilab water.inp levels=30 -o            # settings on the command line too -> water.out
```

The calculation of the screenshots of 21.0 as an input file:

```
calculation        = nuclear
molecule           = H2(16)O     # H2(16)O | H2(17)O | H2(18)O | D2(16)O
coordinates        = radau       # jacobi | radau
ns1                = 50          # Hermite DVR points in R1 and in R2
np                 = 50          # Legendre DVR points in cos(theta)
re                 = 2.0 bohr    # Re (bohr or angstrom; "0,8" with a decimal comma is read too)
rmax               = 0.8 bohr    # Rmax
jmax               = 0           # J; for J > 0 also parity = 0 (K = 0 ... J) | 1 (K = 1 ... J)
levels             = 100
eigenvectors       = yes         # no: "Eigenvalues" (the eigenvalues only)
expectation_values = yes
eigensolver        = lanczos     # jacobi-davidson | davidson | inverse-power | rayleigh-quotient | dense
linear_solver      = cg          # minres | chebyshev | bicg
preconditioner     = ilu         # jacobi | none
gaussian_start     = yes
```

Further keys: `eigenvalue_tolerance`, `residual_tolerance`, `linear_tolerance` (E_h),
`max_iterations`, `max_linear_iterations`, `jd_inner_iterations`, `davidson_inner_iterations`,
`subspace_size`, `threads` (0: all cores). Keys and values are case-insensitive; the app's and the
original program's names are accepted as well (`J`, `nmax`, `npar`, `nkoord`, `psikiind`, `sv`,
`Lánczos`, `CG`). The *Input* section of every nuclear-motion output file is such an input file.

## The C++ backend

The calculations are done by a C++17 backend (standard library plus the vendored
`nlohmann/json` single header, MIT) that the app compiles directly and calls through a small C
API. The rest of this README documents the backend (CMake library `psilab_core`, C++ namespace
`psilab`, C API `psilab_*` in `backend/include/psilab/psilab_api.h`).

### What it computes

- **General molecules** in Gaussian basis sets: [Hartree–Fock and Full-CI](#general-molecules-h2-lih-h2o-version-30),
  [coupled cluster](#coupled-cluster-version-40), and since [15.0](#150) UHF and ROHF references and MP2–MP5,
  CISD … CISDTQ and QCISD … QCISDTQ in a spin-orbital engine with automatic differentiation; since 29.0 MP6
  and all five- and six-fold excitations in a [string-based code](#string-based-methods-version-290); analytic
  [gradients](#analytic-derivatives-version-50) and [Hessians](#analytic-hessians-version-100), geometry
  optimisation, frequencies and thermochemistry, relaxed scans and transition states,
  [orbitals](#molecular-orbitals-version-80).
- The **analytic solutions** of the hydrogen atom ([25.0](#250)), the hydrogen-like ions and H₂⁺ ([27.0](#270)).
- The **nuclear motion** of the water isotopologues ([20.0](#200)).
- **HeH⁺ in a minimal basis**, the calculation ΨLab began with, described next.

The sections below describe each part as the version in their title introduced it; what later versions
changed is noted with their numbers.

For HeH⁺ (two electrons, one s-type STO-nG contracted function per atom, n = 1, 2, 3):

1. **Restricted Hartree–Fock** – a port of the Szabo & Ostlund (*Modern Quantum Chemistry*,
   Appendix B) FORTRAN program, via `reference/hartree_fock_sto3g.py`. The routine structure is
   kept (`calculate_integrals`, `collect_matrices`, `form_g`, `diag_2x2`, `scf`; primitive
   overlap/kinetic/nuclear-attraction/two-electron integrals; Boys `F0`; `derfother`), as are the
   details that make the printed output identical to the FORTRAN program: `PI = 3.1415926535898`,
   the Abramowitz–Stegun `erf` approximation (optionally `std::erf`), the analytic 2×2
   diagonalisation with its `E2 <= E1` swap rule, and the convergence test
   `sqrt(Σ(P − Pold)² / 4) < 1e-4` (max. 25 iterations, `P = 0` start).
2. **Full-CI** in the converged HF MO basis: `h` and `(pq|rs)` are transformed to the MO basis, the
   4 determinants with M_s = 0 in 4 spin orbitals are coupled with Slater–Condon rules, the
   Hamiltonian is diagonalised with a built-in Jacobi solver, ⟨S²⟩ is evaluated for every
   eigenvector (singlet/triplet labels), and the ground state's singlet configuration weights
   `(1σ)²`, `(1σ)¹(2σ)¹`, `(2σ)²` are reported. The correlation energy is
   `E_FCI − E_HF(total)`, with `E_HF` the converged SCF energy as printed.

Reference values (R = 1.4632 bohr, STO-3G, ζ = 2.0925 / 1.24): E_HF,total = −2.860661992 Eh
(6 iterations), E_FCI = −2.880711848 Eh, E_corr = −0.020049857 Eh.

### General molecules: H2, LiH, H2O (version 3.0)

ΨLab 3.0 adds H₂, LiH and H₂O (closed shell) in the correlation-consistent basis sets aug-cc-pVXZ
and aug-cc-pCVXZ (X = D, T, Q, 5), up to h functions (l = 5) and up to 341 basis functions (H₂O in
aug-cc-pCV5Z), with restricted Hartree–Fock and Full-CI, in the app and in `psilab`. Later versions
extended both to other molecules (7.0, 9.0, 15.0), basis sets (14.0–16.0) and open shells (15.0: UHF and
ROHF, `scf_open.cpp`; 28.0: the stability analysis of the SCF solution, `scf_stability.cpp`); 29.0: up to i functions
([sextuple-zeta sets](#sextuple-zeta-basis-sets-and-mp2-energies-version-290)).

- **Basis sets**: the Gaussian94 files in [`basis/`](basis/README.md), downloaded from the Basis
  Set Exchange and read at run time (`basis.cpp`, G94 parser with `D` exponents, SP shells, scale
  factors). Spherical harmonics; primitive and contraction normalisation. aug-cc-pCVXZ is not
  defined for H, so aug-cc-pVXZ is used for H (and reported); aug-cc-pCV5Z does not exist for Li,
  so LiH/aug-cc-pCV5Z is refused.
- **Integrals** (`gto_integrals.cpp`): overlap and kinetic energy by Obara–Saika recurrences;
  nuclear attraction and electron repulsion by the Obara–Saika vertical recurrence per primitive
  quartet, contraction, then the Head-Gordon–Pople horizontal recurrence and the transformation to
  real solid harmonics (Helgaker, Jørgensen, Olsen, Eqs. 6.4.47–50). Boys function from a
  tabulated 7-term Taylor expansion with downward recursion (asymptotic form above T = 45),
  relative error ≈ 1e-15. Schwarz screening; 8-fold permutational symmetry.
- **RHF** (`rhf.cpp`): canonical orthogonalisation (overlap eigenvalues below 1e-7 are removed and
  reported), core-Hamiltonian guess (since 14.0 the superposition of atomic densities), DIIS (8 vectors), convergence |ΔE| < 1e-10 Eₕ and
  max |X†(FPS − SPF)X| < 1e-7. The unique two-electron integrals are kept in memory when they fit
  into 1 GB (default), otherwise every Fock matrix is built integral-direct. Integrals and Fock
  builds run on all processor cores (`std::thread`). Householder/QL eigensolver. 29.0: EDIIS and the quadratically convergent SCF
  ([SCF algorithms](#scf-algorithms-diis-ediis-and-qc-version-290)).
- **Driver** (`molecular.cpp`): input validation, basis assignment, a size and time estimate
  before the calculation (warning above 30 s), the text report (geometry, basis per atom, SCF
  iterations, energy components, virial ratio, orbital energies).

- **Full-CI with determinants** (`mo_integrals.cpp`, `ci.cpp`; since 29.0 only with `fci_algorithm = determinants`, the
  default is described [below](#full-ci-in-configuration-state-functions-version-290)): all electrons correlated, determinants with
  M_S = 0, lowest singlet state (15.0: the lowest state of any multiplicity 2S + 1, M_S = S; 29.0: over all spatial
  symmetries). The two-electron integrals are transformed to the RHF orbitals (15.0: ROHF, or the alpha orbitals of UHF)
  integral-direct (shell quartets → (μν|rs) → (pq|rs), matrix products). The CI vector is a matrix
  C(I_α, I_β) over occupation strings; σ = HC is built from the one-spin string Hamiltonian F
  (σ = CF + FC) and, for the opposite-spin part, the (N−1)-electron resolution of the identity:
  D_jl(K_α,K_β) = ⟨K_α|a_j|J_α⟩⟨K_β|a_l|J_β⟩C(J_α,J_β), E = (ij|kl)·D as one matrix product
  (cost n⁶ for two electrons per spin, instead of n⁸), then the scatter back with a⁺_i a⁺_k.
  Davidson method with diagonal preconditioner; the trial vectors are kept symmetric (C = Cᵀ), which
  removes triplet components. Output: energy, correlation energy, ⟨S²⟩ (= |S₊Ψ|²), weight of the
  reference determinant, leading determinants, natural-orbital occupation numbers.
- **The lowest state of all symmetries** (29.0). H does not couple determinants of different spatial symmetry, so an
  iteration that starts from one determinant cannot leave its symmetry.
  - *Blocks.* The symmetry blocks are found from the MO integrals: all changes of sign of orbitals that leave h_pq and
    (pq|rs) unchanged (linear equations over the integers modulo 2). They are the operations of D₂ₕ and its
    subgroups that the orbitals really have; dissociated molecules have more. No geometry is needed, and nothing is
    assumed about UHF orbitals.
  - *One iteration for all blocks.* Every trial vector is the sum of one vector per block. H does not mix them, so one
    product HC serves all; the small eigenvalue problem, the residual and the orthogonalisation are done block by block.
    An iteration costs one product and one pair of vectors, as before.
  - *Start.* The block of the determinant of lowest energy starts from this determinant. The other blocks start from the
    exact states in the space of their lowest determinants (about 100), plus a small pseudo-random part. If two
    blocks have the same energy (²Π), the state in the block of that determinant is reported, or else in the first of
    them.
  - *End.* The lowest state has converged, and no other block can come below it, judged by its energy and residual.
  - *Second search.* A block can hold several species of a symmetry that is not a change of signs (Σ⁺ and Δ with
    arbitrarily turned π orbitals), or states of almost the same energy, which the threshold of the residual does not
    separate. If the spaces of the lowest determinants show such a state (up to 0.1 Eₕ, plus the correlation energy that
    this space misses, above the state found), the blocks concerned are searched once more, in the complement of the
    states found.
  - *Several states together.* With several broken bonds the electrons of every bond keep their own spin, although no
    change of signs shows it. The determinants of lowest energy then have parallel spins in some bonds (they avoid the ionic terms)
    and no part at all in the ground state, and the order of the states in the small spaces is wrong by 0.1 Eₕ and more. So
    neither the start nor the second search is reliable. Such a state is recognised by the number of effectively unpaired electrons
    beyond 2S, Σ n(2 − n) − 2S with the occupation numbers n of the orbitals (Takatsuka, Fueno and Yamaguchi 1978): one broken bond
    gives 2, two give 4. Above 3 (open shells: 1.8, a triplet bond next to an unpaired electron) the four lowest states of every block
    are optimised together, one new trial vector for each. They start from the state found, the SCF determinant (in which every bond
    is a singlet), the low states of the small space and pseudo-random vectors, which contain every state. A state is
    given up when it is certainly higher: when its distance exceeds √N times the residual, because a random vector of N elements contains a
    single state with an amplitude of about 1/√N. As long as all states of the group are as low as the lowest one, their number is
    doubled (up to 64, if the memory allows it). Ordinary molecules near equilibrium have at most 2.4 (O₂, ¹Δg), C₂ and square H₄
    2.3, and are not affected. The same search runs if a second state lies within 10⁻⁵ Eₕ, or if the energy lies above that of the SCF or
    of a solution that its stability analysis found.
  - *Limits.* The energy of the lowest state is right within about 10⁻⁹ Eₕ also for nearly equal levels (tested with 14 states within
    10⁻⁵ Eₕ), unless more states than the group can hold lie within 10⁻⁴ Eₕ; a warning says so. For more than about 200,000 CSFs or
    determinants the group is smaller, because the vectors would need more than 64 MB. The estimate before the calculation does not know
    whether bonds are broken, so its memory can be exceeded by these 64 MB and its time several times. No search of this kind is a strict
    proof.
  - *Nearly symmetric molecules* (rounded coordinates): the tiny integrals that connect the blocks are left out during
    the search. If they matter for the residual, the final iterations use all integrals.
- **Limits**: Full-CI is refused, with an explanation, above 2·10⁷ determinants in one irreducible representation (29.0; with
  `fci_algorithm = determinants`, and until 28.0, in all together) or above the memory limit (`fciMemoryMB`, default 4 GB).
  Determinants per case, in brackets those of the largest representation:

  | Basis set | H₂ | LiH | H₂O |
  |---|---|---|---|
  | 6-31G | 16 (8) | 3,025 (937) | 1,656,369 (414,441) |
  | aug-cc-pVDZ | 324 (66) | 246,016 (64,882) | 5.6e11 (1.4e11) — refused |
  | aug-cc-pVTZ | 2,116 (350) | 5,503,716 (1,402,500) | 2.4e15 (6.0e14) — refused |
  | aug-cc-pVQZ | 8,464 (1,256) | 62,015,625 (15,637,025) | 1.4e18 (3.5e17) — refused |
  | aug-cc-pV5Z | 25,600 (3,608) | 454,585,041 (114,148,821) — refused | 2.5e20 (6.1e19) — refused |
  | aug-cc-pCVDZ | 324 (66) | 396,900 (105,300) | 1.5e12 (3.7e11) — refused |
  | aug-cc-pCVTZ | 2,116 (350) | 11,029,041 (2,818,993) | 9.3e15 (2.3e15) — refused |
  | aug-cc-pCVQZ | 8,464 (1,256) | 142,444,225 (35,970,463) — refused | 6.8e18 (1.7e18) — refused |
  | aug-cc-pCV5Z | 25,600 (3,608) | – (basis not defined for Li) | 1.4e21 (3.5e20) — refused |

  Before a calculation ΨLab estimates its memory and time and warns above 30 s.

**Verification** (`backend/tests/test_rhf.cpp`, `test_fci.cpp`, run by CTest):

- RHF total energies agree with [PySCF](https://pyscf.org) 2.15 — an independent program reading
  the same `.gbs` files with its own parser, at identical geometries — to better than 1e-9 Eₕ in
  all 23 cases (`reference/pyscf_rhf_reference.py` → `backend/tests/data/rhf_reference.json`;
  CI runs the cases up to 130 functions, the workflow input *full* runs all). Timings with 4
  threads on a 2.1 GHz x86-64 machine: H₂O aug-cc-pVQZ 2.9 s (integrals in memory), aug-cc-pCVQZ
  29 s, aug-cc-pV5Z 2.4 min, aug-cc-pCV5Z 3.9 min (integral-direct); LiH aug-cc-pV5Z 34 s; all
  other cases below 2 s.
- Integral invariants (traces and norms of S, T, V; norm of the ERI tensor; Σ(pp|qq), Σ(pq|pq))
  agree with PySCF to 1e-10, for a test basis with every l up to 5 and for H₂O/aug-cc-pV(D,T)Z;
  individual shell quartets up to (hh|hh) agree to 1e-13.
- Published Hartree–Fock limits from numerical (basis-set-free) HF calculations: H₂ at
  R = 1.4 bohr, −1.133629571 Eₕ (Kołos & Roothaan, Rev. Mod. Phys. 32, 219 (1960) give −1.13363);
  LiH at R = 3.015 bohr, −7.987352 Eₕ (Laaksonen, Pyykkö & Sundholm, Comput. Phys. Rep. 4, 313
  (1986)). The aug-cc-pVXZ energies decrease monotonically towards the limit from above:
  H₂ 4.8e-3, 6.0e-4, 1.6e-4, 1.9e-5 Eₕ and LiH 3.2e-3, 5.6e-4, 1.4e-4, 2.0e-5 Eₕ above it for
  X = D, T, Q, 5.

- 29.0: the lowest Full-CI states of 25 atoms and molecules (singlets to quintets, nearly symmetric molecules, and four
  with almost degenerate states) agree with PySCF within 1e-9 Eₕ for every possible reference (RHF, UHF, ROHF; LiH₄⁻:
  the orbitals of the one-electron Hamiltonian); the small ones also in turned orbitals, and four in a general
  orientation. PySCF solves every irreducible
  representation separately, small spaces by diagonalising the whole matrix. The gradients and Hessians with both
  references agree with each other, and the gradients with finite differences. HCN⁺, the derivatives of CO⁺, CO and
  BN, stretched N₂ with determinants and H₁₀ form the test `psilab_fci_long_tests` (label `long`).
- 29.0: 15 molecules with several stretched or broken bonds, and nearly free atoms with up to 14 states within 10⁻⁵ Eₕ (H₆ to H₈, H₂O,
  N₂, O₂), agree with complete diagonalisations within 1e-9 Eₕ for both Full-CI codes and every reference. 40 random H₆ clusters and
  18 nearly symmetric ones are compared with the Slater–Condon matrix of the test program, random H₈ and H₁₀ clusters between the two codes.
- Full-CI energies agree with PySCF to every printed digit (10 decimals; `reference/pyscf_fci_reference.py`
  → `backend/tests/data/fci_reference.json`): H₂ in aug-cc-pV{D,T,Q,5}Z (reference: PySCF CCSD, which
  is exact for two electrons) and LiH in aug-cc-pVDZ, aug-cc-pCVDZ, aug-cc-pVTZ (PySCF's determinant
  Full-CI, `fci.direct_spin0`). LiH/aug-cc-pCVTZ (11 million determinants) runs through the same
  code; it was not recomputed with PySCF, whose solver needed 2.2 h already for aug-cc-pVTZ (ΨLab:
  57 s). The string-driven σ algorithm is also compared with
  a dense Hamiltonian matrix built from spin-orbital Slater–Condon rules for 1, 2 and 5 electrons
  per spin (H₂, LiH and H₂O in truncated orbital spaces): agreement to 1e-12 Eₕ; ⟨S²⟩ = 0 to 1e-8.
- Exact non-relativistic energies: Full-CI lies above them and approaches them with the basis set,
  e.g. H₂ at R = 1.4 bohr (exact −1.1744757142 Eₕ, Pachucki, Phys. Rev. A 82, 032509 (2010)):
  9.9e-3, 1.8e-3, 6.1e-4 Eₕ above it in aug-cc-pV{D,T,Q}Z. For LiH (exact ≈ −8.07055 Eₕ at
  3.015 bohr, explicitly correlated Gaussians) the core-valence set aug-cc-pCVDZ recovers most of the
  Li 1s correlation that aug-cc-pVDZ misses (1.9e-2 instead of 4.9e-2 Eₕ above the exact energy).

Full-CI energies at the default geometries (E_h):

| Basis set | H₂ | LiH |
|---|---|---|
| aug-cc-pVDZ | −1.1646244795 | −8.0212084789 |
| aug-cc-pVTZ | −1.1726340136 | −8.0386964311 |
| aug-cc-pVQZ | −1.1738672462 | −8.0449340192 (29.0) |
| aug-cc-pV5Z | −1.1742521870 | refused |
| aug-cc-pCVDZ | (= aug-cc-pVDZ) | −8.0518951298 |
| aug-cc-pCVTZ | (= aug-cc-pVTZ) | −8.0652388024 |

Timings with 4 threads (2.1 GHz x86-64; SCF, integral transformation and Davidson), 29.0 and in brackets the determinant code:
H₂/aug-cc-pV5Z 16 s, 1.5 GB (21 s, 1.6 GB), LiH/aug-cc-pVTZ 11 s, 274 MB (61 s, 1.5 GB), LiH/aug-cc-pCVTZ 30 s, 515 MB (165 s, 2.8 GB),
LiH/aug-cc-pVQZ 5.1 min, 2.5 GB (not possible). All other Full-CI cases of the table take a few seconds.

RHF energies at the default geometries (E_h; identical to PySCF in every printed digit, with the same
threshold 1e-7 for removing near-linear dependencies — PySCF's own default, 1e-6, would remove one
function combination in LiH/aug-cc-pCVQZ, whose smallest overlap eigenvalue is 8.5e-7):

| Basis set | H₂ (R = 0.74144 Å) | LiH (R = 1.5949 Å) | H₂O (0.9572 Å, 104.52°) |
|---|---|---|---|
| aug-cc-pVDZ | -1.1287937367 (18) | -7.9841394069 (32) | -76.0414279605 (41) |
| aug-cc-pVTZ | -1.1330212852 (46) | -7.9867905250 (69) | -76.0606132999 (92) |
| aug-cc-pVQZ | -1.1334669066 (92) | -7.9872114378 (126) | -76.0660008181 (172) |
| aug-cc-pV5Z | -1.1336044053 (160) | -7.9873310001 (207) | -76.0673205023 (287) |
| aug-cc-pCVDZ | -1.1287937367 (18) | -7.9844061601 (36) | -76.0417253915 (45) |
| aug-cc-pCVTZ | -1.1330212852 (46) | -7.9869238626 (82) | -76.0608386487 (105) |
| aug-cc-pCVQZ | -1.1334669066 (92) | -7.9872421887 (155) | -76.0660945771 (201) |
| aug-cc-pCV5Z | -1.1336044053 (160) | not defined for Li | -76.0673328556 (341) |

(number of basis functions in parentheses; for H₂ the aug-cc-pCVXZ rows equal aug-cc-pVXZ, because
H takes the aug-cc-pVXZ functions)

### SCF algorithms: DIIS, EDIIS and QC (version 29.0)

`rhf.cpp` (RHF), `scf_open.cpp` (UHF, ROHF and the switch), `scf_convergence.cpp` (EDIIS, the test for a stall), `scf_qc.cpp` (QC),
`orbital_hessian.cpp` (orbital Hessian times a vector, shared with the stability analysis).

| `scf_algorithm` | What it does | When to use it |
|---|---|---|
| `diis` | DIIS with the commutator FPS − SPF (Pulay 1982), up to 8 Fock matrices. Open shells start with a level shift of 0.3 E_h until the gradient is below 10⁻² | to repeat calculations of 28.0 |
| `ediis` (default) | EDIIS far from convergence, DIIS close to it, as in Gaussian | always |
| `qc` | second-order steps from the first orbitals on | if the others fail, or for a check |

- **EDIIS** (Kudin, Scuseria and Cancès 2002). The next Fock matrix is Σ c_i F_i with c_i ≥ 0 and Σ c_i = 1. The coefficients minimise
  E(c) = Σ c_i E_i − ¼ Σ c_i c_j Tr[(F_i − F_j)(P_i − P_j)], for open shells with the trace summed over α and β. E(c) is exactly the
  Hartree–Fock energy of the density Σ c_i P_i. ΨLab finds the exact minimum from the linear equations of every subset of the matrices.
  - *EDIIS or DIIS?* The rule of Garza and Scuseria (2012), Gaussian's default. *e* is the largest element of the orbital gradient, taken in
    the symmetric (Löwdin) basis, which is unique, so that rounding does not change the path of the SCF:
    *e* > 0.1 EDIIS; *e* < 10⁻⁴ DIIS; between them 10*e* parts of EDIIS and 1 − 10*e* of DIIS; EDIIS also if *e* is more than 10 % above its smallest
    value. Below 10⁻⁴ always DIIS.
  - The start density (a sum of atomic densities) stays out of EDIIS: it has no orbitals, and its energy is often too low.
  - UHF: EDIIS replaces the level shift. ROHF: both together; the coefficients come from the α and β matrices and are applied to the
    effective Fock matrices. For ROHF there is no proof that this lowers the energy.
- **When the SCF changes to QC** (`scf_fallback = qc`): after 32 iterations (Gaussian's limit for SCF=XQC), or before if it *stalls*:
  for 15 iterations neither the energy fell below its lowest value (by more than 10⁻⁶ E_h) nor the largest gradient element below its
  smallest value. QC starts from the last orbitals if their energy is within 10⁻⁶ E_h of the lowest one, otherwise from
  the orbitals with the lowest energy.
- **QC** follows Gaussian's description of SCF=QC. Gradient above 0.1: linear searches along the gradient divided by the
  orbital-energy differences. Below: Newton–Raphson steps with a limited rotation, solved with conjugate gradients. A step that raises the energy
  is shortened. At the start after a switch, and at the end, an occupied orbital above an empty one is exchanged with it if this
  lowers the energy. In UHF this always works (Bach 1994), so no UHF solution keeps such an order; RHF and ROHF can, and a warning appears. At most 100 steps.
  If the energy is almost flat along a curved path, for example when the hole of a linear radical turns about the axis, the other orbitals
  are relaxed before the energy of the step is judged. Two differences: Gaussian changes to Newton steps at 0.01, and it has no QC for ROHF.
- **Finite differences** (numerical gradients and Hessians) need the same solution at every displaced geometry. If EDIIS or QC ends in another one
  (overlap of the occupied orbitals below 0.98), the SCF is repeated with DIIS alone from the orbitals of the undisplaced geometry. If that does not
  help, a warning says that the derivatives are not reliable. Example: with DIIS alone the numerical Hessian of N₂O⁺ or N₃ (UHF/6-31G) cannot be computed.
- **Which solution?** A difficult case has several SCF solutions, and no algorithm finds the lowest one with certainty. In some of them the last
  bits of the arithmetic decide: with four sets of tiny shifts of the atoms (10⁻¹³ Å), 12 of the 743 calculations ended in different solutions with
  `ediis`, 19 with `diis`. The stability
  analysis warns if the solution is a saddle point; it cannot tell which of two minima is lower.

In the output file (OH, UHF/6-31G at 1.37 Å with `scf_algorithm = diis`; `psilab` and the app show the same):

```text
      23          -75.283789446854      -6.891e-04     1.239e-02  DIIS
      24          -75.282056057641       1.733e-03     1.455e-02  DIIS
      25          -75.282227798717      -1.717e-04     1.294e-02
    The SCF stalls: no lower energy and no smaller orbital gradient for 15 iterations.
    Switch to the quadratically convergent SCF (QC) from the orbitals of iteration 10 (lowest energy, -75.2974766213 E_h).
      26          -75.301160158023      -3.684e-03     7.021e-03  QC, Newton (5 Fock builds)
      27          -75.303109513207      -1.949e-03     6.924e-03  QC, Newton (3 Fock builds)
      28          -75.303428071218      -3.186e-04     7.087e-04  QC, Newton (4 Fock builds)
      29          -75.303431294885      -3.224e-06     4.920e-05  QC, Newton (5 Fock builds)
      30          -75.303431299088      -4.203e-09     2.016e-07  QC, Newton (6 Fock builds)
      31          -75.303431299088      -1.247e-13     4.396e-09  QC, Newton (5 Fock builds)

    DIIS stalled after 25 iterations; switch to the quadratically convergent SCF (QC): converged in 6 steps (28 Fock builds)
```

**Comparison** (`psilab_scf_tests long`: 743 calculations with atoms H–Ar and Sc–Zn, 34 diatomic and 14 triatomic systems, bonds up to
3 times the normal length; *ordinary* cases converge with DIIS within 32 iterations, *difficult* ones do not):

| | Converged | Fock builds, ordinary (610) | Fock builds, difficult (133) | Change to QC | Another solution in ordinary cases |
|---|---|---|---|---|---|
| `diis`, `scf_fallback = none` | 652 | 11.0 | 84.8 | – | – |
| `diis` | 743 | 11.0 | 66.5 | 133 | 0 |
| `ediis` | 743 | 10.9 | 24.9 | 24 | 28 (19 lower, 9 higher) |
| `qc` | 743 | 18.7 | 32.4 | – | 49 (43 lower, 6 higher) |

Difficult cases, with the SCF converged to a gradient of 10⁻⁹ (iterations / Fock builds). Every energy is a solution that PySCF finds, too
(`reference/pyscf_scf_reference.py`):

| Case | `diis` | `ediis` | `qc` | Energy (E_h) |
|---|---|---|---|---|
| CO, RHF/STO-3G, 2.26 Å (28.0: not converged) | 39 / 55 | 21 / 21 | 10 / 24 | −110.780977593 |
| OH, UHF/6-31G, 1.37 Å | 31 / 56 | 28 / 28 | 7 / 30 | −75.303431299 |
| Ring of 5 H atoms, UHF/STO-3G, 3.00 Å | 37 / 43 | 14 / 14 | 9 / 15 | −2.333165576 |
| CO⁺, ROHF/6-31G, 1.68 Å | 27 / 63 | 19 / 19 | 9 / 38 | −111.963309862 |
| SO, ROHF/6-31G, 2.22 Å | 24 / 48 | 36 / 52 | 9 / 32 | −472.187858388 |
| CN, ROHF/STO-3G, 1.755 Å | 26 / 54 | 22 / 22 | 9 / 27 | `diis` −90.785319155, others −90.803521278 |
| Cd²⁺–imidazole, RHF/3-21G (Hu and Yang 2010) | 42 / 67 | 23 / 23 | about 60 / 110 | −5663.143380989 |

References (every DOI checked at Crossref). Read for this work: Kudin 2002, Garza 2012, Hu 2010 (it compares EDIIS with ADIIS, which ΨLab does
not have) and the pages of Gaussian ([SCF](https://gaussian.com/scf/)). Not read: Pulay 1980 and 1982, Bacskay 1981 (named by Gaussian as the
source of its QC) and 1982 (open shells), and Bach 1994 except its abstract (a UHF minimum has no empty orbital below an occupied one).

```bibtex
@article{Pulay_1980,
	doi       = {10.1016/0009-2614(80)80396-4},
	title     = {Convergence acceleration of iterative sequences. The case of {SCF} iteration},
	author    = {Pulay, P{\'e}ter},
	publisher = {Elsevier},
	journal   = {Chemical Physics Letters},
	year      = {1980},
	volume    = {73},
	issue     = {2},
	pages     = {393--398},
	url       = {https://doi.org/10.1016/0009-2614(80)80396-4}
}

@article{Pulay_1982,
	doi       = {10.1002/jcc.540030413},
	title     = {Improved {SCF} convergence acceleration},
	author    = {Pulay, P.},
	publisher = {Wiley},
	journal   = {Journal of Computational Chemistry},
	year      = {1982},
	volume    = {3},
	issue     = {4},
	pages     = {556--560},
	url       = {https://doi.org/10.1002/jcc.540030413}
}

@article{Kudin_2002,
	doi       = {10.1063/1.1470195},
	title     = {A black-box self-consistent field convergence algorithm: One step closer},
	author    = {Kudin, Konstantin N. and Scuseria, Gustavo E. and Canc{\`e}s, Eric},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {2002},
	volume    = {116},
	issue     = {19},
	pages     = {8255--8261},
	url       = {https://doi.org/10.1063/1.1470195}
}

@article{Garza_2012,
	doi       = {10.1063/1.4740249},
	title     = {Comparison of self-consistent field convergence acceleration techniques},
	author    = {Garza, Alejandro J. and Scuseria, Gustavo E.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {2012},
	volume    = {137},
	issue     = {5},
	pages     = {054110},
	url       = {https://doi.org/10.1063/1.4740249}
}

@article{Hu_2010,
	doi       = {10.1063/1.3304922},
	title     = {Accelerating self-consistent field convergence with the augmented {Roothaan--Hall} energy function},
	author    = {Hu, Xiangqian and Yang, Weitao},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {2010},
	volume    = {132},
	issue     = {5},
	pages     = {054109},
	url       = {https://pmc.ncbi.nlm.nih.gov/articles/PMC2830258}
}

@article{Bacskay_1981,
	doi       = {10.1016/0301-0104(81)85156-7},
	title     = {A quadratically convergent {Hartree--Fock} ({QC-SCF}) method. {Application} to closed shell systems},
	author    = {Bacskay, George B.},
	publisher = {Elsevier},
	journal   = {Chemical Physics},
	year      = {1981},
	volume    = {61},
	issue     = {3},
	pages     = {385--404},
	url       = {https://doi.org/10.1016/0301-0104(81)85156-7}
}

@article{Bacskay_1982,
	doi       = {10.1016/0301-0104(82)85211-7},
	title     = {A quadratically convergent {Hartree--Fock} ({QC-SCF}) method. {Application} to open shell orbital optimization and coupled perturbed {Hartree--Fock} calculations},
	author    = {Bacskay, George B.},
	publisher = {Elsevier},
	journal   = {Chemical Physics},
	year      = {1982},
	volume    = {65},
	issue     = {3},
	pages     = {383--396},
	url       = {https://doi.org/10.1016/0301-0104(82)85211-7}
}

@article{Bach_1994,
	doi       = {10.1103/PhysRevLett.72.2981},
	title     = {There are no unfilled shells in unrestricted {Hartree--Fock} theory},
	author    = {Bach, Volker and Lieb, Elliott H. and Loss, Michael and Solovej, Jan Philip},
	publisher = {American Physical Society},
	journal   = {Physical Review Letters},
	year      = {1994},
	volume    = {72},
	issue     = {19},
	pages     = {2981--2983},
	url       = {https://doi.org/10.1103/PhysRevLett.72.2981}
}
```

### Full-CI in configuration state functions (version 29.0)

`full_ci.cpp` (driver of all job types), `csf_ci.cpp` (CSFs, σ = H C, the search), `csf_densities.cpp` (densities and responses),
`abelian_symmetry.cpp` (point groups and orbitals), `ci_davidson.h` (the iterative solver, shared with the determinant code).

- **CSFs.** A CSF is an orbital configuration (doubly occupied and open shells) with a spin function built by genealogical coupling
  (Helgaker, Jørgensen and Olsen 2000, section 2.6): one small matrix for every number of open shells. The vectors hold the CSFs
  of one spin and one irreducible representation, so spin and symmetry are exact. The numbers of all representations sum to the
  Weyl–Paldus formula (Paldus 1974).
- **σ = H C with determinants** (Olsen 2014; Fales and Martínez 2020). The vector is expanded in the determinants of its
  representation, multiplied by H there, and transformed back. The product is that of the determinant code, but strings and
  orbital pairs are sorted by representation, so that the matrix products split into blocks: in a group of h operations they cost
  about 1/h² (H₂O/6-31G: 1/13). The opposite-spin part sums over states with one electron less per spin, or with one more
  where these are fewer (more than half-filled spaces, e.g. H₂O₂/STO-3G). The alternative, the graphical unitary group approach (Shavitt 1978), would need the matrix
  elements between CSFs one by one (1.4·10⁸ for H₂O/6-31G and up to 9·10⁹ for LiH/aug-cc-pCVTZ in every iteration).
- **Point group** (`abelian_symmetry.cpp`): the largest Abelian subgroup, D₂ₕ, D₂, C₂ᵥ, C₂ₕ, C₂, Cₛ, Cᵢ or C₁ (atoms and D∞ₕ: D₂ₕ, C∞ᵥ: C₂ᵥ,
  T_d: D₂). Axes and names follow Mulliken (1955): planar C₂ᵥ molecules have x perpendicular to the plane; in D₂ₕ z passes through
  the most atoms, then the most bonds. The output prints the axes. An electric field keeps the operations that leave it unchanged.
- **Orbitals.** The Full-CI energy does not depend on the orbitals, but the iterations need symmetric ones, and SCF orbitals can be turned
  within degenerate shells or have broken symmetry. RHF and ROHF orbitals that are symmetric keep their form and number, the others
  are replaced by the eigenvectors of the projected orbital energies. UHF: the natural orbitals of the total density (Pulay and
  Hamilton 1988). The densities are turned back where the derivative code needs the SCF orbitals.
- **The lowest state of all representations.** One Davidson iteration per representation, in the order of their energies in small
  model spaces. A representation is left as soon as its energy and residual exclude a lower state (typically after 3–6 iterations).
  Symmetry that the group does not contain (Σ⁺ and Δ, distant atoms) is treated within each representation as in the determinant
  code. If the lowest state has several broken bonds, every representation is searched for several states together, also as in the determinant
  code, and is left only when none of them can be lower. Of degenerate states (²Π, ³P, ¹Δg) the one in the representation of the SCF
  determinant is reported, or else the first
  of the table, and the partners are named.
- **A chosen representation** (`fci_irrep`). The geometry is made exactly symmetric first, if no atom moves by more than 10⁻³ bohr
  (the shift is printed): even 10⁻⁴ bohr of asymmetry would mix a higher state with lower ones. Optimisations and
  transition-state searches keep the group of the start geometry: only the totally symmetric part of each step is used. In a relaxed
  scan the group is that of all points, i.e. of a geometry in which the scanned coordinate has another value (one O–H bond of H₂O:
  Cₛ; the dihedral angle of H₂O₂: C₂). Numerical derivatives of a polyatomic molecule are possible only if the state is the lowest
  of all, because displaced geometries have less symmetry; for the same reason the estimate counts their determinants.
- **Nearly symmetric geometries** (rounded coordinates), lowest state: the search uses the group that holds within 10⁻³ bohr. An energy
  ends there if the small integrals between the representations change it by less than 10⁻¹⁰ E_h (second-order estimate, printed).
  Otherwise, and for gradients and Hessians, the last iterations use all integrals in the group that holds exactly. Their residual
  limit follows the distance to the next state, so that a nearly degenerate partner cannot change the energy by more than 10⁻¹⁰ E_h.
- **Derivatives.** The one- and two-particle densities and transition densities come from the same intermediates as σ. A displacement
  or an electric field changes the representation; each part of the response (H − E) cˣ = −(Hˣ − Eˣ) c is solved in its own
  representation (only the linearly independent equations, as many as there are symmetry-adapted displacements), for the lowest
  state by conjugate gradients, for a chosen higher state by MINRES (Paige and Saunders 1975).
  A state that a displacement splits (Jahn–Teller effect) has no second derivatives: the job stops with an explanation. The test:
  a partner of nearly the same energy (below 10⁻⁵ E_h) that contributes more than 20 E_h/bohr² to a second derivative; Jahn–Teller states gave 40
  and more. The two components of a Π state in a linear molecule with rounded coordinates (Renner–Teller effect) contribute up to 5
  and keep their Hessian. If their energies differ by less than about 10⁻¹⁰ E_h, it is that of the exactly linear molecule.

**Verification** (`backend/tests/test_csf.cpp`; `psilab_csf_tests`, and `psilab_csf_long_tests` with the label `long`):

- the energies of every representation against PySCF (`reference/pyscf_csf_reference.py` → `csf_reference.json`, orbitals
  symmetrised there without PySCF's own symmetry module) within 10⁻⁹ E_h: 16 atoms and molecules of all eight groups, of T_d, D₃ₕ and C₃ᵥ, linear ones, singlets
  to sextets, with RHF, UHF and ROHF references, in two orientations; the restricted determinant code gives the same values;
- spin functions (S², orthonormality), random vectors (H C, S², diagonal elements, transition densities) against the determinant code,
  and the numbers of CSFs against the Weyl–Paldus formula for every number of orbitals (up to 12), electrons and spin;
- several stretched bonds with C₂, Cᵢ and D₂ₕ symmetry (H₆, H₈): every representation, both codes, two thresholds;
- gradients, second derivatives and dipole moments of chosen higher states against differences of PySCF energies;
- nearly symmetric and almost linear geometries, any orientation, electric fields, degenerate states, optimisations and scans with a
  chosen representation, limits and error messages.

References (every DOI checked at Crossref):

```bibtex
@article{Olsen_2014,
	doi       = {10.1063/1.4884786},
	title     = {A direct method to transform between expansions in the configuration state function and Slater determinant bases},
	author    = {Olsen, Jeppe},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {2014},
	volume    = {141},
	issue     = {3},
	pages     = {034112},
	url       = {https://doi.org/10.1063/1.4884786}
}

@article{Fales_2020,
	doi       = {10.1063/5.0005155},
	title     = {Fast transformations between configuration state function and Slater determinant bases for direct configuration interaction},
	author    = {Fales, B. Scott and Mart{\'\i}nez, Todd J.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {2020},
	volume    = {152},
	issue     = {16},
	pages     = {164111},
	url       = {https://doi.org/10.1063/5.0005155}
}

@article{Olsen_1988,
	doi       = {10.1063/1.455063},
	title     = {Determinant based configuration interaction algorithms for complete and restricted configuration interaction spaces},
	author    = {Olsen, Jeppe and Roos, Bj{\"o}rn O. and J{\o}rgensen, Poul and Jensen, Hans J{\o}rgen Aa.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {1988},
	volume    = {89},
	issue     = {4},
	pages     = {2185--2192},
	url       = {https://doi.org/10.1063/1.455063}
}

@article{Paldus_1974,
	doi       = {10.1063/1.1681883},
	title     = {Group theoretical approach to the configuration interaction and perturbation theory calculations for atomic and molecular systems},
	author    = {Paldus, Josef},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {1974},
	volume    = {61},
	issue     = {12},
	pages     = {5321--5330},
	url       = {https://doi.org/10.1063/1.1681883}
}

@article{Shavitt_1978,
	doi       = {10.1002/qua.560140803},
	title     = {Matrix element evaluation in the unitary group approach to the electron correlation problem},
	author    = {Shavitt, Isaiah},
	publisher = {Wiley},
	journal   = {International Journal of Quantum Chemistry},
	year      = {1978},
	volume    = {14},
	issue     = {S12},
	pages     = {5--32},
	url       = {https://doi.org/10.1002/qua.560140803}
}

@article{Pulay_1988,
	doi       = {10.1063/1.454704},
	title     = {{UHF} natural orbitals for defining and starting {MC-SCF} calculations},
	author    = {Pulay, Peter and Hamilton, Tracy P.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {1988},
	volume    = {88},
	issue     = {8},
	pages     = {4926--4933},
	url       = {https://doi.org/10.1063/1.454704}
}

@article{Mulliken_1955,
	doi       = {10.1063/1.1740655},
	title     = {Report on Notation for the Spectra of Polyatomic Molecules},
	author    = {Mulliken, Robert S.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {1955},
	volume    = {23},
	issue     = {11},
	pages     = {1997--2011},
	url       = {https://doi.org/10.1063/1.1740655}
}

@article{Davidson_1975,
	doi       = {10.1016/0021-9991(75)90065-0},
	title     = {The iterative calculation of a few of the lowest eigenvalues and corresponding eigenvectors of large real-symmetric matrices},
	author    = {Davidson, Ernest R.},
	publisher = {Elsevier},
	journal   = {Journal of Computational Physics},
	year      = {1975},
	volume    = {17},
	issue     = {1},
	pages     = {87--94},
	url       = {https://doi.org/10.1016/0021-9991(75)90065-0}
}

@article{Takatsuka_1978,
	doi       = {10.1007/BF00549017},
	title     = {Distribution of odd electrons in ground-state molecules},
	author    = {Takatsuka, K. and Fueno, T. and Yamaguchi, K.},
	publisher = {Springer},
	journal   = {Theoretica Chimica Acta},
	year      = {1978},
	volume    = {48},
	issue     = {3},
	pages     = {175--183},
	url       = {https://doi.org/10.1007/BF00549017}
}

@article{Paige_1975,
	doi       = {10.1137/0712047},
	title     = {Solution of Sparse Indefinite Systems of Linear Equations},
	author    = {Paige, C. C. and Saunders, M. A.},
	publisher = {Society for Industrial and Applied Mathematics},
	journal   = {SIAM Journal on Numerical Analysis},
	year      = {1975},
	volume    = {12},
	issue     = {4},
	pages     = {617--629},
	url       = {https://doi.org/10.1137/0712047}
}

@book{Helgaker_2000,
	doi       = {10.1002/9781119019572},
	author    = {Helgaker, Trygve and J{\o}rgensen, Poul and Olsen, Jeppe},
	title     = {Molecular Electronic-Structure Theory},
	publisher = {Wiley},
	address   = {Chichester},
	isbn      = {9780471967552},
	series    = {},
	edition   = {1},
	year      = {2000},
	volume    = {},
	pages     = {908},
	biburl    = {https://doi.org/10.1002/9781119019572}
}
```

### Coupled cluster (version 4.0)

ΨLab 4.0 adds CCSD, CCSD(T), CCSDT and CCSDTQ for H₂, LiH and H₂O on the canonical RHF orbitals,
all electrons correlated (no frozen core); the Fock matrix is used in full. These programs run every
closed-shell molecule; UHF and ROHF references use the spin-orbital engine of [15.0](#150).

- **CCSD and CCSD(T)** (`cc_closed_shell.cpp`): closed-shell, spin-adapted CCSD equations
  (Stanton–Gauss intermediates in the form of PySCF's `rccsd`) written as matrix products. The
  integrals with at least one occupied index come from a transformation that keeps one occupied
  index in the ket (memory o·n·N(N+1)/2). The particle–particle ladder Σ_cd (ac|bd) τ_ij^cd runs in
  the AO basis: τ_ij is back-transformed with the virtual orbitals, split into its symmetric and
  antisymmetric parts, contracted with the AO integrals like an exchange matrix (o² "densities"
  at once) and transformed back. The AO integrals are kept in memory when they fit, otherwise
  recomputed with Schwarz screening, so no (vv|vv) integrals are stored. (T):
  E = Σ_ijk Σ_abc (4W_abc + W_bca + W_cab)(V_abc − V_cba)/(3D_ijk^abc), looping over i ≥ j ≥ k
  with matrix products (cost o³v⁴).
- **CCSDT and CCSDTQ** (`cc_general.cpp`): a general-order spin-orbital engine. Amplitudes t(A;I)
  are stored once per pair of sorted sets of spin orbitals, blocked by the number of α orbitals
  and addressed with the combinatorial number system (6.8·10⁷ for CCSDTQ of H₂O/aug-cc-pVDZ
  instead of 2.7·10¹¹ in a full spin-orbital array). The residuals ⟨μ|(H e^T)_C|0⟩ are the 183
  connected diagrams up to quadruples from `backend/tools/cc_diagrams.py`, which enumerates them,
  orders the cluster vertices of each for the lowest cost and determines every sign by fitting to
  a brute-force evaluation of ⟨μ|e^−T H e^T|0⟩ in a determinant space (exact to 1e-13). Each
  diagram is evaluated from the Hamiltonian vertex outwards, one cluster vertex at a time, as one
  matrix product per spin case (gather, product, signed scatter); diagrams that begin alike share
  their intermediates. The engine also runs CCSD (used for cross-checks).
- Both engines: Jacobi updates with DIIS, converged when the largest amplitude change is below
  1e-9 (28.0, B10, OI-45; until then 1e-8 in energy jobs) and |ΔE| below 1e-10 Eₕ. The report lists the energies, the (T) correction, the T1
  diagnostic, the amplitude norms per rank and the largest amplitudes.
- **Limits** (`cc_estimate.cpp`): memory and time are estimated before running; a calculation is
  refused above `fciMemoryMB` (60 % of the RAM in the app, at most 48 GB) or above three days.
  CCSDTQ for H₂O needs about 5.5 GB in aug-cc-pVDZ and is refused in larger basis sets; CCSDT
  for H₂O runs up to aug-cc-pVTZ (about 4 GB, estimated 77 min on 4 threads). For two electrons
  every method equals Full-CI; for four electrons (LiH) CCSDTQ equals Full-CI. ΨLab adds a note
  in both cases.

Verification:

- CCSD and CCSD(T) agree with PySCF (`reference/pyscf_cc_reference.py`: same basis files,
  geometries and linear-dependency threshold) within 3e-10 Eₕ for H₂ (aug-cc-pVDZ, aug-cc-pVTZ),
  LiH (aug-cc-pVDZ, aug-cc-pCVDZ) and H₂O (aug-cc-pVDZ, aug-cc-pCVDZ, aug-cc-pVTZ), with the AO
  integrals of the ladder in memory and recomputed.
- CCSD, CCSDT and CCSDTQ from both engines agree within 1e-12 Eₕ with brute-force coupled cluster
  in the determinant space (`backend/tests/gen_cc_reference.py`, no coupled-cluster equations
  coded): random integrals with a non-diagonal Fock matrix (6 electrons in 7 orbitals), H₂O/STO-3G
  and LiH/6-31G.
- Exactness: CCSD, CCSDT and CCSDTQ equal Full-CI for H₂, and CCSDTQ equals Full-CI for
  LiH/aug-cc-pVDZ (−8.0212084789 Eₕ, 246,016 determinants).

Energies at the default geometries (Eₕ, aug-cc-pVDZ):

| Method | H₂ | LiH | H₂O |
| --- | --- | --- | --- |
| RHF | −1.1287937367 | −7.9841394069 | −76.0414279605 |
| CCSD | −1.1646244795 | −8.0211854592 | −76.2707727838 |
| CCSD(T) | −1.1646244795 | −8.0212069372 | −76.2760053269 |
| CCSDT | −1.1646244795 | −8.0212097170 | −76.2762366785 |
| CCSDTQ | −1.1646244795 | −8.0212084789 | (about 5.5 GB) |
| Full-CI | −1.1646244795 | −8.0212084789 | not possible |

Timings with 4 threads (2.1 GHz x86-64, portable matrix products; the app uses Accelerate):
H₂O CCSD(T) in aug-cc-pVDZ 0.5 s, aug-cc-pVTZ 6 s, aug-cc-pVQZ 51 s; H₂O CCSDT/aug-cc-pVDZ
2.6 min (20 iterations); LiH CCSDTQ/aug-cc-pVDZ 1.6 min.

### String-based methods (version 29.0)

`string_vectors.cpp`, `string_methods.cpp`, `method_choice.cpp`: MP2–MP6, CI-n, QCI-n and CC-n with n = 2 … 6 (CISD …
CISDTQ56, QCISD … QCISDTQ56, CCSD … CCSDTQ56) for RHF, UHF and ROHF, energies and analytic derivatives. The dense spin blocks
of the spin-orbital engine would take 206 GB (five-fold) and 30 TB (six-fold excitations) for H₂O/6-31G; here only the
341,712 and 514,080 unique amplitudes are stored. Other programs with excitations of any rank: Hirata and Bartlett, *Chem.
Phys. Lett.* 321, 216 (2000); Kállay and Surján, *J. Chem. Phys.* 113, 1359 (2000); Olsen, *J. Chem. Phys.* 113, 7140 (2000).

- **Vectors.** The determinants are sorted by their excitation levels a (α) and b (β) with respect to the reference;
  a vector consists of the blocks C[a][b] with a + b up to the highest rank. The numbers of a block are also the amplitudes
  of the excitation operator, each once. Closed shells use C(I_α, I_β) = C(I_β, I_α).
- **Two operations** are enough for every method: H C, with separate α and β integrals, as matrix products over the states
  with two electrons less (as in the Full-CI), and the product of two excitation operators, a sum over all ways to
  divide the holes and particles of a determinant between them.
  - CI-n: ⟨μ|H (1 + C)|0⟩ = E c_μ.
  - CC-n: C = e^T|0⟩ up to rank n + 2 from k C_k = Σ_j j T_j C_(k−j); then ⟨μ|e^(−T) H C⟩ = 0.
  - QCI-n: the connected terms linear in T, and the quadratic term (T₁T₂)_C in the singles, ½(T₂²)_C in the doubles and
    (T₂T_p)_C in the equation of rank p > 2. This is the size-extensive QCI of Cremer and He, *Theor. Chim. Acta* 88, 47
    (1994), which He, He and Cremer, *Chem. Phys. Lett.* 317, 535 (2000), Eqs. (4)–(7), define for every n; QCISDTQ5 and
    QCISDTQ56 are its members n = 5 and 6.
  - MPn: the connected amplitudes order by order, H₀ = f_oo + f_vv. MP6 needs connected quadruples at most, like MP5.
- **Derivatives.** Both operations are linear or bilinear, so reverse and forward differentiation of the sequence of
  operations gives the multipliers, the one- and two-electron densities, the amplitude responses and the second-order
  terms exactly. The orbital response and the dipole derivatives are those of the [other
  methods](#analytic-derivatives-version-50).
- **Which code runs** (`method_choice.cpp`, the same decision in the estimate and in the calculation): MP2 energies have
  [a code of their own](#sextuple-zeta-basis-sets-and-mp2-energies-version-290); MP5, MP6 and the
  methods with quadruple and higher excitations use this code (MP5, CISDTQ, QCISDTQ and open-shell CCSDTQ fall back to the
  spin-orbital engine if only that fits into memory); closed-shell CCSDT and CCSDTQ use it for gradients and
  Hessians; the other methods of the spin-orbital engine use it where that engine needs more than the memory limit
  (`fci_memory`), or more than ten minutes per energy (estimate for one thread) while this code is at least ten times faster.
  The methods with (T) have no string-based version. The output file names the code.

H₂O/6-31G (R(O–H) 0.9572 Å, 104.52°, all electrons), deviation from Full-CI (−76.1208374731 E_h, 1,656,369 determinants) in
10⁻⁶ E_h, and time of the energy with 4 threads (2.1 GHz x86-64):

| Excitations up to | CI | QCI | CC | | Perturbation theory | |
|---|---|---|---|---|---|---|
| doubles | +6779.28 (0.1 s) | +1374.94 (0.1 s) | +1517.75 (0.2 s) | | MP2 | +8044.47 (< 0.1 s) |
| triples | +5795.62 (0.3 s) | +209.19 (0.6 s) | +441.44 (0.9 s) | | MP3 | +6463.31 (< 0.1 s) |
| quadruples | +171.08 (1.5 s) | +351.02 (2.4 s) | +11.38 (3.2 s) | | MP4 | +1253.07 (< 0.1 s) |
| five-fold | +101.12 (4.8 s) | +355.74 (6.5 s) | +3.12 (7.9 s) | | MP5 | +565.96 (0.1 s) |
| six-fold | +1.38 (10 s) | +355.59 (12 s) | +0.05 (18 s) | | MP6 | +167.59 (0.3 s) |

QCI does not improve beyond triple excitations here: its equations contain only one quadratic term per rank. CI contains the
simultaneous correlation of two electron pairs only from quadruple excitations on, and perturbation theory from MP4 on; QCI and
CC contain it already with doubles, through the terms in ½T₂².

Verified (`psilab_string_tests`; H₂O/6-31G, CH₃⋯H₂ and the derivatives with quadruples against the spin-orbital engine in
`psilab_string_long_tests`, label `long`):

- every method and every order of MP6 against `reference/so_brute_force.py` (all determinants, equations from the
  definitions; a second file, `string_reference.json`) within 1 × 10⁻¹⁰ E_h, and the norms of the amplitudes of every rank:
  a stretched H₈ chain (RHF), stretched CH₃ (UHF, ROHF), the B and C atoms, BH and the molecules of 28.0;
- CI-n = CC-n = Full-CI for five (B) and six electrons (C, BH); QCI is not exact, its deviation is printed;
- all levels of the table against `reference/string_levels.py`, an independent model with PySCF's H C, within 1 × 10⁻⁹ E_h;
- published values (computed once, outside the test programs, with Dunning's DZ basis, which is not in ΨLab's library): H₂O,
  4,008,004 determinants, deviations from Full-CI in mE_h, ΨLab (He, He and Cremer 2000): CCSD 1.790 (1.790), CCSDT 0.435
  (0.434), QCISD 1.482 (1.482), QCISDT 0.072 (0.072), MP6 0.087 (0.087), QCISDTQ 0.293 (0.297). The difference of 0.004 mE_h
  for QCISDTQ is larger than the rounding and has no explanation yet; the equations are the same;
- energies, densities and responses against the spin-orbital engine (which can compute MP6 of very small molecules, too);
- slowly converging equations: stretched H₂ (two electrons, every method exact), singlet atoms;
- the estimates of memory and time against what a calculation uses;
- size consistency at 100 Å within 5 × 10⁻¹⁰ E_h (MP6, QCI, CC; BH⋯H₂, BeH⋯H₂, CH₃⋯H₂);
- analytic gradients, Hessians and dipole derivatives against finite differences for every new method and closed-shell CCSDT
  and CCSDTQ, with RHF, UHF and ROHF references; Hessians from energies against analytic ones.

Limits: CC-n and QCI-n need determinants up to rank n + 2, so the memory grows quickly with the basis set (H₂O/cc-pVDZ:
CISDTQ and CCSDT fit into 4 GB, CCSDTQ5 does not). No frozen core. For diatomic molecules with many electrons the analytic
CCSDT and CCSDTQ Hessians take longer than the few energies of earlier versions, with the same result (Cl₂/STO-3G CCSDT
frequencies on one thread: 29 s instead of 6 s); for larger molecules and small basis sets they are faster.

### Analytic derivatives (version 5.0)

ΨLab 5.0 differentiates the energy with respect to the nuclear coordinates. The first stage is
the integral machinery and the analytic RHF gradient and Hessian (`gto_derivatives.cpp`,
`rhf_derivatives.cpp`).

- **Derivative integrals**: the derivative of a contracted spherical Gaussian with respect to its
  centre, d/dA_k [x^c exp(−a r²)] = 2a G(c + 1_k) − c_k G(c − 1_k), is written as "component
  shells" (angular momentum l + 1 with the contraction coefficients times 2a, and l − 1), each with
  an output transform whose rows are the 3(2l+1) derivatives of the spherical functions; second
  derivatives use l + 2, l and l − 2 components with 6(2l+1) rows. (14.0: the same for Cartesian
  shells, whose output transform is the normalisation of their (l+1)(l+2)/2 components.) The unchanged Obara–Saika /
  Head-Gordon–Pople engines evaluate them (shells up to l = 7 for second derivatives of h
  functions). Translational invariance gives the derivative with respect to the last centre:
  B for overlap and kinetic energy, the nucleus for nuclear attraction, D for electron repulsion
  (second derivatives from the AA, BB, CC, AB, AC, BC blocks).
- **RHF gradient**: dE/dx = Σ P h^x + Σ Γ (μν|λσ)^x − Σ W S^x + dV_nn/dx with the
  energy-weighted density W = 2 Σ_i ε_i C_i C_iᵀ, over the unique shell quartets (8-fold symmetry),
  multithreaded. When near-linearly dependent combinations are removed (canonical
  orthogonalisation), the kept orbital space rotates with the geometry; ΨLab adds the exact term
  2 Σ_{l removed, k kept} (e_lᵀ S^x e_k)(e_lᵀ F P S e_k) / (s_k (s_k − s_l)) (e, s: eigenvectors and
  eigenvalues of S), so the gradient is the derivative of the energy that is actually computed.
  PySCF omits this term.
- **RHF Hessian**: second-derivative integrals contracted with P, Γ and W, the explicit Fock
  derivatives F^(x) = h^x + G^x(P), and the coupled-perturbed HF equations for all 3N coordinates
  at once (Krylov subspace solver, orbital-energy preconditioner, one Fock build per coordinate and
  iteration). The same response gives the **dipole derivatives** (atomic polar tensors) for IR
  intensities. Without the second-order term of the orbital-space rotation, the analytic Hessian
  is exact only when no functions are removed; with removed functions, ΨLab differentiates the
  analytic gradients numerically instead (see the frequency section).

Verification (`backend/tests/test_gradients.cpp`, run by CTest; PySCF values from
`reference/pyscf_gradient_reference.py` → `backend/tests/data/gradient_reference.json`):

- Integral derivatives against 4-point central finite differences of the integrals, for a test
  basis with s … h shells on O, H and Li (62 functions): first derivatives of S, h = T + V
  (including the operator derivative), the dipole integrals and Σ Γ (μν|λσ) to 1e-9 relative
  (matrices of dS/dx, dh/dx and G^x(D) element by element); second derivatives to 1e-9 (S),
  1e-8 (h, rounding floor of the finite differences) and 3e-9 (ERI) relative.
- RHF gradient against finite differences of the energy, at distorted geometries without
  symmetry: H₂O (aug-cc-pVDZ, aug-cc-pCVDZ), LiH (aug-cc-pCVDZ), H₂ (aug-cc-pVTZ), all within
  2e-10 Eₕ/bohr. With two removed combinations (H₂O/aug-cc-pVDZ, threshold raised to 1e-2) the
  gradient including the rotation term agrees within 1.4e-10, while the term itself is
  3.2e-4 Eₕ/bohr.
- Against PySCF 2.15 (analytic gradient, analytic CPHF Hessian, dipole moment): energies within
  1e-9 Eₕ, gradients within 1.2e-10 Eₕ/bohr (H₂O aug-cc-pVDZ … aug-cc-pV5Z, LiH aug-cc-pVDZ and
  aug-cc-pCVTZ, H₂ aug-cc-pVTZ and aug-cc-pV5Z; with removed functions, ΨLab's gradient minus the
  rotation term), Hessians within 6e-10 Eₕ/bohr² (H₂O aug-cc-pVDZ and aug-cc-pVTZ, LiH
  aug-cc-pVDZ, H₂ aug-cc-pVTZ), dipole moments within 2.5e-9 e·bohr.
- RHF Hessian against finite differences of the analytic gradient (H₂O/aug-cc-pVDZ, distorted):
  1e-10 Eₕ/bohr²; dipole derivatives against finite differences of the dipole moment: 5e-10;
  translational sum rules of the Hessian and of the dipole derivatives: 1e-11.

Timings with 4 threads (2.1 GHz x86-64): H₂O/aug-cc-pVTZ gradient 1.2 s, Hessian 7 s;
H₂O/aug-cc-pVQZ gradient 10 s, Hessian 73 s (61 s derivative integrals, 12 s CPHF).

#### Correlated gradients (stage 2)

The gradients of CCSD, CCSD(T) and Full-CI are analytic (`gradient.cpp`, `correlated_gradient.cpp`,
`cc_gradient.cpp`, `ci.cpp`). 15.0: the gradients of MP2–MP5, CI and QCI are analytic as well, and on UHF and
ROHF references those of every method, also CCSDT and CCSDTQ (`so_derivatives.cpp`, `uhf_correlated.cpp`,
`open_shell_correlated.cpp`; the table at [15.0](#150)). 29.0: every method on every reference, closed-shell
CCSDT and CCSDTQ included ([string-based methods](#string-based-methods-version-290)).

- **Relaxed densities** (`correlated_gradient.cpp`): a method supplies its one- and
  two-particle response densities D and G in the RHF orbitals (E = Σ D h + Σ G (pq|rs) + V_nn,
  every Fock-matrix dependence written through h and (pq|rs)). ΨLab forms the orbital Lagrangian
  X_tp = 2 Σ h_tq D_qp + 4 Σ (tq|rs) G_pqrs, solves one Z-vector (CPHF) equation for the
  occupied–virtual orbital response, back-transforms G to the AO basis (stored once per
  8-fold-symmetric index class) and contracts everything with the derivative integrals of stage 1.
  The same relaxed density gives the relaxed dipole moment. The methods are invariant to
  occupied–occupied and virtual–virtual rotations, which the program checks (X_pq − X_qp below
  1e-11 in those blocks).
- **CCSD and CCSD(T)** (`cc_gradient.cpp`): closed-shell Λ equations (Stanton–Gauss
  intermediates in PySCF's formulation, DIIS), with the (vv|vv) ladder through the same
  AO-driven operator as the amplitude equations, so no (vv|vv) integrals are stored. The
  spin-traced densities are accumulated block by block into the packed two-particle density
  (the vvvv block slice by slice). CCSD(T): the Λ equations of the CCSD(T) Lagrangian get the (T)
  source terms, and the densities the (T) contributions, with triples denominators from the full
  Fock matrix (so the Lagrangian stays rotation-invariant); these terms are evaluated per ordered
  triple of occupied orbitals with v³ blocks (no o³v³ arrays).
- **Full-CI** (`ci.cpp`): the two-particle density from the CI vector through (N−1)-electron
  intermediates A_xy(K) = ⟨K| a_y,β a_x,α |Ψ⟩ (opposite spins) and (N−2)-electron ones (same spin),
  each one matrix product. Full-CI is invariant to all orbital rotations, so the Z-vector
  vanishes (checked).
- **Numerical gradients**: correlated methods, when near-linear dependencies were removed or the analytic
  gradient would not fit into the memory limit (until 28.0 also closed-shell CCSDT and CCSDTQ), use
  central differences of energies (step 0.005 bohr / rad) along internal coordinates: R for H₂
  and LiH (2 energies); for H₂O the symmetric stretch and the bend when the molecule is C₂ᵥ
  (4 energies, the antisymmetric derivative vanishes by symmetry), otherwise both O–H bonds and
  the angle (6 energies). The result says that it is numerical and why. The SCF of every displaced
  geometry starts from the orbitals of the reference geometry.

Verification (`backend/tests/test_correlated_gradients.cpp`; PySCF values from
`reference/pyscf_correlated_gradient_reference.py` →
`backend/tests/data/correlated_gradient_reference.json`):

- Against 4-point finite differences of the energy: CCSD and CCSD(T) for H₂O/aug-cc-pVDZ without
  symmetry within 1.7e-10 and 8.6e-11 Eₕ/bohr; LiH/aug-cc-pVDZ CCSD, CCSD(T) and Full-CI within
  6e-11; H₂/aug-cc-pVTZ Full-CI within 4e-10; in the *full* CI job also H₂O/aug-cc-pVTZ CCSD(T)
  within 2.7e-10 and LiH/aug-cc-pCVDZ Full-CI within 1e-10.
- Against PySCF 2.15 (`pyscf.grad.ccsd`, `pyscf.grad.ccsd_t`, CASCI with all orbitals active):
  energies within 5e-12 Eₕ, gradients within 7.5e-10 Eₕ/bohr (CCSD, CCSD(T) of H₂O and LiH; CCSD of
  H₂) and 4.9e-9 (Full-CI of LiH). For H₂/aug-cc-pVTZ, PySCF's CASCI gradient differs from PySCF's
  own CCSD gradient (exact for two electrons, energies equal to 1e-12) by 2.5e-7; ΨLab's Full-CI
  gradient agrees with the CCSD one within 3e-10.
- The densities reproduce the energies within 3e-12 Eₕ; the blocked (T) terms agree with the
  full-array formulation within 2e-18; numerical gradients agree with the analytic ones within
  1e-5 Eₕ/bohr; the numerical CCSDT gradient of H₂ equals the analytic Full-CI one within 8e-6, the analytic one
  (29.0) within 1e-7.

Timings with 4 threads: H₂O CCSD(T) gradient in aug-cc-pVDZ 1.5 s, aug-cc-pVTZ 24 s; LiH Full-CI
gradient in aug-cc-pVTZ 89 s.

### Analytic Hessians (version 10.0)

`correlated_hessian.cpp` (general part, Full-CI), `cc_hessian.cpp` (CCSD, CCSD(T)),
`gto_derivatives.cpp` (first-derivative two-electron integrals of all coordinates in packed form),
`ci.cpp` (CI vector responses), `cc_closed_shell.cpp` and `cc_gradient.cpp` (residuals of the
amplitude and Λ equations, Lagrangian densities, the bilinear form of the (T) expression). 15.0: MP2–MP5,
CI and QCI, and every method on UHF and ROHF references, have analytic Hessians too
(`so_derivatives.cpp`, `open_shell_correlated.cpp`, `scf_open_hessian.cpp`). 29.0: also MP6, all methods with
five- and six-fold excitations, and closed-shell CCSDT and CCSDTQ (`string_methods.cpp`).

- **Framework**: the Hessian is the derivative of the relaxed-density gradient,
  E^xy = Σ D h^(xy) + Σ G g^(xy) + Σ D^(y) h^(x) + Σ G^(y) g^(x) + V_nn^xy, with D, G the
  Lagrangian densities of the method in the RHF orbitals and h^(x), g^(x) the MO integrals
  differentiated together with the orbitals (C(x) = C U(x)). U^x solves the coupled-perturbed HF
  equations of all 3N coordinates (U_oo = U_vv = −S/2: the methods are invariant to those
  rotations). The second-order response U^xy enters only through the orbital Lagrangian of the
  gradient: its symmetric part follows from orthonormality, its occupied–virtual part from the
  Z-vector of the gradient (Handy–Schaefer interchange, no second-order CPHF). The explicit
  second-derivative integrals are contracted with the relaxed densities (one-particle, two-particle
  with its separable Z-vector term, energy-weighted). With the RHF densities this reproduces the
  analytic RHF Hessian to 6e-12 Eₕ/bohr² — a test of the orbital part alone.
- **Internal directions**: the responses of the method are solved only along the 3N − 6 (3N − 5)
  Cartesian directions orthogonal to the translations and rotations; the other columns of the
  Hessian follow exactly from the invariance (H u = 0 for a translation, the rotated gradient for a
  rotation), with the gradient ⟨D, H^(x)⟩ + V_nn^x from the same quantities.
- **Full-CI**: the CI vector responses (H − E) c^q = −(H^(q) − E^(q)) c by projected
  preconditioned conjugate gradients; the density responses are the bilinear densities
  [D(c + c^q) − D(c − c^q)] / 2 (exact, the densities are quadratic).
- **CCSD**: only the amplitude responses J t^q = −Ω(t; H^(q)) are solved: with the derivative of
  the Λ equations the multiplier responses drop out (2n + 2 rule),
  ⟨D^(q), H^(p)⟩ = L_t(H^(p))·t^q + L_t(H^(q))·t^p + t^p L_tt t^q. The Jacobian products are exact:
  the residual is a polynomial of degree 4 in the amplitudes, so the symmetric five-point formula
  has no truncation error; the iterations use a forward difference against the residual at t
  (12.0; one residual per product — 11.0: a central difference, two), corrected by exact
  residuals (defect correction), and the (vv|vv) ladder, linear in τ, is applied once per product. The pair
  terms t^p L_tt t^q are second derivatives of the scalar Lagrangian
  E_corr + 2 l₁·Ω₁ + (2 l₂ − l₂ᵀ)·Ω₂ (with the ladder part Z(λ)·τ).
- **CCSD(T)**: the (T) functional is homogeneous of degree one in the Hamiltonian but rational
  through the orbital-energy denominators, so the response term gains its curvature
  L_HH[H^(p), H^(q)]. It comes from the (T) Lagrangian density along H + a H^(q), evaluated in the
  semicanonical orbitals of the perturbed Fock matrix (the (T) functional is invariant to
  occupied–occupied and virtual–virtual rotations; degenerate orbitals need no special care), in
  one directional derivative together with the amplitude part. The (T) energy is a homogeneous
  quadratic function of the amplitudes: the (T) pair terms come from its bilinear form, all pairs
  in one pass over the triples.
- **Dipole derivatives**: the three components of a uniform field are further perturbations
  (CPHF with the dipole integrals, h~^F = r, no overlap or two-electron derivative); the mixed
  derivatives d²E/dq dF give dμ/dq (Full-CI from the existing CI responses, CC with three more
  amplitude responses), completed with the translations and rotations; the relaxed dipole moment
  comes with them.

Verification (`backend/tests/test_correlated_hessian.cpp`, against 4-point differences, step 0.005
bohr, of analytic gradients and their relaxed dipoles; aug-cc-pVDZ):

| | Hessian (Eₕ/bohr²) | dipole derivatives (e) |
|---|---|---|
| Full-CI: H₂, HeH⁺, H₃⁺ (C1), LiH | ≤ 1.4e-9 | ≤ 2.3e-10 |
| CCSD: LiH, H₂O, HOF (C1) | 1.2e-10, 9.3e-9, 1.6e-9 | 3.8e-10, 6.5e-8, – |
| CCSD(T): LiH, H₂O, HOF (C1), NH₃ (C₃ᵥ) | 1.2e-10, 1.1e-8, 1.5e-9, 4.8e-9 | 8.3e-10, 6.6e-8, –, – |

Without the (T) curvature term the CCSD(T) errors would be 6e-5 (LiH) and 2e-2 (H₂O). The
relaxed dipole moments agree with those of the analytic gradients within 2e-10 e bohr.

Timings of the frequency step (4 threads, including the energy and gradient at the geometry),
analytic vs the numerical route of earlier versions (2-point differences of analytic gradients
along the internal directions): Full-CI LiH/aug-cc-pVDZ 6.0 s vs 4.1 s (2 gradients);
H₂O/aug-cc-pVDZ CCSD 13 s vs 8 s, CCSD(T) 21 s vs 11 s (6 gradients). The analytic Hessian also
solves 3 field responses for the IR intensities. For molecules this small the differences are
cheaper but about 10⁴ times less accurate; the cost of the analytic route grows with 3N − 3
responses instead of 2(3N − 6) gradients.

### Geometry optimisation (version 5.0)

`internal_coordinates.cpp`, `optimizer.cpp`: minimisation in redundant internal coordinates
(Pulay & Fogarasi, J. Chem. Phys. 96, 2856 (1992); Peng, Ayala, Schlegel & Frisch, J. Comput.
Chem. 17, 49 (1996)).

- **Coordinates**: bonds between atoms closer than 1.3 × the sum of their covalent radii (separate
  fragments are joined through their closest atoms), bends at every atom with two bonds, and two
  linear-bend components in perpendicular planes when an angle exceeds 175° (back to a bend below
  170°). Wilson B matrix (analytic for stretches and bends), G = BBᵀ with its generalised inverse,
  internal gradient g_q = G⁻ B g_x, projector P = G G⁻.
- **Step**: rational-function optimisation (lowest eigenvector of the augmented Hessian of the
  projected gradient and Hessian P H P + 1000 (1 − P)), scaled to the trust radius (0.3 at the
  start, adapted between 0.001 and 0.5 from the ratio of the actual to the predicted energy
  change); iterative back-transformation x ← x + Bᵀ G⁻ (q_target − q(x)) to 1e-10 bohr.
- **Hessian**: initial Hessian analytic (the RHF Hessian of stage 1 in internal coordinates,
  including the gradient term Σ g_q ∂²q/∂x², when the method is RHF and the basis has at most 100
  functions; 10.0: also the analytic CCSD, CCSD(T) and Full-CI Hessians, without dipole
  derivatives, where they fit into the memory limit), otherwise Lindh's model Hessian (Chem. Phys. Lett. 241, 423 (1995)); Schlegel's is
  available. Negative eigenvalues of an analytic initial Hessian are replaced by their magnitude;
  if the start is a saddle point with no gradient along the negative-curvature direction (e.g. H₂O
  at exactly 180°), the first step follows that direction. BFGS updates (skipped, and reported,
  when the curvature condition fails). 15.0: the Hessian can be computed at every step or at every N-th
  step (`opt_hessian = calcall`, `recalcfc=N`), and `opt_algorithm = gediis` chooses the hybrid GEDIIS/RFO step.
- **Convergence** (as in Gaussian): maximum and RMS internal force (normal 4.5e-4 and 3.0e-4
  Eₕ/bohr, tight 1.5e-5 and 1.0e-5) and maximum and RMS displacement of the next step (normal
  1.8e-3 and 1.2e-3 bohr, tight 6.0e-5 and 4.0e-5), plus the energy change since the previous
  step (normal 1e-6, tight 1e-8 Eₕ); converged when all are met, or when both forces are 100 times
  below their thresholds. Each step reports which criteria are met. Default at most 50 steps; an
  optimisation that does not converge stops with a message, and no frequency or single-point step
  follows (jobs 4 and 5).
- **Symmetry**: H₂O is optimised in all three internal coordinates without constraints; the report
  says whether the C₂ᵥ start stays C₂ᵥ (|R(O–H1) − R(O–H2)|, 1e-14 bohr in practice). A change of the
  number of removed near-linear dependencies along the path is reported (the energy surface is
  then not continuous).

Verification (`backend/tests/test_optimizer.cpp`; references from
`reference/pyscf_optimization_reference.py` → `backend/tests/data/optimization_reference.json`):

- Tight optimisations from the default geometries against PySCF analytic gradients minimised by
  geomeTRIC (an independent optimiser): H₂O RHF/aug-cc-pVDZ and aug-cc-pVTZ, CCSD/aug-cc-pVDZ,
  CCSD(T)/aug-cc-pVDZ; LiH RHF, CCSD(T) and Full-CI/aug-cc-pVDZ; H₂ Full-CI/aug-cc-pVTZ. Bond
  lengths agree within 8e-6 Å, angles within 6e-4°, energies within 1e-10 Eₕ. (PySCF's own
  gradient scanner for CCSD(T) passes the CCSD Λ multipliers to the (T) gradient and returns the
  CCSD energy; the reference script uses a scanner with the CCSD(T) Λ equations instead — with
  PySCF's scanner the H₂O CCSD(T) optimum is 1.9e-3 Å and 0.12° off and 6.7e-6 Eₕ higher.)
- Difficult starts reach the same RHF minimum: an asymmetric start (1.05 Å, 0.90 Å, 120°) ends
  C₂ᵥ; 179°; exactly 180° (a saddle point, left along the bend, C₂ᵥ kept); 0.8 Å and 70°.
- Wilson B matrices (also linear bends) against finite differences to 1e-10; back-transformation
  residual below 1e-15; a CCSDT optimisation of H₂ with numerical gradients (29.0: forced by a small
  memory limit) reaches the analytic Full-CI optimum within 7e-6 Å; the step limit stops with a message.

### Harmonic frequencies and thermochemistry (version 5.0)

`hessian.cpp`, `frequencies.cpp`, `constants.cpp`.

- **Hessian**: RHF analytic (stage 1: second-derivative integrals and CPHF, with analytic dipole
  derivatives). 10.0: CCSD, CCSD(T) and Full-CI analytic as well (see
  [Analytic Hessians](#analytic-hessians-version-100)); with `hessian = numerical`, as in
  versions 5–9, central differences of analytic gradients along internal
  coordinates (step 0.005 bohr / rad); for C₂ᵥ H₂O the symmetry-adapted S1 (A1, symmetric stretch),
  S2 (A1, bend) and S3 (B2, antisymmetric stretch), 6 gradients; for H₂ and LiH the bond, 2
  gradients. The Cartesian Hessian is Bᵀ H_q B + Σ g_q ∂²q/∂x², exact also away from a stationary
  point. The displaced geometries are superimposed on the reference (mass-weighted, Horn's
  quaternion method, i.e. the Eckart frame), so the relaxed dipole moments of the gradients give
  the dipole derivatives. Where only energies fit into memory (until 28.0 closed-shell CCSDT and CCSDTQ
  always): second differences of energies along the same
  coordinates (mixed A1 × B2 terms vanish by symmetry; C₂ᵥ H₂O 9 energies, diatomics 2), dipole
  moments by finite fields μ = −dE/dF at the displaced geometries (10 and 4 more energies). 29.0: for all other
  molecules (custom ones of three or more atoms, four atoms, linear H₂O) second differences along the
  m = 3N − 6 (linear 3N − 5) Cartesian directions orthogonal to the translations and rotations: m² + m + 1
  energies, and 6m + 6 with an electric field for the IR intensities (NH₃ 43 + 42), converged to 1e-12 E_h. With
  removed near-linear dependencies, RHF also differentiates its analytic gradients numerically.
  The output and the app say which was used. The SCF accepts a uniform electric field for this
  (and for the tests of the relaxed dipoles).
- **Normal modes**: masses of the most abundant isotopes (AME 2020: ¹H 1.007825031898 u,
  ⁷Li 7.016003434 u, ¹⁶O 15.994914619257 u); mass-weighted Hessian in the orthonormal complement of
  the translations and of the rotations about the principal axes through the centre of mass
  (Eckart conditions; 5 for linear molecules); harmonic wavenumbers (negative = imaginary),
  normalised Cartesian displacements, reduced masses, force constants (mdyn/Å), IR intensities
  (km/mol) from dμ/dQ, symmetry species for C₂ᵥ H₂O (A1, B2) and diatomics (7.0, 9.0: for the point groups
  named under [Custom molecules](#custom-molecules-version-90)); the residual
  curvature of the translations and rotations is printed as a check.
- **Thermochemistry** (CODATA 2018): ideal-gas translation at the chosen pressure (Sackur–Tetrode),
  rigid rotor (linear for H₂ and LiH, nonlinear for H₂O; σ(H₂) = 2, σ(LiH) = 1, σ(H₂O) = 2), harmonic
  oscillators with the zero-point energy, electronic partition function q_el = 2S + 1, the spin degeneracy of the
  electronic ground state (27.0: q_el = 1); spatial degeneracy (e.g. the ²Π ground state of OH), spin–orbit
  splitting and excited electronic states are neglected. Reported: zero-point
  energy; thermal corrections and totals of U, H = U + pV (pV = RT per mole of ideal gas), S (total and its electronic,
  translational, rotational and vibrational parts), A = U − TS, G = H − TS; C_V; moments of
  inertia, rotational constants (GHz, cm⁻¹), rotational and vibrational temperatures; in hartree,
  kcal/mol, kJ/mol and cal/(mol K) (also J/(mol K)). Imaginary frequencies and those below 10 cm⁻¹
  are left out of the vibrational sums, with a warning.

Verification (`backend/tests/test_frequencies.cpp`; `reference/pyscf_frequency_reference.py` →
`backend/tests/data/frequency_reference.json`):

- RHF wavenumbers, reduced masses and force constants against PySCF's analytic Hessian and
  harmonic analysis (given the same AME 2020 masses; by default PySCF uses standard atomic
  weights such as 1.008 for H, which shifts the wavenumbers of H₂O by 0.4 cm⁻¹) at the
  PySCF/geomeTRIC geometries of H₂O (aug-cc-pVDZ, aug-cc-pVTZ), LiH and H₂: within 2e-3 cm⁻¹,
  1e-6 u and 1e-5 mdyn/Å.
- Thermochemistry against a hand evaluation of the formulas with CODATA 2018 (in the reference
  script, independent of both programs): ZPE, U, H, G, A within 1e-9 Eₕ, entropies and C_V within
  5e-5 J/(mol K); against PySCF's `thermo` (older CODATA constants) within 3e-6 Eₕ and
  5e-3 J/(mol K).
- Numerical Hessians: finite differences of analytic RHF gradients reproduce the analytic
  wavenumbers within 0.05 cm⁻¹ and the IR intensities within 6e-4 km/mol; for CCSD(T) (H₂O) and
  Full-CI (LiH) the gradient-based and the energy-based Hessians agree within 0.03 cm⁻¹, and the IR
  intensities from relaxed dipoles and from finite-field dipoles within 0.007 km/mol; relaxed
  dipole moments equal −dE/dF within 1e-9 e·bohr.
- At linear H₂O the degenerate bend is imaginary (twice) and left out of the thermochemistry with
  two warnings.

### Job types and the output file (version 5.0)

`jobs.cpp`, `output.cpp`. Nine job types for every molecule (5.0: jobs 1–5 for H₂, LiH and H₂O; 7.0: jobs
6–9, described in [the next section](#relaxed-scans-transition-states-h2o2-and-nh3-version-70)). HeH⁺ as the
Szabo–Ostlund calculation has the energy job only, and so has a single atom:

| Job | What runs | Geometry of each step |
|---|---|---|
| 1 `energy` | single-point energy, as in 4.0 | input |
| 2 `opt` | geometry optimisation | input → optimised |
| 3 `freq` | Hessian, normal modes, IR intensities, thermochemistry; a warning if the input geometry is not stationary (largest gradient component above 4.5e-4 Eₕ/bohr) | input |
| 4 `opt+freq` | optimisation, then frequencies | frequencies at the optimised geometry |
| 5 `opt+freq+sp` | optimisation and frequencies with `method`/`basis`, then a single-point energy with `sp_method`/`sp_basis`; final U, H, G, A = single-point energy + thermal corrections of step 2 | optimised |
| 6 `scan` | relaxed potential-energy scan (a diatomic: single points) | the scanned coordinate frozen, the others optimised |
| 7 `ts` | transition-state optimisation (three or more atoms) | input → transition state |
| 8 `ts+freq` | then frequencies; exactly one must be imaginary | frequencies at the transition state |
| 9 `ts+freq+sp` | then a single-point energy as in job 5 | transition state |

If the optimisation of job 4, 5, 8 or 9 does not converge within `max_steps`, the job stops after it
with an error termination that says why ("the frequency and single-point steps were not run:
they need a stationary point"). Every method can be used where its energy is possible. Gradients and
Hessians are analytic for every method and reference (since 10.0 and 15.0 for most correlated methods; 29.0: all
of them), and numerical where the analytic calculation does not fit into the memory limit. The
estimate lists each step with how it is computed, the number of energies, gradients or steps,
the time and the memory; jobs that would take more than three days are refused. A job whose single point is
impossible is refused before anything runs. (Until 28.0 CCSDTQ optimisations and frequencies of H₂O, and CCSDT
and CCSDTQ frequencies of molecules other than diatomics and H₂O, were refused as well.)

The **output file** is written while the job runs and is identical in the app's *Output* view, in
*File ▸ Export Results as Text* and in `psilab`'s output file. In order:

1. header: program and version, start time, job type, threads; the input (keys as understood, for
   `psilab` also the input file as given);
2. molecule: electrons, charge, Cartesian coordinates in Å and bohr, bond lengths and angle,
   nuclear repulsion; basis set per element (primitives → contraction, functions), number of
   functions and shells, storage of the two-electron integrals;
3. estimates: size of Full-CI or coupled cluster, each step of the job, total time, warnings or the
   refusal;
4. every energy calculation as it happens: SCF iterations (energy, change, orbital gradient,
   DIIS); CC iterations (energy, correlation energy, change, largest amplitude change) or Davidson
   iterations; Lambda iterations; CPHF / Z-vector iterations;
5. at the energy job's geometry or the optimised geometry: energy components (kinetic, nuclear
   attraction, electron repulsion, virial ratio), all orbital energies with HOMO, LUMO and gap,
   Mulliken and Löwdin charges, dipole moment (SCF density; relaxed density for correlated
   gradients), the coupled-cluster or Full-CI report (T1 diagnostic, leading amplitudes or
   determinants, natural occupations);
6. optimisation, every step: the Cartesian geometry it uses, the energy and its change, the
   Cartesian gradient and how it was computed, the table of internal coordinates (name,
   definition, value in bohr/rad and Å/deg, force, step), the Hessian (initial or update), the
   RFO step (λ, length, trust radius, predicted change, ratio of actual to predicted change), and
   the convergence table (item, value, threshold, converged?); then "Stationary point found", a
   step summary, the optimised geometry and parameters (start in parentheses) and whether H₂O kept
   C₂ᵥ;
7. frequencies: the geometry used, how the Hessian and the dipole derivatives were obtained (and
   each displaced calculation of a numerical Hessian), isotopes and masses, the residual curvature
   of translations and rotations, the table of modes (symmetry, wavenumber, reduced mass, force
   constant, IR intensity) and the normalised Cartesian displacements;
8. thermochemistry: T, p, mass, symmetry number, moments of inertia, rotational constants and
   temperatures, vibrational temperatures; ZPE and the thermal corrections to U, H, A, G in Eₕ,
   kcal/mol and kJ/mol; E + ZPE, U, H, A, G; E, C_V and S of the electronic, translational,
   rotational and vibrational parts in kcal/mol, cal/(mol K) and J/(mol K), with partition
   functions;
9. single point of job 5 with its own SCF and correlated iterations;
10. summary (final geometry, final energy and its label, convergence, wavenumbers, thermochemistry);
11. (13.0) the **basis set in full** — for every atom (atoms with the same functions as an earlier
    one of their element are named once) each shell with the numbers of its spherical functions,
    the exponents (bohr⁻²) and the contraction coefficients of normalised primitives (every
    contracted function normalised) — and the **molecular orbitals of the Orbitals tab**: the RHF
    canonical orbitals (all occupied ones and ten virtual ones; 28.0: for open shells the UHF alpha and beta
    or the ROHF orbitals) and, after Full-CI, its natural orbitals, five per block with number, HOMO/LUMO label, energy and occupation, and the AO
    coefficient of every basis function (labelled by atom, shell and m, real solid harmonics
    m = −l … l; 14.0: Cartesian functions by their component, e.g. `O1 3dxy`);
12. (13.0) the **archive**: the complete results — everything the app shows — as JSON (the result of
    the C API without its "output", plus "archive": format, program, time), ASCII with non-ASCII
    characters escaped, 100 columns per line between the lines `@@PSILAB-ARCHIVE-BEGIN 1` and
    `@@PSILAB-ARCHIVE-END`; joined without the line breaks it equals the JSON (tested). The app reads
    it with *File ▸ Open Output File…*; it is written for every job that was not cancelled (also
    for a refusal or an error, with what exists), not for the points of the app's potential curve,
    whose output is not kept;
13. "Normal termination" with the total time, or "Error termination" with the reason
    (refusal, non-converged optimisation, failed SCF) or "Calculation cancelled".

`psilab`'s output files of HeH⁺ in STO-nG (and the app's text export of them) end with the archive
too. [`examples/outputs/h2o-ccsd-opt-freq.out`](examples/outputs/h2o-ccsd-opt-freq.out) is an
example (H₂O CCSD/aug-cc-pVDZ optimisation + frequencies, `psilab` 29.0, from
[`h2o-ccsd-opt-freq.inp`](examples/outputs/h2o-ccsd-opt-freq.inp)).

Warnings (non-stationary geometry, removed near-linear dependencies, imaginary frequencies left out
of the thermochemistry, rises of the energy during the optimisation) appear where they occur and
again in the summary.

Verification (`backend/tests/test_jobs.cpp`, `backend/tests/test_psilab.cpp`):

- every job type with RHF for H₂ (aug-cc-pVTZ), LiH and H₂O (aug-cc-pVDZ), tight convergence,
  through the C API: optimised bond lengths and angle against PySCF + geomeTRIC within
  2e-5 Å and 2e-3°, energies within 1e-9 Eₕ; frequencies against PySCF's analytic Hessian at the
  same geometry within 0.01 cm⁻¹, at ΨLab's own optimised geometry within 0.05 cm⁻¹; ZPE, S and G
  against PySCF's `thermo`;
- job 5 (H₂O, RHF/aug-cc-pVDZ geometry and frequencies, CCSD(T)/aug-cc-pVTZ single point): the
  single point equals an energy job at the optimised geometry (both converge the amplitudes to 1e-9;
  until B10 the energy job to 1e-8, 8e-10 Eₕ apart), and E + ZPE,
  U, H, G, A equal the single-point energy plus the thermal corrections (1e-10 Eₕ);
- correlated methods (aug-cc-pVDZ): `opt+freq` with CCSD, CCSD(T), CCSDT, CCSDTQ and Full-CI for
  H₂, where CCSD = CCSDT = CCSDTQ = Full-CI exactly (two electrons): R_e, the wavenumber and the
  energy agree (analytic CCSD and, 29.0, CCSDT and CCSDTQ against analytic Full-CI within 1e-6 Å and 0.05 cm⁻¹;
  CCSDT and CCSDTQ with too little memory for analytic derivatives within 5e-5 Å and 0.5 cm⁻¹); LiH `opt+freq` with CCSD, CCSD(T) and Full-CI (in the
  *full* CI job also CCSDT and CCSDTQ, with CCSDTQ = Full-CI for four electrons); LiH CCSD(T) and Full-CI and H₂O
  CCSD and CCSD(T) geometries against PySCF + geomeTRIC;
- refusals (CCSDTQ of H₂O above the memory limit, Full-CI of H₂O, an impossible single
  point in job 5), the counts of the numerical Hessians in the estimates (H₂O CCSDTQ: 9 energies +
  10 finite-field energies; CCSD(T): 6 gradients; diatomics: 2);
- the streamed output: read with `psilab_job_output` while the job runs, it is identical to the
  final `output`; progress text; cancellation during an optimisation step (the run returns
  "calculation cancelled" and the output says so);
- `psilab`: all new keys and their errors, the streamed text equals the output file.

### Relaxed scans, transition states, H2O2 and NH3 (version 7.0)

**Relaxed scans** (job `scan`) follow Gaussian's `Opt=ModRedundant`: the line
`N1 N2 [N3 [N4]] S nsteps stepsize` (two atoms a bond, three an angle, four a dihedral angle; the
letters B, A, D may precede them) gives nsteps + 1 points, the first at the input value or at
`scan_start`. At each point the coordinate is frozen and the others are optimised, starting from
the previous point's geometry, orbitals and BFGS-updated Hessian. Frozen coordinates use the
projector P̃ = P − PC(CᵀPC)⁻¹CᵀP (Peng, Ayala, Schlegel and Frisch, *J. Comput. Chem.* 17, 49
(1996)) for the RFO step and the convergence test, and a correction PC(CᵀPC)⁻¹(target − q) drives the
coordinate to its value; an angle frozen at 180° is imposed through its two linear-bend
components. The redundant internal coordinates now include torsions (IUPAC sign, Blondel–Karplus
B rows, differences reduced to (−π, π]) and improper torsions at atoms with three bonds (the
umbrella of NH₃). The summary table gives E, ΔE in kcal/mol and kJ/mol, the steps per point and the
other parameters along the scan, and minima and maxima from parabolas through three points.
Diatomics have nothing else to relax: their scan is a series of single points.

**Transition states** (jobs `ts`, `ts+freq`, `ts+freq+sp`) follow Gaussian's `Opt=TS`: the Hessian
is computed at the first point (CalcFC), at every point (CalcAll) or (15.0) at every N-th point
(RecalcFC=N) — analytic for RHF, since 10.0 for CCSD, CCSD(T) and Full-CI and since 15.0 for the methods of
the spin-orbital engine — and transformed to internal
coordinates as H_q = G⁻B(H_x − K)BᵀG⁻; between computed Hessians Bofill updates (Murtagh–Sargent and
Powell mixed with φ = (ξ·s)²/((ξ·ξ)(s·s))). The partitioned RFO step (Baker, *J. Comput. Chem.* 7,
385 (1986)) maximises along the followed mode (the lowest at the first step, then the one with the
largest overlap with the previous) and minimises along all others; the trust radius stays at 0.30
bohr/rad. The eigenvalue test stops the search unless the Hessian has exactly one negative
eigenvalue (`eigen_test = no`: Gaussian's NoEigenTest). `ts+freq` ends with an error unless the
frequencies give exactly one imaginary mode; `ts+freq+sp` adds a single point at the transition
state, and its U, H, G and A are that energy plus the thermal corrections.

**H₂O₂ and NH₃**: H₂O₂ (O1, O2, H3 on O1, H4 on O2; C₂ axis along z) from R(O–O), R(O–H), the
O–O–H angle and the H–O–O–H dihedral angle (defaults 1.4556 Å, 0.9670 Å, 102.32°, 113.70°); NH₃
(N1, H2–H4; C₃ᵥ) from R(N–H) and the H–N–H angle (1.012 Å, 106.7°; 120° gives the planar D₃ₕ
molecule). Nitrogen is in every basis file (BSE 0.12, the same data as the other elements).
Point groups C₁, Cₛ, Cᵢ, C₂, C₂ᵥ, C₂ₕ, C₃, C₃ᵥ and D₃ₕ (9.0: every other group too, see
[Custom molecules](#custom-molecules-version-90)) are found from the symmetry operations (to
2·10⁻³ bohr, tightened if needed), the species of the normal modes from the characters, and the
symmetry number of the rotational partition function is the number of proper rotations.

**HeH⁺** with a correlation-consistent basis set (14.0: any set that defines He) runs the general calculation: every method and
job type except the TS search, which is refused for all diatomics. He has no core-valence sets;
aug-cc-pCVXZ falls back to aug-cc-pVXZ with a note.

Verification (all against independent PySCF/geomeTRIC calculations, in CI):

| Check | Result |
|---|---|
| H₂O RHF scans, R(O–H) frozen at 0.85 and 1.20 Å; angle 90° … 180° | ≤ 2.1·10⁻¹⁰ Eₕ, ≤ 9.4·10⁻⁷ Å, ≤ 5·10⁻⁵° |
| H₂O CCSD(T) scan point, R(O–H) frozen at 1.10 Å | 9.6·10⁻¹¹ Eₕ, 9.3·10⁻⁷ Å |
| H₂O₂ torsion scan 0–180° (RHF), NH₃ umbrella to the planar molecule | ≤ 10⁻⁹ Eₕ |
| RHF energies and gradients of H₂O₂ and NH₃ (aug-cc-pVDZ, aug-cc-pVTZ, aug-cc-pCVDZ) | ≤ 2·10⁻¹² Eₕ, ≤ 8·10⁻¹¹ Eₕ/bohr |
| Tight optimisations of H₂O₂ and NH₃ (RHF, CCSD(T)) vs geomeTRIC | ≤ 5·10⁻⁷ Å, 7·10⁻⁴°, 10⁻¹¹ Eₕ |
| Transition states vs geomeTRIC `transition=True`: trans and cis H₂O₂, planar NH₃ (RHF), NH₃ CCSD(T) | ≤ 3·10⁻¹⁰ Eₕ, ≤ 2·10⁻⁵ Å |
| Imaginary frequencies vs PySCF's analytic Hessian: 312.41i (Aᵤ, C₂ₕ), 626.74i (A₂, C₂ᵥ), 871.98i cm⁻¹ (A₂″, D₃ₕ) | ≤ 0.13 cm⁻¹ |

The CCSD(T)/aug-cc-pVDZ inversion barrier of NH₃ (planar transition state minus pyramidal minimum)
is 5.77 kcal/mol. The scripts are `reference/pyscf_scan_reference.py`,
`pyscf_molecules_reference.py` and `pyscf_ts_reference.py`; the test programs `psilab_scan_tests`,
`psilab_molecule_tests` and `psilab_ts_tests`.

### Molecular orbitals (version 8.0)

**Molecular orbitals**: the result contains the basis and the canonical RHF orbitals (all occupied
ones and up to ten virtual ones; 28.0: for open shells the UHF alpha and beta or the ROHF orbitals) and, after Full-CI, the natural orbitals (eigenvectors of the
Full-CI one-particle density, in AO coefficients C_RHF·U). The backend evaluates an orbital on a grid —
spherical shells as Σ_m M(m, c) x^a y^b z^c Σ_p c_p e^(−α_p r²), the same solid harmonics as the
integrals (14.0: Cartesian shells as N_abc x^a y^b z^c Σ_p c_p e^(−α_p r²)) — and extracts the isosurfaces ψ = ±c by marching tetrahedra (six tetrahedra around the
main diagonal of each cube, so neighbouring cubes split their faces alike; shared vertices). A
coarse grid (0.5 bohr) finds the region |ψ| ≥ c/2, a grid of at most 400 000 points covers it with a
margin of 1 bohr, and every vertex is then moved onto the exact isovalue by Newton steps along its
normal, with the normal recomputed from the gradient of the orbital.

The app (*Methods ▸ Orbitals*) shows the orbitals of the result as an energy-level diagram and a
table, and the chosen one as isosurfaces (SceneKit, the molecule as balls and sticks; seen from 30°
above the plane of the two longest principal axes, the third axis up) or as a contour plot at
±c·2ᵏ in the molecular plane or a plane of two principal axes (non-planar molecules start in a plane
that contains their unique axis; for NH₃ the σᵥ plane through N1 and H2).

Verification (against PySCF, in CI; `reference/pyscf_orbitals_reference.py`, `psilab_orbital_tests`).
The comparisons do not depend on how a program orders or signs its harmonics, or on the phases of
the orbitals:

| Check | Result |
|---|---|
| Basis functions l = 0 … 5 (O, Li, He, H aug-cc-pV5Z; N aug-cc-pCV5Z): Σ_m φ_lm(r) φ_lm(r′) | ≤ 1.1·10⁻¹⁵ (relative) |
| RHF orbitals of H₂O, NH₃, H₂O₂ at 24 points (up to the sign; NH₃ e pairs by Σψ²); density | ≤ 1.6·10⁻⁷; ≤ 6·10⁻¹⁰ (relative) |
| Full-CI natural orbitals of LiH: occupations; density Σ n_k χ_k²; Cᵀ S C = 1 | 1.6·10⁻⁸; 7.5·10⁻⁹; 4·10⁻¹⁴ |
| Isosurfaces: |ψ| at the vertices of the H₂O HOMO after the Newton steps; a Gaussian sphere closed, oriented, volume | 1.5·10⁻⁷ (relative); 0.15 % |

### List of algorithms (version 29.0)

Every numerical algorithm of the backend. The files are in `backend/src/` (`ci_davidson.h` in `backend/include/psilab/`, `tools/` in `backend/`). The last column says what the code is, compared with the source:

- **original**: the published algorithm, without a change that matters; **variant**: it differs as described;
- **standard**: a textbook method without one particular source; **own**: developed for ΨLab.

A tick (✓) marks a paper that was read for this version. All other sources are those that the code names; they were not read again for this list. The keys belong to
the BibTeX entries [below the tables](#sources-of-the-algorithms) or in the sections [SCF algorithms](#scf-algorithms-diis-ediis-and-qc-version-290) and
[Full-CI in configuration state functions](#full-ci-in-configuration-state-functions-version-290). "DOPI program" is `cpp_DOPI_expval_array.cpp` in `reference/nuclear_motion/`,
the program of the MSc thesis cited at [20.0](#200).

#### Integrals

| Purpose | Algorithm | File | Source | Original or variant |
|---|---|---|---|---|
| Overlap, kinetic energy | Obara–Saika recurrence | `gto_integrals` | Obara_1986 | variant: recurrence for the overlap only; the kinetic energy is a combination of overlaps |
| Dipole moment | overlaps with l + 1 | `gto_integrals` | – | standard |
| Nuclear attraction | Obara–Saika vertical and Head-Gordon–Pople horizontal recurrence | `gto_integrals` | Obara_1986, HeadGordon_1988 | original |
| Electron repulsion | the same: [e0\|f0] for every primitive quartet, contraction, horizontal recurrence | `gto_integrals` | HeadGordon_1988 | original; the recurrence takes the direction with the smallest exponent; primitive pairs below 10⁻¹⁷ are left out; l ≤ 6 (second derivatives 8) |
| Boys function F_m(T) | table with 7 Taylor terms and downward recursion; for T ≥ 45 the asymptotic form | `gto_integrals` | – | standard |
| Cartesian to spherical functions | closed formula of the real solid harmonics | `gto_integrals`, `ecp` | Helgaker_2000, Eqs. 6.4.47–50 | original |
| Skipping small integrals | Schwarz screening | `rhf`, `gto_derivatives` | – | standard; stored integrals 10⁻¹⁴, direct 10⁻¹³ with the density, derivatives 10⁻¹⁵; none in the transformation to molecular orbitals |
| First and second derivatives | shells with l ± 1 (l ± 2); the last centre from translational invariance | `gto_derivatives` | – | standard |
| ECP, local part | Obara–Saika recurrence for three centres | `ecp` | Obara_1986 | original |
| ECP, semi-local part, angles | expansion in spherical harmonics and Bessel functions | `ecp` | McMurchie_1981 | original |
| ECP, semi-local part, radius | Gauss–Legendre quadrature | `ecp` | FloresMoreno_2006 | variant: always 64 points around the peak, no adaptive grid |
| Bessel functions for the ECP | series, Miller's downward or upward recurrence, by the size of x | `ecp` | – | standard |
| Integrals in molecular orbitals | direct transformation in two halves | `mo_integrals` | – | standard; the half-transformed integrals stay in memory |
| Integrals of the Szabo–Ostlund HeH⁺ | closed formulas for s functions | `integrals` | Szabo_1996, Appendix B | original, with the constants of the book's program |
| erf(x) of the same program | rational approximation 7.1.26 | `integrals` | Abramowitz_1964 | original; `exact_erf` takes the exact function |

#### Hartree–Fock

| Purpose | Algorithm | File | Source | Original or variant |
|---|---|---|---|---|
| HeH⁺ of Szabo and Ostlund | Roothaan iterations without acceleration | `scf` | Szabo_1996, Appendix B | original |
| Orthonormal basis | canonical orthogonalisation | `rhf`, `scf_open` | – | standard; overlap eigenvalues below 10⁻⁷ are removed |
| Start density | superposition of atomic densities | `rhf` | – | own: a small SCF of every atom in the basis set of the molecule |
| Start from the last geometry | Löwdin orthonormalisation of the occupied orbitals | `rhf`, `scf_open`, `scf_qc` | – | standard |
| Fock matrix | unique integrals (8-fold symmetry), stored or direct | `rhf` | – | standard; direct RHF adds the change of the density, with a full build after 8 iterations |
| UHF | Pople–Nesbet equations | `scf_open` | Pople_1954 | original |
| ROHF | one effective Fock matrix (Roothaan) | `scf_open` | PySCF, `get_roothaan_fock` | original; blocks: F_β closed–open, F_α open–empty, the mean for all others |
| Convergence close to the solution | DIIS, commutator form | `rhf`, `scf_open` | Pulay_1982, Garza_2012 ✓ | original; 8 matrices; UHF: one set of coefficients; the form of Pulay_1980 is not used |
| Convergence far from the solution | EDIIS | `scf_convergence` | Kudin_2002 ✓ | original; exact minimum over all subsets; ROHF is an own extension |
| Change from EDIIS to DIIS | weights by the size of the error | `scf_convergence` | Garza_2012 ✓, p. 054110-3 | variant: *e* is taken in the symmetric (Löwdin) basis; for RHF and ROHF it is twice the value of the paper |
| First iterations of open shells | level shift 0.3 E_h until the gradient is below 10⁻² | `scf_open` | – | standard; not in UHF with EDIIS |
| Detecting a stall | 15 iterations without lower energy or gradient, at most 32 iterations | `scf_convergence` | the 32: Gaussian, SCF=XQC | own |
| Difficult cases | quadratically convergent SCF (QC) | `scf_qc` | Gaussian, SCF=QC; Bacskay_1981 | variant: details of the steps are own; also for ROHF |
| QC, far from convergence | line search with a cubic polynomial | `scf_qc` | – | own; direction: gradient divided by orbital-energy differences |
| QC, close to convergence | Newton–Raphson, preconditioned conjugate gradients, limited rotation | `scf_qc` | – | own; negative curvature: step to the limit; flat, curved valleys: up to three more Newton steps before the energy is judged; the last step is reused as the first direction where the Hessian is almost singular |
| QC, order of the orbitals | exchange of an occupied and an empty orbital if this lowers the energy | `scf_qc` | Bach_1994 (theorem for UHF) | own |
| Rotation C exp(κ) | exponential of an antisymmetric matrix from the eigenvectors of κᵀκ | `orbital_hessian` | – | standard |

#### Orbital response and derivatives of Hartree–Fock

| Purpose | Algorithm | File | Source | Original or variant |
|---|---|---|---|---|
| Orbital Hessian times vectors | Fock builds with trial densities | `orbital_hessian` | ROHF: PySCF, `newton_ah` | original; valid away from convergence, too |
| Stability analysis | lowest eigenvalue of the orbital Hessian | `scf_stability` | Seeger_1977, Bauernschmitt_1996 | original; in addition ROHF → UHF; the search for a lower solution (both directions, 4 steps) is own |
| Its lowest eigenvalue | Davidson method | `scf_stability` | – | standard; start vectors with small random parts, so that no symmetry is missed |
| Gradient of RHF, UHF, ROHF | derivative integrals with density and energy-weighted density | `rhf_derivatives`, `scf_open_derivatives` | – | standard; an extra term if basis functions were removed |
| RHF Hessian, dipole derivatives | coupled-perturbed Hartree–Fock (CPHF) | `rhf_derivatives` | Pople_1979 | original |
| UHF and ROHF Hessian | coupled-perturbed equations with general occupation numbers | `scf_open_hessian` | – | own derivation, written in the file |
| Response equations | Krylov subspace, preconditioned with orbital-energy differences | `rhf_derivatives`, `scf_open_hessian` | – | standard; residual 10⁻⁹ |
| Numerical gradient | central differences of energies, step 0.005 bohr or rad | `gradient` | – | standard; only where no analytic gradient is possible |
| Displaced geometry in another SCF solution | smallest singular value of the overlap of the occupied orbitals (limit 0.98); the SCF is repeated with DIIS alone | `gradient` | – | own |

#### Correlated methods

| Purpose | Algorithm | File | Source | Original or variant |
|---|---|---|---|---|
| MP2 energy | (ia\|jb) in batches of occupied orbitals, direct, not iterative | `mp2_energy` | – | standard; semicanonical orbitals for UHF and ROHF |
| Equations up to quadruples | enumeration of diagrams; the signs from a fit to brute-force values in a determinant space | `tools/cc_diagrams.py`, `tools/so_equations.py` | – | own |
| MP3, MP4, CI, QCI, open-shell CC, (T) | spin-orbital tensors in spin blocks, contracted with matrix products | `so_engine`, `so_methods` | – | own |
| Λ equations, densities, responses | automatic differentiation of the contractions (forward and reverse) | `so_engine`, `string_methods` | – | standard; exact, no step size |
| Solving the amplitude equations | Jacobi steps with orbital-energy denominators and DIIS | `so_methods`, `string_methods`, `cc_closed_shell`, `cc_general`, `cc_gradient`, `cc_hessian` | Pulay_1980, Pulay_1982 | variant: the error vector is the Jacobi step |
| CISD … CISDTQ56 | amplitude equations in intermediate normalisation | `so_methods`, `string_methods` | – | variant: no Davidson diagonalisation |
| QCISD … QCISDTQ | linear terms and one quadratic term (T₂ T_m)_C per level | `so_methods`, `string_methods` | Pople_1987, Cremer_1994, Cremer_1994b, He_2000 | original |
| QCISDTQ5, QCISDTQ56 | the same rule with (T₂ T₅)_C and (T₂ T₆)_C | `string_methods` | He_2000 | original (Eqs. 4–7 for every n) |
| MP3 … MP6 | order-by-order expansion of the coupled-cluster equations | `so_methods`, `string_methods` | ROHF: Knowles_1991 | standard; at most quadruples; iterated, because f_oo and f_vv of ROHF are not diagonal |
| CC up to CCSDTQ56 | string-based: C = e^T, Z = H C, division by e^T gives the residual | `string_methods` | Olsen_2000, Hirata_2000, Kallay_2000 | variant: no diagrams and no commutators |
| H times a vector sorted by excitation level | strings with one or two electrons less | `string_vectors` | Olsen_2000, Kallay_2000 | variant: matrix products, as in Full-CI |
| Products e^T, T₂ T_m | all divisions of the holes and particles between two operators | `string_vectors` | – | own |
| Position of strings in memory | combinatorial number system | `string_vectors`, `cc_general`, `ci`, `csf_ci` | – | standard |
| Closed-shell CCSD | spin-adapted equations with intermediates | `cc_closed_shell` | Stanton_1991; PySCF, `rccsd` | variant: the ladder term is computed from integrals over basis functions, stored or direct |
| Closed-shell (T) | loop over triples of occupied orbitals | `cc_closed_shell` | – | standard, o³v⁴ |
| Other (T) corrections | T₃ from its own linear equations | `so_methods` | Pople_1987 (QCISD(T)); factor as in Psi4 | variant: also for orbitals that are not canonical |
| Closed-shell CCSDT, CCSDTQ energies | generated diagrams, packed amplitudes, one vertex after the other | `cc_general` | – | own |
| Λ equations of CCSD and CCSD(T) | equations of PySCF | `cc_gradient` | PySCF, `ccsd_lambda` and others | variant: blocks instead of full arrays for (T) |
| Correlated gradients, RHF | relaxed densities with one Z-vector equation | `correlated_gradient`, `so_derivatives` | Handy_1984 | standard |
| Correlated gradients, UHF and ROHF | the same with coupled-perturbed UHF; ROHF: multipliers of the SCF conditions | `uhf_correlated`, `open_shell_correlated` | – | UHF standard, ROHF own |
| Correlated Hessians, RHF | derivative of the relaxed density, first-order response only | `correlated_hessian`, `so_derivatives` | Handy_1984 | variant: only the 3N − 6 internal directions are solved |
| Correlated Hessians, UHF and ROHF | 2n + 2 rule with symmetrically orthonormalised orbitals | `open_shell_correlated` | – | own |
| CCSD Hessian | five-point differences, exact because the residual is a polynomial of degree 4 | `cc_hessian` | – | own |
| (T) part of the CCSD(T) Hessian | one central difference of the density | `cc_hessian` | – | own; the only numerical part, error about 10⁻¹⁰ E_h/bohr² |

#### Full-CI

| Purpose | Algorithm | File | Source | Original or variant |
|---|---|---|---|---|
| HeH⁺ of Szabo and Ostlund | full matrix (Slater–Condon rules), Jacobi rotations | `fci` | – | standard |
| H c in determinants | alpha and beta strings, matrix products | `ci` | Knowles_1984, Olsen_1988 | variant: opposite spins through states with one electron less of each spin |
| H c in CSFs (default) | CSF vector → determinants → H → CSFs | `csf_ci` | Olsen_2014, Fales_2020 | variant: one irreducible representation at a time |
| Spin functions of the CSFs | genealogical coupling | `csf_ci` | Helgaker_2000, section 2.6 | original |
| More than half-filled orbitals | states with one electron more instead of less | `csf_ci`, `csf_densities` | – | own |
| Lowest state | Davidson method, one search for all symmetry blocks | `ci_davidson.h` | Davidson_1975 | variant: one trial vector for all blocks, thick restart |
| Its start vectors | exact states of a small space of 75 to 125 determinants or CSFs | `ci_davidson.h`, `ci`, `csf_ci` | – | own |
| No lower state missed | energy bounds from the residual, second search | `ci_davidson.h`, `csf_ci` | – | own; estimates, no strict proof |
| Several broken bonds, nearly equal levels | block Davidson method for a growing group of states, random start vectors | `ci_davidson.h`, `csf_ci` | Davidson_1975 | variant: size of the group and limit of the residual from the amplitude of a random vector; estimate, no strict proof |
| Detection of several broken bonds | number of effectively unpaired electrons | `ci_davidson.h` | Takatsuka_1978 | variant: occupation numbers of the CI orbitals, an upper bound |
| Symmetry without the geometry | sign changes of orbitals that leave all integrals unchanged (linear equations modulo 2) | `ci`, `csf_ci` | – | own |
| Pure spin with determinants | Löwdin's projector | `ci` | Loewdin_1955 | variant: applied to every Davidson vector |
| Number of CSFs | Weyl–Paldus formula; per representation from the numbers of determinants | `ci`, `csf_ci` | Paldus_1974 | variant |
| Densities, natural orbitals | matrix products of states with one or two electrons less | `ci`, `csf_densities` | – | standard |
| Response of the CI vector | conjugate gradients; MINRES for a chosen higher state | `ci`, `csf_densities` | MINRES: Paige_1975 | variant: positive diagonal preconditioner |
| States without second derivatives (Jahn–Teller) | second solution with a shift of 10⁻⁷ E_h | `ci`, `csf_densities` | – | own |
| Point group and axes | the eight sign changes of the axes, Mulliken's rules | `abelian_symmetry` | Mulliken_1955 | variant: own rules where Mulliken leaves a choice |
| Symmetric geometries and orbitals | averages and projection operators | `abelian_symmetry`, `full_ci` | – | standard |
| Orbitals for a UHF reference | UHF natural orbitals | `abelian_symmetry` | Pulay_1988 | variant: used for all orbitals, not to choose an active space |
| Free axes of atoms and linear molecules | mirror planes that change the density least, golden-section search | `abelian_symmetry` | – | own |
| Nearly symmetric geometries | second-order estimate of the neglected integrals | `csf_ci`, `ci` | – | own |
| Weight of the SCF determinant | determinants of the overlaps of the occupied orbitals | `csf_ci`, `full_ci` | – | standard |

#### Geometry optimisation

| Purpose | Algorithm | File | Source | Original or variant |
|---|---|---|---|---|
| Coordinates | redundant internal coordinates | `internal_coordinates` | Pulay_1992, Peng_1996 | original; linear bends above 175°, improper torsions for atoms with three bonds |
| Derivatives of the coordinates | Wilson's B matrix | `internal_coordinates` | Blondel_1996 (dihedral angles) | original; linear bends and second derivatives by central differences |
| Gradient, Hessian and new geometry in these coordinates | generalised inverse of BBᵀ, iterative back-transformation | `internal_coordinates`, `optimizer` | Pulay_1992, Peng_1996 | original |
| First Hessian, if none is computed | model of Lindh | `optimizer` | Lindh_1995 | variant: diagonal in the internal coordinates; elements from Na on use the third row |
| Second model Hessian (C++ interface only) | model of Schlegel | `optimizer` | Schlegel_1984 | variant: own values for the dihedral angles |
| Step of a minimisation (default) | rational function optimisation (RFO) | `optimizer` | – | standard; a too long step is shortened |
| Largest step | trust radius from actual and predicted energy change | `optimizer` | – | standard; 0.001 to 0.5 bohr or rad |
| Update of the Hessian | BFGS | `optimizer` | – | standard |
| Step on request | hybrid GEDIIS/RFO | `optimizer` | Li_2006 ✓ | variant: at most 5 points; RFO instead of GDIIS close to convergence |
| Computed Hessian in a minimisation | negative eigenvalues replaced by their magnitude | `optimizer` | – | own |
| Start at a saddle point | displacement along the negative curvature | `optimizer` | – | own |
| End of an optimisation | limits for forces and displacements | `optimizer` | Gaussian | variant: internal coordinates, and also the energy change |
| Transition states, step | partitioned RFO with eigenvector following | `optimizer` | Baker_1986 | original |
| Transition states, update | Bofill's formula | `optimizer` | Bofill_1994 | original |
| Fixed coordinate in a scan | projector | `optimizer` | Peng_1996 | original |
| Next value of the scanned coordinate | repeated smallest change in internal coordinates | `optimizer` | – | own |
| Minima and maxima of a scan | parabola through three points | `jobs` | – | standard |
| Time and memory of a job | operation counts with measured times | `molecular`, `jobs`, `method_choice` | – | own |

#### Frequencies and thermochemistry

| Purpose | Algorithm | File | Source | Original or variant |
|---|---|---|---|---|
| Hessian from gradients | central differences along internal coordinates, or along Cartesian directions without translations and rotations | `hessian`, `gradient` | – | own; translations and rotations follow from invariance, also away from a stationary point |
| Hessian from energies | second differences of energies; dipole derivatives from electric fields | `hessian` | – | standard; mixed derivatives from two more energies; only where gradients are not possible |
| Orientation of displaced geometries | quaternion method, weighted with the masses | `hessian` | Horn_1987 | original |
| Wavenumbers, normal modes | mass-weighted Hessian without translations and rotations | `frequencies` | – | standard |
| IR intensities | double harmonic approximation | `frequencies` | – | standard |
| Point group, symmetry number | test of candidate axes and planes | `symmetry` | – | own; S₁₀ and S₁₂ are not tested, so D₅d, D₆d and I_h are printed as incomplete |
| Symmetry species of the modes | reduction formula with character tables | `symmetry` | Mulliken_1955 (axes) | standard |
| U, H, S, G, heat capacity | ideal gas, rigid rotor, harmonic oscillator | `frequencies` | – | standard; modes below 10 cm⁻¹ are left out, with a warning |
| Atomic charges | Mulliken and Löwdin populations | `output` | – | standard |

#### One-electron systems and orbital surfaces

| Purpose | Algorithm | File | Source | Original or variant |
|---|---|---|---|---|
| H and hydrogen-like ions | closed solution, three-term recurrences | `hydrogen` | – | standard |
| H₂⁺ and other one-electron diatomics | separation in prolate spheroidal coordinates, two matrix eigenvalue problems | `h2plus` | Hunter_1967, Scott_2006 | original |
| H₂⁺, function of ξ | expansion in Laguerre functions | `h2plus` | Hylleraas_1931 | original |
| H₂⁺, function of η | expansion in associated Legendre functions | `h2plus` | Baber_1935 | original |
| H₂⁺, integrals over ξ | Gauss–Laguerre quadrature | `h2plus` | Golub_1969 | variant: points refined with Newton steps, weights from the closed formula |
| H₂⁺, energy and equilibrium distance | Brent's methods for a root and for a minimum | `h2plus` | Brent_1973 | original |
| H₂⁺, LCAO comparison | closed formulas; golden-section search for ζ | `h2plus` | – | standard |
| Values of orbitals | direct evaluation of the Gaussian functions | `orbitals` | – | standard |
| Surfaces | marching tetrahedra | `orbitals` | – | standard |
| Grid and exact surface points | coarse grid, fine grid, Newton steps along the normal | `orbitals`, `hydrogen`, `h2plus` | – | own |

#### Nuclear motion

| Purpose | Algorithm | File | Source | Original or variant |
|---|---|---|---|---|
| Potential energy | CVRQD surfaces | `cvrqd` | Barletta_2006; the authors' Fortran routines | original, translated by a script |
| Levels of water isotopologues | DOPI: DVR, orthogonal coordinates, direct product basis, iterative diagonalisation | `nuclear_motion` | DOPI program; Czako_2004, Furtenbacher_2006 | variant: J = 1 like every other J; Radau coordinates |
| Radial grid | Hermite DVR | `nuclear_motion` | DOPI program | original |
| Angular grid | associated-Legendre DVR for every K | `nuclear_motion` | DOPI program | original |
| Rotation | parity-adapted K blocks with Coriolis coupling | `nuclear_motion` | DOPI program; Furtenbacher_2006 | variant: no special case for J = 1 |
| Coordinates | Jacobi or Radau | `nuclear_motion` | DOPI program | variant: Radau was only planned there |
| Range of the grid | largest O–H distance at the corners of the grid | `nuclear_motion` | – | own |
| Lowest levels (default) | shift-invert Lanczos, full reorthogonalisation | `nuclear_motion` | DOPI program | variant: test at every step, orthogonalised twice |
| Lowest levels | Davidson | `nuclear_motion` | DOPI program | variant: several levels, restarts |
| Lowest levels | Jacobi–Davidson | `nuclear_motion` | DOPI program; Fokkema_1998 (shift) | variant: several levels, converged ones are projected out |
| Lowest levels | inverse iteration, for several levels in a subspace | `nuclear_motion` | DOPI program | variant: several levels |
| Lowest levels | Rayleigh-quotient iteration with deflation | `nuclear_motion` | DOPI program | variant: several levels; protected against wrong shifts |
| All levels of a small matrix | dense diagonalisation | `nuclear_motion`, `linalg` | – | standard |
| Tridiagonal matrix | implicit QL | `nuclear_motion` | DOPI program | original |
| Linear systems (default) | preconditioned conjugate gradients | `nuclear_motion` | DOPI program | original |
| Linear systems | MINRES | `nuclear_motion` | Paige_1975 | original |
| Linear systems | Chebyshev iteration | `nuclear_motion` | Saad_2003, Algorithm 12.1 | variant: with a preconditioner; range of the eigenvalues from a short Lanczos run (own) |
| Linear systems | biconjugate gradients | `nuclear_motion` | DOPI program | variant: with a preconditioner |
| Preconditioner | symmetric Gauss–Seidel ("ILU"), Jacobi or none | `nuclear_motion` | DOPI program | variant: the triangles of H itself, no factorisation; in parallel by levels |
| Orthogonal vectors | Gram–Schmidt, always twice | `nuclear_motion` | Giraud_2005 | original |
| Start vector (option) | product of Gaussians | `nuclear_motion` | MSc thesis, Algorithm 5 | variant: widths computed from the surface |
| Mean distances and angle | DVR quadrature | `nuclear_motion` | DOPI program | original |
| Quantum numbers | spreads of the wavefunction, order of the energies, symmetry | `nuclear_motion` | – | own, approximate |

#### Helpers

| Purpose | Algorithm | File | Source | Original or variant |
|---|---|---|---|---|
| Eigenvalues of symmetric matrices | Householder tridiagonalisation and QL | `linalg` | EISPACK `tred2`, `tql2` (as in JAMA) | original |
| Small eigenvalue problems | Jacobi rotations | `linalg`, `symmetry` | – | standard |
| Small linear systems | Gaussian elimination with pivoting | `rhf`, `scf_open`, `scf_convergence`, `rhf_derivatives`, `scf_open_hessian` | – | standard |
| Matrix products | blocks and packed panels; Accelerate on macOS; CPU and GPU libraries if found | `gemm`, `accelerators` | – | standard |
| Tensor contractions | permutation of the indices and one matrix product | `tensor` | – | standard |

#### Sources of the algorithms

<details>
<summary>BibTeX, 43 entries (every DOI checked at Crossref)</summary>

```bibtex
@article{Obara_1986,
	doi       = {10.1063/1.450106},
	title     = {Efficient recursive computation of molecular integrals over {Cartesian} {Gaussian} functions},
	author    = {Obara, S. and Saika, A.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {1986},
	volume    = {84},
	issue     = {7},
	pages     = {3963--3974},
	url       = {https://doi.org/10.1063/1.450106}
}

@article{HeadGordon_1988,
	doi       = {10.1063/1.455553},
	title     = {A method for two-electron {Gaussian} integral and integral derivative evaluation using recurrence relations},
	author    = {Head-Gordon, Martin and Pople, John A.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {1988},
	volume    = {89},
	issue     = {9},
	pages     = {5777--5786},
	url       = {https://doi.org/10.1063/1.455553}
}

@article{McMurchie_1981,
	doi       = {10.1016/0021-9991(81)90053-X},
	title     = {Calculation of integrals over ab initio pseudopotentials},
	author    = {McMurchie, Larry E and Davidson, Ernest R},
	publisher = {Elsevier},
	journal   = {Journal of Computational Physics},
	year      = {1981},
	volume    = {44},
	issue     = {2},
	pages     = {289--301},
	url       = {https://doi.org/10.1016/0021-9991(81)90053-X}
}

@article{FloresMoreno_2006,
	doi       = {10.1002/jcc.20410},
	title     = {Half-numerical evaluation of pseudopotential integrals},
	author    = {Flores-Moreno, Roberto and Alvarez-Mendez, Rodrigo J. and Vela, Alberto and K{\"o}ster, Andreas M.},
	publisher = {Wiley},
	journal   = {Journal of Computational Chemistry},
	year      = {2006},
	volume    = {27},
	issue     = {9},
	pages     = {1009--1019},
	url       = {https://doi.org/10.1002/jcc.20410}
}

@article{Pople_1954,
	doi       = {10.1063/1.1740120},
	title     = {Self-Consistent Orbitals for Radicals},
	author    = {Pople, J. A. and Nesbet, R. K.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {1954},
	volume    = {22},
	issue     = {3},
	pages     = {571--572},
	url       = {https://doi.org/10.1063/1.1740120}
}

@article{Li_2006,
	doi       = {10.1021/ct050275a},
	title     = {Energy-Represented Direct Inversion in the Iterative Subspace within a Hybrid Geometry Optimization Method},
	author    = {Li, Xiaosong and Frisch, Michael J.},
	publisher = {American Chemical Society},
	journal   = {Journal of Chemical Theory and Computation},
	year      = {2006},
	volume    = {2},
	issue     = {3},
	pages     = {835--839},
	url       = {https://doi.org/10.1021/ct050275a}
}

@article{Seeger_1977,
	doi       = {10.1063/1.434318},
	title     = {Self-consistent molecular orbital methods. {XVIII}. {Constraints} and stability in {Hartree--Fock} theory},
	author    = {Seeger, Rolf and Pople, John A.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {1977},
	volume    = {66},
	issue     = {7},
	pages     = {3045--3050},
	url       = {https://doi.org/10.1063/1.434318}
}

@article{Bauernschmitt_1996,
	doi       = {10.1063/1.471637},
	title     = {Stability analysis for solutions of the closed shell {Kohn--Sham} equation},
	author    = {Bauernschmitt, R{\"u}diger and Ahlrichs, Reinhart},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {1996},
	volume    = {104},
	issue     = {22},
	pages     = {9047--9052},
	url       = {https://doi.org/10.1063/1.471637}
}

@article{Pople_1979,
	doi       = {10.1002/qua.560160825},
	title     = {Derivative studies in {Hartree--Fock} and {M{\o}ller--Plesset} theories},
	author    = {Pople, J. A. and Krishnan, R. and Schlegel, H. B. and Binkley, J. S.},
	publisher = {Wiley},
	journal   = {International Journal of Quantum Chemistry},
	year      = {1979},
	volume    = {16},
	issue     = {S13},
	pages     = {225--241},
	url       = {https://doi.org/10.1002/qua.560160825}
}

@article{Handy_1984,
	doi       = {10.1063/1.447489},
	title     = {On the evaluation of analytic energy derivatives for correlated wave functions},
	author    = {Handy, Nicholas C. and Schaefer, Henry F.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {1984},
	volume    = {81},
	issue     = {11},
	pages     = {5031--5033},
	url       = {https://doi.org/10.1063/1.447489}
}

@article{Stanton_1991,
	doi       = {10.1063/1.460620},
	title     = {A direct product decomposition approach for symmetry exploitation in many-body methods. I. Energy calculations},
	author    = {Stanton, John F. and Gauss, J{\"u}rgen and Watts, John D. and Bartlett, Rodney J.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {1991},
	volume    = {94},
	issue     = {6},
	pages     = {4334--4345},
	url       = {https://doi.org/10.1063/1.460620}
}

@article{Pople_1987,
	doi       = {10.1063/1.453520},
	title     = {Quadratic configuration interaction. A general technique for determining electron correlation energies},
	author    = {Pople, John A. and Head-Gordon, Martin and Raghavachari, Krishnan},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {1987},
	volume    = {87},
	issue     = {10},
	pages     = {5968--5975},
	url       = {https://doi.org/10.1063/1.453520}
}

@article{Cremer_1994,
	doi       = {10.1007/BF01113733},
	title     = {Analysis of coupled cluster methods},
	author    = {Cremer, Dieter and He, Zhi},
	publisher = {Springer},
	journal   = {Theoretica Chimica Acta},
	year      = {1994},
	volume    = {88},
	issue     = {1},
	pages     = {47--67},
	url       = {https://doi.org/10.1007/BF01113733}
}

@article{Cremer_1994b,
	doi       = {10.1016/0009-2614(94)00328-9},
	title     = {Size-extensive {QCISDT} -- implementation and application},
	author    = {Cremer, Dieter and He, Zhi},
	publisher = {Elsevier},
	journal   = {Chemical Physics Letters},
	year      = {1994},
	volume    = {222},
	issue     = {1--2},
	pages     = {40--45},
	url       = {https://doi.org/10.1016/0009-2614(94)00328-9}
}

@article{He_2000,
	doi       = {10.1016/S0009-2614(99)01409-8},
	title     = {Size-extensive quadratic {CI} methods including quadruple excitations: {QCISDTQ} and {QCISDTQ(6)} -- {On} the importance of four-electron correlation effects},
	author    = {He, Yuan and He, Zhi and Cremer, Dieter},
	publisher = {Elsevier},
	journal   = {Chemical Physics Letters},
	year      = {2000},
	volume    = {317},
	issue     = {6},
	pages     = {535--544},
	url       = {https://doi.org/10.1016/S0009-2614(99)01409-8}
}

@article{Knowles_1991,
	doi       = {10.1016/S0009-2614(91)85118-G},
	title     = {Restricted {M{\o}ller--Plesset} theory for open-shell molecules},
	author    = {Knowles, Peter J. and Andrews, Jamie S. and Amos, Roger D. and Handy, Nicholas C. and Pople, John A.},
	publisher = {Elsevier},
	journal   = {Chemical Physics Letters},
	year      = {1991},
	volume    = {186},
	issue     = {2--3},
	pages     = {130--136},
	url       = {https://doi.org/10.1016/S0009-2614(91)85118-G}
}

@article{Olsen_2000,
	doi       = {10.1063/1.1290005},
	title     = {The initial implementation and applications of a general active space coupled cluster method},
	author    = {Olsen, Jeppe},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {2000},
	volume    = {113},
	issue     = {17},
	pages     = {7140--7148},
	url       = {https://doi.org/10.1063/1.1290005}
}

@article{Hirata_2000,
	doi       = {10.1016/S0009-2614(00)00387-0},
	title     = {High-order coupled-cluster calculations through connected octuple excitations},
	author    = {Hirata, So and Bartlett, Rodney J.},
	publisher = {Elsevier},
	journal   = {Chemical Physics Letters},
	year      = {2000},
	volume    = {321},
	issue     = {3--4},
	pages     = {216--224},
	url       = {https://doi.org/10.1016/S0009-2614(00)00387-0}
}

@article{Kallay_2000,
	doi       = {10.1063/1.481925},
	title     = {Computing coupled-cluster wave functions with arbitrary excitations},
	author    = {K{\'a}llay, Mih{\'a}ly and Surj{\'a}n, P{\'e}ter R.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {2000},
	volume    = {113},
	issue     = {4},
	pages     = {1359--1365},
	url       = {https://doi.org/10.1063/1.481925}
}

@article{Knowles_1984,
	doi       = {10.1016/0009-2614(84)85513-X},
	title     = {A new determinant-based full configuration interaction method},
	author    = {Knowles, P. J. and Handy, N. C.},
	publisher = {Elsevier},
	journal   = {Chemical Physics Letters},
	year      = {1984},
	volume    = {111},
	issue     = {4--5},
	pages     = {315--321},
	url       = {https://doi.org/10.1016/0009-2614(84)85513-X}
}

@article{Loewdin_1955,
	doi       = {10.1103/PhysRev.97.1509},
	title     = {Quantum theory of many-particle systems. {III}. {Extension} of the {Hartree--Fock} scheme to include degenerate systems and correlation effects},
	author    = {L{\"o}wdin, Per-Olov},
	publisher = {American Physical Society},
	journal   = {Physical Review},
	year      = {1955},
	volume    = {97},
	issue     = {6},
	pages     = {1509--1520},
	url       = {https://doi.org/10.1103/PhysRev.97.1509}
}

@article{Pulay_1992,
	doi       = {10.1063/1.462844},
	title     = {Geometry optimization in redundant internal coordinates},
	author    = {Pulay, P. and Fogarasi, G.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {1992},
	volume    = {96},
	issue     = {4},
	pages     = {2856--2860},
	url       = {https://doi.org/10.1063/1.462844}
}

@article{Peng_1996,
	doi       = {10.1002/(SICI)1096-987X(19960115)17:1<49::AID-JCC5>3.0.CO;2-0},
	title     = {Using redundant internal coordinates to optimize equilibrium geometries and transition states},
	author    = {Peng, Chunyang and Ayala, Philippe Y. and Schlegel, H. Bernhard and Frisch, Michael J.},
	publisher = {Wiley},
	journal   = {Journal of Computational Chemistry},
	year      = {1996},
	volume    = {17},
	issue     = {1},
	pages     = {49--56},
	url       = {https://doi.org/10.1002/(SICI)1096-987X(19960115)17:1<49::AID-JCC5>3.0.CO;2-0}
}

@article{Blondel_1996,
	doi       = {10.1002/(SICI)1096-987X(19960715)17:9<1132::AID-JCC5>3.0.CO;2-T},
	title     = {New formulation for derivatives of torsion angles and improper torsion angles in molecular mechanics: Elimination of singularities},
	author    = {Blondel, Arnaud and Karplus, Martin},
	publisher = {Wiley},
	journal   = {Journal of Computational Chemistry},
	year      = {1996},
	volume    = {17},
	issue     = {9},
	pages     = {1132--1141},
	url       = {https://doi.org/10.1002/(SICI)1096-987X(19960715)17:9<1132::AID-JCC5>3.0.CO;2-T}
}

@article{Lindh_1995,
	doi       = {10.1016/0009-2614(95)00646-L},
	title     = {On the use of a {Hessian} model function in molecular geometry optimizations},
	author    = {Lindh, Roland and Bernhardsson, Anders and Karlstr{\"o}m, Gunnar and Malmqvist, Per-{\AA}ke},
	publisher = {Elsevier},
	journal   = {Chemical Physics Letters},
	year      = {1995},
	volume    = {241},
	issue     = {4},
	pages     = {423--428},
	url       = {https://doi.org/10.1016/0009-2614(95)00646-L}
}

@article{Schlegel_1984,
	doi       = {10.1007/BF00554788},
	title     = {Estimating the {Hessian} for gradient-type geometry optimizations},
	author    = {Schlegel, H. Bernhard},
	publisher = {Springer},
	journal   = {Theoretica Chimica Acta},
	year      = {1984},
	volume    = {66},
	issue     = {5},
	pages     = {333--340},
	url       = {https://doi.org/10.1007/BF00554788}
}

@article{Baker_1986,
	doi       = {10.1002/jcc.540070402},
	title     = {An algorithm for the location of transition states},
	author    = {Baker, Jon},
	publisher = {Wiley},
	journal   = {Journal of Computational Chemistry},
	year      = {1986},
	volume    = {7},
	issue     = {4},
	pages     = {385--395},
	url       = {https://doi.org/10.1002/jcc.540070402}
}

@article{Bofill_1994,
	doi       = {10.1002/jcc.540150102},
	title     = {Updated {Hessian} matrix and the restricted step method for locating transition structures},
	author    = {Bofill, Josep Maria},
	publisher = {Wiley},
	journal   = {Journal of Computational Chemistry},
	year      = {1994},
	volume    = {15},
	issue     = {1},
	pages     = {1--11},
	url       = {https://doi.org/10.1002/jcc.540150102}
}

@article{Horn_1987,
	doi       = {10.1364/JOSAA.4.000629},
	title     = {Closed-form solution of absolute orientation using unit quaternions},
	author    = {Horn, Berthold K. P.},
	publisher = {Optica Publishing Group},
	journal   = {Journal of the Optical Society of America A},
	year      = {1987},
	volume    = {4},
	issue     = {4},
	pages     = {629--642},
	url       = {https://doi.org/10.1364/JOSAA.4.000629}
}

@article{Hunter_1967,
	doi       = {10.1063/1.1841016},
	title     = {{Born--Oppenheimer} separation for three-particle systems. {II}. {Two}-center wavefunctions},
	author    = {Hunter, G. and Pritchard, H. O.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {1967},
	volume    = {46},
	issue     = {6},
	pages     = {2146--2152},
	url       = {https://doi.org/10.1063/1.1841016}
}

@article{Scott_2006,
	doi       = {10.1016/j.chemphys.2005.10.031},
	title     = {New approach for the electronic energies of the hydrogen molecular ion},
	author    = {Scott, Tony C. and Aubert-Fr{\'e}con, Monique and Grotendorst, Johannes},
	publisher = {Elsevier},
	journal   = {Chemical Physics},
	year      = {2006},
	volume    = {324},
	issue     = {2--3},
	pages     = {323--338},
	url       = {https://doi.org/10.1016/j.chemphys.2005.10.031}
}

@article{Hylleraas_1931,
	doi       = {10.1007/BF01344443},
	title     = {{\"U}ber die {Elektronenterme} des {Wasserstoffmolek{\"u}ls}},
	author    = {Hylleraas, Egil A.},
	publisher = {Springer},
	journal   = {Zeitschrift f{\"u}r Physik},
	year      = {1931},
	volume    = {71},
	issue     = {11--12},
	pages     = {739--763},
	url       = {https://doi.org/10.1007/BF01344443}
}

@article{Baber_1935,
	doi       = {10.1017/S0305004100013566},
	title     = {The Two Centre Problem in Wave Mechanics},
	author    = {Baber, W. G. and Hass{\'e}, H. R.},
	publisher = {Cambridge University Press},
	journal   = {Mathematical Proceedings of the Cambridge Philosophical Society},
	year      = {1935},
	volume    = {31},
	issue     = {4},
	pages     = {564--581},
	url       = {https://doi.org/10.1017/S0305004100013566}
}

@article{Golub_1969,
	doi       = {10.1090/S0025-5718-69-99647-1},
	title     = {Calculation of {Gauss} quadrature rules},
	author    = {Golub, Gene H. and Welsch, John H.},
	publisher = {American Mathematical Society},
	journal   = {Mathematics of Computation},
	year      = {1969},
	volume    = {23},
	issue     = {106},
	pages     = {221--230},
	url       = {https://doi.org/10.1090/S0025-5718-69-99647-1}
}

@article{Barletta_2006,
	doi       = {10.1063/1.2378766},
	title     = {{CVRQD} \textit{ab initio} ground-state adiabatic potential energy surfaces for the water molecule},
	author    = {Barletta, Paolo and Shirin, Sergei V. and Zobov, Nikolai F. and Polyansky, Oleg L. and Tennyson, Jonathan and Valeev, Edward F. and Cs{\'a}sz{\'a}r, Attila G.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {2006},
	volume    = {125},
	issue     = {20},
	pages     = {204307},
	url       = {https://doi.org/10.1063/1.2378766}
}

@article{Czako_2004,
	doi       = {10.1080/0026897042000274991},
	title     = {Variational vibrational calculations using high-order anharmonic force fields},
	author    = {Czak{\'o}, G{\'a}bor and Furtenbacher, Tibor and Cs{\'a}sz{\'a}r, Attila G. and Szalay, Viktor},
	publisher = {Informa UK Limited},
	journal   = {Molecular Physics},
	year      = {2004},
	volume    = {102},
	issue     = {23--24},
	pages     = {2411--2423},
	url       = {https://doi.org/10.1080/0026897042000274991}
}

@article{Furtenbacher_2006,
	doi       = {10.1016/j.molstruc.2005.06.052},
	title     = {The methylene saga continues: Stretching fundamentals and zero-point energy of {$\tilde{X}\,^3B_1$} {CH$_2$}},
	author    = {Furtenbacher, Tibor and Czak{\'o}, G{\'a}bor and Sutcliffe, Brian T. and Cs{\'a}sz{\'a}r, Attila G. and Szalay, Viktor},
	publisher = {Elsevier},
	journal   = {Journal of Molecular Structure},
	year      = {2006},
	volume    = {780--781},
	issue     = {},
	pages     = {283--294},
	url       = {https://doi.org/10.1016/j.molstruc.2005.06.052}
}

@article{Fokkema_1998,
	doi       = {10.1137/S1064827596300073},
	title     = {{Jacobi--Davidson} style {QR} and {QZ} algorithms for the reduction of matrix pencils},
	author    = {Fokkema, Diederik R. and Sleijpen, Gerard L. G. and Van der Vorst, Henk A.},
	publisher = {Society for Industrial and Applied Mathematics},
	journal   = {SIAM Journal on Scientific Computing},
	year      = {1998},
	volume    = {20},
	issue     = {1},
	pages     = {94--125},
	url       = {https://doi.org/10.1137/S1064827596300073}
}

@article{Giraud_2005,
	doi       = {10.1016/j.camwa.2005.08.009},
	title     = {The loss of orthogonality in the {Gram--Schmidt} orthogonalization process},
	author    = {Giraud, Luc and Langou, Julien and Rozlo{\v{z}}n{\'i}k, Miroslav},
	publisher = {Elsevier},
	journal   = {Computers \& Mathematics with Applications},
	year      = {2005},
	volume    = {50},
	issue     = {7},
	pages     = {1069--1075},
	url       = {https://doi.org/10.1016/j.camwa.2005.08.009}
}

@book{Szabo_1996,
	doi       = {},
	author    = {Szabo, Attila and Ostlund, Neil S.},
	title     = {Modern Quantum Chemistry: Introduction to Advanced Electronic Structure Theory},
	publisher = {Dover Publications},
	address   = {Mineola, New York},
	isbn      = {978-0-486-69186-2},
	series    = {},
	edition   = {1},
	year      = {1996},
	volume    = {},
	pages     = {},
	biburl    = {}
}

@book{Abramowitz_1964,
	doi       = {},
	author    = {Abramowitz, Milton and Stegun, Irene A.},
	title     = {Handbook of Mathematical Functions with Formulas, Graphs, and Mathematical Tables},
	publisher = {National Bureau of Standards},
	address   = {Washington, D.C.},
	isbn      = {},
	series    = {Applied Mathematics Series 55},
	edition   = {1},
	year      = {1964},
	volume    = {},
	pages     = {},
	biburl    = {}
}

@book{Brent_1973,
	doi       = {},
	author    = {Brent, Richard P.},
	title     = {Algorithms for Minimization without Derivatives},
	publisher = {Prentice-Hall},
	address   = {Englewood Cliffs, New Jersey},
	isbn      = {978-0-13-022335-7},
	series    = {},
	edition   = {1},
	year      = {1973},
	volume    = {},
	pages     = {},
	biburl    = {}
}

@book{Saad_2003,
	doi       = {10.1137/1.9780898718003},
	author    = {Saad, Yousef},
	title     = {Iterative Methods for Sparse Linear Systems},
	publisher = {Society for Industrial and Applied Mathematics},
	address   = {Philadelphia},
	isbn      = {978-0-89871-534-7},
	series    = {},
	edition   = {2},
	year      = {2003},
	volume    = {},
	pages     = {},
	biburl    = {https://doi.org/10.1137/1.9780898718003}
}
```

</details>

### Layout

```
backend/include/psilab/  public headers (psilab_api.h is the C API)
backend/src/             HeH+ in STO-nG: linalg, integrals, scf, fci, report
                         the input and the results: calculation, api, molecular (driver, size and time
                           estimates), job (cancel, progress), jobs (job types, scans), output (output file)
                         molecules and basis sets: molecule, structure_file (.xyz, Gaussian inputs), basis,
                           ecp (14.0), symmetry (point groups, species), constants (CODATA 2018, AME 2020)
                         integrals: gto_integrals, gto_derivatives, mo_integrals
                         Hartree-Fock: rhf, rhf_derivatives; 15.0: scf_open (UHF, ROHF),
                           scf_open_derivatives, scf_open_hessian; 28.0: scf_stability; 29.0: scf_convergence (EDIIS, stall),
                           scf_qc (quadratically convergent SCF), orbital_hessian
                         Full-CI: ci (determinants); 29.0: full_ci (driver), csf_ci, csf_densities (configuration
                           state functions), abelian_symmetry (point groups, orbitals), ci_davidson.h (solver)
                         coupled cluster (closed shells): cc_closed_shell (CCSD, (T)), cc_general (CCSDT, CCSDTQ),
                           cc_estimate, cc_gradient, cc_hessian
                         spin-orbital engine (15.0; MPn, CI, QCI, open-shell CC): so_engine, so_methods,
                           so_derivatives, uhf_correlated, open_shell_correlated
                         string-based methods (29.0; MP2-MP6, CI, QCI, CC up to six-fold excitations):
                           string_vectors, string_methods; method_choice (which code computes what)
                         mp2_energy (29.0; MP2 energies without iterations and with little memory)
                         derivatives in general: gradient, correlated_gradient, correlated_hessian, hessian
                         internal_coordinates, optimizer (RFO, BFGS, GEDIIS, transition states), frequencies
                         orbitals (orbital sets, grids, isosurfaces)
                         analytic solutions: hydrogen (25.0: H; 27.0: the hydrogen-like ions), h2plus (27.0:
                           H2+ in prolate spheroidal coordinates, curves, LCAO, surfaces)
                         nuclear motion (20.0): nuclear_motion, cvrqd (the potential energy surfaces)
                         tools: gemm, accelerators (15.0: cuBLAS, hipBLAS, CPU BLAS), tensor, helpers
backend/cli/main.cpp     developer command-line tool `psilab-json` (flags / JSON)
backend/cli/psilab*      terminal version `psilab` (text input file -> text output file)
backend/tests/           test programs (CTest), reference data in tests/data/
backend/tools/           cc_diagrams.py and so_equations.py (generate and verify the coupled-cluster and
                         spin-orbital equations), sto_ng.py (STO-1G), basis_identity.py (built-in Gaussian sets),
                         cv6z.py (cc-pCV6Z and aug-cc-pCV6Z from their sources; 29.0),
                         cvrqd/ (Fortran 77 -> C++ translation of the surfaces), nuclear_memory_check.py
basis/                   Gaussian94 basis-set files, from basissetexchange.org except cc-pCV6Z, aug-cc-pCV6Z (+ README)
examples/                input and structure files for `psilab`; examples/outputs/: complete output files
reference/               hartree_fock_sto3g.py, the verified Python reference (HeH+); pyscf_*.py, the PySCF
                         reference scripts; so_brute_force.py (every correlated method from its definition);
                         string_levels.py (H2O/6-31G: all levels up to six-fold excitations; 29.0)
                         nuclear_motion/ (the original program and the Fortran surfaces)
app/                     the SwiftUI app, its unit tests and icon (see App sources)
xcode/                   XcodeGen project, UI smoke test
docs/                    review of version 27.0, open issues, handover notes
third_party/nlohmann/    json.hpp (MIT)
CMakeLists.txt           library + CLI + tests (for testing; Xcode compiles the sources directly)
```

### Build, test and run

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure            # -LE long leaves out the long tests (label `long`)
```

```bash
./build/psilab-json                     # text report (default: HeH+, STO-3G, print level 2)
./build/psilab-json --n 2 --R 1.6 --print 1
./build/psilab-json --json              # JSON instead of the text report
./build/psilab-json --input in.json     # read the API input JSON ("-" = stdin); flags override it
./build/psilab-json --help
```

Options: `--R --zeta1 --zeta2 --ZA --ZB --n --exact-erf --max-iter --conv --print --json --input`.
General molecules go through `--input`, e.g.
`echo '{"molecule":"H2O","basis":"aug-cc-pVTZ"}' | ./build/psilab-json --input -`.
The exit status is 0 on success and 1 (message on stderr) if the input is invalid or the SCF did
not converge.

The expected HF reports in `backend/tests/data/` are generated by the reference script
(`python3 backend/tests/gen_expected.py`, needs NumPy) and must never be edited by hand; the C++
text report is compared with them byte for byte (print levels 0, 1, 2; STO-1G/2G/3G; R = 2.5).

### Text report

The HF part reproduces the output of `reference/hartree_fock_sto3g.py` exactly (headings, spacing,
MATOUT layout, Fortran `D` numbers). The Full-CI section is appended after it:
determinants, (level 2: MO `h`, CI Hamiltonian and MO integrals), all eigenvalues with ⟨S²⟩ and
spin label, the ground-state CI vector, singlet weights, FCI energies and the correlation energy.
Print level 0 is silent (empty report, use the JSON fields), level 1 is the summary, level 2 prints
every SCF iteration.

### C API

```c
char* psilab_run(const char* input_json);   // never throws; returns malloc'ed JSON
void  psilab_free(char* p);                 // release the string

// Jobs: cancellation and progress of long calculations (thread-safe).
psilab_job* psilab_job_create(void);
char* psilab_run_job(const char* input_json, psilab_job* job);   // like psilab_run
void  psilab_job_cancel(psilab_job* job);    // from another thread; the run then returns
                                             // "error": "calculation cancelled"
void  psilab_job_progress(const psilab_job* job, int* stage, int* iteration,
                          double* energy, double* residual);
      // stage 0 idle, 1 integrals, 2 SCF, 3 integral transformation, 4 Full-CI, 5 done,
      // 6 coupled-cluster iterations (residual = largest amplitude change), 7 (T) correction
      // (iteration = percent done); 5.0: 8 gradient, 9 Hessian, 10 CPHF, 11 Lambda equations,
      // 12 geometry optimisation, 13 numerical Hessian
char* psilab_job_output(const psilab_job* job, long long offset, long long* total);
      // 5.0: the output file written so far, from byte `offset` on (free with psilab_free);
      // *total = its full length, so a reader polls with offset = the previous total
char* psilab_job_progress_text(const psilab_job* job);
      // 5.0: one line about the current step (free with psilab_free), e.g.
      // "Optimisation step 4 · E = -76.0418435426 E_h · max force 1.10e-04",
      // "Hessian: displacement 3 of 6 (S2 -)", "Orbital response iteration 7 · residual 3.1e-06"
void  psilab_job_free(psilab_job* job);      // after psilab_run_job has returned

// 9.0: an .xyz file or a Gaussian input, given as text -> JSON (see Custom molecules)
char* psilab_parse_structure(const char* text, const char* hint);

// 20.0: nuclear motion; a job handle gives progress, cancellation and the output file as above
char* psilab_nuclear_run_job(const char* input_json, psilab_job* job);
char* psilab_nuclear_estimate(const char* input_json);    // {"dimension","nonzeros","memoryMB","refusal"}
char* psilab_nuclear_export(const char* request_json);    // 21.0: levels, eigenvectors, start vector as text
```

The orbital functions (8.0) follow [below](#output-json). The analytic solutions have functions of their
own, described in the header: `psilab_hydrogen_radial`, `psilab_hydrogen_angular` and
`psilab_hydrogen_surface` (25.0), `psilab_hydrogenic_radial` and `psilab_hydrogenic_surface` (27.0, with the
nuclear charge Z), `psilab_h2plus` (27.0; JSON tasks `states`, `curves`, `functions`, `plane`) and
`psilab_h2plus_surface`. The header also lists the input keys and results of the nuclear-motion functions.

The app polls `psilab_job_progress` four times a second for the progress line of the sidebar.
The output buffer of a job is a string guarded by a mutex inside the job handle: the calculation
appends each piece of the output file as it is produced and `psilab_job_output` copies the part a
reader has not seen yet, so the app's *Output* view follows the job without blocking it.

#### Input JSON

```json
{"R":1.4632,"zeta1":2.0925,"zeta2":1.24,"ZA":2,"ZB":1,"nGaussians":3,
 "exactErf":false,"maxIter":25,"convergence":1e-4,"printLevel":2}
```

All keys are optional (the values above are the defaults). Validation: `R`, `zeta1`, `zeta2`,
`ZA`, `ZB`, `convergence` > 0; `nGaussians` ∈ {1,2,3}; `maxIter` ≥ 1; `printLevel` ∈ {0,1,2}.
Invalid or malformed input yields an error JSON; the call never crashes.

General molecules are selected with `"molecule"` (`"HeH+"` is the default and keeps everything
above unchanged):

```json
{"molecule":"H2O","basis":"aug-cc-pVTZ","R":1.808846,"angle":104.52,"method":"RHF",
 "basisDirectory":"/path/to/basis","threads":0,"memoryMB":1024,"fciMemoryMB":4096,
 "scfMaxIter":100,"energyConvergence":1e-10,"gradientConvergence":1e-7,"estimateOnly":false,
 "printLevel":2}
```

`R` is in bohr (H₂O: O–H) and defaults to the experimental equilibrium bond length; `angle`
(degrees, H₂O) defaults to 104.52; `method` is `"HF"` (`"RHF"`, `"UHF"`, `"ROHF"`), `"CCSD"`, `"CCSD(T)"`,
`"CCSDT"`, `"CCSDTQ"`, `"FCI"`, (15.0) `"MP2"` … `"MP5"`, `"CISD"`, `"CISDT"`, `"CISDTQ"`, `"QCISD"`,
`"QCISD(T)"`, `"QCISDT"`, `"QCISDTQ"` or (29.0) `"MP6"`, `"CISDTQ5"`, `"CISDTQ56"`, `"QCISDTQ5"`, `"QCISDTQ56"`,
`"CCSDTQ5"`, `"CCSDTQ56"`, also with the prefix of the reference (`"UMP2"`, `"ROCCSD(T)"`);
`fciMemoryMB` is the memory limit of Full-CI and coupled cluster;
`basisDirectory` defaults to `$PSILAB_BASIS_DIR` or the compiled-in source folder. With
`"estimateOnly":true` only the molecule, the basis set, the size and time estimate, the warnings
and (for a Full-CI or coupled-cluster calculation that is not possible) the refusal are
returned, without an error.

Version 5.0 adds the job keys (the Szabo–Ostlund calculation of HeH⁺ only runs the energy job):

```json
{"job":"opt+freq+sp","spMethod":"CCSD(T)","spBasis":"aug-cc-pVTZ",
 "temperature":298.15,"pressure":101325,"optConvergence":"normal","maxSteps":50}
```

`job` is `"energy"` (default), `"opt"`, `"freq"`, `"opt+freq"` or `"opt+freq+sp"` (other
spellings such as `"OPT FREQ"` or `"5"` are accepted); `spMethod`/`spBasis` default to `method`
and `basis`; `temperature` in K (0 < T ≤ 10⁵), `pressure` in Pa; `optConvergence` `"normal"` or
`"tight"`; `maxSteps` 1–1000. With `"estimateOnly":true` the result's `job.estimate` lists the
steps of the job (how each is computed, how many energies, gradients or steps, time, memory) and
the refusal, if any.

Version 7.0 adds the molecules `"H2O2"` and `"NH3"`, HeH⁺ in the correlation-consistent basis sets,
the scan and the transition-state jobs:

```json
{"molecule":"H2O2","R":1.82737,"ROO":2.75069,"angle":102.32,"dihedral":113.70,
 "job":"scan","scan":"D 3 1 2 4 S 18 10","scanStart":0,"tsHessian":"calcfc","eigenTest":true}
```

`ROO` (bohr) and `dihedral` (degrees, IUPAC sign) are those of H₂O₂; for H₂O₂ and NH₃ `R` is the
X–H bond (bohr) and `angle` the O–O–H or H–N–H angle. `job` may also be `"scan"` (6), `"ts"` (7,
also `"Opt=TS"`), `"ts+freq"` (8) or `"ts+freq+sp"` (9). `scan` is Gaussian's ModRedundant line
`[B|A|D] N1 N2 [N3 [N4]] S nsteps stepsize` (step in Å or degrees; without the letter the number
of atoms gives the type), `scanStart` the first value in Å or degrees (default: the input
geometry's). `tsHessian` is `"calcfc"`, `"calcall"` or (15.0) `"recalcfc"`, `eigenTest` `true` or `false`. For
`"molecule":"HeH+"`, `"basis"` selects the calculation: a correlation-consistent set the general
one, `"STO-1G"`, `"STO-2G"` or `"STO-3G"` (or no basis) the Szabo–Ostlund one (15.0: unless
`"szaboOstlund"` is `false`).

Later versions add:

```json
{"molecule":"custom","title":"water","charge":0,"multiplicity":1,
 "atoms":[{"symbol":"O","x":0,"y":0,"z":0.1173},{"symbol":"H","x":0,"y":0.7572,"z":-0.4692},
          {"symbol":"H","x":0,"y":-0.7572,"z":-0.4692}],
 "basis":"6-31G*","method":"QCISD(T)","reference":"RHF","job":"opt+freq",
 "hessian":"analytic","initialHessian":"auto","optHessian":"recalcfc","recalcFC":3,
 "optAlgorithm":"rfo","scfStability":"check","scfAlgorithm":"ediis","scfFallback":"qc"}
```

`atoms` (Å) and `title` describe a custom molecule (9.0); `charge` and `multiplicity` (15.0) apply to every
molecule and default to its own; `reference` (15.0) is `"RHF"`, `"UHF"` or `"ROHF"` (default: RHF for
closed-shell singlets, UHF otherwise, ROHF for open-shell Full-CI). `hessian` (`"analytic"` or `"numerical"`)
and `initialHessian` (`"auto"`, `"analytic"` or `"model"`) are those of 10.0. `optHessian` (15.0) is
`"auto"`, `"calcfc"`, `"calcall"` or `"recalcfc"`, `recalcFC` the N of `"recalcfc"`, also for `tsHessian`;
`optAlgorithm` `"rfo"` or `"gediis"`. `scfStability` (28.0) is `"check"`, `"follow"` or `"off"`. For Full-CI (29.0) `fciIrrep` is
`"auto"` (default) or a representation (`"A1"`, `"B1u"`, `"A'"` …) and `fciAlgorithm` `"csf"` (default) or `"determinants"`; the
result repeats them only if they are given. The same holds for the SCF (29.0): `scfAlgorithm` is `"ediis"` (default), `"diis"` or `"qc"`, and
`scfFallback` `"qc"` (default) or `"none"`. `scfMaxIter` (default 100): with `"qc"` as fallback the ordinary SCF ends after
min(32, `scfMaxIter`) iterations, and QC has its own limit of 100 steps; with `"none"` it is the limit of the ordinary SCF.

#### Output JSON

```text
{
  "input":  { ...the (defaulted) input echoed... },
  "error":  null | "message",
  "hf": {
    "converged", "iterations", "electronicEnergy", "nuclearRepulsion", "totalEnergy",
    "orbitalEnergies": [e1, e2],
    "C", "P", "S", "X", "H", "F", "G", "PS":   2x2 matrices as [[row0],[row1]],
    "integrals": {"S12","T11","T12","T22","V11A","V12A","V22A","V11B","V12B","V22B",
                  "V1111","V2111","V2121","V2211","V2221","V2222"},
    "scfHistory": [{"iteration","electronicEnergy","deltaP"}, ...]
  },
  "fci": {
    "totalEnergy", "electronicEnergy", "correlationEnergy",
    "states": [{"energy","S2","spin","vector"}, ...],      // ascending, total energies
    "groundStateVector": [c1..c4],
    "determinants": ["|1α 1β>", "|1α 2β>", "|2α 1β>", "|2α 2β>"],
    "singletWeights": [{"configuration":"(1sigma)^2","weight":…}, …]   // ground state
  },
  "report": "FORTRAN-style text report"
}
```

On invalid input `hf` and `fci` are `null`. If the SCF does not converge, `hf` is present with
`converged:false`, `fci` is `null` and `error` is set.

For general molecules the output is

```text
{
  "input": {...}, "error": null | "message",
  "molecule": {"name","electrons","coreElectrons" (14.0: in ECPs),"charge","R","angle","nuclearRepulsion",
               "atoms":[{"symbol","Z","position":[x,y,z]}]},                    // bohr
  "basis":    {"name","functions","shells","maxL",
               "cartesianD","functionTypes",                              // 14.0
               "atoms":[{"symbol","basis","contraction","primitives","functions","ecp","ecpElectrons"}]},
  "estimate": {"basisFunctions","uniqueIntegrals","integralMemoryMB","integralsStored",
               "threads","rhfSeconds","totalSeconds","longCalculation",
               "fci": {"orbitals","alphaElectrons","betaElectrons","alphaStrings","betaStrings",
                       "determinants","memoryMB","seconds","feasible","reason",
                       "csfs","group","largestDeterminants",                     // 29.0, not for "determinants"
                       "representations":[{"name","determinants","csfs"}]} | null,
               "coupledCluster": {"method","engine","occupied","virtuals","amplitudes","memoryMB",
                       "ladderIntegralsStored","iterations","iterationSeconds","triplesSeconds",
                       "seconds","feasible","reason"} | null},
  "notes":    ["aug-cc-pCVDZ is not defined for H ..."],
  "warnings": ["Long calculation: ... Estimated time about 6 min on 8 threads."],
  "refusal":  null | "Full-CI is not possible here: ...",
  "rhf": {"converged","iterations","totalEnergy","electronicEnergy","nuclearRepulsion",
          "kineticEnergy","nuclearAttractionEnergy","electronRepulsionEnergy","virialRatio",
          "orbitalEnergies","occupiedOrbitals","homo","lumo","smallestOverlapEigenvalue",
          "removedFunctions","integralsStored","uniqueIntegrals","threads",
          "integralSeconds","scfSeconds",
          "scfHistory":[{"iteration","totalEnergy","deltaE","gradient","diis"}]} | null,
  "fullCI": {"converged","iterations","totalEnergy","electronicEnergy","correlationEnergy","S2",
             "hfWeight","orbitals","alphaElectrons","betaElectrons","alphaStrings","betaStrings",
             "determinants","naturalOccupations","transformSeconds","ciSeconds",
             "leadingDeterminants":[{"coefficient","alpha":[MOs],"beta":[MOs],"excitation"}],
             "history":[{"iteration","totalEnergy","residual","subspace"}],
             "algorithm","residualTolerance","energyTolerance",                  // 29.0
             // 29.0, not for "determinants" without "fciIrrep" ("representations" is empty for "determinants"):
             "representation","representationChosen","group","pointGroup","axes","linearSpecies" | null,"asymmetry",
             "representations":[{"name","determinants","csfs","searched","converged","excluded","degenerate",
                                 "iterations","energy" | null}],
             "ciOrbitals":[{"representation","occupation","energy","scfOrbital" | null}],"naturalUHF"} | null,
  "coupledCluster": {"method","engine","converged","iterations","occupied","virtuals",
             "referenceEnergy","correlationEnergy","ccEnergy","triplesCorrection" | null,
             "totalEnergy","t1Diagnostic","amplitudeCounts":[by rank],"amplitudeNorms":[by rank],
             "leadingAmplitudes":[{"value","rank","occupied":[MOs],"virtuals":[MOs],"spins"}],
             "history":[{"iteration","totalEnergy","correlationEnergy","deltaE","residual"}],
             "ladder","transformSeconds","ccSeconds","triplesSeconds"} | null,
  "hf": null, "fci": null,
  "report": "text report"
}
```

A refused calculation (e.g. LiH/aug-cc-pCV5Z, Full-CI for H₂O, CCSDTQ for H₂O/aug-cc-pVTZ) has
`error` set and `rhf`, `fullCI` and `coupledCluster` `null`; for Full-CI and coupled cluster the
reason is also in `refusal`. `correlationEnergy` and `ccEnergy` exclude (T); `totalEnergy`
includes it.

Version 5.0 adds (`null` where the job has no such step):

```text
  "job": {"type","title","termination":"normal"|"error"|"refused"|"estimate",
          "completed","message","seconds","warnings",
          "estimate": {"steps":[{"name","method","basis","how","analytic","evaluations",
                                 "evaluationKind":"steps"|"gradients"|"energies"|"Hessians",
                                 "seconds","memoryMB"}],
                       "totalSeconds","memoryMB","longCalculation","refusal","warnings","notes",
                       "fciGroup","fciRepresentations"},   // 29.0, Full-CI only: what "fciIrrep" can choose in this job
          "initialGeometry","finalGeometry",           // {"atoms","R","R1","R2","angle"}, bohr, deg
          "finalEnergy","finalEnergyLabel",            // e.g. -76.33, "CCSD(T)/aug-cc-pVTZ"
          "singlePointMethod","singlePointBasis"},
  "optimization": {"converged","steps","message","initialHessian","gradient",
          "criteria":{"maxForce","rmsForce","maxDisplacement","rmsDisplacement","energy"},
          "initialEnergy","finalEnergy","initialGeometry","finalGeometry",
          "initialParameters","finalParameters":[{"name","value","angle"}],   // bohr or degrees
          "symmetricStart","symmetricEnd","symmetryDeviation","seconds",
          "history":[{"step","energy","deltaE","geometry",
                      "coordinates":[{"name","definition","value","gradient","step"}],
                      "convergence":[{"name","value","threshold","met","applicable"}],
                      "converged","hessianUpdate","trustRadius","stepNorm","stepScaled",
                      "predictedChange","ratio","warnings","seconds"}]},
  "frequencies": {"analytic","description","numericalReason","gradientEvaluations",
          "energyEvaluations","coordinates","intensities","intensityDescription","dipole",
          "linear","vibrations","masses","isotopes","geometry","energy","lowFrequencies",
          "modes":[{"wavenumber","imaginary","symmetry","reducedMass","forceConstant",
                    "irIntensity","displacement":[[x,y,z] per atom]}],"seconds"},
  "thermochemistry": {"temperature","pressure","symmetryNumber","linear","mass","moments",
          "rotationalConstantsGHz","rotationalConstantsCm","rotationalTemperatures",
          "vibrationalTemperatures","excludedModes","warnings",
          "terms":{"translation"|"rotation"|"vibration"|"electronic"|"total":
                   {"energy","entropy","cv","q"}},                 // J/mol, J/(mol K)
          "zeroPointEnergy","corrections":{"zeroPoint","thermalEnergy","enthalpy","gibbs",
          "helmholtz"},                                             // J/mol
          "electronicEnergy","totals":{...same keys...}},           // E_h
  "singlePoint": {"method","energy","converged","rhfEnergy","correlationEnergy","geometry",
          "warnings","seconds"},
  "output": "the complete output file"
```

`molecule`, `basis`, `rhf`, `fullCI`, `coupledCluster` and `report` then describe the final
energy calculation of the job (the optimised geometry; for `opt+freq+sp` the single point). In
`thermochemistry.totals` the energy is the job's final energy (for `opt+freq+sp` the single point)
plus the thermal corrections of the frequency step.

Version 7.0 adds:

```text
  "scan": {"coordinate":{"type","letter","atoms","definition","unit"},   // "angstrom" | "degrees"
          "start","stepSize","steps","inputValue","relaxed","converged","message","lowest",
          "highest","points":[{"index","value","measured","energy","relativeEnergy","converged",
          "steps","maxForce","geometry","parameters","optimizationSteps":[{"step","energy",
          "maxForce"}],"warnings","seconds"}],"extrema":[{"kind","index","value","energy"}],
          "seconds"},
  "optimization": {..., "transitionState","tsHessian","hessianEvaluations",
          "negativeEigenvalues","eigenTestFailed",
          "history":[{..., "ts":{"hessianEigenvalues","negativeEigenvalues","followedEigenvalue",
                      "followedGradient","followedOverlap","followedMode","lambdaP","lambdaN",
                      "hessianComputed"} | null}]},
  "frequencies": {..., "pointGroup"},                          // "C2", "C2v", "C2h", "C3v", "D3h", …
```

Geometries (`geometry`, `initialGeometry`, …) of H₂O₂ also give `ROO`, `R1`, `R2`, `angle1`,
`angle2` and `dihedral`, those of NH₃ `R1`–`R3`, `angle1`–`angle3` and `pyramidal`
(360° − ΣH–N–H).

Versions 15.0 and 28.0 add the open shells and the methods of the spin-orbital engine:

```text
  "molecule": {..., "multiplicity","formula","title","reference","custom","preset"},
  "reference": "RHF" | "UHF" | "ROHF",
  "rhf": {..., "reference","multiplicity","alphaElectrons","betaElectrons","S2","S2Exact",   // the SCF of
          "orbitalEnergiesBeta","homoBeta","lumoBeta",                                     // any reference
          // 29.0, not for "diis" if QC was not needed ("switchToQC" and "qcFailure" only if they happened):
          "algorithm","fockBuilds","qcSteps","qcFailure",
          "switchToQC":{"iteration","reason":"stall"|"limit","startIteration","startEnergy"},
          "scfHistory":[{...,"step":"EDIIS"|"EDIIS+DIIS"|"QC, linear search"|"QC, Newton"|...,"fockBuilds"}],   // not in DIIS iterations
          "aufbau":false},                                     // 29.0, only if an empty orbital lies below an occupied one
  "estimate": {..., "stabilitySeconds","scfSwitchSeconds",      // the second one: 29.0, only with estimateOnly and if at least 10 s
          "correlated": {"method","engine","amplitudes","determinants","integralPasses","memoryMB","seconds","feasible","reason"} | null},
  "correlated": {"method","label","reference","referenceEnergy","converged","iterations",   // MPn, CI, QCI, open-shell
          "stringBased",                                                                   // CC, CCSDTQ5, CCSDTQ56
          "integralPasses",                                                                // 29.0: MP2 energies
          "terms":[{"label","value"}],
          "correlationEnergy","totalEnergy","t1Diagnostic",
          "amplitudes":[{"name","rank","count","norm"}],
          "history":[{"iteration","stage","totalEnergy","deltaE","residual"}],"seconds"} | null,
  "scfStability": {"mode","reference","stable","eigenvalues","energy","lowerSolutionFound",
          "lowestEnergy","energyLowering","lowestReference","lowestSolutionStable","followed",
          "steps","seconds"} | null                                                        // 28.0
```

Version 8.0 adds the molecular orbitals:

```text
  "orbitals": {"basis","functions","atoms":[{"symbol","Z","position","ecp" (14.0)}],
          "shells":[{"l","atom","center","exponents","coefficients","first","pure"}],
          "sets":[{"kind","title","orbitals":[{"number","energy","occupation","label"}],
                   "coefficients":[[AO coefficients] per orbital]}]}
```

`orbitals` (also for HeH⁺ in STO-nG, then with the two Szabo–Ostlund orbitals; 28.0: for UHF one set each
of alpha and beta orbitals; `null` for an estimate or a refused calculation) belongs to the final calculation of the job: the
shells' `coefficients` include the normalisation of the primitives and of the contraction, the
functions of a shell are the real solid harmonics m = −l … l from `first` on (14.0: with
`"pure": false` the (l+1)(l+2)/2 Cartesian functions xx, xy, xz, yy, yz, zz …, each normalised —
the d shells of the 6-31G family; a shell without `"pure"`, as written by 13.0, is spherical). The C API draws an
orbital from this object:

```c
char* psilab_orbital_surface(const char* orbitals_json, int set, int orbital, double isovalue,
                             int max_points, psilab_mesh* positive, psilab_mesh* negative);
char* psilab_orbital_plane(const char* orbitals_json, int set, int orbital, const double* origin,
                           const double* u, const double* v, int nu, int nv, float* values);
void psilab_mesh_free(psilab_mesh* mesh);
```

`psilab_orbital_surface` returns the isosurfaces ψ = +isovalue and ψ = −isovalue (`psilab_mesh`:
vertex positions in bohr, unit normals pointing out of the lobe, triangles counter-clockwise seen
from outside) on a grid of at most `max_points` points (0: 400 000); `psilab_orbital_plane` the
orbital at origin + i·u + j·v (i < nu fastest). Both return `NULL` or an error message (free it
with `psilab_free`).

### Adding to Xcode

How the backend is wired into the ΨLab Xcode target (the full step-by-step guide for the app is
[`app/SETUP.md`](app/SETUP.md); `xcode/project.yml` encodes the same settings for XcodeGen):

1. Copy or reference this repository's folders in the Xcode project (*File ▸ Add Files to …*,
   "Create folder references" or groups; do **not** tick "Copy items" if you want to keep a single
   source of truth).
2. In the app target's **Build Phases ▸ Compile Sources** add every `.cpp` file in `backend/src/`
   (the files of the library `psilab_core` in `CMakeLists.txt`; `xcode/project.yml` adds the whole
   folder, so a new source file needs no list updated); add the folder `basis/`
   as a folder reference to *Copy Bundle Resources* (the app passes its path as `basisDirectory`). Do **not** add `backend/cli/main.cpp` or anything in
   `backend/tests/` (they have their own `main`). Headers (every file in `backend/include/psilab/`,
   the `.h` headers and the `.inc` tables, and `third_party/nlohmann/json.hpp`) need no compile phase but should be in the project.
3. **Build Settings ▸ Header Search Paths** (`HEADER_SEARCH_PATHS`): add
   `$(SRCROOT)/backend/include` and `$(SRCROOT)/third_party` (adjust the prefix to where the folders
   live relative to the `.xcodeproj`).
4. **Build Settings ▸ C++ Language Dialect** (`CLANG_CXX_LANGUAGE_STANDARD`): `C++17`
   (or `GNU++17`). C++ standard library: `libc++` (default).
5. Recommended: **Other C++ Flags** `-ffp-contract=off`. Apple clang contracts `a*b+c` into fused
   multiply-adds on Apple Silicon by default, which can change the last bits of the results
   relative to the reference output (the CMake build and CI use this flag).
6. **Build Settings ▸ Objective-C Bridging Header** (`SWIFT_OBJC_BRIDGING_HEADER`): point to a
   header such as `PsiLab-Bridging-Header.h` containing

   ```c
   #include "psilab/psilab_api.h"
   ```

   The header is plain C (`extern "C"` guarded), so Swift imports `psilab_run`/`psilab_free`
   directly; no Objective-C++ wrapper is needed.
7. Call it from Swift:

   ```swift
   import Foundation

   func runPsiLab(inputJSON: String) -> Data? {
       guard let raw = psilab_run(inputJSON) else { return nil }   // nil only if out of memory
       defer { psilab_free(raw) }
       return Data(bytes: raw, count: strlen(raw))                // UTF-8 JSON
   }

   // let data = runPsiLab(inputJSON: #"{"R":1.4632,"nGaussians":3}"#)
   // let result = try JSONSerialization.jsonObject(with: data!)  // or Codable
   ```

   Run it off the main thread for scans; the library keeps no global state, so concurrent calls
   are safe.

### Custom molecules (version 9.0)

**Input.** JSON `"molecule": "custom"` with `"atoms"` (`[{"symbol": "C", "x": 0, "y": 0, "z": 1.16}, …]`,
Å), `"charge"` (0), `"multiplicity"` (1) and `"title"`; `psilab`: `molecule = custom` and
`geometry = file.xyz` (or .gjf/.com, relative to the input file; `charge`, `multiplicity`, `title`
override the file's; see `examples/co2.inp`). `psilab_parse_structure(text, hint)` reads XYZ files
(several frames: the first one, with a note) and Gaussian inputs (Link 0 and route lines, the title
section, charge and multiplicity, labels such as `C1`, `C(Fragment=1)`, freeze codes, `Units=AU`);
Z-matrices, ghost and dummy atoms are refused with the line number. Every element (Z = 1 … 118) can
be read; masses are those of the most abundant isotope (AME 2020 up to Kr).

**Basis sets.** The eight Gaussian94 files of 9.0 (aug-cc-pVXZ, aug-cc-pCVXZ) contain every element the Basis Set Exchange defines
among H–Ar and Sc–Kr (see [`basis/README.md`](basis/README.md); the 5Z sets of Sc–Zn, which need i functions, since 29.0). K and Ca have no aug-cc-pVXZ sets, and beyond Kr these sets need effective core
potentials (aug-cc-pVXZ-PP), which ΨLab does not have: such molecules are refused with this
explanation, and the def2 sets (14.0) take their place, with their
[effective core potentials](#effective-core-potentials-140), up to Rn and Lr. Open shells (15.0): any
multiplicity that fits the number of electrons, with a UHF or ROHF reference; until 14.0 only closed-shell
singlets were accepted.

**General code paths.** The built-in molecules have Z-matrix coordinates for their numerical
derivatives; a custom molecule (atoms in any order) uses the Cartesian directions orthogonal to the
three translations and the rotations about the centroid: 3N − 6 (linear: 3N − 5) directions, so a
numerical gradient takes 2(3N − 6) energies and a numerical Hessian 2(3N − 6) analytic gradients.
The Hessian is completed exactly in the rigid-motion space by invariance — H t = 0 for a translation
and H (n × (x − c)) = n × g for a rotation — so it is correct also away from a stationary point; the
atomic polar tensor is completed likewise (a translation changes μ by the charge times the shift, a
rotation by n × (μ − Q c)). 29.0: numerical Hessians from energies, where the analytic derivatives do not fit
into memory, work for custom molecules too (second differences along the same directions). The point group is found from the
symmetry operations (C2 … C8, S3 … S8, reflections, inversion; candidate axes from atoms, pairs and
triangles of equivalent atoms and the principal axes): C1 … Oh and C∞v, D∞h, with the rotational
symmetry number of the thermochemistry (e.g. CH₄ 12, C₆H₆ 12, CO₂ 2); species of the normal modes for
C1, Cs, Ci, C2, C2v, C2h, C3, C3v, D3h, D2, D2h (Mulliken's axes), D3, D3d, Td and linear molecules
(Σ, Π with g/u). The potential curve of the app (X–H bonds stretched) is for the built-in molecules;
use the relaxed scan for custom molecules.

**Verification** (`psilab_custom_tests`; `reference/pyscf_custom_reference.py` in CI):

| Check | Result |
|---|---|
| RHF energies of 23 custom molecules against PySCF (CO₂, CH₄, C₂H₄, HCN, BeH₂, BH₃, LiF, NaH, SiH₄, PH₃, H₂S, HCl, HBr, Kr, Zn, ZnH₂, CuH, NH₄⁺, OH⁻, HOCl; HCl and SiH₄ in aug-cc-pCVDZ) | ≤ 2·10⁻¹⁰ Eₕ |
| CCSD(T)/aug-cc-pVDZ of HCl and CH₄ | ≤ 1.2·10⁻⁹ Eₕ |
| Analytic RHF gradient of HOCl | 8·10⁻¹⁰ Eₕ/bohr |
| Numerical gradient (6 energies) and Hessian (6 gradients, not at a minimum) of HOCl against the analytic ones | 1.4·10⁻⁵ Eₕ/bohr; 0.10 cm⁻¹, IR intensities 3·10⁻⁵ (relative) |
| NH₃ with the atoms in another order against the built-in NH₃ (energy, analytic frequencies, species, G) | 3·10⁻¹³ Eₕ, 10⁻⁹ cm⁻¹ |
| H₂O (H, O, H) CCSD/aug-cc-pVDZ opt+freq against the built-in H₂O | energy identical to 10⁻¹⁰ Eₕ; wavenumbers within 0.1 cm⁻¹, IR intensities within 10⁻⁴ km/mol |
| Point groups and symmetry numbers of 18 molecules (C1, Cs, C2v, C2, C3v, D3h, Td, D2h, D2d, D3d, C3h, D4h, D6h, Oh, D∞h, C∞v) | all correct |

### Sextuple-zeta basis sets and MP2 energies (version 29.0)

ΨLab 29.0 adds cc-pV6Z, aug-cc-pV6Z, cc-pCV6Z and aug-cc-pCV6Z, whose heavier elements have i functions (l = 6).

| Set | Elements | H₂O | Source |
|---|---|---|---|
| cc-pV6Z | H, He, Be, B–Ne, Al–Ar | 322 functions | Basis Set Exchange |
| aug-cc-pV6Z | H, He, B–Ne, Al–Ar | 443 | Basis Set Exchange |
| cc-pCV6Z | (H, He,) B–Ne, Al–Ar | 412 | Al–Ar: ccRepo; B–Ne: cc-pV6Z and the core functions of the EMSL library |
| aug-cc-pCV6Z | (H, He,) B–Ne, Al–Ar | 533 | cc-pCV6Z and the diffuse functions of aug-cc-pV6Z |

- **No sextuple-zeta set is published for Li, Na and Mg**, and only cc-pV6Z for Be. ΨLab refuses these elements and names the
  set to use instead, e.g. cc-pV5Z for LiH.
- **The core functions of B–Ne (cc-pCV6Z) have not been printed in a journal.** The EMSL library cites them as "to be published"
  (B–F: Wilson and Dunning; Ne: Feller). The output says so. All sources and checks: [`basis/README.md`](basis/README.md).
- **Sc–Zn in cc-pV5Z and aug-cc-pV5Z**, which also need i functions, are available now.
- **Integrals.** The recurrences are general in l, so only the limits of the tables changed; the integrals of all other sets are
  the same to the last bit. Precision: the recurrences lose digits for two shells of high l on different atoms. A single integral
  of two pairs of i shells can deviate by 10⁻⁹ (h: 6 · 10⁻¹¹, g: 2 · 10⁻¹²; found with extended precision). Energies and gradients are
  not affected: N₂/cc-pV6Z (Hartree–Fock) agrees with PySCF within 10⁻¹² E_h and 6 · 10⁻¹¹ E_h/bohr, its MP2 energy within 2 · 10⁻¹⁰ E_h (SCF
  converged to 10⁻⁹).
- **MP2 energies** (`mp2_energy.cpp`). The spin-orbital engine and the string-based code keep all molecular integrals; H₂O would need
  15.7 GB in cc-pV5Z and about 100 GB in cc-pV6Z. The MP2 energy code computes only (ia|μν) with one occupied orbital i, for as many i as fit into the memory limit, and
  repeats the pass over the integrals for the others. The energy is E⁽²⁾ = Σ |f_ia|² / D_ia + ¼ Σ |⟨ij||ab⟩|² / D_ijab in
  semicanonical orbitals, the same as in the other codes, for RHF, UHF and ROHF (there with the single excitations). There are no
  iterations. The analytic gradients and Hessians of MP2 use the two other codes; where these do not fit into `fci_memory`, the derivatives
  are numerical, from the energies.

Time and memory (4 threads, 2.1 GHz x86-64, integrals recomputed in every iteration, without the stability check):

| H₂O | Functions | Time | Memory | Energy |
|---|---|---|---|---|
| MP2/cc-pV5Z (refused until 28.0) | 201 | 42 s (Hartree–Fock 35 s) | 229 MB | −76.3958609715 E_h |
| MP2/cc-pV6Z | 322 | 4.8 min (Hartree–Fock 3.9 min) | 900 MB | −76.4053241765 E_h |
| CCSD/cc-pV6Z | 322 | 17 min | 2.2 GB | −76.4059725400 E_h |
| MP2/aug-cc-pV6Z | 443 | 15 min (Hartree–Fock 13 min) | 2.0 GB | −76.4063121606 E_h |

- The stability check of the SCF solution (`scf_stability = check`, the default) is estimated to take about twice as long as the
  Hartree–Fock calculation itself in such large sets; `scf_stability = off` leaves it out.
- Sc–Zn have long contractions: Hartree–Fock of a Zn atom takes 13 min in cc-pV5Z (cc-pVQZ: 3.4 min).
- **Estimates** (4 threads): the announced time of these calculations is 1.2 to 1.8 times the real one for H₂O and 0.7 times for Zn/cc-pV5Z; the
  announced memory is within 12 % for MP2 and a third too high for CCSD.

**Verification** (`psilab_sextuple_tests`, and `psilab_sextuple_long_tests` with the label `long`; `reference/pyscf_sextuple_reference.py`):

| Check | Result |
|---|---|
| Integrals with every l up to 6 against PySCF; first and second derivatives with s to i functions on three atoms against finite differences | ≤ 10⁻⁹ |
| Values of the basis functions of N/aug-cc-pV6Z against PySCF | 7 · 10⁻¹⁶ |
| 27 energies against PySCF with the same files: He, Be, B, N, Ne, S, Ar, Sc³⁺, Zn, H₂, BH, HF, HCl, N₂, H₂O (RHF, UHF, ROHF) | HF ≤ 5 · 10⁻¹¹ E_h, MP2 and CCSD ≤ 2 · 10⁻¹⁰ E_h |
| Analytic gradients of BH and N₂ (HF) and H₂ (HF, CCSD) against PySCF | ≤ 5 · 10⁻¹⁰ E_h/bohr |
| Hartree–Fock Hessians of BH and H₂ against PySCF | ≤ 3 · 10⁻¹⁰ E_h/bohr² |
| Hartree–Fock energies from 5Z to 6Z: H, He, B–Ne and Al–Ar in cc-pVXZ and aug-cc-pVXZ, B and Ne in the core-valence sets | fall by 4 to 291 · 10⁻⁶ E_h |
| Exact energy of H₂ at 1.4 bohr (two electrons: Full-CI = CCSD) in cc-pVQZ, cc-pV5Z, cc-pV6Z | 6.8, 2.5 and 1.3 · 10⁻⁴ E_h above it |
| MP2 energies against the spin-orbital engine and the string-based code (nine cases, one and several passes) | 5 · 10⁻¹² E_h |
| The files: elements, contractions, the rule for the diffuse functions, the valence functions of cc-pV6Z in cc-pCV6Z | exact |

References (every DOI checked at Crossref; the abstract of Wilson and Dunning read in the original):

```bibtex
@article{Wilson_1996,
	doi       = {10.1016/S0166-1280(96)80048-0},
	title     = {Gaussian basis sets for use in correlated molecular calculations. {VI}. Sextuple zeta correlation consistent basis sets for boron through neon},
	author    = {Wilson, Angela K. and van Mourik, Tanja and Dunning, Thom H.},
	publisher = {Elsevier},
	journal   = {Journal of Molecular Structure: THEOCHEM},
	year      = {1996},
	volume    = {388},
	issue     = {},
	pages     = {339--349},
	url       = {https://doi.org/10.1016/S0166-1280(96)80048-0}
}

@article{Peterson_1994,
	doi       = {10.1063/1.466884},
	title     = {Benchmark calculations with correlated molecular wave functions. {IV}. The classical barrier height of the {H}+{H$_2$}→{H$_2$}+{H} reaction},
	author    = {Peterson, Kirk A. and Woon, David E. and Dunning, Thom H.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {1994},
	volume    = {100},
	issue     = {10},
	pages     = {7410--7415},
	url       = {https://doi.org/10.1063/1.466884}
}

@article{vanMourik_1999,
	doi       = {10.1080/00268979909482990},
	title     = {Benchmark calculations with correlated molecular wavefunctions. {XIII}. Potential energy curves for {He$_2$}, {Ne$_2$} and {Ar$_2$} using correlation consistent basis sets through augmented sextuple zeta},
	author    = {van Mourik, Tanja and Wilson, Angela K. and Dunning, Thom H.},
	publisher = {Informa UK Limited},
	journal   = {Molecular Physics},
	year      = {1999},
	volume    = {96},
	issue     = {4},
	pages     = {529--547},
	url       = {https://doi.org/10.1080/00268979909482990}
}

@article{vanMourik_2000,
	doi       = {10.1002/(SICI)1097-461X(2000)76:2<205::AID-QUA10>3.0.CO;2-C},
	title     = {Gaussian basis sets for use in correlated molecular calculations. {VIII}. Standard and augmented sextuple zeta correlation consistent basis sets for aluminum through argon},
	author    = {van Mourik, Tanja and Dunning, Thom H.},
	publisher = {Wiley},
	journal   = {International Journal of Quantum Chemistry},
	year      = {2000},
	volume    = {76},
	issue     = {2},
	pages     = {205--221},
	url       = {https://doi.org/10.1002/(SICI)1097-461X(2000)76:2<205::AID-QUA10>3.0.CO;2-C}
}

@article{Prascher_2011,
	doi       = {10.1007/s00214-010-0764-0},
	title     = {Gaussian basis sets for use in correlated molecular calculations. {VII}. Valence, core-valence, and scalar relativistic basis sets for {Li}, {Be}, {Na}, and {Mg}},
	author    = {Prascher, Brian P. and Woon, David E. and Peterson, Kirk A. and Dunning, Thom H. and Wilson, Angela K.},
	publisher = {Springer},
	journal   = {Theoretical Chemistry Accounts},
	year      = {2011},
	volume    = {128},
	issue     = {1},
	pages     = {69--82},
	url       = {https://doi.org/10.1007/s00214-010-0764-0}
}

@article{Hill_2010,
	doi       = {10.1063/1.3308483},
	title     = {Correlation consistent basis sets for molecular core-valence effects with explicitly correlated wave functions: The atoms {B}--{Ne} and {Al}--{Ar}},
	author    = {Hill, J. Grant and Mazumder, Shivnath and Peterson, Kirk A.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {2010},
	volume    = {132},
	issue     = {5},
	pages     = {054108},
	url       = {https://doi.org/10.1063/1.3308483}
}

@article{Woon_1995,
	doi       = {10.1063/1.470645},
	title     = {Gaussian basis sets for use in correlated molecular calculations. {V}. Core-valence basis sets for boron through neon},
	author    = {Woon, David E. and Dunning, Thom H.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {1995},
	volume    = {103},
	issue     = {11},
	pages     = {4572--4585},
	url       = {https://doi.org/10.1063/1.470645}
}

@book{Wilson_1997,
	doi       = {},
	author    = {Wilson, Angela K. and Dunning, Thom H.},
	title     = {Sextuple Zeta Core-valence Correlation Consistent Basis Sets: Benchmark Calculations Near the Complete Basis Set Limit. Abstract in: Eighteenth Annual West Coast Theoretical Chemistry Conference: Book of Abstracts, April 9--11, 1997},
	publisher = {Ernest Orlando Lawrence Berkeley National Laboratory},
	address   = {Berkeley, California},
	isbn      = {},
	series    = {LBNL-40103},
	edition   = {},
	year      = {1997},
	volume    = {},
	pages     = {},
	biburl    = {https://www.osti.gov/biblio/475603}
}

@article{Feller_1996,
	doi       = {10.1002/(SICI)1096-987X(199610)17:13<1571::AID-JCC9>3.0.CO;2-P},
	title     = {The role of databases in support of computational chemistry calculations},
	author    = {Feller, David},
	publisher = {Wiley},
	journal   = {Journal of Computational Chemistry},
	year      = {1996},
	volume    = {17},
	issue     = {13},
	pages     = {1571--1586},
	url       = {https://doi.org/10.1002/(SICI)1096-987X(199610)17:13<1571::AID-JCC9>3.0.CO;2-P}
}

@article{Schuchardt_2007,
	doi       = {10.1021/ci600510j},
	title     = {Basis Set Exchange: A Community Database for Computational Sciences},
	author    = {Schuchardt, Karen L. and Didier, Brett T. and Elsethagen, Todd and Sun, Lisong and Gurumoorthi, Vidhya and Chase, Jared and Li, Jun and Windus, Theresa L.},
	publisher = {American Chemical Society},
	journal   = {Journal of Chemical Information and Modeling},
	year      = {2007},
	volume    = {47},
	issue     = {3},
	pages     = {1045--1052},
	url       = {https://doi.org/10.1021/ci600510j}
}

@article{Pritchard_2019,
	doi       = {10.1021/acs.jcim.9b00725},
	title     = {New Basis Set Exchange: An Open, Up-to-Date Resource for the Molecular Sciences Community},
	author    = {Pritchard, Benjamin P. and Altarawy, Doaa and Didier, Brett and Gibson, Tara D. and Windus, Theresa L.},
	publisher = {American Chemical Society},
	journal   = {Journal of Chemical Information and Modeling},
	year      = {2019},
	volume    = {59},
	issue     = {11},
	pages     = {4814--4820},
	url       = {https://doi.org/10.1021/acs.jcim.9b00725}
}

@article{Balabanov_2005,
	doi       = {10.1063/1.1998907},
	title     = {Systematically convergent basis sets for transition metals. {I}. All-electron correlation consistent basis sets for the 3d elements {Sc}--{Zn}},
	author    = {Balabanov, Nikolai B. and Peterson, Kirk A.},
	publisher = {AIP Publishing},
	journal   = {The Journal of Chemical Physics},
	year      = {2005},
	volume    = {123},
	issue     = {6},
	pages     = {064107},
	url       = {https://doi.org/10.1063/1.1998907}
}
```

### Pople and def2 basis sets (version 14.0)

ΨLab 14.0 adds 25 basis sets to the eight correlation-consistent ones; with STO-nG (15.0) and the cc-pVXZ
and cc-pCVXZ sets (16.0) and the sextuple-zeta sets (29.0) the library (`basis_set_library()` in `basis.cpp`) has 48 sets in eight
families:

| Family | Sets | Function types | Elements (ΨLab) |
|---|---|---|---|
| Pople STO-nG (15.0) | STO-1G, STO-2G, STO-3G | s and p (STO-2G, STO-3G also spherical d) | STO-1G: H–Ca; STO-2G, STO-3G: H–Xe |
| Pople 6-31G | 6-31G, 6-31G\*, 6-31+G, 6-31+G\*, 6-31+G\*\*, 6-31++G\*, 6-31++G\*\* | Cartesian d (6D), spherical f (7F) | 6-31G, 6-31G\*: H–Kr; the diffuse sets H–Ar |
| Pople 6-311G | 6-311G, 6-311G\*, 6-311+G, 6-311+G\*, 6-311+G\*\*, 6-311++G\*, 6-311++G\*\*, 6-311++G(2d,2p), 6-311++G(3df,3pd) | spherical (5D, 7F) | 6-311G, 6-311G\*: H–Ca, Ga–Kr, I; 6-311+G…: H–Ca; 6-311++G…: H, Li–Ca; (3df,3pd): H, Li–Ar |
| Karlsruhe def2 | def2-SVP, def2-mTZVP, def2-mTZVPP, def2-TZVP, def2-TZVPP, def2-TZVPPD, def2-QZVP, def2-QZVPP, def2-QZVPPD | spherical (5D, 7F) | H–Rn (TZVPPD, QZVPPD: H–La, Hf–Rn; mTZVP, mTZVPP also Th–Lr), with ECPs from Rb on |
| Dunning (16.0) | cc-pVDZ … cc-pV6Z | spherical | H–Ar, Ca–Kr (6Z: H, He, Be, B–Ne, Al–Ar) |
| Dunning | aug-cc-pVDZ … aug-cc-pV6Z | spherical | H–Ar, Sc–Kr (not K, Ca; 6Z: H, He, B–Ne, Al–Ar) |
| Dunning core-valence (16.0) | cc-pCVDZ … cc-pCV6Z | spherical | Li–Ar, Ca (5Z: B–Ar, Ca; 6Z: B–Ne, Al–Ar; H, He: cc-pVXZ) |
| Dunning core-valence | aug-cc-pCVDZ … aug-cc-pCV6Z | spherical | Li–Ar (5Z: B–Ar; 6Z: B–Ne, Al–Ar; H, He: aug-cc-pVXZ) |

- **Names**: any case; Gaussian's notation for the Pople polarisation functions, `6-31G(d)` =
  6-31G\*, `6-31+G(d,p)` = 6-31+G\*\*, `6-311++G(d,p)` = 6-311++G\*\*; `def2SVP` = def2-SVP. The
  files use Psi4's names (`+` → p, `*` → s, `(`, `,`, `)` → `_`: `6-31pgss.gbs`,
  `6-311ppg_3df_3pd_.gbs`).
- **Cartesian d functions (6D)**: the six d functions x², xy, xz, y², yz, z² (each normalised; their
  span contains the five spherical d functions and the s-type combination r²) of every d shell of
  the 6-31G family, as Gaussian uses these sets by default and as the Basis Set Exchange marks them.
  `Shell::pure` is false for such a shell; its output transform (`cartesian_transform(l)`) is the
  diagonal of the factors √[(2l−1)!! / ((2i−1)!! (2j−1)!! (2k−1)!!)] that normalise x^i y^j z^k
  (the contraction coefficients carry the normalisation of x^l). Every integral (one-electron,
  electron repulsion, dipole), every derivative integral (first and second derivatives, so the
  analytic gradients and Hessians of all methods), the orbital values and the output go through the
  shell's transform, so nothing else changes. The f functions of 6-31G\* (Sc–Zn) remain spherical,
  as in Gaussian (6D 7F). The BSE marks the Na–Ar d functions of 6-311G\* Cartesian (they come from
  the McLean–Chandler sets); Gaussian, and ΨLab, use the whole 6-311G family with 5D.
- **Elements**: each file holds every element for which the BSE defines the set (the Pople sets up
  to Kr, 6-311G and 6-311G\* also I; the def2 sets with their ECPs, below). A molecule with an
  element outside a set is refused with the elements the set covers (e.g. "6-311++G\*\* is not
  available for He: ΨLab has it for H, Li-Ca"). def2-QZVP and def2-QZVPP are
  identical for H–Ne and Al–Ar (they differ for Na, Mg, K–Kr), so they give the same results for
  the built-in molecules.

Number of basis functions (6D for the 6-31G family):

| | H₂ | HeH⁺ | LiH | H₂O | NH₃ | H₂O₂ |
|---|---|---|---|---|---|---|
| 6-31G | 4 | 4 | 11 | 13 | 15 | 22 |
| 6-31G\* | 4 | 4 | 17 | 19 | 21 | 34 |
| 6-31+G\*\* | 10 | 10 | 24 | 29 | 34 | 48 |
| 6-31++G\*\* | 12 | 12 | 25 | 31 | 37 | 50 |
| 6-311G\* | 6 | 6 | 21 | 24 | 27 | 42 |
| 6-311++G\*\* | 14 | – | 29 | 36 | 43 | 58 |
| 6-311++G(3df,3pd) | 36 | – | 57 | 75 | 93 | 114 |
| def2-SVP | 10 | 10 | 14 | 24 | 29 | 38 |
| def2-TZVP | 12 | 12 | 20 | 43 | 49 | 74 |
| def2-TZVPPD | 34 | 34 | 39 | 74 | 88 | 114 |
| def2-QZVPPD | 66 | 66 | 68 | 132 | 162 | 198 |

(all sets: [`basis/README.md`](basis/README.md)).

#### Effective core potentials (14.0)

Beyond Kr the def2 sets are valence basis sets for the Stuttgart–Cologne pseudopotentials (the
def2-ECP): 28 core electrons for Rb–Xe, 46 for Cs–La, 28 with the 4f shell in the valence for
Ce–Lu, 60 for Hf–Rn. The files hold them in Gaussian's ECP format (`I-ECP 3 28`, then the local
part U_L and U_l − U_L for l < L, each a sum of terms c·exp(−a r²)). For def2-mTZVP and
def2-mTZVPP, which the BSE gives without ECPs, ΨLab attaches the def2-ECP (Rb–Rn: their valence
bases are those of def2-TZVP, the same largest exponents) and the small-core ECP60MWB of the
actinides (Th–Lr: their (14s13p10d8f1g)/[10s9p5d4f1g] valence basis is the Cao–Dolg segmented set
of ECP60MWB, Turbomole's def-TZVP), as ORCA uses these sets; the files say so in their header.

- **Integrals** (`ecp.cpp`): ⟨a|U|b⟩ for Cartesian shells up to l = 9. The local part (a Gaussian in
  r about the ECP centre C) is a three-centre overlap (Obara–Saika). For a projected part, the
  angular projection of a shell function onto Y_lm on the sphere of radius r about C follows from
  the binomial expansion of (r − a)^c (a = A − C) and the expansion of exp(2α r a·r̂) in modified
  spherical Bessel functions; the angular integrals ∫ Y_λμ Y_lm x^p y^q z^s are exact (polynomials
  on the sphere), the radial integral of the two projections times exp(−ζ r²) r² is a 64-point
  Gauss–Legendre quadrature over ±9 widths about the peak of each Gaussian product (64 against 160
  points: 3.5e-14 relative). Scaled Bessel functions e^−x i_n(x): series, Miller's downward and
  upward recurrence by range.
- **Nuclear charges and derivatives**: the atom carries its ECP (`Atom::ecp`, set by `attach_ecps`
  when the basis is built); the electrons see Z less the core electrons (electron count, nuclear
  repulsion, dipoles, Mulliken charges). The ECP is part of the nuclear attraction of its atom, so
  every first and second derivative — with respect to the shell centres through the component
  shells, with respect to C by translational invariance — and hence every analytic gradient,
  Hessian, CPHF and response equation includes it.
- **Reports**: the molecule ("HI, 26 electrons (and 28 core electrons in ECPs)"), the basis block
  (`I def2-SVP (10s7p6d) -> [4s4p2d] 26 functions, ECP28`) and, in the appendix, the potential in
  full; JSON `molecule.coreElectrons`, `basis.atoms[].ecp`, `orbitals.atoms[].ecp`.

**Verification** (`psilab_basis_tests`; `reference/pyscf_ecp_reference.py` in CI; PySCF with the
same files, basis functions and ECPs):

| Check | Result |
|---|---|
| RHF energies: HI in def2-SVP, TZVP, QZVPP (h functions), TZVPPD, mTZVP; Xe/def2-QZVPP; CsF (ECP46); AuH (ECP60); PbO; ICl; LuF₃ (lanthanide ECP28, projectors up to g); ThO₂/def2-mTZVPP (ECP60MWB); HI/6-311G\* all-electron | ≤ 1.7·10⁻¹¹ Eₕ |
| CCSD(T)/def2-SVP of HI | 4·10⁻¹¹ Eₕ |
| Analytic RHF gradients (HI, CsF, PbO, LuF₃), CCSD gradient of HI | ≤ 3.3·10⁻¹⁰ Eₕ/bohr |
| RHF Hessians of HI and PbO | ≤ 3.4·10⁻¹⁰ Eₕ/bohr² |
| Analytic CCSD(T) Hessian of HI with ECP against 4-point differences of analytic gradients; dipole derivatives | 9.9·10⁻¹¹ Eₕ/bohr²; 3.8·10⁻¹⁰ e |
| AuH, PbO turned and shifted: energy unchanged | 4·10⁻¹³ Eₕ |
| e^−x i_n(x) against closed forms and the recurrence, every range | ≤ 3.3·10⁻¹⁴ |

**SCF guess (14.0)**: the SCF starts from the superposition of atomic densities (SAD) — for each
element (and ECP) an SCF of the neutral atom in its basis functions, filling the orbitals by
energy with the electrons of the last, partly filled group of degenerate orbitals spread evenly
over it, damped — instead of the core-Hamiltonian orbitals (`RHFOptions::guess = "core"`), which
left CsF, LuF₃ and ThO₂ unconverged after 300 iterations; with SAD they converge in 11–16.
Optimisations and finite differences still start from the orbitals of the previous geometry.

**Verification of the Pople and def2 sets up to Kr** (`psilab_basis_tests`; `reference/pyscf_basis_sets_reference.py` in CI; PySCF with
`cart=True` for the 6-31G family, the 6D 7F case of Zn from PySCF's Cartesian integrals transformed
to spherical f functions):

| Check | Result |
|---|---|
| RHF energies of H₂O in all 25 sets | ≤ 6.3·10⁻¹³ Eₕ |
| RHF energies of LiH, NH₃, CH₄, HCl (6D in 6-31G\*, 5D in 6-311G\*), KH (6-31G: Cartesian valence d), CaH₂, ZnH₂ (6-31G\*: 6D 7F; def2-TZVPP: g functions), HBr, HeH⁺ | ≤ 2.3·10⁻¹² Eₕ |
| CCSD(T) energies (H₂O 6-31G\* and def2-SVP, NH₃ 6-311++G\*\*) | ≤ 7·10⁻¹¹ Eₕ |
| Analytic RHF gradients (6-31+G\*\*, HCl 6-31G\*, def2-TZVP), analytic CCSD/6-31G\* gradient | ≤ 7.6·10⁻¹⁰, 3.1·10⁻⁹ Eₕ/bohr |
| RHF/6-31G\* Hessian, dipole moment, orbital energies, HOMO and LUMO values at points | 7.9·10⁻¹⁰ Eₕ/bohr², ≤ 3·10⁻⁹ |
| Analytic Hessians (RHF, CCSD/6-31+G\*, CCSD(T)/6-31G\*, Full-CI LiH/6-31G\*) against 4-point differences of analytic gradients; dipole derivatives | ≤ 1.1·10⁻⁹ Eₕ/bohr²; ≤ 1.4·10⁻⁸ e |
| Cartesian d of O: ⟨xx\|xx⟩ = ⟨xy\|xy⟩ = 1, ⟨xx\|yy⟩ = 1/3, ⟨xx\|xy⟩ = 0; unit diagonal of S in all sets | ≤ 2·10⁻¹⁵ |
| Integral-direct against stored-integral RHF (6-31++G\*\*) | 10⁻¹³ Eₕ |

## App sources

The SwiftUI sources of ΨLab are in `app/PsiLab/`, the app icon in `app/PsiLab/Assets.xcassets`
(regenerated by `app/icon/make_icon.py`, master image `app/icon/AppIcon-1024.png`), and the
XcodeGen project spec in `xcode/project.yml`; the unit tests are in `app/PsiLabTests`, the UI smoke test is
`xcode/ci/ui_smoke.sh`. See [`app/SETUP.md`](app/SETUP.md) for building.

## Continuous integration

- **When the workflows run** (28.0, B4): `backend.yml` and `app.yml` run on a push to `main`, on a
  pull request to `main` (it builds the merge with `main`) and by hand (*Run workflow*); a push to
  another branch starts nothing, and a tag push neither. `app.yml` runs only when `app/`,
  `backend/`, `third_party/`, `xcode/` or `app.yml` changed. A newer push to a pull request cancels
  its running build; on `main` a running build is not cancelled.
- **Actions** are pinned by commit SHA, with the version as a comment (`@<sha> # v7.0.1`), and run
  on Node 24. `.github/dependabot.yml` proposes newer versions once a week (Monday 06:00,
  Europe/Budapest) in one pull request.
- `.github/workflows/backend.yml` builds the C++ backend and runs its tests on `ubuntu-latest`
  (Python 3 + NumPy regenerate the expected reports and verify they are unchanged). A second job
  installs PySCF and recomputes the stored integral and RHF reference values (a third, in
  parallel, the SCF stability references at 1–4 threads). A macOS job (`macos-26`, Apple clang,
  Accelerate) builds the backend and `psilab`, runs all tests, installs `psilab` and runs an
  optimisation + frequencies + single-point job with it, with the basis-set files taken from the
  installed copy. After the tests, the Linux and the macOS job print the largest deviation of the
  SO engine from its brute-force reference energies (`largest |PsiLab - reference|`, from
  `psilab_so_tests`; a notice on the run and a line in the job summary).
- **rhf-full**, the job with every RHF case up to 341 basis functions, every Full-CI case and the
  large gradient and job cases, then the tests of the ctest label `long` (about 1.4 h: 82.7 min
  in run 697 of 18 Dec 2026 for 28.0, 23.3 min of it the long tests; the runner of 7 Dec took 1.7
  times as long for the same steps, which would make about 2.4 h of the job's limit of 3 h), runs
  by hand with the input *full* and **once a week on `main`**: Monday 00:17 UTC, i.e. 01:17 CET in winter and 02:17 CEST in summer
  (Europe/Budapest). The scheduled run runs this job and the two sanitizer jobs (28.0, B9); the
  other jobs ran for the same commit on its push to `main`. A failed scheduled run is shown under *Actions* ▸ *backend*; GitHub
  notifies the user who last changed the `cron` line of `backend.yml` (or who re-enabled the
  schedule), by e-mail if *Settings* ▸ *Notifications* ▸ *Actions* asks for failed workflows.
  GitHub disables the schedule of a public repository after 60 days without activity in it;
  *Actions* ▸ *backend* ▸ *Enable workflow* turns it on again.
- `.github/workflows/app.yml` builds the universal ΨLab app on a `macos-26` runner (XcodeGen +
  Xcode), checks that the basis-set files are inside the bundle, runs a UI smoke test in four parts
  (`xcode/ci/ui_smoke.sh`: the analytic solutions, H₃⁺ from the sidebar and nuclear motion; HeH⁺, menus,
  H₂, LiH and H₂O, coupled cluster, jobs, scans and transition states; orbitals, custom molecules, Hessians,
  3D viewer, opened output files and basis sets; open shells, the start-up window, geometries and the
  nuclear-motion example): launch, all
  tabs, potential-curve scans, menus, light and dark appearance; H₂O RHF, LiH Full-CI, an H₂ curve,
  the refused Full-CI of H₂O, a long-calculation warning, H₂O CCSD(T), the open method menu, LiH
  CCSDT and the refused CCSDTQ of H₂O/aug-cc-pVTZ; for 5.0 the open job menu, an H₂O RHF
  optimisation, LiH CCSD(T) frequencies and thermochemistry, H₂O optimisation + frequencies with
  a CCSD(T)/aug-cc-pVTZ single point, the Output tab while a job runs, Cancel and the refused
  CCSDTQ frequencies of H₂O; for 6.0 the molecule of the optimisation steps, still and while
  *Play steps* runs, and the animated normal modes of LiH and H₂O (two captures 0.3 s apart must
  differ; a few screenshots are printed into the log as small JPEGs); for 7.0 HeH⁺ Full-CI/aug-cc-pVTZ
  optimisation + frequencies, the relaxed torsion scan of H₂O₂ (also played), the transition
  states of NH₃ and H₂O₂ (CalcAll), the scan settings of NH₃, the refused TS search of LiH; for 8.0
  the orbitals (isosurfaces of the H₂O HOMO and LUMO, a contour plot of NH₃, the natural orbitals of
  HeH⁺ Full-CI, the Szabo–Ostlund orbitals of HeH⁺). The calculations are selected with launch arguments
  `-psilabMolecule`, `-psilabBasis`, `-psilabMethod`, `-psilabJob`, `-psilabSPMethod`,
  `-psilabSPBasis`, `-psilabR` (Å), `-psilabAngle`, `-psilabROO` (Å), `-psilabDihedral`,
  `-psilabScan`, `-psilabScanStart`, `-psilabTSHessian`, `-psilabEigenTest`, `-psilabTab`,
  `-psilabOrbital`, `-psilabOrbitalSet`, `-psilabOrbitalView`, `-psilabIsovalue`,
  `-psilabAutoRun`, `-psilabPlaySteps`, `-psilabStructure`, `-psilabStructureName` and
  `-psilabSaveOptimized`, `-psilabHessian` and `-psilabInitialHessian`, `-psilabCharge`,
  `-psilabMultiplicity`, `-psilabReference`, `-psilabFCIIrrep`, `-psilabFCIAlgorithm`, `-psilabSCFAlgorithm`,
  `-psilabSCFFallback`, `-psilabOptHessian`, `-psilabRecalcFC` and `-psilabGEDIIS`,
  `-psilabCalculation nuclear` with `-psilabNuclearNs1`, `-psilabNuclearNp`, `-psilabNuclearJmax`,
  `-psilabNuclearLevels`, `-psilabNuclearSolver` and others of this prefix, `-psilabExact`,
  `-psilabShell` and `-psilabPhi`, (13.0) `-psilabOpenOutput` (opens an output file at launch,
  without a calculation; the app is sandboxed, so the path must lie in its container: the smoke test
  copies the example output of H₂O CCSD opt+freq there and shows its Summary, Optimisation,
  Frequencies and Orbitals pages), (17.0) `-psilabSzaboOstlund` (HeH⁺ in STO-nG as the
  Szabo–Ostlund calculation; without any `-psilab…` argument the app opens with the hydrogen atom)
  and the viewer settings `-viewer3D.*` (12.0). The screenshots are taken on the runner's 1024-pt-wide screen,
  where the window has its minimum width of 1000 pt. The workflow then publishes the **ΨLab-app** download.
- **Unit tests** (28.0, review of 27.0, R-14): `app/PsiLabTests` is an XCTest bundle hosted by the
  app (`@testable import PsiLab`). `app.yml` builds it (`xcodebuild build-for-testing`, Debug) and
  runs it (`test-without-building`) before the Release build and the UI smoke test; a failing test
  fails the job. The tests cover the request that `currentInput` sends for every molecule, job,
  method and reference (presets send no potential-curve R), the checks made before a run (spin,
  RHF for an open shell, scan, refused Full-CI), the decoding of backend JSON, `MoleculeStore` (a corrupt or foreign
  Molecules.json is kept, copied to `Molecules-unreadable-<time>.json` and reported, R-23), the
  formatting of numbers, units and Full-CI labels, and the exact energies (reduced mass, Dirac
  Ar¹⁷⁺). The backend JSON fixtures in `app/PsiLabTests/Fixtures` are made with the CLI:
  `bash app/PsiLabTests/Fixtures/regenerate.sh` (builds `psilab-json` if needed; commit the changed
  files together with the backend change that caused them). Since OI-14 the Linux job of
  `backend.yml` regenerates them into a temporary folder (`regenerate.sh --out DIR`) and compares
  them with the committed ones (`compare_fixtures.py`: keys and labels exactly, numbers within
  1e-8 + 1e-8·|x|, orbital coefficients and normal modes up to sign and rotations within degenerate
  levels, angles modulo 360°, a stated tolerance for three ill-conditioned quantities; the report
  and output texts word for word, their numbers through the archive; timings, dates and the program
  string ignored. The fixtures are not bit-identical between GCC 13, GCC 15 and clang). A difference
  fails the job and names the fixture and the key. `app.yml` runs the unit tests with code coverage and
  prints the `xccov` report (OI-15; no threshold).
- **How a release is made** (28.0; `.github/workflows/releases.yml`, job *publish*, and
  `.github/scripts/release-tags.sh`). A release is published from a tag; a push to `main` alone
  publishes nothing.
  1. Set the version on `main`: `MARKETING_VERSION` in `xcode/project.yml` and `kProgramVersion`
     in `backend/include/psilab/jobs.h` (the backend workflow fails when they differ), and the
     build number `CURRENT_PROJECT_VERSION` in `xcode/project.yml` to its major number (28.0 → 28;
     checked since 28.0, OI-06). Write the version's entry under *Versions* as `### <version>`.
     Set the line *Current version* at the top of this README.
  2. Push a tag `v<version>` on that commit of `main` or a later one, e.g.
     `git tag v28.0 <commit> && git push origin v28.0`. The tag may be pushed before the builds of
     the commit have finished.
  3. The workflow publishes the release when, for the tagged commit, the commit is on `main`, the
     tag equals its `MARKETING_VERSION`, and the latest *backend* run and the latest *app* run (push
     runs of `main` and runs started by hand) have both passed. It runs on the tag push and again
     whenever a backend or app run completes, so a tag waits for builds still going. The release
     holds the build of that app run (`PsiLab-<version>.app.zip`, title *ΨLab <version>*) and is
     marked as the latest unless a higher version is already released. Its notes are a paragraph
     on the build (commit, app and backend runs) followed by the section `### <version>` of this
     README at the tagged commit, with relative links made absolute
     (`.github/scripts/release-notes.sh`; 28.0, B6; until 27.0 they only pointed to this section);
     a tag whose README has no such section is refused.
  4. A tag with a suffix, e.g. `v28.0-rc1`, is published the same way as a **prerelease** and is
     never marked as the latest; only its numeric part is compared with `MARKETING_VERSION`.
  5. Otherwise the run fails with a message naming the cause, and nothing is published: a tag
     outside `main` or with another version (delete it with `git push origin :refs/tags/<tag>` and
     push a correct one), or a backend or app run that did not pass (the run is named; re-run it
     if the cause was temporary, otherwise fix `main` and tag a new commit). A release that exists
     is left unchanged; to replace it, delete the release and run *releases* again.
  6. **Expired build**: CI artifacts are kept 90 days, and a run cannot be re-run after 30 days.
     If the app run's artifact has expired, build the commit again with
     `gh workflow run app.yml --ref <tag>` (or *Actions* ▸ *app* ▸ *Run workflow*, *Tags*: the
     tag); when that run has passed, the tag is published. The same applies when the app workflow
     did not run for the commit (it runs only when `app/`, `backend/`, `third_party/`, `xcode/` or
     `app.yml` changed).
  7. *Actions* ▸ *releases* ▸ *Run workflow* with a tag runs the same check by hand (without a
     tag it runs the job *repair* below).
  A macOS job cancelled because no runner was found is re-run after 30 minutes, at most twice
  (attempts 1 and 2; since B4, before once), by
  `.github/workflows/runner-retry.yml` (push runs of `main`, not pull requests; not a run cancelled by a person or by
  a newer run). 23.0–27.0 published instead the first successful app build of `main` with a new
  `MARKETING_VERSION`, without the backend tests, and created its tag; each of those runs is
  listed on the workflow's page (*Publish the build of app run …*). Until 22.0 the app workflow
  published the releases itself, so the releases of 8.0 to 22.0 do not appear among the runs of
  `releases.yml`.
- `.github/workflows/releases.yml`, job *repair*, lists the builds of versions 1.0 to 4.0, 6.0 and 7.0 (CI
  artifacts) and makes their releases hold them. For a tag at the version's commit it creates a
  missing release on the tag, or attaches the build and sets the notes of a release that lacks
  them. It never creates, moves or deletes a tag; a tag that is missing or at another commit is
  reported, and the run fails. It runs when the file changes on `main` or by hand.
- **Tags at older commits.** The workflow token (`GITHUB_TOKEN`) may create or move a tag at an
  older commit only while a *branch* points at a commit with the same workflow files
  (`.github/workflows/`); tags do not count. Otherwise GitHub refuses it with HTTP 403
  (*Resource not accessible by integration*; with `git push`: *refusing to allow a GitHub App to
  create or update workflow … without `workflows` permission*). GitHub does not document this;
  it is what the runs of November 2026 show: v1.0, v2.0 and v4.0 were created while branches
  pointed at commits with their workflow files, v6.0 (`9904c29`) was refused three times although
  the tag v5.0 has the same workflow files and was created at the first try once the branch
  `claude/release-6.0` pointed at `9904c29`, and v7.0 was moved to `c11b1d7`, the tip of
  `claude/fervent-thompson-voh6gk`. To set such a tag:
  1. a branch at the commit: `git push origin <commit>:refs/heads/<name>`, or on github.com open
     `…/tree/<commit>` and create it with the branch menu;
  2. the tag, either by a workflow run (`gh api -X POST repos/<owner>/<repo>/git/refs -f
     ref=refs/tags/v<version> -f sha=<commit>`; to move a tag, `-X PATCH
     …/git/refs/tags/v<version> -f sha=<commit> -F force=true`; the one-off workflow of commit
     `5033893`, run with *Run workflow* on its branch, did this for v6.0 and v7.0) or on
     github.com: *Releases* ▸ *Draft a new release*, tag `v<version>` (*Create new tag on
     publish*), that branch as target, no assets, without *Set as the latest release*;
  3. run `releases.yml`, which attaches the build and the notes. The branch can then be deleted.
- Until 8.0 every build of `main` replaced the release of its
  version: the builds of the 7.0 stages had replaced `v6.0`, and the orbital viewer, merged while
  numbered 7.0, had become `v7.0`. `v6.0` is again the build of 6.0, and `v7.0` is 6.0 with the
  scans, transition states, H₂O₂, NH₃ and HeH⁺ of stages 7.1–7.4 (commit `c11b1d7`), without
  the orbital viewer.

## Version 5.0 in detail (historical)

*A historical record of version 5.0 as released; later versions changed much of it (see
[Versions](#versions)).*

ΨLab 5.0, the version after 4.0, added geometry optimisation,
harmonic frequencies, IR intensities and thermochemistry for H₂, LiH and H₂O, five job types and a
complete output file; HeH⁺ (Szabo–Ostlund) is unchanged (its Hartree–Fock text output is still
identical to `reference/hartree_fock_sto3g.py`).

**Job types** (app: the sidebar's *Job* menu; `psilab`: `job = …`; C API: `"job"`):
1 *energy*; 2 *opt* (geometry optimisation); 3 *freq* (frequencies and thermochemistry at the
input geometry, with a warning if it is not stationary); 4 *opt+freq* (frequencies at the
optimised geometry); 5 *opt+freq+sp* (then a single point with `sp_method` / `sp_basis`, final
U, H, G, A = single-point energy + thermal corrections). Jobs 4 and 5 stop with a message if the
optimisation does not converge. Every step prints the geometry it uses.

**What is analytic and what is numerical**

| Method | Gradient | Hessian | Dipole derivatives (IR) |
|---|---|---|---|
| HF (RHF) | analytic (derivative integrals, energy-weighted density) | analytic (second-derivative integrals, CPHF) | analytic (CPHF) |
| CCSD, CCSD(T) | analytic (Λ equations, relaxed densities, Z-vector) | central differences of analytic gradients along symmetry-adapted internal coordinates (H₂O 6, diatomics 2 gradients) | relaxed dipoles of those gradients |
| Full-CI | analytic (relaxed densities, Z-vector) | as CCSD(T) | as CCSD(T) |
| CCSDT, CCSDTQ | numerical (central differences of energies along internal coordinates: H₂O 4, diatomics 2 energies) | second differences of energies (H₂O 9, diatomics 2) | finite fields μ = −dE/dF (H₂O 10, LiH 4 more energies) |

Correlated methods also differentiate numerically when near-linear dependencies were removed from
the basis or the analytic gradient would not fit into the memory limit, and RHF uses numerical
second derivatives of its analytic gradients then; the output file, the app and the JSON say
which was used and why. CCSDTQ optimisations and frequencies of H₂O are refused (hours per energy
and more than 5 GB); a single point with CCSDTQ in job 5 remains possible where the energy is.

**Verification** (each stage has its own test program, run by `ctest` and in CI; references from
PySCF 2.15 and geomeTRIC by the scripts in `reference/`):

| Stage | What | Result |
|---|---|---|
| 1 | first and second derivative integrals vs finite differences | 7e-10 relative (first); S 1e-11, h 2e-9, ERI 5e-9 (second) |
| 1 | RHF gradient vs finite differences / PySCF (aug-cc-pVDZ … aug-cc-pV5Z) | 2e-10 / 1.2e-10 Eₕ/bohr |
| 1 | RHF Hessian vs PySCF / finite differences; dipole derivatives | 6e-10 / 1e-10 Eₕ/bohr²; 5e-10 e |
| 2 | CCSD, CCSD(T), Full-CI gradients vs finite differences | ≤ 1.7e-10 Eₕ/bohr |
| 2 | vs PySCF (`grad.ccsd`, `grad.ccsd_t`, CASCI) | ≤ 7.5e-10 (CC), 4.9e-9 (Full-CI) |
| 3 | optimised geometries vs PySCF + geomeTRIC (8 cases) | ≤ 8e-6 Å, 6e-4°, 1e-10 Eₕ |
| 4 | RHF wavenumbers vs PySCF analytic Hessian | ≤ 2e-3 cm⁻¹ |
| 4 | thermochemistry vs the formulas evaluated by hand (CODATA 2018) / PySCF `thermo` | 1e-9 Eₕ, 5e-5 J/(mol K) / 3e-6 Eₕ |
| 4 | numerical vs analytic Hessians; relaxed dipoles vs −dE/dF | ≤ 0.05 cm⁻¹; 1e-9 e bohr |
| 5 | all job types through the C API vs PySCF; H₂: CCSD = CCSDT = CCSDTQ = Full-CI; LiH: CCSDTQ = Full-CI (*full* job) | 2e-5 Å, 0.01–0.05 cm⁻¹; 1.5e-9 Å (analytic), 7.4e-6 Å and 0.15 cm⁻¹ (numerical); 6e-12 Eₕ and 2.4e-3 cm⁻¹ |
| 5 | streamed output = final output file; cancellation; refusals; estimates | identical; < 1 ms during an optimisation step |

**Comparison with experiment.** Harmonic constants from optimisations and frequencies with the
largest feasible calculations (all electrons correlated):

| Quantity | ΨLab | Experiment |
|---|---|---|
| H₂ rₑ, Full-CI/aug-cc-pV5Z | 0.741602 Å | 0.74144 Å |
| H₂ ωₑ, Full-CI/aug-cc-pV5Z | 4403.42 cm⁻¹ | 4401.21 cm⁻¹ |
| LiH rₑ, Full-CI/aug-cc-pCVTZ | 1.601196 Å | 1.5949 Å |
| LiH ωₑ, Full-CI/aug-cc-pCVTZ | 1393.36 cm⁻¹ | 1405.65 cm⁻¹ |
| H₂O rₑ, θₑ, CCSD(T)/aug-cc-pVTZ | 0.958852 Å, 104.342° | 0.95782 Å, 104.48° |
| H₂O ω₁ (A₁), ω₂ (A₁), ω₃ (B₂), CCSD(T)/aug-cc-pVTZ | 3838.53, 1641.38, 3942.48 cm⁻¹ | 3832.2, 1648.5, 3942.5 cm⁻¹ |
| same, CCSD(T)/aug-cc-pCVTZ | 3813.59, 1645.52, 3920.97 cm⁻¹ (rₑ 0.960573 Å, θₑ 104.289°) | |
| S°(H₂O, 298.15 K, 1 bar), CCSD(T)/aug-cc-pVTZ | 188.69 J/(mol K) | 188.83 J/(mol K) |

Sources: H₂O harmonic frequencies from the NIST Computational Chemistry Comparison and Benchmark
Database (experimental data); H₂O equilibrium structure from Császár et al., J. Chem. Phys. 122,
214305 (2005) (rₑ = 0.95782 Å, θₑ = 104.48(5)°; the default geometry of ΨLab, 0.9572 Å and
104.52°, is the older, widely quoted value); S°(H₂O) from the NIST-JANAF tables (188.834) and the
CODATA key values for thermodynamics (188.835 ± 0.010); LiH and H₂ spectroscopic constants from
Huber & Herzberg, *Constants of Diatomic Molecules* (1979). The H₂ values (Full-CI in a nearly
complete basis) differ by 2 cm⁻¹ and 2e-4 Å — what the Born–Oppenheimer approximation leaves
out. For LiH and H₂O the differences are those of the basis sets (aug-cc-pCVTZ and aug-cc-pVTZ are
not complete; for H₂O also the missing core-correlating functions in aug-cc-pVTZ) and, for
CCSD(T), of the method. The rigid-rotor, harmonic-oscillator entropy of H₂O is 0.14 J/(mol K)
below the tabulated value, the size of the anharmonic and rotation–vibration contributions it
leaves out.

**Terminal version on macOS**: `psilab` builds with CMake on macOS too, with Apple's Accelerate for
the matrix products; CI builds and tests it on Linux and on macOS (all tests, plus an installed
`psilab` running job 5).

**Not in this version**: analytic gradients of CCSDT and CCSDTQ (they need general-order Λ
equations; the gradients are numerical), analytic Hessians of the correlated methods (numerical
from analytic gradients), analytic correlated gradients with removed near-linear dependencies
(numerical then), transition-state searches, anharmonic frequencies, open-shell molecules.

**Usage**: choose the job in the sidebar's **Job** menu, the method and basis set (and for job 5
the single-point method and basis set), set the starting geometry, temperature, pressure and
convergence, and press **Run**; the *Optimisation*, *Frequencies* and *Output* tabs fill as the
job runs. In the terminal: `job = opt+freq` (see [Terminal version](#terminal-version-linux-and-macos));
`tail -f` follows the output file.
