/*
 * PsiLab C API.
 *
 *   psilab_run(input_json)  runs HF (+ FCI) and returns the result as a JSON string.
 *                          It never throws and never returns NULL except when memory
 *                          is exhausted. Errors are reported in the "error" field.
 *   psilab_free(p)          releases a string returned by psilab_run.
 *
 * Jobs (cancellation and progress of long calculations, thread-safe):
 *   psilab_job_create()          a new job handle;
 *   psilab_run_job(json, job)    like psilab_run; the job may be cancelled from another thread,
 *                               then the result has "error": "calculation cancelled";
 *   psilab_job_cancel(job)       requests cancellation (returns at once);
 *   psilab_job_progress(job, …)  current stage (0 idle, 1 integrals, 2 SCF, 3 integral
 *                               transformation, 4 Full-CI, 5 done, 6 coupled-cluster
 *                               iterations, 7 (T) correction), iteration (for 7: percent
 *                               done), total energy (E_h) and residual (SCF gradient, CI
 *                               residual or largest amplitude change);
 *                               (stages 8-13 of ΨLab 5.0: 8 gradient, 9 Hessian, 10 CPHF,
 *                               11 Lambda equations, 12 geometry optimisation, 13 numerical
 *                               Hessian);
 *   psilab_job_output(job, offset, &total)
 *                               the output file written so far from byte `offset` on (UTF-8,
 *                               free with psilab_free); `total` receives its full length, so
 *                               a reader polls with offset = the total of the previous call;
 *   psilab_job_progress_text(job) one line describing the current step, e.g.
 *                               "Optimisation step 4 · E = -76.0266 E_h · max force 2.1e-3"
 *                               (free with psilab_free);
 *   psilab_job_free(job)         releases the handle (after psilab_run_job has returned).
 *
 * Input keys of ΨLab 5.0 (H2, LiH, H2O): "job" (energy | opt | freq | opt+freq | opt+freq+sp),
 * "spMethod", "spBasis" (opt+freq+sp; default: method and basis), "temperature" (K, 298.15),
 * "pressure" (Pa, 101325), "optConvergence" (normal | tight), "maxSteps" (50). The result adds
 * "job", "optimization", "frequencies", "thermochemistry", "singlePoint" and "output" (the
 * complete output file); see README.
 *
 * Output files (ΨLab 13.0): "output" ends, before the termination banner, with the basis set in
 * full, the molecular orbitals (AO coefficients) and the archive: this result without "output",
 * plus "archive": {"format": 1, "program", "written"}, as ASCII JSON in lines of 100 characters
 * between "@@PSILAB-ARCHIVE-BEGIN 1" and "@@PSILAB-ARCHIVE-END" (psilab::archive_from_output_text
 * in calculation.h joins them); the app opens output files with it.
 *
 * Molecular orbitals (ΨLab 8.0). The result has "orbitals": the atoms, the basis shells and the
 * orbital sets ("sets": RHF canonical orbitals, all occupied and up to 10 virtual ones; Full-CI
 * natural orbitals; for HeH+ in STO-nG the two Szabo-Ostlund orbitals) with their AO
 * coefficients. Pass that object back as text:
 *   psilab_orbital_surface(orbitals, set, orbital, isovalue, max_points, &positive, &negative)
 *                               the isosurfaces psi = +isovalue and psi = -isovalue (bohr;
 *                               normals point out of the lobes, triangles counter-clockwise
 *                               seen from outside) on a grid of at most max_points points
 *                               (0: 400000); release the meshes with psilab_mesh_free;
 *   psilab_orbital_plane(orbitals, set, orbital, origin, u, v, nu, nv, values)
 *                               the orbital at origin + i u + j v (bohr), i < nu fastest, j < nv,
 *                               into values (nu * nv floats).
 * Both return NULL on success, else an error message (free with psilab_free).
 *
 * Custom molecules (ΨLab 9.0). Input "molecule": "custom" with "atoms" (an array of
 * {"symbol", "x", "y", "z"} in angstrom), "charge" (0), "multiplicity" (1; RHF needs a singlet)
 * and "title" (the name of the molecule; may contain LaTeX such as "CO$_2$"). Structure files:
 *   psilab_parse_structure(text, hint)
 *                               reads an XYZ file or a Gaussian input (.gjf/.com) given as text;
 *                               `hint` is "xyz", "gaussian", the file name (its extension decides)
 *                               or NULL/"" (recognised from the text). Returns JSON (free with
 *                               psilab_free): {"error": null or a message, "format", "title",
 *                               "charge", "multiplicity", "hasCharge", "warnings": [...],
 *                               "atoms": [{"symbol", "Z", "x", "y", "z"}] (angstrom)}.
 */
#ifndef PSILAB_API_H
#define PSILAB_API_H

#ifdef __cplusplus
extern "C" {
#endif

char* psilab_run(const char* input_json);
void psilab_free(char* p);

typedef struct psilab_job psilab_job;
psilab_job* psilab_job_create(void);
char* psilab_run_job(const char* input_json, psilab_job* job);
void psilab_job_cancel(psilab_job* job);
void psilab_job_progress(const psilab_job* job, int* stage, int* iteration, double* energy, double* residual);
char* psilab_job_output(const psilab_job* job, long long offset, long long* total);
char* psilab_job_progress_text(const psilab_job* job);
void psilab_job_free(psilab_job* job);

typedef struct psilab_mesh {
    int vertex_count;
    float* positions;   /* 3 per vertex (bohr) */
    float* normals;     /* 3 per vertex, unit */
    int triangle_count;
    int* indices;       /* 3 per triangle */
} psilab_mesh;

char* psilab_orbital_surface(const char* orbitals_json, int set, int orbital, double isovalue, int max_points,
                             psilab_mesh* positive, psilab_mesh* negative);
char* psilab_orbital_plane(const char* orbitals_json, int set, int orbital, const double* origin, const double* u,
                           const double* v, int nu, int nv, float* values);
void psilab_mesh_free(psilab_mesh* mesh);

/* ΨLab 25.0: the analytic hydrogen atom (atomic units, Z = 1, see hydrogen.h). real != 0: the real
 * functions (p_x, p_y, p_z, d_xy, ...), 0: the complex psi_nlm (modulus with the sign of R P_l^|m|;
 * the phase is e^{i m phi}). All return NULL on success, else an error message (free with psilab_free).
 *   psilab_hydrogen_radial(n, l, r, count, out)            R_nl(r) at `count` radii (bohr)
 *   psilab_hydrogen_angular(l, m, real, theta, phi, count, out)
 *                                                         the angular function at `count` directions
 *   psilab_hydrogen_surface(n, l, m, real, density, max_points, &positive, &negative,
 *                          &half_width, &max_density)    the surface |psi|^2 = density in its parts
 *                                                         psi > 0 and psi < 0 (bohr; release with
 *                                                         psilab_mesh_free); the half width of the
 *                                                         grid cube and the largest |psi|^2 on it
 *                                                         (either pointer may be NULL) */
char* psilab_hydrogen_radial(int n, int l, const double* r, int count, double* out);
char* psilab_hydrogen_angular(int l, int m, int real, const double* theta, const double* phi, int count, double* out);
char* psilab_hydrogen_surface(int n, int l, int m, int real, double density, int max_points, psilab_mesh* positive,
                              psilab_mesh* negative, double* half_width, double* max_density);

/* ΨLab 27.0: the hydrogen-like ions (one electron, nuclear charge Z = 1 … 118: H, He+, Li2+, …), as the
 * functions above with Z (E_n = -Z^2/(2n^2), R_nl(Z; r) = Z^{3/2} R_nl(1; Zr); hydrogen.h). */
char* psilab_hydrogenic_radial(double Z, int n, int l, const double* r, int count, double* out);
char* psilab_hydrogenic_surface(double Z, int n, int l, int m, int real, double density, int max_points,
                                psilab_mesh* positive, psilab_mesh* negative, double* half_width, double* max_density);

/* ΨLab 27.0: the exact (Born-Oppenheimer) solution of H2+ in prolate spheroidal coordinates (h2plus.h).
 *   psilab_h2plus(json)  always returns a JSON text (free with psilab_free); "error" is null or a message.
 *                       Input "task": "states" (R, maxN: every state of united-atom n <= maxN, sorted by
 *                       energy, with the LCAO energies of the lecture notes), "curves" (states [{m,q,k}],
 *                       Rmin, Rmax, points: E_total(R), the minima R_e, E_e, D_e, the LCAO curves),
 *                       "functions" (R, m, q, k, phi: X(xi), Y(eta), psi along the axis), "plane" (R, m,
 *                       q, k, phi, uMax, zMax, nu, nz: psi on the plane through the axis); "ZA", "ZB"
 *                       (default 1). phi: "cos", "sin" or "complex" (m != 0).
 *   psilab_h2plus_surface(R, m, q, k, phi (0 cos, 1 sin, 2 complex), density, max_points, ...)
 *                       the surface |psi|^2 = density as psilab_hydrogen_surface (nuclei at z = -+R/2). */
char* psilab_h2plus(const char* input_json);
char* psilab_h2plus_surface(double R, int m, int q, int k, int phi, double density, int max_points,
                            psilab_mesh* positive, psilab_mesh* negative, double* half_width, double* max_density);

char* psilab_parse_structure(const char* text, const char* hint);

/* ΨLab 20.0/21.0: nuclear motion (rovibrational levels of H2(16)O, H2(17)O, H2(18)O, D2(16)O on the
 * CVRQD surfaces; see nuclear_motion.h and README).
 *   psilab_nuclear_run_job(json, job)  runs the calculation (job: progress, cancellation and the
 *                                     output file, as for psilab_run_job; may be NULL). Input keys:
 *                                     "isotopologue", "J", "parityBlock", "radialPoints",
 *                                     "angularPoints", "rCentre", "rHalfWidth" (bohr), "levels",
 *                                     "coordinates" (jacobi | radau; 21.0), "eigenvectors" (bool;
 *                                     21.0), "gaussianStart" (bool; 21.0), "eigensolver" (lanczos |
 *                                     jacobi-davidson | davidson | inverse-power | rayleigh-quotient
 *                                     | dense), "linearSolver" (pcg | minres | chebyshev | bicg),
 *                                     "preconditioner" (ilu | jacobi | none),
 *                                     "eigenvalueTolerance", "residualTolerance",
 *                                     "linearTolerance", "maxIterations", "maxLinearIterations",
 *                                     "jdInnerIterations", "davidsonInnerIterations" (21.0),
 *                                     "subspaceSize", "expectationValues", "threads". The result
 *                                     has "levels" (energy in E_h from the minimum of the surface,
 *                                     residual (null: not known), r1/r2 moments in bohr, theta in
 *                                     degrees, kWeights, 21.0 "wavefunction": cuts and densities
 *                                     as base64 float32 arrays), the grids, the solver history,
 *                                     21.0 "firstSolve"/"lastSolve" (residuals of a linear solve),
 *                                     "startVector", "hasVectors", "exportId" (21.0, for
 *                                     psilab_nuclear_export), "output" (the output file) and
 *                                     "error" (null or a message).
 *   psilab_nuclear_estimate(json)      {"dimension", "nonzeros", "memoryMB", "refusal"}.
 * Both return malloc'ed UTF-8 JSON (free with psilab_free). */
/* 21.0: writes the eigenvalues, eigenvectors and/or Gaussian start vector of the last nuclear-motion
 * result as text: {"exportId" (from its result), "path", "eigenvalues", "eigenvectors",
 * "startVector" (bools)} -> {"error": null or a message, "path"}. */
char* psilab_nuclear_export(const char* request_json);
char* psilab_nuclear_run_job(const char* input_json, psilab_job* job);
char* psilab_nuclear_estimate(const char* input_json);

#ifdef __cplusplus
}
#endif

#endif /* PSILAB_API_H */
