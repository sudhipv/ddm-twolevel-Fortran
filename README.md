# Two-Level Deterministic DDM Solver

## Overview
This repository contains the deterministic High-Performance Uncertainty Quantification (HPUQ) two-level preconditioned conjugate gradient domain decomposition (PCGM-DDM) solver.  The code solves a steady advection-diffusion equation on partitioned meshes using PETSc-based sparse matrices, Neumann-Neumann preconditioners, and MPI for distributed solves.  The workflow is:

1. Build a decomposed mesh with Gmsh and the provided preprocessing utilities.
2. Assemble subdomain matrices/vector directly into PETSc objects.
3. Solve the interface system with a two-level PCGM (or one of the other solvers) and write the global solution in VTK format for visualization.

## Repository Layout
| Path | Purpose |
| --- | --- |
| `src/main.F90` | Entry point: drives preprocessing, calls PETSc solvers, gathers solution, writes `out_deterministic.vtk`. |
| `src/common.F90` | Shared utility routines (mesh IO, VTK writer, BLAS/LAPACK helpers, scatter/gather utilities). |
| `src/myCommon.F90` | Domain-decomposition helpers (restriction/prolongation matrices, coarse weighting, serial PCGM implementation). |
| `src/variationalform.F90` | Defines the weak form, PDE coefficients, forcing, and boundary conditions. |
| `src/PETScAssembly.F90` | Assembles subdomain matrices/vectors directly into PETSc sparse objects. |
| `src/PETScommon.F90` | PETSc helper routines (KSP setup, sequential vector/matrix creation, wrappers). |
| `src/PETScSolvers.F90` | Two-level Neumann-Neumann PCGM implementation plus other PETSc-based solvers. |
| `src/solvers.F90` | Legacy dense/serial DDM solvers (direct, lumped PCGM, etc.). |
| `src/preprocmesh1_AD.F90`, `src/preprocmesh2_AD.F90` | Convert `gmsh.msh` into global/local `.dat` files required by the solver. |
| `meshes/square.geo` | Sample unit-square geometry used by `gmsh`.  `lc` controls mesh resolution. |
| `scripts/generate_data*.sh` | Mesh generation helpers (local and Graham cluster variants). |
| `scripts/run_ddm*.sh` | Execution helpers (local and Graham/SLURM). |
| `makefile`, `makefile_graham` | Example PETSc-aware build configurations. |
| `scripts/clean.sh` | Removes generated mesh/solution artifacts.

## Requirements
- MPI implementation (OpenMPI, MPICH, Intel MPI, etc.).
- PETSc built with Fortran support; both `PETSC_DIR` and `PETSC_ARCH` must be set in the makefile/run scripts.
- BLAS/LAPACK (used via PETSc and directly from Fortran).
- `gfortran` (or compatible) and `make`.
- [Gmsh](https://gmsh.info/) for mesh generation and partitioning with `-part`.
- ParaView (or any VTK viewer) for post-processing.
- Bash shell for the helper scripts.

## Quick Workflow
1. **Generate mesh data**: run `scripts/generate_data.sh` (or the Graham variant) after updating the Gmsh path and the number of partitions (`NP`).
2. **Compile**: adjust `PETSC_DIR/PETSC_ARCH` in the desired makefile and run `make all`.
3. **Execute**: run `scripts/run_ddm.sh` locally or submit `scripts/run_ddm_graham.sh` through SLURM.  The MPI size must match the number of partitions (`NP`).
4. **Inspect results**: open `out_deterministic.vtk` in ParaView.
5. **Reset**: `sh scripts/clean.sh` removes `.dat`, `.msh`, `.vtk`, `.o`, and module/output files.

## Mesh Generation & Preprocessing
- `meshes/square.geo` defines a unit square; change `lc` to refine/coarsen the mesh and edit/add CAD features as needed.
- Edit `NP` and the `gmsh` executable path inside `scripts/generate_data.sh`/`scripts/generate_data_graham.sh`.
- Run the script to:
  ```bash
  sh scripts/generate_data.sh   # creates gmsh.msh and all *.dat files
  ```
  This performs:
  1. `gmsh -2 meshes/square.geo -part $NP -o gmsh.msh` — partitions the mesh.
  2. `gfortran src/preprocmesh1_AD.F90 ...` — extracts global data (`points.dat`, `triangles.dat`, `boundary_nodes.dat`, `dbounds.dat`, etc.).
  3. `gfortran src/preprocmesh2_AD.F90 ...` — creates per-subdomain files such as `points0001.dat`, `meshdim0001.dat`, `bnodes0001.dat`, `cnodes0001.dat`, `rnodes0001.dat`, etc.
- Keep `NP` synchronized with the MPI process count that will be used at runtime; each partition corresponds to a subdomain/Rank.

## Building
1. Export or hard-code your PETSc installation:
   ```make
   PETSC_DIR=/path/to/petsc
   PETSC_ARCH=arch-linux2-c-debug
   ```
2. Build with:
   ```bash
   make all           # uses makefile (local build)
   # or
   make -f makefile_graham all
   ```
3. The resulting executable is `./a.out`.  Modify `COMP`/`COMP_OPS` in the makefile if you need a different compiler or optimization flags.

## Running the Solver
### Local (workstation)
```
sh scripts/run_ddm.sh
```
The script recompiles (via `make all`) and launches `${PETSC_ARCH}/bin/mpiexec -np $NP ./a.out`.  You can also invoke manually:
```
${PETSC_ARCH}/bin/mpiexec -np 50 ./a.out -ksp_converged_reason -ksp_monitor
```
Pass any PETSc KSP options directly on the command line (e.g., `-ksp_rtol`, `-pc_type`, `-log_summary`).

### HPC / Graham cluster
`scripts/run_ddm_graham.sh` is a SLURM batch script that loads the required modules, builds the code, and runs `mpiexec -np 48 ./a.out`.  Update the `#SBATCH` resources, module list, `NP`, and PETSc path so that they match the allocation you request.

## Output & Visualization
- Solver timing and convergence information prints to stdout (one MPI rank reports).
- After the solve, `src/main.F90` gathers the distributed solution and writes `out_deterministic.vtk` (scalar point data) suitable for ParaView:
  ```bash
  paraview out_deterministic.vtk
  ```
- Intermediate `.dat` files capture mesh topology and restriction/prolongation maps; keep them if you plan to reuse the mesh without regenerating it.

## Cleaning & Regeneration
`sh scripts/clean.sh` removes `.msh`, `.dat`, `.vtk`, `.o`, `.mod`, and Fortran executables so you can regenerate everything from scratch.  Be careful: this deletes mesh data needed for reruns.

## Code Organization & Key Modules
- `src/main.F90`: sets solver tolerances, reads mesh partitions, calls `PETSc_detnncpcgm`, then collects and writes the solution.
- `src/common.F90`: file IO for mesh/solution data, VTK writing, BLAS/LAPACK helpers (`invert`, `solve`, `pcgm`, etc.).
- `src/myCommon.F90`: builds restriction matrices (`getRM`, `getRcS`, `getRrS`), weighting matrices (`getBDM`), and corner/remaining-node utilities required by the coarse problem.
- `src/variationalform.F90`: defines the advection-diffusion weak form (`advdiff`) along with boundary/source terms; adjust this file to experiment with different PDEs.
- `src/PETScAssembly.F90`: assembles the block matrices (`PAii`, `PAcc`, `PAic`, ...) directly in PETSc sparse format from each subdomain’s mesh data.
- `src/PETScommon.F90`: wraps PETSc vector/matrix creation and KSP configuration.
- `src/PETScSolvers.F90`: contains `PETSc_detnncpcgm` (two-level Neumann-Neumann PCGM), plus hooks for one-level solvers and coarse solves via PETSc.
- `src/solvers.F90`: alternative dense/serial solvers retained for reference/testing.

## Customization Tips
- **PDE / forcing**: modify `src/variationalform.F90` (`b`, `c`, `f`, `g`, `gn`, etc.) to change coefficients, boundary conditions, or sources.
- **Solver parameters**: adjust `maxiter`, `tol`, `amp`, and `const_diff` in `src/main.F90`.
- **Mesh**: edit `meshes/square.geo` or provide a different `.geo` file; ensure `scripts/generate_data*.sh` targets it.
- **Partitioning**: set `NP` consistently across `scripts/generate_data*.sh`, `scripts/run_ddm*.sh`, and your MPI launch command.
- **PETSc runtime**: experiment with other preconditioners/solvers without recompilation by adding PETSc options when launching `./a.out`.

## Troubleshooting
- **Mesh/partition mismatch**: `NP` must equal the number of MPI ranks, otherwise rank-local `.dat` files are missing and the code will stop while reading mesh data.
- **PETSc not found**: double-check `PETSC_DIR`/`PETSC_ARCH` and ensure the matching `lib/petsc/conf/{variables,rules}` files exist.
- **gmsh not found**: update the absolute path inside the generation script or add Gmsh to your `PATH`.
- **Convergence issues**: lower `tol`, increase `maxiter`, or add PETSc options like `-pc_type asm`/`-sub_ksp_type preonly` for experimentation.

## Contact
For questions and collaboration requests:
Sudhi Sharma P V : sudhisharmapadillath@gmail.com
