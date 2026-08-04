# Repository Guidelines

## Project Structure & Module Organization

- `meshgeneration/`: MATLAB skeleton smoothing and hexahedral control-mesh generation.
- `spline_src/`: C++11 spline construction and Bézier extraction.
- `nsvms_src/`, `transport_src/`: MPI/PETSc Navier–Stokes and transport solvers.
- `example/`: inputs, intermediates, and reference results. Do not add large simulation outputs.

Preserve interfaces documented in `README.md`, including `controlmesh.vtk`, `bzpt.txt`, `cmat.txt`, `.ntiga`, partitions, and velocity fields.

## Build, Test, and Development Commands

Build only the stage being changed:

```bash
make -C spline_src
make -C nsvms_src
make -C transport_src
```

MPI runs require a matching METIS partition:

```bash
mpmetis example/bifurcation/bzmeshinfo.txt 28
mpiexec -np 28 ./transport_src/transport example/bifurcation/ 28
```

Site-specific compiler and `PETSC_DIR` settings belong in local overrides, not commits.

## Bridges-2 Execution

Use login nodes only to edit, compile, and submit. Run CPU smoke tests interactively:

```bash
interact -A mch260002p -p RM-shared -t 00:30:00
module load anaconda3
```

Use `sbatch` for production and allocation `mch260002p`. Launch repository MPI
builds with `mpiexec`; plain `srun` may fail in `MPI_Init_thread`.

## Coding Style & Naming Conventions

Use tabs, function braces on separate lines, `PascalCase` classes/methods, and descriptive lowercase locals. Preserve established MATLAB names such as `TreeSmooth.m`. No formatter is configured; compile with `-Wall` and resolve new warnings.

## Testing Guidelines

No automated coverage gate exists. Rebuild modified components and run the smallest relevant case on a compute node. Check exit status, outputs, partition/process-count agreement, Jacobians, and numerical norms. Inspect changed geometry in ParaView.

## Commit & Pull Request Guidelines

Use short imperative commits, for example `Update makefiles`. Do not commit binaries, objects, VTK results, partitions, `.ntiga`, or Slurm logs. Pull requests must name the workflow stage, describe numerical/file-format effects, list validation commands and process counts, link issues, and include geometry images when applicable.
