# Automotive Suspension – Lower Control Arm FEA & Design Optimisation

Academic engineering project covering automotive suspension lower control arm analysis, CAD modelling, finite element analysis (FEA), and structural design optimisation.

## Source code

The initial import contains seven Python scripts from the V6 project archive:

- `fem.py`: tetrahedral meshing, stiffness assembly, solution and stress calculation.
- `beam.py`: beam model and pivot reactions.
- `params.py`: load case parameters.
- `run_fea.py` and `run_case.py`: FEA execution and result export.
- `lowerarm.py` and `components.py`: parametric CAD geometry.

The scripts require Python with NumPy, SciPy, Gmsh and CadQuery. Some scripts retain original absolute paths which need adapting to the local environment. Execution and numerical results have not been independently validated.

## Import status

This is a partial source import. Remaining scripts, CAD files, figures, spreadsheets and reports have not been uploaded. Academic reports should be checked for personal information and redistribution permissions before public publication.
