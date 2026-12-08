# Drug Transport in a Stenosed Artery

MATLAB code accompanying our SIURO paper on drug transport through a stenosed artery. The model couples a two-phase blood flow model with an axisymmetric advection-diffusion equation to investigate the effects of drug diffusivity, hematocrit, catheter radius, and boundary conditions on drug distribution.

The arterial geometry is based on experimental data from Back et al. (1984), following Orizaga et al. (2020). The drug transport equation is solved using conservative finite differences and a second-order backward differentiation formula (BDF2).

## Reproducing the Results

MATLAB R2025a or later is required. No additional toolboxes are needed.

To generate all figures, run `main.m` from the repository directory. Figures are saved to `output/`. Individual figure scripts may also be run independently.

| Script | Description |
| --- | --- |
| `fig1_geometry.m` | Arterial geometry |
| `fig2_velocity_field.m` | Plasma velocity field |
| `fig3_bc_comparison.m` | Comparison of boundary conditions |
| `fig4to6_D_sweep.m` | Effect of drug diffusivity |
| `fig7to9_C_sweep.m` | Effect of hematocrit |
| `fig10to12_r1_sweep.m` | Effect of catheter radius |
| `fig_pressure_velocity.m` | Pressure gradient and velocity profiles |
| `fig_convergence.m` | Convergence study of BE and BDF2 (about 2 minutes) |
| `benchmark_timing.m` | Solver run times for each parameter configuration and the convergence study (about 1 minute) |

## Modifying the Model

Model parameters can be adjusted at the beginning of each figure script. The baseline solution uses diffusivity `D = 0.01`, hematocrit `C = 0.5`, catheter radius `r1 = 0.1`, and a no-flux boundary condition at the catheter surface.

The numerical solvers and supporting functions are located in `functions/`. The script `benchmark_timing.m` measures the solver run times reported in the paper. Set `run_reference = false` to skip its one-minute reference solve.
