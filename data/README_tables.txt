Tables of this folder. Columns, units and flags.

All quantities are dimensionless. Lengths are divided by the edge L of the cubic cell and velocities by the
superficial velocity U. Re = U L / nu. G is the body force per unit mass that drives the flow.
Networks: G Gyroid, D Diamond, S Fischer-Koch S, P Primitive, I I-WP, V Neovius. Empty cells mean "not applicable".

runs.csv - every simulation
  run              name of the run
  group            group of the run, as in figure S1. The groups "rotated uniform" and "rotated uniform, weak inertia",
                   the sinusoidal and sawtooth gradients and "gradient period" form table 1 of the paper.
                   "other lattices" are not discussed in the paper: rotated lattices with cells stretched along z
                   (stretch = 2) and oblique sinusoidal gradients of amplitude 0.10. "uniform reference" is the
                   uniform lattice along the cell axis and "numerical check" belongs to section S3.
  family           network
  N                grid nodes per cell edge
  box              cells of the periodic box in x, y and z
  force_x, _y, _z  unit vector of the body force in the axes of the lattice
  porosity         mean porosity of the voxel lattice
  stretch          length of the cell along z divided by L at constant volume, 1 for the cubic cell
  gradient         sinusoidal or sawtooth (asymmetric), empty for uniform lattices
  amplitude        half the range of the nominal porosity along the gradient
  period_cells     period of the gradient normal to its layers, in cells
  phi_deg          angle between the force and the gradient, 0 streamwise, 90 transverse, oblique in between
  gradient_sign    sawtooth gradients only, positive if the porosity rises along the force over the longer part of the period
  Re_target, Re    intended and measured Reynolds number
  K_over_L2        permeability of the same voxel lattice in the direction of the force, creeping flow
  f                friction factor G L / U^2
  R                G K / (nu U), the drag divided by that of creeping flow, R = f Re K/L^2
  U_x, U_y, U_z    unit vector of the mean flow
  deflection_deg   angle between the mean flow and the force
  k_over_U2        kinetic energy of the fluctuations, averaged over the box
  std_error        standard error of the mean velocity divided by the mean (eight blocks of the record)
  drift            relative change of the mean velocity from the first to the second half of the record
  C_s              constant of the subgrid model, 0 without model
  nut_over_nu      mean eddy viscosity divided by the molecular one
  umax_over_cs     peak velocity divided by the lattice sound speed
  run_length       simulated time in L/U
  used             yes if the run enters the results of the paper
  remark           reason if it does not
  Runs that became unstable and were repeated with the subgrid model are listed with their repeat only.

uniform_axis_runs.csv - further uniform lattices with the flow along the cell axis, from a separate set of simulations, that enter the layered-medium model
uniform_drag_law.csv - nodes of the layered-medium model, R = 1 + F Re sqrt(K)/L, interpolated in ln K, ln F and ln Re
weak_inertia_constants.csv - alpha and beta of R - 1 = Re^2 (alpha + beta (n1^4 + n2^4 + n3^4)), not multiplied by
  1000. R111_minus_1 is simulated along [111] at Re = 1 and R111_law is alpha + beta/3.
creeping_flow_prediction.csv - K, the onset constant A of inertia (R - 1 = A Re^2) for flow along the axis (A_0), at 45 degrees (A_45)
  and along [111] (A_111), and alpha and beta of the same law, all from linear problems on 48 cells per edge (section S8 of the supplementary material).
  The Neovius of porosity 0.40 is added for the layers of the graded lattices. It has no counterpart in weak_inertia_constants.csv
quadratic_term.csv - difference of the deflection between a positive and a negative oblique gradient (45 degrees, full range of
  porosity) per unit Re, in 0.001 degrees, from Stokes flow on 32 and 48 cells per edge and from the simulations (section S7)
numerical_checks.csv - change of f in per cent and of the deflection in degrees when the grid, the box or the model
  constant is altered, relative to N = 96 (table S3)

published_laws.csv - error of each published law and of the layered-medium model on each simulation of table 2 of the paper. error is
  (law minus simulation)/simulation in per cent, or for the deflection the difference of the two angles in degrees
carry_over_length.csv - carry-over length at Re = 300 and three porosities, columns as for figure 7
length_scales.csv - streamwise gradients of positive sign at Re <= 300 (figure 17). P period in cells, profile, range of porosity, lg_P spacing
  between constrictions and lc_P carry-over length of the uniform lattice, both divided by the gradient period, lam_g mean change of ln(layer drag)
  between neighbouring constrictions, err |f_l - f|/f with f_l the layered-medium model, f_over_model f/f_l

figures/ - the numbers behind each figure, named by the number of the figure. Maps and three-dimensional views are
  represented by the averages quoted in the text. Figure 1 shows the geometry only. Columns that are not listed
  above mean
  panel, kind, part      part of the figure
  l_c, carried, k_share  carry-over length in cells, kinetic energy carried by the mean flow in U^2, share of k in it (figure 7)
  l_c_over_P, plane_y    carry-over length divided by the period of the gradient, position y/L of the plane drawn (figure 7)
  s_over_P, eps, Us, Ut  position along the gradient, porosity, mean velocity of the layer across and along the layers, / U (figure 14).
                         *_model, *_Ergun, *_Darcy are the layered-medium model, layers of Ergun and the Darcy law of layered media
  coarse                 the same energy after halving the resolution of the stored field, divided by it
  departure              drag of the graded lattice relative to the layered-medium model, in per cent
  simulation             simulated value
  law                    value of the theory in the same units
  model                  value of the layered-medium model in the same units
  eps, theta, delta      porosity, angle of the force to the cell axis, angle of the mean flow (degrees)
  delta_y                part of the deflection out of the plane of the force and the cell axis
  R_t15, R_t30, R_t45, R_111, R0   R at theta = 15, 30, 45 degrees, along [111] and along the axis
  r_t00 ... r_111        drag divided by that along the axis
  beta_Re2               beta Re^2
  f_mean, avg_from       mean drag at the end of the run and the start of this average in L/U (figure S3)
  f_ratio_3_to_10        mean drag between 3 and 10 L/U divided by f_mean
  rms_end                fluctuation of the drag at the end of the run divided by f_mean
  t_reach_80pct          time at which the drag first exceeds 0.8 f_mean, counted from 3 L/U
  Re_K, f_sqrtK          U sqrt(K)/nu and f sqrt(K)/L
  *_over_*               ratio of the two quantities named, for example F_over_Ergun
  over_uniform           drag divided by that of the uniform lattice of the same mean porosity
  simulation_over_model, r_iso    drag divided by that of the layered-medium model with isotropic drag
  simulation_over_model_directional, r_dir   the same with direction-dependent drag, that of each layer in the direction of its own flow
  model_direction, delta_model_dir   deflection of that model. model_corrected and delta_model_corr add the difference
                         found in creeping flow. simulation_over_model_directional_creep is the drag with the same correction
  creeping, creep_*      creeping flow
  delta_gdir, delta_goblw   deflection with the gradient rotated and with lattice and gradient rotated together
  f_ratio                drag of the second of these divided by that of the first
  Ks, Kt, contrast       permeability across and along the layers and their ratio Kt/Ks
  f_BC, x                loss of Borda and Carnot as a contribution to f, value on the axis (angle or period)
  ratio, ratio_throat    drag divided by the law of the panel, and by a stack of layers with the throat porosities
  P                      period of the gradient in cells
  Do_minus_1             diodicity minus 1, f of the negative divided by f of the positive gradient, minus 1. err is twice the standard error.
  k_mean, kd_mean        kinetic energy of the fluctuations and of the steady pore-scale motion, / U^2
  k_min_porosity, k_max_porosity   k in the layer of minimum and of maximum porosity, kd_* likewise, k_peak_s its place
  u_max, back_frac, tau  peak speed / U, share of the pore space with backflow, tortuosity
  umax_over_pore         peak speed divided by the mean speed in the pores
  open_share             share of the flow speed in the high-porosity half of the layers
  paths, delta_paths     number of streamlines and their mean direction
  A_creeping, A_simulation   onset constant of inertia from the linear problems and from the simulations at Re = 1
  R_predicted, R_Ergun   R from the drag law with the constants of creeping flow, and from the law of Ergun
  simulation_over_predicted, delta_predicted   drag divided by, and deflection of, the layered-medium model with that drag law
  simulation_over_Ergun_layers   drag divided by that of the layered-medium model with the law of Ergun
  n, median, p95, max, n_zero   number of runs, statistics over them and number of steady runs
