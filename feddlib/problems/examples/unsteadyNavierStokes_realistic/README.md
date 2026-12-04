# Unsteady Navier-Stokes on realistic geometries

Derived from `../unsteadyNavierStokes`, with two differences:

- only unstructured meshes (`Mesh Type = unstructured`, 2D or 3D, P2/P1 or P1/P1);
- the physical data comes from a metadata file (`--metadata`, default
  `simulation_metadata.txt`): density, viscosity, boundary flags, the inflow
  waveform and the outlet RCR values.

## Boundary conditions

- **Walls**: no slip.
- **Inlets**: flow-rate Dirichlet condition `u = Q(t)/F * s(x) * d`. `s` is the
  stored inflow profile (below), `d` is the inward area-weighted mean normal of the
  inlet, and `F` is the discrete flux of `s*d`. The flux through the inlet is
  therefore exactly `Q(t)`, for any inlet shape and orientation. `Q(t)` is the
  periodic inflow waveform, with an optional half-cosine start-up ramp
  (`Parameter/Inflow ramp time`).
- **Outlets** (class `NavierStokesResistance` in `main.cpp`): resistance condition `(rho nu grad(u) - p I) n = -P n` with
  `P = distal pressure + R * Q_out`, set separately for each outlet, with
  `R = Rp + Rd` from the RCR table (the steady limit of the RCR model; the
  compliance `C` is not used).
  With `Resistance Coupling = Explicit` (default), `Q_out` is taken from the
  solution at the start of the time step. With `Iterative`, it is taken from the
  current nonlinear iterate.
- Boundary flags that are not listed get the natural (do-nothing) condition.

All surface integrals use outward normals oriented geometrically, independent of
the node ordering of the surface elements.

## Inflow profile (Laplace problem)

The profile `s` solves `-Laplace(s) = 1` in the fluid domain, with `s = 0` on all
wall flags and natural conditions on the inlets and outlets. At each inlet this gives
a developed profile of the cross section that vanishes at the wall; it is exactly
parabolic for a straight cylindrical inflow extension. One solve gives the profiles of
all inlets.

`Parameter/Inflow Profile Mode` selects the workflow:

| Mode              | Action                                                        |
|-------------------|---------------------------------------------------------------|
| `Compute`         | solve, store `<Inflow Profile File>.h5` (+ ParaView `<Inflow Profile File>_paraview`), stop |
| `Read`            | read the stored profile and simulate                          |
| `Compute and Run` | solve, store, read back and simulate                          |

The profile belongs to one mesh and velocity discretization. Because unstructured
meshes keep their global numbering, it can be read with any number of MPI ranks.

## Metadata format

`readMetadata()` in `main.cpp` reads these entries of `simulation_metadata.txt`;
all other lines are ignored:

```
Density: <rho>
Viscosity (dynamic): <mu>                   # nu = mu/rho is used ("Viscosity (kinematic):" also works)
Wall: ... FEDDLib flag <flag> ...
Outlet    Flag    Rp    C    Rd    Distal pressure
<name>    <flag>  <Rp>  <C>  <Rd>  <P>      # one row per outlet; the table ends at the next other line
Boundary: inflow; FEDDLib flag <flag>
Period: <T>
BEGIN_INFLOW_WAVEFORM
<t> <Q>
...
END_INFLOW_WAVEFORM
```

- In this example `Q > 0` flows into the domain. If the file contains the sentence
  "negative Q is inward" (outward-normal convention), the waveform is negated.
- The waveform is interpolated linearly and repeated with `Period`.
- Use one consistent unit system (CGS for the supplied data).
- The cap-rim nodes must carry the wall flag, so that they are no-slip.

## Running

```sh
cmake --build build --target problems_unsteadyNavierStokes_realistic -j 4
cd build/feddlib/problems/examples/unsteadyNavierStokes_realistic
# Inflow Profile Mode = Compute, then Read (or Compute and Run in one go)
mpirun -np 8 ./problems_unsteadyNavierStokes_realistic.exe
```

`parametersPrec.xml` is set up for 3D (`DofsPerNode1 = 3`); use 2 in 2D. Output:
ParaView velocity/pressure, `inflowProfile_paraview` (profile), node flags, and
`flowRates.txt` (outlet flow rates and pressures per time step).
