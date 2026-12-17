# Physics Model

This document describes the simplified electromagnetic shower model
implemented by `src/physics.c`, `src/transport.c`, and `src/detector.c`.
Units are centimetres, GeV, and radians. The model follows the MiniCalo lab
brief: longitudinal shower development through bremsstrahlung and pair
production, a small lateral angular spread, local deposition below tracking
thresholds, boundary escape, and explicit rest-mass accounting.

## Default parameters

| Parameter | Field | Default | Notes |
|-----------|-------|---------|-------|
| Radiation length | `radiation_length` (`X0`) | 0.5612 cm | lead |
| Material density | `density` | 11.35 g/cm3 | used for `--x0-mass` conversion |
| Bremsstrahlung length factor | `brems_length_factor` (`cb`) | 1.0 | `lambda_e = cb * X0` |
| Charged tracking threshold | `ecut` | 0.001 GeV (1 MeV) | strictly above to be tracked |
| Photon tracking threshold | `photon_threshold` | 0.01 GeV (10 MeV) | must be >= `2 m_e c^2` |
| Bremsstrahlung fraction range | `zmin`, `zmax` | 0.05, 0.95 | uniform `z` |
| Pair sharing range | `pair_rmin`, `pair_rmax` | 0.1, 0.9 | uniform `r` |
| Angular spread scale | `theta0` | 0.05 rad | |
| Angular spread cap | `sigma_max` | 0.25 rad | |
| Reference energy | `e_ref` | 1.0 GeV | |
| Electron rest energy | `electron_mass` | 0.00051099895 GeV (0.511 MeV) | `2 m_e = 1.0219979 MeV` |

Default detector: `32 x 32 x 64` voxels of `0.5 x 0.5 x 0.5` cm, i.e.
`16 x 16 x 32` cm^3 of lead (roughly 28.5 `X0` deep). Default beam: 1000
electrons of 10 GeV entering at the centre of the front face `(8, 8, 0)` cm
along `(0, 0, 1)`; global seed `12345`.

`physics_config_validate` enforces finite positive `X0`, density, `cb`,
`ecut`, `electron_mass`, `e_ref`; `photon_threshold >= 2 m_e`;
`0 <= zmin < zmax <= 1`; `0 <= pair_rmin < pair_rmax <= 1`; and
`theta0, sigma_max >= 0`.

## Primary beam and event energies

A primary charged particle's `energy` is its **kinetic** energy; the rest
mass of the primary is outside the energy budget. A primary photon's energy
is its total energy.

- Homogeneous workload: `E_event = energy_min` for every event.
- Heterogeneous workload: energies are sampled log-uniformly in
  `[energy_min, energy_max]` from a deterministic hash of `(seed, event_id)`
  independent of the particle RNG stream:
  `u = (mix64(seed ^ mix64(event_id ^ domain)) >> 11) * 2^-53`,
  `E = exp(ln E_min + u (ln E_max - ln E_min))`, clamped to the bounds.

The initial simulation energy is the Kahan-compensated sum of all event
energies. For each event `event_id` the primary particle is created by
`particle_init_primary`, which normalises the beam direction and seeds the
primary's private RNG from `(global_seed, event_id)`.

## Random streams

- Generator: `xoshiro256**` seeded by four outputs of SplitMix64.
- Primary stream: `rng_seed_event(global_seed, event_id)`.
- Daughter stream: the daughter id is
  `id_d = rng_derive_id(parent_id, parent_interactions, slot)` and its RNG
  is seeded with `rng_seed_particle(global_seed, id_d)`.
- Every particle owns its own `rng_t`; no RNG is shared between workers or
  particles. This is what makes histories scheduling-independent.

## Interaction distance and boundary

For each tracked particle, the distance to the next interaction is

```
s_int = -lambda_tau * ln(U),   U ~ Uniform(0, 1)
```

with type-dependent mean free path

```
lambda_e = cb * X0          (electrons and positrons)
lambda_gamma = (9/7) * X0   (photons)
```

(`rng_exponential` clamps `U = 0` to the smallest positive 53-bit value so
the step is strictly positive). The geometry module computes the distance to
the exit boundary `s_boundary` by the slab method. The particle moves by

```
s = min(s_int, s_boundary),    r' = r + s * u.
```

If `s_boundary <= s_int`, the boundary wins ties: the particle is clamped to
the box face, treated as escaped, and `p.energy` is added to
`escaped_energy` (`escapes++`). Otherwise the particle interacts at `r'`.

## Tracking thresholds and local absorption

A particle is trackable if its energy is **strictly greater** than its
threshold:

- charged particles: `E > ecut`;
- photons: `E > photon_threshold` (and `photon_threshold >= 2 m_e`, so
  trackable photons always exceed the pair-production threshold).

On entry to `transport_segment`, an already non-trackable particle is
absorbed locally: `below_threshold++` and its full energy is deposited at
its current position through `deposit_local` (which increments `deposits`
and `deposited_energy`, or `deposit_errors` plus `escaped_energy` on a failed
deposit; zero energy is skipped).

## Bremsstrahlung

For a tracked electron or positron of kinetic energy `E`:

```
z ~ Uniform(zmin, zmax)
E_gamma = z * E
E'_e = (1 - z) * E
```

Both energies are in GeV. The interaction counters increment
(`interactions++`, `brems_count++`). The photon daughter:

- if `E_gamma > photon_threshold`, becomes a child with type photon, slot 0,
  derived id, generation +1, and a perturbed direction; otherwise its energy
  is deposited locally at the interaction point.

The continuing charged particle keeps its id, generation, and RNG stream;
its energy becomes `E'_e` and its `interactions` count increments. Its
daughter id for future interactions is therefore derived from the updated
interaction count. If `E'_e > ecut`, its direction is perturbed and it is
returned as the next child; otherwise its energy is deposited locally. Child
order is `[photon, continuing charged]` for the trackable products.

Because the photon is derived before the parent's interaction counter is
incremented, its id is `rng_derive_id(parent.id, parent.interactions_before, 0)`.

## Pair production

For a tracked photon of energy `E_gamma` (necessarily above `2 m_e`):

```
rest       = 2 * m_e
E_avail    = E_gamma - rest
r ~ Uniform(pair_rmin, pair_rmax)
E_e-       = r * E_avail
E_e+       = (1 - r) * E_avail
```

`rest` is added to `rest_mass_energy`; the parent RNG is used only to draw
`r`. Interaction counters increment (`interactions++`, `pair_count++`).
Each daughter is created with type electron (slot 0) or positron (slot 1),
its own derived id and private RNG, generation +1, and a perturbed direction.
Daughter energies are kinetic energies. A daughter above `ecut` becomes a
child; otherwise its energy is deposited locally at the interaction point.
Child order is `[e-, e+]` among trackable products.

The defensive branch in `transport_segment` for a non-trackable photon (below
the pair threshold) deposits it locally without creating daughters. Validated
configurations cannot reach it for a tracked photon because
`photon_threshold >= 2 m_e` and tracking uses a strict `>` comparison.

## Angular spread

At each branching, a trackable daughter's direction is perturbed around the
parent direction `u` with an energy-dependent Gaussian width

```
sigma_theta(E) = min(sigma_max, theta0 * sqrt(e_ref / max(E, ecut)))
```

The implementation builds a deterministic orthonormal basis `(t1, t2)`
perpendicular to `u`, draws two independent standard normals
`theta_x, theta_y ~ N(0, sigma_theta^2)`, computes

```
u' = normalize(u + theta_x * t1 + theta_y * t2)
```

and leaves the direction unchanged if `sigma_theta == 0` or the basis is
degenerate. Photon daughters use their photon energy; charged daughters use
their post-split kinetic energy. The perturbation is a phenomenological
lateral-spread model, not full multiple-scattering transport.

## Energy accounting

Every pathway conserves energy in the budget

```
E_initial = E_deposited + E_escaped + E_rest
E_rest    = sum of 2 m_e c^2 over all pair-production interactions
```

- `E_initial` is the compensated sum of primary energies.
- `E_deposited` is the compensated sum of the final reduced detector map
  (`detector_total`).
- `E_escaped` sums energy leaving the boundary plus any energy from failed
  local deposits (`deposit_errors`); failed deposits therefore never break
  the balance silently.
- Products below threshold are deposited at the interaction point, so no
  energy is lost when a daughter is not created.
- Zero-energy deposits are ignored.
- The reported `conservation_error` is
  `|E_initial - E_deposited - E_escaped - E_rest|`; the relative error
  divides by `E_initial` (or uses the absolute value if `E_initial == 0`,
  which validated configurations exclude).

In typical runs the relative error is at the `1e-14` to `1e-13` level,
dominated by floating-point addition order; tests require below `1e-10`
relative error and zero `deposit_errors`.

## Numerical and modelling notes

- Splits use double precision; no variance reduction, weighting, or
  Russian roulette is applied.
- The uniform `z` distribution is a deliberate simplification of the
  bremsstrahlung spectrum; the pair ratio `r` is also uniform on its
  configured interval.
- The model has no positron annihilation, no Compton/photoelectric
  interactions, no ionisation loss between interactions, and no magnetic
  field; positrons are transported as charged particles with the same
  bremsstrahlung rules as electrons.
- Photons below the tracking threshold are absorbed locally at entry or on
  production, so a run's `below_threshold` counter can only increase when a
  non-trackable particle is explicitly processed (for example a
  low-energy primary); produced below-threshold daughters are deposited
  directly in `transport_segment` without becoming tasks.
- Geometry is a homogeneous lead box; the radiation length and density are
  configuration values, not position-dependent fields.
- The transport kernel is stateless outside the particle, worker map, and
  worker statistics, so it can be called identically from sequential, static,
  or dynamic workers.
