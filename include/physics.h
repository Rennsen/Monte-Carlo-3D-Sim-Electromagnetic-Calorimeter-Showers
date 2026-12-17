#ifndef MINICALO_PHYSICS_H
#define MINICALO_PHYSICS_H

/*
 * Simplified electromagnetic shower physics.
 *
 * The model follows the laboratory report:
 *   - charged particles interact after an exponential step with mean
 *     lambda_e = brems_length_factor * X0;
 *   - photons interact after an exponential step with mean
 *     lambda_gamma = (9/7) * X0;
 *   - bremsstrahlung transfers a uniform fraction z in [zmin, zmax] of the
 *     charged particle's kinetic energy to a photon;
 *   - pair production converts a photon above 2*m_e*c^2 into an e-/e+ pair
 *     sharing the available kinetic energy with a uniform ratio in
 *     [pair_rmin, pair_rmax]; the created rest mass is recorded separately;
 *   - branching directions are perturbed by two Gaussian angular offsets
 *     with an energy-dependent width sigma_theta(E).
 *
 * All energies are in GeV and lengths in cm.  The electron rest mass is
 * 0.00051099895 GeV, so 2*m_e*c^2 = 0.0010219979 GeV (~1.022 MeV).
 */

#include <stddef.h>

#include "particle.h"

#define MINICALO_ELECTRON_MASS_GEV 0.00051099895

typedef struct {
    double radiation_length;    /* X0 in cm */
    double density;             /* g/cm^3 (used for mass-thickness conversion) */
    double brems_length_factor; /* c_b in lambda_e = c_b * X0 */
    double ecut;                /* charged tracking threshold (GeV) */
    double photon_threshold;    /* photon tracking threshold (GeV) */
    double zmin;                /* minimum bremsstrahlung energy fraction */
    double zmax;                /* maximum bremsstrahlung energy fraction */
    double pair_rmin;           /* minimum pair energy-sharing ratio */
    double pair_rmax;           /* maximum pair energy-sharing ratio */
    double theta0;              /* angular spread scale (rad) */
    double sigma_max;           /* angular spread cap (rad) */
    double e_ref;               /* reference energy for angular spread (GeV) */
    double electron_mass;       /* electron rest energy (GeV) */
} physics_config_t;

/* Populate physically reasonable lead-calorimeter defaults. */
void physics_config_default(physics_config_t *pc);

/* Validate all parameters.  Returns 0 if valid, -1 otherwise; when `err` is
 * non-NULL a human-readable reason is written to `err`. */
int physics_config_validate(const physics_config_t *pc, char *err,
                            size_t errlen);

/* Pair-production threshold 2 * m_e (GeV). */
double physics_pair_threshold(const physics_config_t *pc);

/* Mean interaction length (cm) for a particle type. */
double physics_interaction_length(const physics_config_t *pc,
                                  particle_type_t type);

/* Sample an interaction distance s = -lambda * ln(U) (cm). */
double physics_sample_distance(rng_t *rng, const physics_config_t *pc,
                               particle_type_t type);

/* Trackable if the energy is above the type's threshold (strictly). */
int physics_is_trackable(const physics_config_t *pc, particle_type_t type,
                         double energy);

/* sigma_theta(E) = min(sigma_max, theta0 * sqrt(e_ref / max(E, ecut))). */
double physics_sigma_theta(const physics_config_t *pc, double energy);

/*
 * Perturb a unit direction by two Gaussian angular offsets around the
 * parent direction, then renormalize.  Uses two standard-normal draws from
 * `rng` when sigma_theta(E) > 0; leaves the direction untouched when the
 * width is zero.
 */
void physics_perturb_direction(rng_t *rng, const physics_config_t *pc,
                               double energy, double *ux, double *uy,
                               double *uz);

/* Sample the bremsstrahlung energy fraction z in [zmin, zmax]. */
double physics_sample_brems_fraction(rng_t *rng, const physics_config_t *pc);

/* Sample the pair-production sharing ratio r in [pair_rmin, pair_rmax]. */
double physics_sample_pair_sharing(rng_t *rng, const physics_config_t *pc);

/* Split a charged particle's energy: E_gamma = z E, E_e' = (1-z) E. */
void physics_brems_split(double energy, double z, double *photon_energy,
                         double *electron_energy);

/*
 * Split a photon energy above threshold:
 *   available = E_gamma - 2 m_e
 *   E_e- = r * available, E_e+ = (1-r) * available, rest = 2 m_e.
 * Precondition: photon_energy > 2 * electron_mass.
 */
void physics_pair_split(const physics_config_t *pc, double photon_energy,
                        double r, double *electron_energy,
                        double *positron_energy, double *rest_mass);

#endif /* MINICALO_PHYSICS_H */
