#include "physics.h"

#include <math.h>
#include <stdio.h>

#define MINICALO_PHOTON_LENGTH_FACTOR (9.0 / 7.0)

void physics_config_default(physics_config_t *pc)
{
    if (pc == NULL) {
        return;
    }

    /* Lead absorber: X0 = 0.5612 cm, rho = 11.35 g/cm^3. */
    pc->radiation_length = 0.5612;
    pc->density = 11.35;
    pc->brems_length_factor = 1.0;
    pc->ecut = 0.001;            /* 1 MeV */
    pc->photon_threshold = 0.01; /* 10 MeV, safely above 2 m_e */
    pc->zmin = 0.05;
    pc->zmax = 0.95;
    pc->pair_rmin = 0.1;
    pc->pair_rmax = 0.9;
    pc->theta0 = 0.05;    /* rad */
    pc->sigma_max = 0.25; /* rad */
    pc->e_ref = 1.0;      /* GeV */
    pc->electron_mass = MINICALO_ELECTRON_MASS_GEV;
}

static int validation_failure(char *err, size_t errlen, const char *message)
{
    if (err != NULL && errlen > 0) {
        snprintf(err, errlen, "%s", message);
    }
    return -1;
}

int physics_config_validate(const physics_config_t *pc, char *err,
                            size_t errlen)
{
    double pair_threshold;

    if (pc == NULL) {
        return validation_failure(err, errlen, "null physics configuration");
    }

    if (!isfinite(pc->radiation_length) || !(pc->radiation_length > 0.0)) {
        return validation_failure(err, errlen,
                                  "radiation_length must be finite and > 0");
    }
    if (!isfinite(pc->density) || !(pc->density > 0.0)) {
        return validation_failure(err, errlen,
                                  "density must be finite and > 0");
    }
    if (!isfinite(pc->brems_length_factor) ||
        !(pc->brems_length_factor > 0.0)) {
        return validation_failure(
            err, errlen, "brems_length_factor must be finite and > 0");
    }
    if (!isfinite(pc->ecut) || !(pc->ecut > 0.0)) {
        return validation_failure(err, errlen, "ecut must be finite and > 0");
    }
    if (!isfinite(pc->electron_mass) || !(pc->electron_mass > 0.0)) {
        return validation_failure(err, errlen,
                                  "electron_mass must be finite and > 0");
    }
    pair_threshold = 2.0 * pc->electron_mass;
    if (!isfinite(pc->photon_threshold) ||
        pc->photon_threshold < pair_threshold) {
        return validation_failure(
            err, errlen,
            "photon_threshold must be finite and >= 2*electron_mass");
    }
    if (!isfinite(pc->zmin) || !isfinite(pc->zmax) || pc->zmin < 0.0 ||
        pc->zmax > 1.0 || !(pc->zmin < pc->zmax)) {
        return validation_failure(
            err, errlen, "require 0 <= zmin < zmax <= 1");
    }
    if (!isfinite(pc->pair_rmin) || !isfinite(pc->pair_rmax) ||
        pc->pair_rmin < 0.0 || pc->pair_rmax > 1.0 ||
        !(pc->pair_rmin < pc->pair_rmax)) {
        return validation_failure(
            err, errlen, "require 0 <= pair_rmin < pair_rmax <= 1");
    }
    if (!isfinite(pc->theta0) || pc->theta0 < 0.0) {
        return validation_failure(err, errlen,
                                  "theta0 must be finite and >= 0");
    }
    if (!isfinite(pc->sigma_max) || pc->sigma_max < 0.0) {
        return validation_failure(err, errlen,
                                  "sigma_max must be finite and >= 0");
    }
    if (!isfinite(pc->e_ref) || !(pc->e_ref > 0.0)) {
        return validation_failure(err, errlen, "e_ref must be finite and > 0");
    }
    return 0;
}

double physics_pair_threshold(const physics_config_t *pc)
{
    return 2.0 * pc->electron_mass;
}

double physics_interaction_length(const physics_config_t *pc,
                                  particle_type_t type)
{
    if (type == PARTICLE_PHOTON) {
        return MINICALO_PHOTON_LENGTH_FACTOR * pc->radiation_length;
    }
    return pc->brems_length_factor * pc->radiation_length;
}

double physics_sample_distance(rng_t *rng, const physics_config_t *pc,
                               particle_type_t type)
{
    return rng_exponential(rng, physics_interaction_length(pc, type));
}

int physics_is_trackable(const physics_config_t *pc, particle_type_t type,
                         double energy)
{
    if (!isfinite(energy)) {
        return 0;
    }
    if (type == PARTICLE_PHOTON) {
        return energy > pc->photon_threshold;
    }
    return energy > pc->ecut;
}

double physics_sigma_theta(const physics_config_t *pc, double energy)
{
    double effective;
    double sigma;

    if (!isfinite(energy)) {
        energy = 0.0;
    }
    effective = fmax(energy, pc->ecut);
    sigma = pc->theta0 * sqrt(pc->e_ref / effective);
    return fmin(pc->sigma_max, sigma);
}

void physics_perturb_direction(rng_t *rng, const physics_config_t *pc,
                               double energy, double *ux, double *uy,
                               double *uz)
{
    double sigma = physics_sigma_theta(pc, energy);
    double u_x;
    double u_y;
    double u_z;
    double t1x;
    double t1y;
    double t1z;
    double t2x;
    double t2y;
    double t2z;
    double norm;
    double theta_x;
    double theta_y;
    double nx;
    double ny;
    double nz;

    if (ux == NULL || uy == NULL || uz == NULL) {
        return;
    }
    u_x = *ux;
    u_y = *uy;
    u_z = *uz;
    norm = sqrt(u_x * u_x + u_y * u_y + u_z * u_z);
    if (!(norm > 0.0) || !isfinite(norm)) {
        return;
    }
    u_x /= norm;
    u_y /= norm;
    u_z /= norm;

    if (!(sigma > 0.0)) {
        *ux = u_x;
        *uy = u_y;
        *uz = u_z;
        return;
    }

    /* Ortonormal basis (t1, t2) perpendicular to u. */
    if (fabs(u_x) < 0.9) {
        t1x = 0.0;
        t1y = -u_z;
        t1z = u_y;
    } else {
        t1x = u_z;
        t1y = 0.0;
        t1z = -u_x;
    }
    norm = sqrt(t1x * t1x + t1y * t1y + t1z * t1z);
    if (!(norm > 0.0)) {
        return;
    }
    t1x /= norm;
    t1y /= norm;
    t1z /= norm;

    /* t2 = u x t1 (unit because u and t1 are orthonormal). */
    t2x = u_y * t1z - u_z * t1y;
    t2y = u_z * t1x - u_x * t1z;
    t2z = u_x * t1y - u_y * t1x;

    /* Two Gaussian angular offsets. */
    theta_x = rng_normal(rng) * sigma;
    theta_y = rng_normal(rng) * sigma;

    nx = u_x + theta_x * t1x + theta_y * t2x;
    ny = u_y + theta_x * t1y + theta_y * t2y;
    nz = u_z + theta_x * t1z + theta_y * t2z;
    norm = sqrt(nx * nx + ny * ny + nz * nz);
    if (!(norm > 0.0) || !isfinite(norm)) {
        *ux = u_x;
        *uy = u_y;
        *uz = u_z;
        return;
    }
    *ux = nx / norm;
    *uy = ny / norm;
    *uz = nz / norm;
}

double physics_sample_brems_fraction(rng_t *rng, const physics_config_t *pc)
{
    return rng_uniform_range(rng, pc->zmin, pc->zmax);
}

double physics_sample_pair_sharing(rng_t *rng, const physics_config_t *pc)
{
    return rng_uniform_range(rng, pc->pair_rmin, pc->pair_rmax);
}

void physics_brems_split(double energy, double z, double *photon_energy,
                         double *electron_energy)
{
    if (photon_energy != NULL) {
        *photon_energy = z * energy;
    }
    if (electron_energy != NULL) {
        *electron_energy = (1.0 - z) * energy;
    }
}

void physics_pair_split(const physics_config_t *pc, double photon_energy,
                        double r, double *electron_energy,
                        double *positron_energy, double *rest_mass)
{
    double rest = physics_pair_threshold(pc);
    double available = photon_energy - rest;

    if (available < 0.0) {
        available = 0.0;
    }
    if (electron_energy != NULL) {
        *electron_energy = r * available;
    }
    if (positron_energy != NULL) {
        *positron_energy = (1.0 - r) * available;
    }
    if (rest_mass != NULL) {
        *rest_mass = rest;
    }
}
