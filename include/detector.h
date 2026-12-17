#ifndef MINICALO_DETECTOR_H
#define MINICALO_DETECTOR_H

/*
 * Homogeneous segmented calorimeter.
 *
 * The detector is an axis-aligned box [0, Lx] x [0, Ly] x [0, Lz] divided
 * into nx * ny * nz voxels of size (dx, dy, dz).  Voxel (i, j, k) maps to
 * the contiguous index
 *
 *     (i * ny + j) * nz + k
 *
 * Energy is expressed in GeV throughout the simulator.
 *
 * A detector_t may be geometry-only (energy == NULL), which is useful for
 * sharing read-only geometry between workers.  Each worker owns a separate
 * detector_t with an allocated energy map.
 */

#include <stddef.h>

typedef struct {
    size_t nx;
    size_t ny;
    size_t nz;
    double dx;
    double dy;
    double dz;
    double lx;
    double ly;
    double lz;
    double *energy; /* nx * ny * nz doubles, or NULL for geometry-only */
} detector_t;

/* Initialize geometry and allocate a zeroed energy map.  Returns 0 on
 * success, -1 on invalid dimensions or allocation failure. */
int detector_init(detector_t *det, size_t nx, size_t ny, size_t nz,
                  double dx, double dy, double dz);

/* Initialize geometry only; energy remains NULL. */
int detector_init_geometry(detector_t *det, size_t nx, size_t ny, size_t nz,
                           double dx, double dy, double dz);

/* Allocate (or zero) the energy map for an initialized geometry.
 * Returns 0 on success, -1 on invalid geometry or allocation failure. */
int detector_alloc_map(detector_t *det);

/* Release the energy map and zero the structure. */
void detector_free(detector_t *det);

/* Set every voxel to zero.  No-op for a geometry-only detector. */
void detector_reset(detector_t *det);

/* Number of voxels, or 0 for an invalid detector. */
size_t detector_voxel_count(const detector_t *det);

/* Contiguous index of voxel (i, j, k).  Caller must supply valid indices. */
size_t detector_index(const detector_t *det, size_t i, size_t j, size_t k);

/* Map a position in cm to a voxel.  Positions on the upper faces are clamped
 * to the last voxel.  Returns 0 on success, -1 if the position lies outside
 * the detector. */
int detector_voxel_at(const detector_t *det, double x, double y, double z,
                      size_t *i, size_t *j, size_t *k);

/* Add energy (GeV) at a position.  Returns 0 on success, -1 for an
 * unallocated map, an out-of-bounds position, or negative/NaN energy. */
int detector_deposit(detector_t *det, double x, double y, double z,
                     double energy);

/* Total deposited energy (GeV) using compensated summation. */
double detector_total(const detector_t *det);

/* dst += src.  Returns 0 on success, -1 on mismatched geometry or maps. */
int detector_reduce(detector_t *dst, const detector_t *src);

/* Exact geometry comparison. */
int detector_same_geometry(const detector_t *a, const detector_t *b);

/* Returns 1 if the geometry is valid (positive finite dimensions, no
 * voxel-count overflow), 0 otherwise. */
int detector_validate_geometry(size_t nx, size_t ny, size_t nz, double dx,
                               double dy, double dz);

/*
 * Distance from a position inside the box to the exit boundary along a unit
 * direction.  Returns 0 if the particle is already outside, exactly on the
 * exit boundary, or the direction is degenerate.  The result is in cm.
 */
double detector_boundary_distance(const detector_t *det, double x, double y,
                                  double z, double ux, double uy, double uz);

#endif /* MINICALO_DETECTOR_H */
