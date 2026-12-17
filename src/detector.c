#include "detector.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define MINICALO_BOUNDARY_EPS 1e-9

static int geometry_valid(size_t nx, size_t ny, size_t nz, double dx,
                          double dy, double dz)
{
    double lx;
    double ly;
    double lz;

    if (nx == 0 || ny == 0 || nz == 0) {
        return 0;
    }
    if (!(dx > 0.0) || !(dy > 0.0) || !(dz > 0.0)) {
        return 0;
    }
    if (!isfinite(dx) || !isfinite(dy) || !isfinite(dz)) {
        return 0;
    }

    lx = (double)nx * dx;
    ly = (double)ny * dy;
    lz = (double)nz * dz;
    if (!(lx > 0.0) || !(ly > 0.0) || !(lz > 0.0)) {
        return 0;
    }
    if (!isfinite(lx) || !isfinite(ly) || !isfinite(lz)) {
        return 0;
    }
    return 1;
}

static int voxel_count_checked(size_t nx, size_t ny, size_t nz, size_t *count)
{
    size_t nxy;

    if (nx == 0 || ny == 0 || nz == 0) {
        return -1;
    }
    if (nx > SIZE_MAX / ny) {
        return -1;
    }
    nxy = nx * ny;
    if (nxy > SIZE_MAX / nz) {
        return -1;
    }
    if (nxy * nz > SIZE_MAX / sizeof(double)) {
        return -1;
    }
    *count = nxy * nz;
    return 0;
}

int detector_validate_geometry(size_t nx, size_t ny, size_t nz, double dx,
                               double dy, double dz)
{
    size_t count;

    if (!geometry_valid(nx, ny, nz, dx, dy, dz)) {
        return 0;
    }
    if (voxel_count_checked(nx, ny, nz, &count) != 0) {
        return 0;
    }
    return 1;
}

static int detector_set_geometry(detector_t *det, size_t nx, size_t ny,
                                 size_t nz, double dx, double dy, double dz)
{
    if (det == NULL ||
        !detector_validate_geometry(nx, ny, nz, dx, dy, dz)) {
        return -1;
    }

    det->nx = nx;
    det->ny = ny;
    det->nz = nz;
    det->dx = dx;
    det->dy = dy;
    det->dz = dz;
    det->lx = (double)nx * dx;
    det->ly = (double)ny * dy;
    det->lz = (double)nz * dz;
    det->energy = NULL;
    return 0;
}

int detector_init(detector_t *det, size_t nx, size_t ny, size_t nz, double dx,
                  double dy, double dz)
{
    size_t count;

    if (detector_set_geometry(det, nx, ny, nz, dx, dy, dz) != 0) {
        return -1;
    }
    if (voxel_count_checked(nx, ny, nz, &count) != 0) {
        return -1;
    }

    det->energy = (double *)calloc(count, sizeof(double));
    if (det->energy == NULL) {
        return -1;
    }
    return 0;
}

int detector_init_geometry(detector_t *det, size_t nx, size_t ny, size_t nz,
                           double dx, double dy, double dz)
{
    return detector_set_geometry(det, nx, ny, nz, dx, dy, dz);
}

int detector_alloc_map(detector_t *det)
{
    size_t count;

    if (det == NULL || det->nx == 0 || det->ny == 0 || det->nz == 0) {
        return -1;
    }
    if (voxel_count_checked(det->nx, det->ny, det->nz, &count) != 0) {
        return -1;
    }
    if (det->energy == NULL) {
        det->energy = (double *)calloc(count, sizeof(double));
        if (det->energy == NULL) {
            return -1;
        }
    } else {
        memset(det->energy, 0, count * sizeof(double));
    }
    return 0;
}

void detector_free(detector_t *det)
{
    if (det == NULL) {
        return;
    }
    free(det->energy);
    memset(det, 0, sizeof(*det));
}

void detector_reset(detector_t *det)
{
    size_t count;

    if (det == NULL || det->energy == NULL) {
        return;
    }
    count = detector_voxel_count(det);
    if (count > 0) {
        memset(det->energy, 0, count * sizeof(double));
    }
}

size_t detector_voxel_count(const detector_t *det)
{
    if (det == NULL || det->nx == 0 || det->ny == 0 || det->nz == 0) {
        return 0;
    }
    return det->nx * det->ny * det->nz;
}

size_t detector_index(const detector_t *det, size_t i, size_t j, size_t k)
{
    return (i * det->ny + j) * det->nz + k;
}

static int axis_voxel(double coord, double length, size_t n, size_t *index)
{
    double scaled;
    size_t i;

    if (coord < 0.0) {
        if (coord > -MINICALO_BOUNDARY_EPS * length) {
            coord = 0.0;
        } else {
            return -1;
        }
    } else if (coord > length) {
        if (coord < length * (1.0 + MINICALO_BOUNDARY_EPS)) {
            coord = length;
        } else {
            return -1;
        }
    }

    scaled = coord / length * (double)n;
    if (scaled >= (double)n) {
        i = n - 1;
    } else {
        i = (size_t)scaled;
    }
    *index = i;
    return 0;
}

int detector_voxel_at(const detector_t *det, double x, double y, double z,
                      size_t *i, size_t *j, size_t *k)
{
    size_t ii;
    size_t jj;
    size_t kk;

    if (det == NULL || i == NULL || j == NULL || k == NULL) {
        return -1;
    }
    if (det->nx == 0 || det->ny == 0 || det->nz == 0) {
        return -1;
    }
    if (!isfinite(x) || !isfinite(y) || !isfinite(z)) {
        return -1;
    }

    if (axis_voxel(x, det->lx, det->nx, &ii) != 0 ||
        axis_voxel(y, det->ly, det->ny, &jj) != 0 ||
        axis_voxel(z, det->lz, det->nz, &kk) != 0) {
        return -1;
    }

    *i = ii;
    *j = jj;
    *k = kk;
    return 0;
}

int detector_deposit(detector_t *det, double x, double y, double z,
                     double energy)
{
    size_t i;
    size_t j;
    size_t k;

    if (det == NULL || det->energy == NULL) {
        return -1;
    }
    if (!(energy >= 0.0) || !isfinite(energy)) {
        return -1;
    }
    if (detector_voxel_at(det, x, y, z, &i, &j, &k) != 0) {
        return -1;
    }

    det->energy[detector_index(det, i, j, k)] += energy;
    return 0;
}

double detector_total(const detector_t *det)
{
    double sum = 0.0;
    double compensation = 0.0;
    size_t count;
    size_t n;

    if (det == NULL || det->energy == NULL) {
        return 0.0;
    }
    count = detector_voxel_count(det);
    for (n = 0; n < count; ++n) {
        double y = det->energy[n] - compensation;
        double t = sum + y;
        compensation = (t - sum) - y;
        sum = t;
    }
    return sum;
}

int detector_reduce(detector_t *dst, const detector_t *src)
{
    size_t count;
    size_t n;

    if (dst == NULL || src == NULL) {
        return -1;
    }
    if (dst->energy == NULL || src->energy == NULL) {
        return -1;
    }
    if (!detector_same_geometry(dst, src)) {
        return -1;
    }

    count = detector_voxel_count(dst);
    for (n = 0; n < count; ++n) {
        dst->energy[n] += src->energy[n];
    }
    return 0;
}

int detector_same_geometry(const detector_t *a, const detector_t *b)
{
    if (a == NULL || b == NULL) {
        return 0;
    }
    return a->nx == b->nx && a->ny == b->ny && a->nz == b->nz &&
           a->dx == b->dx && a->dy == b->dy && a->dz == b->dz &&
           a->lx == b->lx && a->ly == b->ly && a->lz == b->lz;
}

static double boundary_axis(double pos, double dir, double length)
{
    if (dir > 0.0) {
        return (length - pos) / dir;
    }
    if (dir < 0.0) {
        return (0.0 - pos) / dir;
    }
    return INFINITY;
}

double detector_boundary_distance(const detector_t *det, double x, double y,
                                  double z, double ux, double uy, double uz)
{
    double tx;
    double ty;
    double tz;
    double t;

    if (det == NULL || det->lx <= 0.0 || det->ly <= 0.0 || det->lz <= 0.0) {
        return 0.0;
    }
    if (!isfinite(x) || !isfinite(y) || !isfinite(z) || !isfinite(ux) ||
        !isfinite(uy) || !isfinite(uz)) {
        return 0.0;
    }

    /* Tolerate tiny round-off excursions outside the closed box. */
    if (x < 0.0) {
        if (x > -MINICALO_BOUNDARY_EPS * det->lx) {
            x = 0.0;
        } else {
            return 0.0;
        }
    } else if (x > det->lx) {
        if (x < det->lx * (1.0 + MINICALO_BOUNDARY_EPS)) {
            x = det->lx;
        } else {
            return 0.0;
        }
    }
    if (y < 0.0) {
        if (y > -MINICALO_BOUNDARY_EPS * det->ly) {
            y = 0.0;
        } else {
            return 0.0;
        }
    } else if (y > det->ly) {
        if (y < det->ly * (1.0 + MINICALO_BOUNDARY_EPS)) {
            y = det->ly;
        } else {
            return 0.0;
        }
    }
    if (z < 0.0) {
        if (z > -MINICALO_BOUNDARY_EPS * det->lz) {
            z = 0.0;
        } else {
            return 0.0;
        }
    } else if (z > det->lz) {
        if (z < det->lz * (1.0 + MINICALO_BOUNDARY_EPS)) {
            z = det->lz;
        } else {
            return 0.0;
        }
    }

    tx = boundary_axis(x, ux, det->lx);
    ty = boundary_axis(y, uy, det->ly);
    tz = boundary_axis(z, uz, det->lz);

    t = tx;
    if (ty < t) {
        t = ty;
    }
    if (tz < t) {
        t = tz;
    }

    if (!isfinite(t) || t < 0.0) {
        return 0.0;
    }
    return t;
}
