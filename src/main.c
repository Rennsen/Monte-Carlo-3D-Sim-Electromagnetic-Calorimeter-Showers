/*
 * MiniCalo -- parallel Monte Carlo simulation of 3D electromagnetic
 * calorimeter showers using POSIX threads.
 *
 * Temporary entry point for the initial project scaffold.  The full
 * command-line interface is added together with the sequential engine.
 */

#include <stdio.h>

#include "version.h"

int main(void)
{
    printf("%s %s\n", MINICALO_PROJECT, MINICALO_VERSION);
    printf("Parallel Monte Carlo simulation of 3D electromagnetic "
           "calorimeter showers\n");
    return 0;
}
