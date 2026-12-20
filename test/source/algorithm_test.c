/* This file is part of PCSTREAM.
 * Copyright (C) 2025 FIL Research Group, ANSA Laboratory
 *
 * PCSTREAM is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published
 * by the Free Software Foundation, either version 3 of the License,
 * or (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see
 * <http://www.gnu.org/licenses/>.
 */
#define _GNU_SOURCE    /* fmemopen (glibc extension), same as \
                          source/algorithm.c */

#include "utils.h"
#include <pcstream/algorithm.h>
#include <stdio.h>
#include <stdlib.h>

#define N_MOD      10
#define N_VER      4
#define CURRENT_BW 50000000 // Bytes/s -> 50Mbps

/* Parse "Cost Value" rows (skipping the header) exactly like
 * _pcs_graph_init does, applying per-module screen-ratio weights
 * to the values. Returns the number of parsed entries, or -1. */
static int parse_metadata(const char        *buffer,
                          size_t             size,
                          double             cost[N_MOD][N_VER],
                          double             wvalue[N_MOD][N_VER],
                          const pcs_ratio_t *weights)
{
  FILE *stream = fmemopen((void *)buffer, size, "r");
  char  line[PCSTREAM_MAX_BUFF];
  float c     = 0;
  float v     = 0;
  int   t     = 0;
  int   count = 0;

  if (stream == PCSTREAM_NULL)
    return -1;

  fgets(line, sizeof(line), stream); /* header */

  while (fgets(line, sizeof(line), stream) != PCSTREAM_NULL)
  {
    if (sscanf(line, "%f %f", &c, &v) == 2 && t < N_MOD * N_VER)
    {
      cost[t / N_VER][t % N_VER] = (double)c;
      wvalue[t / N_VER][t % N_VER] =
          (double)v * (double)weights[t / N_VER];
      count++;
    }
    t++;
  }

  fclose(stream);
  return count;
}

/* Exhaustive reference optimum over all N_VER^N_MOD combinations. */
static double brute_force_best(const double cost[N_MOD][N_VER],
                               const double wvalue[N_MOD][N_VER],
                               double       bw)
{
  long long combos = 1;
  double    best   = -1.0;
  int       sel[N_MOD];
  int       i;

  for (i = 0; i < N_MOD; i++)
    combos *= N_VER;

  for (long long c = 0; c < combos; c++)
  {
    long long x  = c;
    double    tc = 0.0;
    double    tv = 0.0;
    for (i = 0; i < N_MOD; i++)
    {
      sel[i] = (int)(x % N_VER);
      x /= N_VER;
      tc += cost[i][sel[i]];
      tv += wvalue[i][sel[i]];
    }
    if (tc <= bw && tv > best)
      best = tv;
  }
  return best;
}

int main(int argc, char **argv)
{
  if (argc < 2)
  {
    return -1;
  }

  char          *metadata      = PCSTREAM_NULL;
  size_t         metadata_size = 0;
  double         cost[N_MOD][N_VER];
  double         wvalue[N_MOD][N_VER];
  int            parsed = 0;
  int            i;

  // for dp-based
  pcs_ratio_t    screen_ratio[] = {0.1F,
                                   0.2F,
                                   0.05F,
                                   0.05F,
                                   0.05F,
                                   0.05F,
                                   0.0F,
                                   0.0F,
                                   0.2F,
                                   0.3F};
  // tight bandwidths force real cost/value trade-offs
  const pcs_bw_t test_bw[]      = {50000000, 5000000, 3000000};

  // for equal
  pcs_bw_t       bitrates[N_MOD][N_VER] = {
      {8000000, 6000000, 4000000, 2000000},
      {9000000, 7000000, 5000000, 3000000},
      {8500000, 6500000, 4500000, 2500000},
      {8300000, 6300000, 4300000, 2300000},
      {8700000, 6700000, 4700000, 2700000},
      {8100000, 6100000, 4100000, 2100000},
      {8900000, 6900000, 4900000, 2900000},
      {8600000, 6600000, 4600000, 2600000},
      {8200000, 6200000, 4200000, 2200000},
      {8800000, 6800000, 4800000, 2800000}
  };

  metadata = read_file((const char *)argv[1], &metadata_size);
  if (metadata == PCSTREAM_NULL)
    return -1;

  parsed = parse_metadata(
      metadata, metadata_size, cost, wvalue, screen_ratio);
  if (parsed != N_MOD * N_VER)
  {
    fprintf(stderr,
            "metadata parse error: %d entries (expected %d)\n",
            parsed,
            N_MOD * N_VER);
    free(metadata);
    return -1;
  }

  for (unsigned b = 0; b < sizeof(test_bw) / sizeof(test_bw[0]); b++)
  {
    pcs_lod_version_t selection[N_MOD] = {0};
    pcs_ret_t         ret;
    pcs_bw_t          bw = test_bw[b];
    double            tc = 0.0;
    double            tv = 0.0;
    double            best;
    double            diff;
    double            eps;

    ret = pcs_dp_based_solution(N_MOD,
                                N_VER,
                                (void *)metadata,
                                metadata_size,
                                screen_ratio,
                                bw,
                                selection);
    PCSTREAM_CHECK_FATAL(ret);

    for (i = 0; i < N_MOD; i++)
    {
      if (selection[i] >= N_VER)
      {
        fprintf(stderr,
                "bw=%lld: invalid selection[%d]=%u\n",
                (long long)bw,
                i,
                (unsigned)selection[i]);
        free(metadata);
        return -1;
      }
      tc += cost[i][selection[i]];
      tv += wvalue[i][selection[i]];
    }

    if (tc > (double)bw * (1.0 + 1e-5))
    {
      fprintf(stderr,
              "bw=%lld: INFEASIBLE selection, total cost=%.0f\n",
              (long long)bw,
              tc);
      free(metadata);
      return -1;
    }

    best = brute_force_best(cost, wvalue, (double)bw);
    diff = tv - best;
    if (diff < 0.0)
      diff = -diff;
    eps = (best > 0.0) ? best * 1e-4 : 1e-4;

    printf("bw=%10lld  selection=[", (long long)bw);
    for (i = 0; i < N_MOD; i++)
      printf("%u ", (unsigned)selection[i]);
    printf("]  cost=%.0f  dp_value=%.6f  brute_force_optimum=%.6f\n",
           tc,
           tv,
           best);

    if (diff > eps)
    {
      fprintf(stderr,
              "bw=%lld: SUBOPTIMAL solution: dp_value=%.6f vs "
              "brute_force=%.6f\n",
              (long long)bw,
              tv,
              best);
      free(metadata);
      return -1;
    }
  }

  {
    pcs_lod_version_t sel_eq[N_MOD] = {0};
    PCSTREAM_CHECK_FATAL(pcs_equal_solution(
        N_MOD, N_VER, &bitrates[0][0], CURRENT_BW, sel_eq));
    for (i = 0; i < N_MOD; i++)
    {
      if (sel_eq[i] >= N_VER)
      {
        fprintf(stderr,
                "equal solution: invalid sel_eq[%d]=%u\n",
                i,
                (unsigned)sel_eq[i]);
        free(metadata);
        return -1;
      }
    }
  }

  printf("All checks passed: DP output is feasible and matches the "
         "brute-force optimum at every bandwidth.\n");

  free(metadata);
  return 0;
}