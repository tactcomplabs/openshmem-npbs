/*************************************************************************
 *                                                                       *
 *        N  A  S     P A R A L L E L     B E N C H M A R K S  3.3       *
 *                                                                       *
 *                                  D T					 *
 *                                                                       *
 *************************************************************************
 *                                                                       *
 *   This benchmark is part of the NAS Parallel Benchmark 3.3 suite.     *
 *                                                                       *
 *   Permission to use, copy, distribute and modify this software        *
 *   for any purpose with or without fee is hereby granted.  We          *
 *   request, however, that all derived work reference the NAS           *
 *   Parallel Benchmarks 3.3. This software is provided "as is"          *
 *   without express or implied warranty.                                *
 *                                                                       *
 *   Information on NPB 3.3, including the technical report, the         *
 *   original specifications, source code, results and information       *
 *   on how to submit new results, is available at:                      *
 *                                                                       *
 *          http:  www.nas.nasa.gov/Software/NPB                         *
 *                                                                       *
 *   Send comments or suggestions to  npb@nas.nasa.gov                   *
 *   Send bug reports to              npb-bugs@nas.nasa.gov              *
 *                                                                       *
 *         NAS Parallel Benchmarks Group                                 *
 *         NASA Ames Research Center                                     *
 *         Mail Stop: T27A-1                                             *
 *         Moffett Field, CA   94035-1000                                *
 *                                                                       *
 *         E-mail:  npb@nas.nasa.gov                                     *
 *         Fax:     (650) 604-3957                                       *
 *                                                                       *
 *************************************************************************
 *                                                                       *
 *   Author: M. Frumkin							 *
 *					 *
 *                                                                       *
 *************************************************************************/

/*
 * OpenSHMEM port of NPB 3.3.1 DT. Each graph node runs on the PE equal to
 * its index, so the job needs at least as many PEs as the graph has nodes
 * (class S: 5 for BH and WH, 12 for SH). Spare PEs only join the barriers.
 * The MPI send/recv pairs along arcs are replaced by puts into per-arc
 * receive slots with a fence and a flag (see the comment above SendResults).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "npbparams.h"
#include <shmem.h>

#ifndef CLASS
#define CLASS 'S'
#define NUM_PROCS 1
#endif

int passed_verification;
extern double randlc(double *X, double *A);
extern void c_print_results(char *name, char class, int n1, int n2, int n3,
                            int niter, int nprocs_compiled, int nprocs_total,
                            double t, double mops, char *optype,
                            int passed_verification, char *npbversion,
                            char *compiletime, char *shmemcc, char *clink,
                            char *cshmem_lib, char *cshmem_inc, char *cmpi_lib,
                            char *cmpi_inc, char *cflags, char *clinkflags);

void timer_clear(int n);
void timer_start(int n);
void timer_stop(int n);
double timer_read(int n);
int timer_on = 0, timers_tot = 64;

int verify(char *bmname, double rnm2) {
  double verify_value = 0.0;
  double epsilon = 1.0E-8;
  char cls = CLASS;
  int verified = -1;
  if (cls != 'U') {
    if (cls == 'S') {
      if (strstr(bmname, "BH")) {
        verify_value = 30892725.0;
      } else if (strstr(bmname, "WH")) {
        verify_value = 67349758.0;
      } else if (strstr(bmname, "SH")) {
        verify_value = 58875767.0;
      } else {
        fprintf(stderr, "No such benchmark as %s.\n", bmname);
      }
      verified = 0;
    } else if (cls == 'W') {
      if (strstr(bmname, "BH")) {
        verify_value = 4102461.0;
      } else if (strstr(bmname, "WH")) {
        verify_value = 204280762.0;
      } else if (strstr(bmname, "SH")) {
        verify_value = 186944764.0;
      } else {
        fprintf(stderr, "No such benchmark as %s.\n", bmname);
      }
      verified = 0;
    } else if (cls == 'A') {
      if (strstr(bmname, "BH")) {
        verify_value = 17809491.0;
      } else if (strstr(bmname, "WH")) {
        verify_value = 1289925229.0;
      } else if (strstr(bmname, "SH")) {
        verify_value = 610856482.0;
      } else {
        fprintf(stderr, "No such benchmark as %s.\n", bmname);
      }
      verified = 0;
    } else if (cls == 'B') {
      if (strstr(bmname, "BH")) {
        verify_value = 4317114.0;
      } else if (strstr(bmname, "WH")) {
        verify_value = 7877279917.0;
      } else if (strstr(bmname, "SH")) {
        verify_value = 1836863082.0;
      } else {
        fprintf(stderr, "No such benchmark as %s.\n", bmname);
        verified = 0;
      }
    } else if (cls == 'C') {
      if (strstr(bmname, "BH")) {
        verify_value = 0.0;
      } else if (strstr(bmname, "WH")) {
        verify_value = 0.0;
      } else if (strstr(bmname, "SH")) {
        verify_value = 0.0;
      } else {
        fprintf(stderr, "No such benchmark as %s.\n", bmname);
        verified = -1;
      }
    } else if (cls == 'D') {
      if (strstr(bmname, "BH")) {
        verify_value = 0.0;
      } else if (strstr(bmname, "WH")) {
        verify_value = 0.0;
      } else if (strstr(bmname, "SH")) {
        verify_value = 0.0;
      } else {
        fprintf(stderr, "No such benchmark as %s.\n", bmname);
      }
      verified = -1;
    } else {
      fprintf(stderr, "No such class as %c.\n", cls);
    }
    fprintf(stderr, " %s L2 Norm = %f\n", bmname, rnm2);
    if (verified == -1) {
      fprintf(stderr, " No verification was performed.\n");
    } else if (rnm2 - verify_value < epsilon &&
               rnm2 - verify_value >
                   -epsilon) { /* abs here does not work on ALTIX */
      verified = 1;
      fprintf(stderr, " Deviation = %f\n", (rnm2 - verify_value));
    } else {
      verified = 0;
      fprintf(stderr, " The correct verification value = %f\n", verify_value);
      fprintf(stderr, " Got value = %f\n", rnm2);
    }
  } else {
    verified = -1;
  }
  return verified;
}

int ipowMod(int a, long long int n, int md) {
  int seed = 1, q = a, r = 1;
  if (n < 0) {
    fprintf(stderr, "ipowMod: exponent must be nonnegative exp=%lld\n", n);
    n = -n; /* temp fix */
            /*    return 1; */
  }
  if (md <= 0) {
    fprintf(stderr, "ipowMod: module must be positive mod=%d", md);
    return 1;
  }
  if (n == 0)
    return 1;
  while (n > 1) {
    int n2 = n / 2;
    if (n2 * 2 == n) {
      seed = (q * q) % md;
      q = seed;
      n = n2;
    } else {
      seed = (r * q) % md;
      r = seed;
      n = n - 1;
    }
  }
  seed = (r * q) % md;
  return seed;
}

#include "DGraph.h"
DGraph *buildSH(char cls) {
  /*
    Nodes of the graph must be topologically sorted
    to avoid MPI deadlock.
  */
  DGraph *dg;
  int numSources = NUM_SOURCES; /* must be power of 2 */
  int numOfLayers = 0, tmpS = numSources >> 1;
  int firstLayerNode = 0;
  DGArc *ar = NULL;
  DGNode *nd = NULL;
  int mask = 0x0, ndid = 0, ndoff = 0;
  int i = 0, j = 0;
  char nm[BLOCK_SIZE];

  sprintf(nm, "DT_SH.%c", cls);
  dg = newDGraph(nm);

  while (tmpS > 1) {
    numOfLayers++;
    tmpS >>= 1;
  }
  for (i = 0; i < numSources; i++) {
    sprintf(nm, "Source.%d", i);
    nd = newNode(nm);
    AttachNode(dg, nd);
  }
  for (j = 0; j < numOfLayers; j++) {
    mask = 0x00000001 << j;
    for (i = 0; i < numSources; i++) {
      sprintf(nm, "Comparator.%d", (i + j * firstLayerNode));
      nd = newNode(nm);
      AttachNode(dg, nd);
      ndoff = i & (~mask);
      ndid = firstLayerNode + ndoff;
      ar = newArc(dg->node[ndid], nd);
      AttachArc(dg, ar);
      ndoff += mask;
      ndid = firstLayerNode + ndoff;
      ar = newArc(dg->node[ndid], nd);
      AttachArc(dg, ar);
    }
    firstLayerNode += numSources;
  }
  mask = 0x00000001 << numOfLayers;
  for (i = 0; i < numSources; i++) {
    sprintf(nm, "Sink.%d", i);
    nd = newNode(nm);
    AttachNode(dg, nd);
    ndoff = i & (~mask);
    ndid = firstLayerNode + ndoff;
    ar = newArc(dg->node[ndid], nd);
    AttachArc(dg, ar);
    ndoff += mask;
    ndid = firstLayerNode + ndoff;
    ar = newArc(dg->node[ndid], nd);
    AttachArc(dg, ar);
  }
  return dg;
}
DGraph *buildWH(char cls) {
  /*
    Nodes of the graph must be topologically sorted
    to avoid MPI deadlock.
  */
  int i = 0, j = 0;
  int numSources = NUM_SOURCES, maxInDeg = 4;
  int numLayerNodes = numSources, firstLayerNode = 0;
  int totComparators = 0;
  int numPrevLayerNodes = numLayerNodes;
  int id = 0, sid = 0;
  DGraph *dg;
  DGNode *nd = NULL, *source = NULL, *tmp = NULL, *snd = NULL;
  DGArc *ar = NULL;
  char nm[BLOCK_SIZE];

  sprintf(nm, "DT_WH.%c", cls);
  dg = newDGraph(nm);

  for (i = 0; i < numSources; i++) {
    sprintf(nm, "Sink.%d", i);
    nd = newNode(nm);
    AttachNode(dg, nd);
  }
  totComparators = 0;
  numPrevLayerNodes = numLayerNodes;
  while (numLayerNodes > maxInDeg) {
    numLayerNodes = numLayerNodes / maxInDeg;
    if (numLayerNodes * maxInDeg < numPrevLayerNodes)
      numLayerNodes++;
    for (i = 0; i < numLayerNodes; i++) {
      sprintf(nm, "Comparator.%d", totComparators);
      totComparators++;
      nd = newNode(nm);
      id = AttachNode(dg, nd);
      for (j = 0; j < maxInDeg; j++) {
        sid = i * maxInDeg + j;
        if (sid >= numPrevLayerNodes)
          break;
        snd = dg->node[firstLayerNode + sid];
        ar = newArc(dg->node[id], snd);
        AttachArc(dg, ar);
      }
    }
    firstLayerNode += numPrevLayerNodes;
    numPrevLayerNodes = numLayerNodes;
  }
  source = newNode("Source");
  AttachNode(dg, source);
  for (i = 0; i < numPrevLayerNodes; i++) {
    nd = dg->node[firstLayerNode + i];
    ar = newArc(source, nd);
    AttachArc(dg, ar);
  }

  for (i = 0; i < dg->numNodes / 2; i++) { /* Topological sorting */
    tmp = dg->node[i];
    dg->node[i] = dg->node[dg->numNodes - 1 - i];
    dg->node[i]->id = i;
    dg->node[dg->numNodes - 1 - i] = tmp;
    dg->node[dg->numNodes - 1 - i]->id = dg->numNodes - 1 - i;
  }
  return dg;
}
DGraph *buildBH(char cls) {
  /*
    Nodes of the graph must be topologically sorted
    to avoid MPI deadlock.
  */
  int i = 0, j = 0;
  int numSources = NUM_SOURCES, maxInDeg = 4;
  int numLayerNodes = numSources, firstLayerNode = 0;
  DGraph *dg;
  DGNode *nd = NULL, *snd = NULL, *sink = NULL;
  DGArc *ar = NULL;
  int totComparators = 0;
  int numPrevLayerNodes = numLayerNodes;
  int id = 0, sid = 0;
  char nm[BLOCK_SIZE];

  sprintf(nm, "DT_BH.%c", cls);
  dg = newDGraph(nm);

  for (i = 0; i < numSources; i++) {
    sprintf(nm, "Source.%d", i);
    nd = newNode(nm);
    AttachNode(dg, nd);
  }
  while (numLayerNodes > maxInDeg) {
    numLayerNodes = numLayerNodes / maxInDeg;
    if (numLayerNodes * maxInDeg < numPrevLayerNodes)
      numLayerNodes++;
    for (i = 0; i < numLayerNodes; i++) {
      sprintf(nm, "Comparator.%d", totComparators);
      totComparators++;
      nd = newNode(nm);
      id = AttachNode(dg, nd);
      for (j = 0; j < maxInDeg; j++) {
        sid = i * maxInDeg + j;
        if (sid >= numPrevLayerNodes)
          break;
        snd = dg->node[firstLayerNode + sid];
        ar = newArc(snd, dg->node[id]);
        AttachArc(dg, ar);
      }
    }
    firstLayerNode += numPrevLayerNodes;
    numPrevLayerNodes = numLayerNodes;
  }
  sink = newNode("Sink");
  AttachNode(dg, sink);
  for (i = 0; i < numPrevLayerNodes; i++) {
    nd = dg->node[firstLayerNode + i];
    ar = newArc(nd, sink);
    AttachArc(dg, ar);
  }
  return dg;
}

typedef struct {
  int len;
  double *val;
} Arr;
Arr *newArr(int len) {
  Arr *arr = (Arr *)malloc(sizeof(Arr));
  arr->len = len;
  arr->val = (double *)malloc(len * sizeof(double));
  return arr;
}
void arrShow(Arr *a) {
  if (!a)
    fprintf(stderr, "-- NULL array\n");
  else {
    fprintf(stderr, "-- length=%d\n", a->len);
  }
}
double CheckVal(Arr *feat) {
  double csum = 0.0;
  int i = 0;
  for (i = 0; i < feat->len; i++) {
    csum += feat->val[i] * feat->val[i] /
            feat->len; /* The truncation does not work since
                          result will be 0 for large len  */
  }
  return csum;
}
int GetFNumDPar(int *mean, int *stdev) {
  *mean = NUM_SAMPLES;
  *stdev = STD_DEVIATION;
  return 0;
}
int GetFeatureNum(char *mbname, int id) {
  double tran = 314159265.0;
  double A = 2 * id + 1;
  double denom = randlc(&tran, &A);
  char cval = 'S';
  int mean = NUM_SAMPLES, stdev = 128;
  int rtfs = 0, len = 0;
  GetFNumDPar(&mean, &stdev);
  rtfs = ipowMod((int)(1 / denom) * (int)cval, (long long int)(2 * id + 1),
                 2 * stdev);
  if (rtfs < 0)
    rtfs = -rtfs;
  len = mean - stdev + rtfs;
  return len;
}
Arr *RandomFeatures(char *bmname, int fdim, int id) {
  int len = GetFeatureNum(bmname, id) * fdim;
  Arr *feat = newArr(len);
  int nxg = 2, nyg = 2, nzg = 2, nfg = 5;
  int nx = 421, ny = 419, nz = 1427, nf = 3527;
  long long int expon = (len * (id + 1)) % 3141592;
  int seedx = ipowMod(nxg, expon, nx), seedy = ipowMod(nyg, expon, ny),
      seedz = ipowMod(nzg, expon, nz), seedf = ipowMod(nfg, expon, nf);
  int i = 0;
  if (timer_on) {
    timer_clear(id + 1);
    timer_start(id + 1);
  }
  for (i = 0; i < len; i += fdim) {
    seedx = (seedx * nxg) % nx;
    seedy = (seedy * nyg) % ny;
    seedz = (seedz * nzg) % nz;
    seedf = (seedf * nfg) % nf;
    feat->val[i] = seedx;
    feat->val[i + 1] = seedy;
    feat->val[i + 2] = seedz;
    feat->val[i + 3] = seedf;
  }
  if (timer_on) {
    timer_stop(id + 1);
    fprintf(stderr, "** RandomFeatures time in node %d = %f\n", id,
            timer_read(id + 1));
  }
  return feat;
}
void Resample(Arr *a, int blen) {
  long long int i = 0, j = 0, jlo = 0, jhi = 0;
  double avval = 0.0;
  double *nval = (double *)malloc(blen * sizeof(double));
  Arr *tmp = newArr(10);
  for (i = 0; i < blen; i++)
    nval[i] = 0.0;
  for (i = 1; i < a->len - 1; i++) {
    jlo = (int)(0.5 * (2 * i - 1) * (blen / a->len));
    jhi = (int)(0.5 * (2 * i + 1) * (blen / a->len));

    avval = a->val[i] / (jhi - jlo + 1);
    for (j = jlo; j <= jhi; j++) {
      nval[j] += avval;
    }
  }
  nval[0] = a->val[0];
  nval[blen - 1] = a->val[a->len - 1];
  free(a->val);
  a->val = nval;
  a->len = blen;
}
#define fielddim 4
Arr *WindowFilter(Arr *a, Arr *b, int w) {
  int i = 0, j = 0, k = 0;
  double rms0 = 0.0, rms1 = 0.0, rmsm1 = 0.0;
  double weight = ((double)(w + 1)) / (w + 2);

  w += 1;
  if (timer_on) {
    timer_clear(w);
    timer_start(w);
  }
  if (a->len < b->len)
    Resample(a, b->len);
  if (a->len > b->len)
    Resample(b, a->len);
  for (i = fielddim; i < a->len - fielddim; i += fielddim) {
    rms0 = (a->val[i] - b->val[i]) * (a->val[i] - b->val[i]) +
           (a->val[i + 1] - b->val[i + 1]) * (a->val[i + 1] - b->val[i + 1]) +
           (a->val[i + 2] - b->val[i + 2]) * (a->val[i + 2] - b->val[i + 2]) +
           (a->val[i + 3] - b->val[i + 3]) * (a->val[i + 3] - b->val[i + 3]);
    j = i + fielddim;
    rms1 = (a->val[j] - b->val[j]) * (a->val[j] - b->val[j]) +
           (a->val[j + 1] - b->val[j + 1]) * (a->val[j + 1] - b->val[j + 1]) +
           (a->val[j + 2] - b->val[j + 2]) * (a->val[j + 2] - b->val[j + 2]) +
           (a->val[j + 3] - b->val[j + 3]) * (a->val[j + 3] - b->val[j + 3]);
    j = i - fielddim;
    rmsm1 = (a->val[j] - b->val[j]) * (a->val[j] - b->val[j]) +
            (a->val[j + 1] - b->val[j + 1]) * (a->val[j + 1] - b->val[j + 1]) +
            (a->val[j + 2] - b->val[j + 2]) * (a->val[j + 2] - b->val[j + 2]) +
            (a->val[j + 3] - b->val[j + 3]) * (a->val[j + 3] - b->val[j + 3]);
    k = 0;
    if (rms1 < rms0) {
      k = 1;
      rms0 = rms1;
    }
    if (rmsm1 < rms0)
      k = -1;
    if (k == 0) {
      j = i + fielddim;
      a->val[i] = weight * b->val[i];
      a->val[i + 1] = weight * b->val[i + 1];
      a->val[i + 2] = weight * b->val[i + 2];
      a->val[i + 3] = weight * b->val[i + 3];
    } else if (k == 1) {
      j = i + fielddim;
      a->val[i] = weight * b->val[j];
      a->val[i + 1] = weight * b->val[j + 1];
      a->val[i + 2] = weight * b->val[j + 2];
      a->val[i + 3] = weight * b->val[j + 3];
    } else { /*if(k==-1)*/
      j = i - fielddim;
      a->val[i] = weight * b->val[j];
      a->val[i + 1] = weight * b->val[j + 1];
      a->val[i + 2] = weight * b->val[j + 2];
      a->val[i + 3] = weight * b->val[j + 3];
    }
  }
  if (timer_on) {
    timer_stop(w);
    fprintf(stderr, "** WindowFilter time in node %d = %f\n", (w - 1),
            timer_read(w));
  }
  return a;
}

/*
  OpenSHMEM port: point-to-point messages along graph arcs.

  Each arc carries exactly one message, so every PE owns one receive slot per
  in-arc of its node, on the symmetric heap: in_val[k] holds the features and
  in_len[k] is the flag, 0 until the sender has delivered. The sender puts the
  data, fences, then puts the length into the flag; the receiver waits for the
  flag to become nonzero (a feature array is never empty). Slot k of a node is
  the arc's index in the head's inArc[], which every PE knows because every PE
  builds the same graph. The slots are sized for the largest in-degree in the
  graph, so the allocation is symmetric.

  Sinks deliver their checksums to PE 0 the same way, into sink_val[] and
  sink_flag[] indexed by node id. Nothing in the graph traversal is
  collective, so a PE never waits on a PE that isn't its upstream neighbour.

  A feature array is at most (NUM_SAMPLES+STD_DEVIATION)*fielddim long: a
  source's length is GetFeatureNum()*fielddim, which is below
  (mean+stdev)*fielddim, and CombineStreams starts at NUM_SAMPLES*fielddim and
  only grows to the length of its longest input.
*/
#define MAX_FEAT_LEN ((NUM_SAMPLES + STD_DEVIATION) * fielddim)
static int maxInDeg = 0;
static long *in_len = NULL;     /* [maxInDeg] */
static double *in_val = NULL;   /* [maxInDeg][MAX_FEAT_LEN] */
static long *sink_flag = NULL;  /* [numNodes], used on PE 0 */
static double *sink_val = NULL; /* [numNodes], used on PE 0 */

void AllocBuffers(DGraph *dg) {
  int i = 0;
  for (i = 0; i < dg->numNodes; i++) {
    if (dg->node[i]->inDegree > maxInDeg)
      maxInDeg = dg->node[i]->inDegree;
  }
  in_len = (long *)shmem_malloc(maxInDeg * sizeof(long));
  in_val =
      (double *)shmem_malloc((size_t)maxInDeg * MAX_FEAT_LEN * sizeof(double));
  sink_flag = (long *)shmem_malloc(dg->numNodes * sizeof(long));
  sink_val = (double *)shmem_malloc(dg->numNodes * sizeof(double));
  if (!in_len || !in_val || !sink_flag || !sink_val) {
    fprintf(stderr, "PE %d: shmem_malloc of receive buffers failed\n",
            shmem_my_pe());
    shmem_global_exit(1);
  }
  memset(in_len, 0, maxInDeg * sizeof(long));
  memset(sink_flag, 0, dg->numNodes * sizeof(long));
  /* No PE may deliver into a slot before its owner has cleared it */
  shmem_barrier_all();
}

void FreeBuffers(void) {
  shmem_free(sink_val);
  shmem_free(sink_flag);
  shmem_free(in_val);
  shmem_free(in_len);
}

int InSlot(DGNode *head, DGArc *ar) {
  int k = 0;
  for (k = 0; k < head->inDegree; k++) {
    if (head->inArc[k] == ar)
      return k;
  }
  fprintf(stderr, "Arc %d is not an in-arc of %s\n", ar->id, head->name);
  shmem_global_exit(1);
  return -1;
}

Arr *RecvFeat(int k) {
  Arr *feat = NULL;
  shmem_long_wait_until(&in_len[k], SHMEM_CMP_GT, 0);
  feat = newArr((int)in_len[k]);
  memcpy(feat->val, &in_val[(size_t)k * MAX_FEAT_LEN],
         feat->len * sizeof(double));
  return feat;
}

int SendResults(DGraph *dg, DGNode *nd, Arr *feat) {
  int i = 0, k = 0;
  DGArc *ar = NULL;
  DGNode *head = NULL;
  if (!feat)
    return 0;
  if (feat->len <= 0 || feat->len > MAX_FEAT_LEN) {
    fprintf(stderr, "%s: feature length %d outside (0,%d]\n", nd->name,
            feat->len, MAX_FEAT_LEN);
    shmem_global_exit(1);
  }
  for (i = 0; i < nd->outDegree; i++) {
    ar = nd->outArc[i];
    if (ar->tail != nd)
      continue;
    head = ar->head;
    if (head->address != nd->address) {
      k = InSlot(head, ar);
      shmem_double_put(&in_val[(size_t)k * MAX_FEAT_LEN], feat->val, feat->len,
                       head->address);
      shmem_fence();
      shmem_long_p(&in_len[k], feat->len, head->address);
    }
  }
  shmem_quiet();
  return 1;
}

Arr *CombineStreams(DGraph *dg, DGNode *nd) {
  Arr *resfeat = newArr(NUM_SAMPLES * fielddim);
  int i = 0;
  DGArc *ar = NULL;
  DGNode *tail = NULL;
  Arr *feat = NULL, *featp = NULL;

  if (nd->inDegree == 0)
    return NULL;
  for (i = 0; i < nd->inDegree; i++) {
    ar = nd->inArc[i];
    if (ar->head != nd)
      continue;
    tail = ar->tail;
    if (tail->address != nd->address) {
      feat = RecvFeat(i);
      resfeat = WindowFilter(resfeat, feat, nd->id);
      free(feat);
    } else {
      featp = (Arr *)tail->feat;
      feat = newArr(featp->len);
      memcpy(feat->val, featp->val, featp->len * sizeof(double));
      resfeat = WindowFilter(resfeat, feat, nd->id);
      free(feat);
    }
  }
  for (i = 0; i < resfeat->len; i++)
    resfeat->val[i] = ((int)resfeat->val[i]) / nd->inDegree;
  nd->feat = resfeat;
  return nd->feat;
}

double Reduce(Arr *a, int w) {
  double retv = 0.0;
  if (timer_on) {
    timer_clear(w);
    timer_start(w);
  }
  retv = (int)(w * CheckVal(a)); /* The casting needed for node
                                    and array dependent verifcation */
  if (timer_on) {
    timer_stop(w);
    fprintf(stderr, "** Reduce time in node %d = %f\n", (w - 1), timer_read(w));
  }
  return retv;
}

double ReduceStreams(DGraph *dg, DGNode *nd) {
  double csum = 0.0;
  int i = 0;
  DGArc *ar = NULL;
  DGNode *tail = NULL;
  Arr *feat = NULL;
  double retv = 0.0;

  for (i = 0; i < nd->inDegree; i++) {
    ar = nd->inArc[i];
    if (ar->head != nd)
      continue;
    tail = ar->tail;
    if (tail->address != nd->address) {
      feat = RecvFeat(i);
      csum += Reduce(feat, (nd->id + 1));
      free(feat);
    } else {
      csum += Reduce(tail->feat, (nd->id + 1));
    }
  }
  if (nd->inDegree > 0)
    csum = (((long long int)csum) / nd->inDegree);
  retv = (nd->id + 1) * csum;
  return retv;
}

int ProcessNodes(DGraph *dg, int me) {
  double chksum = 0.0;
  Arr *feat = NULL;
  int i = 0, verified = 0;
  DGNode *nd = NULL;
  double rchksum = 0.0;

  for (i = 0; i < dg->numNodes; i++) {
    nd = dg->node[i];
    if (nd->address != me)
      continue;
    if (strstr(nd->name, "Source")) {
      nd->feat = RandomFeatures(dg->name, fielddim, nd->id);
      SendResults(dg, nd, nd->feat);
    } else if (strstr(nd->name, "Sink")) {
      chksum = ReduceStreams(dg, nd);
      shmem_double_p(&sink_val[nd->id], chksum, 0);
      shmem_fence();
      shmem_long_p(&sink_flag[nd->id], 1, 0);
      shmem_quiet();
    } else {
      feat = CombineStreams(dg, nd);
      SendResults(dg, nd, feat);
    }
  }
  if (me == 0) { /* Report node */
    rchksum = 0.0;
    chksum = 0.0;
    for (i = 0; i < dg->numNodes; i++) {
      nd = dg->node[i];
      if (!strstr(nd->name, "Sink"))
        continue;
      shmem_long_wait_until(&sink_flag[nd->id], SHMEM_CMP_EQ, 1);
      rchksum = sink_val[nd->id];
      chksum += rchksum;
    }
    verified = verify(dg->name, chksum);
  }
  return verified;
}

int main(int argc, char **argv) {
  int my_rank, comm_size;
  int i;
  DGraph *dg = NULL;
  int verified = 0, featnum = 0;
  double bytes_sent = 2.0, tot_time = 0.0;

  shmem_init();
  my_rank = shmem_my_pe();
  comm_size = shmem_n_pes();

  if (argc != 2 ||
      (strncmp(argv[1], "BH", 2) != 0 && strncmp(argv[1], "WH", 2) != 0 &&
       strncmp(argv[1], "SH", 2) != 0)) {
    if (my_rank == 0) {
      fprintf(stderr, "** Usage: oshrun -np N ../bin/dt.S.x GraphName\n");
      fprintf(stderr, "** Where \n   - N is integer number of PEs\n");
      fprintf(stderr, "   - S is the class S, W, or A \n");
      fprintf(
          stderr,
          "   - GraphName is the communication graph name BH, WH, or SH.\n");
      fprintf(stderr, "   - the number of PEs N should not be be less than \n");
      fprintf(stderr, "     the number of nodes in the graph\n");
    }
    shmem_finalize();
    exit(0);
  }
  if (strncmp(argv[1], "BH", 2) == 0) {
    dg = buildBH(CLASS);
  } else if (strncmp(argv[1], "WH", 2) == 0) {
    dg = buildWH(CLASS);
  } else if (strncmp(argv[1], "SH", 2) == 0) {
    dg = buildSH(CLASS);
  }

  if (timer_on && dg->numNodes + 1 > timers_tot) {
    timer_on = 0;
    if (my_rank == 0)
      fprintf(stderr, "Not enough timers. Node timeing is off. \n");
  }
  if (dg->numNodes > comm_size) {
    if (my_rank == 0) {
      fprintf(stderr, "**  The number of PEs should not be less than \n");
      fprintf(stderr, "**  the number of nodes in the graph\n");
      fprintf(stderr, "**  Number of PEs = %d\n", comm_size);
      fprintf(stderr, "**  Number nodes in the graph = %d\n", dg->numNodes);
    }
    shmem_finalize();
    exit(0);
  }
  for (i = 0; i < dg->numNodes; i++) {
    dg->node[i]->address = i;
  }
  AllocBuffers(dg);
  if (my_rank == 0) {
    printf("\n\n NAS Parallel Benchmarks 3.3 -- DT Benchmark (OpenSHMEM)\n\n");
    graphShow(dg, 0);
    timer_clear(0);
    timer_start(0);
  }
  verified = ProcessNodes(dg, my_rank);

  featnum = NUM_SAMPLES * fielddim;
  bytes_sent = featnum * dg->numArcs;
  bytes_sent /= 1048576;
  if (my_rank == 0) {
    timer_stop(0);
    tot_time = timer_read(0);
    c_print_results(dg->name, CLASS, featnum, 0, 0, dg->numNodes, 0, comm_size,
                    tot_time, bytes_sent / tot_time, "bytes transmitted",
                    verified, NPBVERSION, COMPILETIME, SHMEMCC, CLINK,
                    CSHMEM_LIB, CSHMEM_INC, CMPI_LIB, CMPI_INC, CFLAGS,
                    CLINKFLAGS);
  }
  /* PE 0 has read every sink's checksum, so all deliveries are done */
  shmem_barrier_all();
  FreeBuffers();
  shmem_finalize();
  return 0;
}
