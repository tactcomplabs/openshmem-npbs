/*
 * Fortran SHMEM bindings for the OpenSHMEM NAS Parallel Benchmarks, on top
 * of OSSS OpenSHMEM, which ships C/C++ bindings only.
 *
 * Covers exactly the routines the Fortran benchmarks call (EP, MG, BT, SP,
 * CG, FT, LU), with gfortran's calling convention: lowercase names with a
 * trailing underscore, every argument by reference, default INTEGER is a C int.
 *
 * The caller's pSync arrays are ignored. Each collective instead gets one from
 * a rotating pool of C 'long' arrays on the symmetric heap. This works around
 * pSync bugs in the benchmarks (arrays sized for a broadcast but passed to a
 * reduction, the same array reused by back-to-back collectives with no
 * barrier in between) and the 4-byte INTEGER vs 8-byte long mismatch. It
 * relies on every collective of a kind running over the same active set on
 * every PE, in the same order, which holds for these benchmarks. FT's
 * all-to-alls are the exception: they run concurrently over disjoint active
 * sets, which is fine as those sets touch disjoint PEs' pSync, and FT puts a
 * barrier_all ahead of each one.
 *
 * The C start_pes() is overridden too: OSSS's calls only its internal
 * shmemc_init(), skipping what shmem_init() sets up on top (the collectives
 * table, so the first barrier calls a NULL pointer; progress threads; the
 * atexit finalize). IS calls it, and linking this library ahead of libshmem
 * makes the definition below win.
 *
 * MPI_Wtime is also provided: the benchmarks only use it as a timer, and
 * mpif.h in this directory gives them the few MPI constants they reference,
 * so they don't need an MPI library at all.
 */

#include <shmem.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
/*
 * A PE can run ahead of a slower one by up to the number of collectives that
 * don't synchronise all PEs (a broadcast root doesn't wait). The longest such
 * run in the benchmarks is LU's ten input broadcasts (bcast_inputs.f), which
 * end in a barrier.
 */
#define FSHMEM_PSYNC_POOL 16

static long *bcast_psync;    /* FSHMEM_PSYNC_POOL x SHMEM_BCAST_SYNC_SIZE */
static long *reduce_psync;   /* FSHMEM_PSYNC_POOL x SHMEM_REDUCE_SYNC_SIZE */
static long *alltoall_psync; /* FSHMEM_PSYNC_POOL x SHMEM_ALLTOALL_SYNC_SIZE */
static unsigned bcast_next;
static unsigned reduce_next;
static unsigned alltoall_next;

static long *fshmem_psync_alloc(size_t count) {
  long *psync = shmem_malloc(FSHMEM_PSYNC_POOL * count * sizeof(*psync));

  if (psync == NULL) {
    abort();
  }

  memset(psync, SHMEM_SYNC_VALUE, FSHMEM_PSYNC_POOL * count * sizeof(long));
  return psync;
}

static long *fshmem_bcast_psync(void) {
  return bcast_psync +
         (bcast_next++ % FSHMEM_PSYNC_POOL) * SHMEM_BCAST_SYNC_SIZE;
}

static long *fshmem_reduce_psync(void) {
  return reduce_psync +
         (reduce_next++ % FSHMEM_PSYNC_POOL) * SHMEM_REDUCE_SYNC_SIZE;
}

static long *fshmem_alltoall_psync(void) {
  return alltoall_psync +
         (alltoall_next++ % FSHMEM_PSYNC_POOL) * SHMEM_ALLTOALL_SYNC_SIZE;
}

/* Setup */

/* Start PEs (C) */
void start_pes(int npes) {
  (void)npes; /* ignored, as by OSSS's own start_pes() */
  shmem_init();
}

/* Start PEs (FORTRAN) */
void start_pes_(const int *npes) {
  (void)npes; /* ignored, as by the C start_pes() */
  shmem_init();

  bcast_psync = fshmem_psync_alloc(SHMEM_BCAST_SYNC_SIZE);
  reduce_psync = fshmem_psync_alloc(SHMEM_REDUCE_SYNC_SIZE);
  alltoall_psync = fshmem_psync_alloc(SHMEM_ALLTOALL_SYNC_SIZE);
  /* Every PE's pool is initialised before anyone uses it */
  shmem_barrier_all();
}

/*
 * Symmetric heap allocation through a Cray pointer, as SGI/Cray SHPALLOC:
 * len counts 32-bit words, errcode is 0 on success, and a nonzero abort
 * makes failure fatal. Collective, like shmem_malloc: every PE must call it
 * in the same order with the same length. Benchmarks use it for arrays that
 * peers put into or get from, so those transfers go over native RMA instead
 * of the emulation that statically allocated (COMMON) arrays get.
 */
void shpalloc_(void **addr, const int *len, int *errcode, const int *abrt) {
  *addr = shmem_malloc((size_t)*len * 4);
  if (*addr == NULL) {
    fprintf(stderr, "fshmem: shpalloc of %d words failed\n", *len);
    if (*abrt) {
      shmem_global_exit(1);
    }
    *errcode = -1;
    return;
  }
  *errcode = 0;
}

void shpdeallc_(void **addr, int *errcode, const int *abrt) {
  (void)abrt;
  shmem_free(*addr);
  *addr = NULL;
  *errcode = 0;
}

int my_pe_(void) { return shmem_my_pe(); }

int num_pes_(void) { return shmem_n_pes(); }

/* MPI_Abort substitute- kills PEs waiting in a collective */
void shmem_global_exit_(const int *status) { shmem_global_exit(*status); }

/* Synchronisation */

void shmem_barrier_all_(void) { shmem_barrier_all(); }

/* Ordering */

void shmem_fence_(void) { shmem_fence(); }

void shmem_quiet_(void) { shmem_quiet(); }

/* RMA; len counts elements */

void shmem_double_put_(double *target, const double *source, const int *len,
                       const int *pe) {
  shmem_double_put(target, source, (size_t)*len, *pe);
}

void shmem_double_get_(double *target, const double *source, const int *len,
                       const int *pe) {
  shmem_double_get(target, source, (size_t)*len, *pe);
}

/* Single-element put of a default INTEGER, e.g. a flag after a fence */
void shmem_int4_p_(int *dest, const int *value, const int *pe) {
  shmem_int_p(dest, *value, *pe);
}

/* Point-to-point synchronisation */

/*
 * The Fortran SHMEM_CMP_* codes are mapped here, not passed through, so that
 * they need not match OSSS's C enum. They are 0..5 both in mpp/shmem.fh in
 * this directory and in Open MPI's, which a plain oshcc compile picks up
 * instead when Open MPI shares OSSS's prefix (config/make.def avoids that).
 */
static int fshmem_cmp(int fcmp) {
  switch (fcmp) {
  case 0:
    return SHMEM_CMP_EQ;
  case 1:
    return SHMEM_CMP_NE;
  case 2:
    return SHMEM_CMP_GT;
  case 3:
    return SHMEM_CMP_LE;
  case 4:
    return SHMEM_CMP_LT;
  case 5:
    return SHMEM_CMP_GE;
  default:
    fprintf(stderr, "fshmem: unknown SHMEM_CMP code %d\n", fcmp);
    abort();
  }
}

void shmem_int4_wait_until_(int *ivar, const int *cmp, const int *value) {
  shmem_int_wait_until(ivar, fshmem_cmp(*cmp), *value);
}

/* Broadcasts; nelems counts 4- or 8-byte elements */

#define FSHMEM_BROADCAST(_fname, _cname)                                       \
  void _fname(void *target, const void *source, const int *nelems,             \
              const int *pe_root, const int *pe_start,                         \
              const int *log_pe_stride, const int *pe_size, int *psync) {      \
    (void)psync;                                                               \
    _cname(target, source, (size_t)*nelems, *pe_root, *pe_start,               \
           *log_pe_stride, *pe_size, fshmem_bcast_psync());                    \
  }

FSHMEM_BROADCAST(shmem_broadcast4_, shmem_broadcast32)
FSHMEM_BROADCAST(shmem_broadcast8_, shmem_broadcast64)

/* Reductions */

#define FSHMEM_REDUCE(_fname, _cname, _type)                                   \
  void _fname(_type *target, const _type *source, const int *nreduce,          \
              const int *pe_start, const int *log_pe_stride,                   \
              const int *pe_size, _type *pwrk, int *psync) {                   \
    (void)psync;                                                               \
    _cname(target, source, *nreduce, *pe_start, *log_pe_stride, *pe_size,      \
           pwrk, fshmem_reduce_psync());                                       \
  }

FSHMEM_REDUCE(shmem_real8_sum_to_all_, shmem_double_sum_to_all, double)
FSHMEM_REDUCE(shmem_real8_max_to_all_, shmem_double_max_to_all, double)
FSHMEM_REDUCE(shmem_real8_min_to_all_, shmem_double_min_to_all, double)
FSHMEM_REDUCE(shmem_int4_max_to_all_, shmem_int_max_to_all, int)

/* All-to-all; nelems counts 8-byte elements per PE pair */

void shmem_alltoall64_(void *target, const void *source, const int *nelems,
                       const int *pe_start, const int *log_pe_stride,
                       const int *pe_size, int *psync) {
  (void)psync;
  shmem_alltoall64(target, source, (size_t)*nelems, *pe_start, *log_pe_stride,
                   *pe_size, fshmem_alltoall_psync());
}

/* MPI_Wtime, for the benchmarks' timers */

double mpi_wtime_(void) {
  struct timespec ts;

  clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec + ts.tv_nsec * 1e-9;
}
