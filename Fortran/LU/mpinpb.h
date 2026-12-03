
c---------------------------------------------------------------------
c---------------------------------------------------------------------

      include 'mpif.h'
      include 'mpp/shmem.fh'

c---------------------------------------------------------------------
c node, no_nodes and the comm_* handles are unused and kept only so
c /mpistuff/ has the same names as in the MPI version.
c---------------------------------------------------------------------
      integer           node, no_nodes, root, comm_setup,
     >                  comm_solve, comm_rhs
      common /mpistuff/ node, no_nodes, root, comm_setup,
     >                  comm_solve, comm_rhs

c---------------------------------------------------------------------
c Reduction sources and targets must be symmetric, so the MPI code's
c local dummy arrays are copied through red_src/red_dst (COMMON). Sized
c for the largest reduction, the t_last+2 = 12 timers in lu.f. fshmem
c ignores the pSync arrays it is passed (it uses its own pool), so they
c only satisfy the interface. pWrk is passed through to OSSS and must
c be symmetric too.
c---------------------------------------------------------------------
      integer          red_len
      parameter        (red_len = 12)
      double precision red_src(red_len), red_dst(red_len)
      integer          psync_bcast(SHMEM_BCAST_SYNC_SIZE),
     >                 psync_reduce(SHMEM_REDUCE_SYNC_SIZE)
      double precision pwrk(SHMEM_REDUCE_MIN_WRKDATA_SIZE)
      common /shmemsync/ red_src, red_dst, pwrk, psync_bcast,
     >                   psync_reduce
