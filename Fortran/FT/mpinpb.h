
c---------------------------------------------------------------------
c---------------------------------------------------------------------

      include 'mpif.h'
      include 'mpp/shmem.fh'

c---------------------------------------------------------------------
c fshmem ignores the pSync arrays it is passed (it uses its own pool),
c so these only satisfy the interface. pWrk is passed through to OSSS,
c and reduction work arrays must be symmetric, hence the COMMON.
c psync_alltoall is sized locally: oshcc's own include directory can
c hold another implementation's mpp/shmem.fh, which shadows fshmem's
c and has no SHMEM_ALLTOALL_SYNC_SIZE.
c---------------------------------------------------------------------
      integer          psync_bcast(SHMEM_BCAST_SYNC_SIZE),
     >                 psync_reduce(SHMEM_REDUCE_SYNC_SIZE),
     >                 psync_alltoall(1)
      double precision pwrk(SHMEM_REDUCE_MIN_WRKDATA_SIZE)
      common /shmemsync/ pwrk, psync_bcast, psync_reduce,
     >                   psync_alltoall
