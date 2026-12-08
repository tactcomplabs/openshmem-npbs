
c---------------------------------------------------------------------
c---------------------------------------------------------------------

      subroutine init_comm

c---------------------------------------------------------------------
c---------------------------------------------------------------------

c---------------------------------------------------------------------
c
c   initialize SHMEM and establish rank and size
c
c This is a module in the OpenSHMEM port of the MPI implementation of
c LUSSOR pseudo application from the NAS Parallel Benchmarks.
c
c---------------------------------------------------------------------

      implicit none

      include 'mpinpb.h'
      include 'applu.incl'

      integer nodedim
      integer num_pes, my_pe
      integer ierr


c---------------------------------------------------------------------
c    initialize SHMEM; shmem_init() registers shmem_finalize() with
c    atexit, so lu.f has no finalize call
c---------------------------------------------------------------------
      call start_pes(0)

c---------------------------------------------------------------------
c   establish the global rank of this process
c---------------------------------------------------------------------
      id = my_pe()

c---------------------------------------------------------------------
c   establish the size of the global group
c---------------------------------------------------------------------
      num = num_pes()

      if (num .lt. nnodes_compiled) then
         if (id .eq. 0) write (*,2000) num, nnodes_compiled
2000     format(' Error: number of processes',i6,
     >          ' less than compiled',i6)
         call shmem_global_exit(1)
      endif

      ndim   = nodedim(num)

      root = 0
      psync_bcast  = SHMEM_SYNC_VALUE
      psync_reduce = SHMEM_SYNC_VALUE

c---------------------------------------------------------------------
c   Receive buffers on the symmetric heap (see applu.incl). shpalloc
c   is collective, so every PE allocates the same sizes in the same
c   order. Lengths are in 32-bit words.
c---------------------------------------------------------------------
      call shpalloc(p_buf1,   2*5*2*isizxy*isiz3, ierr, 1)
      call shpalloc(p_buf2,   2*5*2*isizxy*isiz3, ierr, 1)
      call shpalloc(p_xbuf_n, 2*5*isiz2*isiz3,    ierr, 1)
      call shpalloc(p_xbuf_s, 2*5*isiz2*isiz3,    ierr, 1)
      call shpalloc(p_xbuf_w, 2*5*isiz1*isiz3,    ierr, 1)
      call shpalloc(p_xbuf_e, 2*5*isiz1*isiz3,    ierr, 1)
      call shpalloc(p_xflg_n, isiz3,              ierr, 1)
      call shpalloc(p_xflg_s, isiz3,              ierr, 1)
      call shpalloc(p_xflg_w, isiz3,              ierr, 1)
      call shpalloc(p_xflg_e, isiz3,              ierr, 1)

c---------------------------------------------------------------------
c   exchange_1 flags and epoch; the barrier makes sure no neighbour's
c   first flag put lands before this PE has cleared its flags
c---------------------------------------------------------------------
      xflg_n = 0
      xflg_s = 0
      xflg_w = 0
      xflg_e = 0
      xseq   = 0
      call shmem_barrier_all()


      return
      end
