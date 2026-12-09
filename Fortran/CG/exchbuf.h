c---------------------------------------------------------------------
c  Receive buffer for CG's pairwise SHMEM exchanges (see exch_put in
c  cg.f). On the symmetric heap (a Cray pointer, allocated in
c  initialize_shmem), not in COMMON, so that puts between guests go
c  over native cxl RMA instead of the emulation static data gets. Two
c  slots, each large enough for a PE's whole row block (at most
c  na/num_proc_rows+1 elements), which also covers the 2-element
c  butterfly sums. Include after npbparams.h.
c---------------------------------------------------------------------

      integer            exch_buf_len
      parameter        ( exch_buf_len = na/num_proc_rows+2 )

      double precision   exch_buf(exch_buf_len, 0:1)
      pointer          ( p_exch_buf, exch_buf )
      integer            exch_slot
      common /exchbuf/   p_exch_buf, exch_slot
