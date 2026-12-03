
c---------------------------------------------------------------------
c---------------------------------------------------------------------

      subroutine glob_reduce(op, src, dst, n)

c---------------------------------------------------------------------
c---------------------------------------------------------------------

c---------------------------------------------------------------------
c   All-reduce of n doubles over all PEs, op = 'sum', 'min' or 'max'.
c   Replaces MPI_ALLREDUCE (and MPI_Reduce, whose result only the root
c   uses). src and dst may be local and may alias: they are copied
c   through the symmetric red_src/red_dst in mpinpb.h.
c
c   The leading barrier keeps a PE that is ahead from writing into a
c   slower PE's red_dst for this reduction while that PE is still
c   copying out the previous result. Every call site runs a few times
c   per run, so the extra barrier costs nothing measurable.
c---------------------------------------------------------------------

      implicit none

      include 'mpinpb.h'
      include 'applu.incl'

      character*3 op
      integer n
      double precision src(n), dst(n)

      integer i


      if (n .gt. red_len) then
         write (*,*) 'glob_reduce: n =', n, ' > red_len =', red_len
         call shmem_global_exit(1)
      endif

      do i = 1, n
         red_src(i) = src(i)
      end do

      call shmem_barrier_all()

      if (op .eq. 'sum') then
         call shmem_real8_sum_to_all(red_dst, red_src, n, 0, 0, num,
     >                               pwrk, psync_reduce)
      else if (op .eq. 'min') then
         call shmem_real8_min_to_all(red_dst, red_src, n, 0, 0, num,
     >                               pwrk, psync_reduce)
      else if (op .eq. 'max') then
         call shmem_real8_max_to_all(red_dst, red_src, n, 0, 0, num,
     >                               pwrk, psync_reduce)
      else
         write (*,*) 'glob_reduce: unknown op ', op
         call shmem_global_exit(1)
      endif

      do i = 1, n
         dst(i) = red_dst(i)
      end do

      return
      end
