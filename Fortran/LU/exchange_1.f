
c---------------------------------------------------------------------
c---------------------------------------------------------------------

      subroutine exchange_1( g,k,iex )

c---------------------------------------------------------------------
c---------------------------------------------------------------------

c---------------------------------------------------------------------
c   Wavefront exchange of one k-plane for blts (iex = 0: receive from
c   north and west; iex = 2: send south and east) and buts (iex = 1:
c   receive from south and east; iex = 3: send north and west).
c
c   Only some PEs are active at a time, so this can't use barriers.
c   The sender puts the plane into a receive slot that is private to
c   (direction, k) on the neighbour (xbuf_* in applu.incl), then
c   shmem_fence, then sets the slot's flag to the current epoch xseq.
c   The receiver waits for flag >= xseq and unpacks.
c
c   No slot is written twice in one time step: each plane is sent once
c   per direction, and blts and buts use disjoint directions. Across
c   time steps, ssor advances xseq (identically on every PE) at the top
c   of each step and ends each step's sweeps with a barrier, so no PE
c   overwrites a slot before its owner has consumed the previous step's
c   data. Neighbours in a column (row) share jst/jend (ist/iend), so
c   the slots are indexed by the sender's j (i) as in the MPI version.
c---------------------------------------------------------------------

      implicit none

      include 'mpinpb.h'
      include 'applu.incl'

      double precision  g(5,-1:isiz1+2,-1:isiz2+2,isiz3)
      integer k
      integer iex
      integer i, j
      double precision dum(5,isiz1+isiz2)




      if( iex .eq. 0 ) then

          if( north .ne. -1 ) then
              call shmem_int4_wait_until(xflg_n(k), SHMEM_CMP_GE,
     >                                   xseq)
              do j=jst,jend
                  g(1,0,j,k) = xbuf_n(1,j,k)
                  g(2,0,j,k) = xbuf_n(2,j,k)
                  g(3,0,j,k) = xbuf_n(3,j,k)
                  g(4,0,j,k) = xbuf_n(4,j,k)
                  g(5,0,j,k) = xbuf_n(5,j,k)
              enddo
          endif

          if( west .ne. -1 ) then
              call shmem_int4_wait_until(xflg_w(k), SHMEM_CMP_GE,
     >                                   xseq)
              do i=ist,iend
                  g(1,i,0,k) = xbuf_w(1,i,k)
                  g(2,i,0,k) = xbuf_w(2,i,k)
                  g(3,i,0,k) = xbuf_w(3,i,k)
                  g(4,i,0,k) = xbuf_w(4,i,k)
                  g(5,i,0,k) = xbuf_w(5,i,k)
              enddo
          endif

      else if( iex .eq. 1 ) then

          if( south .ne. -1 ) then
              call shmem_int4_wait_until(xflg_s(k), SHMEM_CMP_GE,
     >                                   xseq)
              do j=jst,jend
                  g(1,nx+1,j,k) = xbuf_s(1,j,k)
                  g(2,nx+1,j,k) = xbuf_s(2,j,k)
                  g(3,nx+1,j,k) = xbuf_s(3,j,k)
                  g(4,nx+1,j,k) = xbuf_s(4,j,k)
                  g(5,nx+1,j,k) = xbuf_s(5,j,k)
              enddo
          endif

          if( east .ne. -1 ) then
              call shmem_int4_wait_until(xflg_e(k), SHMEM_CMP_GE,
     >                                   xseq)
              do i=ist,iend
                  g(1,i,ny+1,k) = xbuf_e(1,i,k)
                  g(2,i,ny+1,k) = xbuf_e(2,i,k)
                  g(3,i,ny+1,k) = xbuf_e(3,i,k)
                  g(4,i,ny+1,k) = xbuf_e(4,i,k)
                  g(5,i,ny+1,k) = xbuf_e(5,i,k)
              enddo
          endif

      else if( iex .eq. 2 ) then

c---------------------------------------------------------------------
c   to the south neighbour this plane comes from the north, and to
c   the east neighbour from the west
c---------------------------------------------------------------------
          if( south .ne. -1 ) then
              do j=jst,jend
                  dum(1,j) = g(1,nx,j,k)
                  dum(2,j) = g(2,nx,j,k)
                  dum(3,j) = g(3,nx,j,k)
                  dum(4,j) = g(4,nx,j,k)
                  dum(5,j) = g(5,nx,j,k)
              enddo
              call shmem_double_put(xbuf_n(1,jst,k), dum(1,jst),
     >                              5*(jend-jst+1), south)
              call shmem_fence()
              call shmem_int4_p(xflg_n(k), xseq, south)
          endif

          if( east .ne. -1 ) then
              do i=ist,iend
                  dum(1,i) = g(1,i,ny,k)
                  dum(2,i) = g(2,i,ny,k)
                  dum(3,i) = g(3,i,ny,k)
                  dum(4,i) = g(4,i,ny,k)
                  dum(5,i) = g(5,i,ny,k)
              enddo
              call shmem_double_put(xbuf_w(1,ist,k), dum(1,ist),
     >                              5*(iend-ist+1), east)
              call shmem_fence()
              call shmem_int4_p(xflg_w(k), xseq, east)
          endif

      else

c---------------------------------------------------------------------
c   to the north neighbour this plane comes from the south, and to
c   the west neighbour from the east
c---------------------------------------------------------------------
          if( north .ne. -1 ) then
              do j=jst,jend
                  dum(1,j) = g(1,1,j,k)
                  dum(2,j) = g(2,1,j,k)
                  dum(3,j) = g(3,1,j,k)
                  dum(4,j) = g(4,1,j,k)
                  dum(5,j) = g(5,1,j,k)
              enddo
              call shmem_double_put(xbuf_s(1,jst,k), dum(1,jst),
     >                              5*(jend-jst+1), north)
              call shmem_fence()
              call shmem_int4_p(xflg_s(k), xseq, north)
          endif

          if( west .ne. -1 ) then
              do i=ist,iend
                  dum(1,i) = g(1,i,1,k)
                  dum(2,i) = g(2,i,1,k)
                  dum(3,i) = g(3,i,1,k)
                  dum(4,i) = g(4,i,1,k)
                  dum(5,i) = g(5,i,1,k)
              enddo
              call shmem_double_put(xbuf_e(1,ist,k), dum(1,ist),
     >                              5*(iend-ist+1), west)
              call shmem_fence()
              call shmem_int4_p(xflg_e(k), xseq, west)
          endif

      endif

      end
