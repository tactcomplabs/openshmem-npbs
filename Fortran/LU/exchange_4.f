
c---------------------------------------------------------------------
c---------------------------------------------------------------------

      subroutine exchange_4(g,h,ibeg,ifin1,jbeg,jfin1)

c---------------------------------------------------------------------
c---------------------------------------------------------------------

c---------------------------------------------------------------------
c   compute the right hand side based on exact solution
c---------------------------------------------------------------------

      implicit none

      include 'mpinpb.h'
      include 'applu.incl'

c---------------------------------------------------------------------
c  input parameters
c---------------------------------------------------------------------
      double precision  g(0:isiz2+1,0:isiz3+1), 
     >        h(0:isiz2+1,0:isiz3+1)
      integer ibeg, ifin1
      integer jbeg, jfin1

c---------------------------------------------------------------------
c  local variables
c---------------------------------------------------------------------
      integer i, j
      integer ny2
      double precision  dum(1024)




      ny2 = ny + 2

c---------------------------------------------------------------------
c   Every PE calls this. Barrier, put, barrier, unpack, once for
c   east/west and again for north/south. The north/south message
c   includes the halo columns j = 0 and ny+1 filled by the east/west
c   phase, so the phases can't share a barrier, and they use different
c   receive buffers (buf1 from the east, buf2 from the south) because
c   a PE may put north while its north neighbour is still unpacking
c   buf1. The leading barrier protects buf1 from the previous user.
c---------------------------------------------------------------------
      call shmem_barrier_all()

c---------------------------------------------------------------------
c   communicate in the east and west directions
c---------------------------------------------------------------------

c---------------------------------------------------------------------
c   send west (arrives in the west neighbour's buf1)
c---------------------------------------------------------------------
      if (jbeg.eq.1) then
        do i = 1,nx
          dum(i) = g(i,1)
          dum(i+nx) = h(i,1)
        end do

        call shmem_double_put(buf1, dum, 2*nx, west)

      end if

      call shmem_barrier_all()

c---------------------------------------------------------------------
c   receive from east
c---------------------------------------------------------------------
      if (jfin1.eq.ny) then
        call xch_copy(2*nx, buf1, dum)

        do i = 1,nx
          g(i,ny+1) = dum(i)
          h(i,ny+1) = dum(i+nx)
        end do

      end if

c---------------------------------------------------------------------
c   communicate in the south and north directions
c---------------------------------------------------------------------

c---------------------------------------------------------------------
c   send north (arrives in the north neighbour's buf2)
c---------------------------------------------------------------------
      if (ibeg.eq.1) then
        do j = 0,ny+1
          dum(j+1) = g(1,j)
          dum(j+ny2+1) = h(1,j)
        end do

        call shmem_double_put(buf2, dum, 2*ny2, north)

      end if

      call shmem_barrier_all()

c---------------------------------------------------------------------
c   receive from south
c---------------------------------------------------------------------
      if (ifin1.eq.nx) then
        call xch_copy(2*ny2, buf2, dum)

        do j = 0,ny+1
          g(nx+1,j) = dum(j+1)
          h(nx+1,j) = dum(j+ny2+1)
        end do

      end if

      return
      end     

c---------------------------------------------------------------------
c---------------------------------------------------------------------

      subroutine xch_copy(n, src, dst)

c---------------------------------------------------------------------
c---------------------------------------------------------------------

c---------------------------------------------------------------------
c   copy the first n doubles of a receive buffer (buf1 or buf2, which
c   are 2-D) into a flat local array, for exchange_4/5/6
c---------------------------------------------------------------------

      implicit none

      integer n
      double precision src(n), dst(n)
      integer i

      do i = 1,n
        dst(i) = src(i)
      end do

      return
      end
