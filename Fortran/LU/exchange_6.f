
c---------------------------------------------------------------------
c---------------------------------------------------------------------

      subroutine exchange_6(g,jbeg,jfin1,active)

c---------------------------------------------------------------------
c---------------------------------------------------------------------

c---------------------------------------------------------------------
c   send the first column of g west, receive the halo column ny+1
c   from the east
c
c   As in exchange_5: every PE calls this so that the barriers match,
c   and active (the same on a sender and its receiver, which are in
c   the same row) gates the put and the unpack.
c---------------------------------------------------------------------

      implicit none

      include 'mpinpb.h'
      include 'applu.incl'

c---------------------------------------------------------------------
c  input parameters
c---------------------------------------------------------------------
      double precision  g(0:isiz2+1,0:isiz3+1)
      integer jbeg, jfin1
      logical active

c---------------------------------------------------------------------
c  local parameters
c---------------------------------------------------------------------
      integer k
      double precision  dum(1024)




      call shmem_barrier_all()

c---------------------------------------------------------------------
c   send west (arrives in the west neighbour's buf1)
c---------------------------------------------------------------------
      if (active .and. jbeg.eq.1) then
        do k = 1,nz
          dum(k) = g(1,k)
        end do

        call shmem_double_put(buf1, dum, nz, west)

      end if

      call shmem_barrier_all()

c---------------------------------------------------------------------
c   receive from east
c---------------------------------------------------------------------
      if (active .and. jfin1.eq.ny) then
        call xch_copy(nz, buf1, dum)

        do k = 1,nz
          g(ny+1,k) = dum(k)
        end do

      end if

      return
      end     
