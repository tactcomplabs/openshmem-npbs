
c---------------------------------------------------------------------
c---------------------------------------------------------------------

      subroutine exchange_5(g,ibeg,ifin1,active)

c---------------------------------------------------------------------
c---------------------------------------------------------------------

c---------------------------------------------------------------------
c   send the first row of g north, receive the halo row nx+1 from the
c   south
c
c   pintgr.f makes this exchange only on the PEs whose subdomain holds
c   the face being integrated. The barriers here must be reached by
c   every PE, so every PE calls this and active gates the put and the
c   unpack. A sender and its receiver are in the same column and so
c   agree on active. The leading barrier is needed because pintgr's
c   phi1 and phi2 calls reuse buf2 back to back.
c---------------------------------------------------------------------

      implicit none

      include 'mpinpb.h'
      include 'applu.incl'

c---------------------------------------------------------------------
c  input parameters
c---------------------------------------------------------------------
      double precision  g(0:isiz2+1,0:isiz3+1)
      integer ibeg, ifin1
      logical active

c---------------------------------------------------------------------
c  local variables
c---------------------------------------------------------------------
      integer k
      double precision  dum(1024)




      call shmem_barrier_all()

c---------------------------------------------------------------------
c   send north (arrives in the north neighbour's buf2)
c---------------------------------------------------------------------
      if (active .and. ibeg.eq.1) then
        do k = 1,nz
          dum(k) = g(1,k)
        end do

        call shmem_double_put(buf2, dum, nz, north)

      end if

      call shmem_barrier_all()

c---------------------------------------------------------------------
c   receive from south
c---------------------------------------------------------------------
      if (active .and. ifin1.eq.nx) then
        call xch_copy(nz, buf2, dum)

        do k = 1,nz
          g(nx+1,k) = dum(k)
        end do

      end if

      return
      end     
