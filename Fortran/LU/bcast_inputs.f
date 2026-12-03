
c---------------------------------------------------------------------
c---------------------------------------------------------------------

      subroutine bcast_inputs

c---------------------------------------------------------------------
c---------------------------------------------------------------------

      implicit none

      include 'mpinpb.h'
      include 'applu.incl'

c---------------------------------------------------------------------
c   root broadcasts the data
c   The data isn't contiguous or of the same type, so just use a
c   separate broadcast for each piece; this runs once.
c   All of it is in COMMON, so symmetric, and is broadcast in place.
c   The root's copy is the source and isn't written. INTEGER and
c   LOGICAL are 4 bytes, double precision is 8.
c---------------------------------------------------------------------
      call shmem_broadcast4(ipr, ipr, 1, root, 0, 0, num, psync_bcast)
      call shmem_broadcast4(inorm, inorm, 1, root, 0, 0, num,
     >                      psync_bcast)
      call shmem_broadcast4(itmax, itmax, 1, root, 0, 0, num,
     >                      psync_bcast)
      call shmem_broadcast8(dt, dt, 1, root, 0, 0, num, psync_bcast)
      call shmem_broadcast8(omega, omega, 1, root, 0, 0, num,
     >                      psync_bcast)
      call shmem_broadcast8(tolrsd, tolrsd, 5, root, 0, 0, num,
     >                      psync_bcast)
      call shmem_broadcast4(nx0, nx0, 1, root, 0, 0, num, psync_bcast)
      call shmem_broadcast4(ny0, ny0, 1, root, 0, 0, num, psync_bcast)
      call shmem_broadcast4(nz0, nz0, 1, root, 0, 0, num, psync_bcast)
      call shmem_broadcast4(timeron, timeron, 1, root, 0, 0, num,
     >                      psync_bcast)

c---------------------------------------------------------------------
c   The root doesn't wait in a broadcast, so it could otherwise run
c   ten collectives ahead of the others (fshmem's pSync pool is 16).
c---------------------------------------------------------------------
      call shmem_barrier_all()

      return
      end
