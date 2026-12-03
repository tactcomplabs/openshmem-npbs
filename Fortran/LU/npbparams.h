c NPROCS = 2 CLASS = S
c  
c  
c  This file is generated automatically by the setparams utility.
c  It sets the number of processors and the class of the NPB
c  in this directory. Do not modify it by hand.
c  

c number of nodes for which this version is compiled
        integer nnodes_compiled, nnodes_xdim
        parameter (nnodes_compiled=2, nnodes_xdim=2)

c full problem size
        integer isiz01, isiz02, isiz03
        parameter (isiz01=12, isiz02=12, isiz03=12)

c sub-domain array size
        integer isiz1, isiz2, isiz3
        parameter (isiz1=6, isiz2=12, isiz3=isiz03)

c number of iterations and how often to print the norm
        integer itmax_default, inorm_default
        parameter (itmax_default=50, inorm_default=50)
        double precision dt_default
        parameter (dt_default = 0.5d0)
        logical  convertdouble
        parameter (convertdouble = .false.)
        character*11 compiletime
        parameter (compiletime='01 Dec 2026')
        character*3 npbversion
        parameter (npbversion='3.2')
        character*46 cs1
        parameter (cs1='OSH_CC="gfortran -I$(FSHMEM_DIR)/include" o...')
        character*11 cs2
        parameter (cs2='$(SHMEMF77)')
        character*6 cs8
        parameter (cs8='(none)')
        character*6 cs9
        parameter (cs9='(none)')
        character*25 cs3
        parameter (cs3='$(FSHMEM_DIR)/libfshmem.a')
        character*6 cs4
        parameter (cs4='(none)')
        character*46 cs5
        parameter (cs5='-O2 -g -I./ -fno-pie -fallow-argument-misma...')
        character*14 cs6
        parameter (cs6='-O2 -g -no-pie')
        character*6 cs7
        parameter (cs7='randi8')
