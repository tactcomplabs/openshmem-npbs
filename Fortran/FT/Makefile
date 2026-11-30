SHELL=/bin/sh
BENCHMARK=ft
BENCHMARKU=FT

include ../config/make.def

OBJS = ft.o ${COMMON}/${RAND}.o ${COMMON}/print_results.o \
       ${COMMON}/timers.o

include ../sys/make.common

${PROGRAM}: config ${OBJS}
	${FLINK} ${FLINKFLAGS} -o ${PROGRAM} ${OBJS} ${FMPI_LIB} -lm

ft.o:		ft.f  global.h mpinpb.h npbparams.h
	${FCOMPILE} ft.f

clean:
	- rm -f *.o *~
	- rm -f npbparams.h core
