CFLAGS += -I$(DOCUMENT_ROOT)/sandbox
CFLAGS += -O2 -disable-dimensions
CFLAGS += -DOUTNC=1


#breaking.tst: CC = mpicc -D_MPI=16

forced.c: breaking.c
	ln -sf breaking.c forced.c

forced.tst: CFLAGS+= -DHOLD_FORCING=1

forced.cuda.tst: CFLAGS+= -DHOLD_FORCING=1

_forced.c: CFLAGS+= -DHOLD_FORCING=1

include $(BASILISK)/Makefile.defs
