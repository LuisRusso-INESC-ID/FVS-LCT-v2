LCTDIR = ../lct
CFLAGS = -std=c99 -O3 -Wall -Wextra -pedantic -I$(LCTDIR)
SPLAY = $(LCTDIR)/splayLCT.c $(LCTDIR)/splayTree.c

all: fvs_splay fvs_ptr fvs_check sals idts

fvs_splay: fvs.c fvsgraph.h
	$(CC) $(CFLAGS) -DNDEBUG $< $(SPLAY) -o $@ -lm

fvs_ptr: fvs.c fvsgraph.h
	$(CC) $(CFLAGS) -DNDEBUG $< $(LCTDIR)/pointerLCT.c -o $@ -lm -lbsd

fvs_check: fvs.c fvsgraph.h
	$(CC) $(CFLAGS) -g $< $(SPLAY) -o $@ -lm

clean:
	rm -f fvs_splay fvs_ptr fvs_check sals sals_meas sals_check \
	  idts idts_check

sals: sals.c fvsgraph.h legal.h
	$(CC) $(CFLAGS) -DNDEBUG $< -o $@ -lm

sals_meas: sals.c fvsgraph.h legal.h
	$(CC) $(CFLAGS) -DNDEBUG -DMEASURE $< -o $@ -lm

sals_check: sals.c fvsgraph.h legal.h
	$(CC) $(CFLAGS) -g -fsanitize=address,undefined $< -o $@ -lm

idts: idts.c fvsgraph.h legal.h
	$(CC) $(CFLAGS) -DNDEBUG $< -o $@ -lm

idts_check: idts.c fvsgraph.h legal.h
	$(CC) $(CFLAGS) -g -fsanitize=address,undefined $< -o $@ -lm
