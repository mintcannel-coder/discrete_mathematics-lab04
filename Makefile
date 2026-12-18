CC=gcc
CFLAGS=-std=c99 -O2 -Wall -Wextra -Wpedantic
LDLIBS=-lm
lab4: main.c expr_tree.c zeta.c expr_tree.h zeta.h
	$(CC) $(CFLAGS) main.c expr_tree.c zeta.c -o lab4 $(LDLIBS)
clean:
	rm -f lab4
