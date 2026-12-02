.PHONY: all ansa1 ansa2 check bench clean
all: ansa1 ansa2

ansa1:
	$(MAKE) -C ansa1 ansa1_ibkem_bench

ansa2:
	$(MAKE) -C ansa2 ansa_ibkem_bench

check: all
	$(MAKE) -C ansa1 check
	$(MAKE) -C ansa2 check

bench: all
	./ansa1/ansa1_ibkem_bench --csv
	./ansa2/ansa_ibkem_bench --csv

clean:
	$(MAKE) -C ansa1 clean
	$(MAKE) -C ansa2 clean
