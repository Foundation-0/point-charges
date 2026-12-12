CC ?= cc
PYTHON ?= python3
SUMMARY ?= ../plane/summary.txt
FLAGS = -std=c11 -pedantic -Wall -Wextra -Werror
SAN = -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer
export CUDA_VISIBLE_DEVICES =
export WEIGHTS = 0

.PHONY: check bench

check:
	@set -eu; bin=$$(mktemp); trap 'rm "$$bin"' EXIT; \
	$(CC) $(FLAGS) -O3 check.c -lgmp -o "$$bin"; \
	release=$$("$$bin" < "$(SUMMARY)"); \
	echo "$$release"; \
	for row in 'x 4 4 8/3 6 2/3 2/3 1/2' 'x 4 4 8/0 6 2/3 2/3 2/3' \
	           'x 4 4 8/3 6 2/3 2/3 2/3 0' 'x 4 4 8/3 6 2/3 2/3' \
	           'x 4 4 8/3 6 0.66 2/3 2/3'; do \
		if echo "$$row" | "$$bin" 2>/dev/null; then exit 1; fi; \
	done; \
	$(CC) $(FLAGS) $(SAN) check.c -lgmp -o "$$bin"; \
	sanitised=$$("$$bin" < "$(SUMMARY)"); \
	test "$$release" = "$$sanitised"
	$(PYTHON) -I -B star.py
	$(PYTHON) -I -O -B star.py
	$(PYTHON) -I -B -W error star.py

bench:
	@set -eu; bin=$$(mktemp); trap 'rm "$$bin"' EXIT; \
	$(CC) $(FLAGS) -O3 check.c -lgmp -o "$$bin"; \
	"$$bin" --bench < "$(SUMMARY)"
