CC     = gcc
STD    := -std=gnu11
OPT    ?= -O2
LIBS   := -lm
SRC    := linreg.c gemm.c gemv.c gaussian.c rng.c
HDRS   := gemm.h gemv.h gaussian.h rng.h timer.h
BIN    := linreg

# -march=native only makes sense above -O0
MARCH  := $(if $(filter -O0,$(OPT)),,-march=native)
CFLAGS := $(STD) $(OPT) $(MARCH)

.PHONY: all clean bench

all: $(BIN)

$(BIN): $(SRC) $(HDRS)
	$(CC) $(CFLAGS) -o $(BIN) $(SRC) $(LIBS)

clean:
	rm -f $(BIN)
	rm -rf bin

# Builds every (compiler, optimization level) combination used in the
# benchmarking report. Skips a compiler if it isn't available on $PATH
# (e.g. icc/icx modules not loaded).
COMPILERS := gcc icc icx
LEVELS    := O0 O2 O3 Ofast

bench:
	mkdir -p bin
	@for cc in $(COMPILERS); do \
	  if ! command -v $$cc >/dev/null 2>&1; then \
	    echo "Skipping $$cc: not found on PATH"; continue; \
	  fi; \
	  for lvl in $(LEVELS); do \
	    flags="$(STD) -$$lvl"; \
	    if [ "$$lvl" != "O0" ]; then flags="$$flags -march=native"; fi; \
	    out="bin/linreg_$${cc}_$${lvl}"; \
	    echo "Building $$out  ($$cc $$flags)"; \
	    $$cc $$flags -o $$out $(SRC) $(LIBS); \
	  done; \
	done
