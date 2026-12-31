# hpcrs-co: common-offset CRS attribute estimation and stacking
#
#   make              build ./hpcrs_co (with OpenMP)
#   make OPENMP=0     build without OpenMP
#   make test         build and run the tests
#   make clean

CC      ?= gcc
CFLAGS  ?= -O3
CFLAGS  += -std=c11 -Wall -Wextra -D_POSIX_C_SOURCE=200809L -Isrc
LDLIBS  := -lm

OPENMP ?= 1
ifeq ($(OPENMP),1)
    CFLAGS  += -fopenmp
    LDFLAGS += -fopenmp
else
    CFLAGS  += -Wno-unknown-pragmas
endif

TARGET   := hpcrs_co
LIB_SRCS := src/su_io.c src/geometry.c src/kernel.c src/mat_writer.c \
            src/config_parser.c src/co_crs_process.c
LIB_OBJS := $(LIB_SRCS:.c=.o)
OBJS     := src/main.o $(LIB_OBJS)

.PHONY: all test clean

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CC) $(LDFLAGS) -o $@ $(OBJS) $(LDLIBS)

src/%.o: src/%.c src/co_crs.h
	$(CC) $(CFLAGS) -c $< -o $@

tests/test_kernel: tests/test_kernel.c $(LIB_OBJS) src/co_crs.h
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ tests/test_kernel.c $(LIB_OBJS) $(LDLIBS)

# 1) DE configuration boundaries and kernel test on synthetic data
# 2) regression test on a subset of the 2022 dataset, compared with the
#    original MATLAB/MEX implementation
test: $(TARGET) tests/test_kernel
	python3 tests/test_de_config.py
	./tests/test_kernel
	mkdir -p tests/out
	./$(TARGET) tests/data/test_cmp74.cfg > tests/out/test_cmp74.log
	python3 tests/compare_reference.py tests/out/test_cmp74 tests/data/reference_cmp74_mex.txt

clean:
	rm -f $(OBJS) $(TARGET) tests/test_kernel
	rm -rf tests/out
