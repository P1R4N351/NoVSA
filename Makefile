CC     ?= cc
CFLAGS := -std=c11 -O2 -Wall -Wextra -Werror -Wconversion -Wno-sign-conversion -Iinclude
LIB    := -lm
SRCS   := src/novsa_dsp.c src/novsa_sync.c src/novsa_ctrl.c src/novsa_pdsch.c src/novsa_turbo.c
OBJS   := $(patsubst src/%.c,build/%.o,$(SRCS))

.PHONY: all test p10 bss clean

all: build/novsa_test

build/%.o: src/%.c include/novsa.h
	@mkdir -p build
	$(CC) $(CFLAGS) -c $< -o $@

build/novsa_test: $(OBJS) tests/novsa_test.c include/novsa.h
	@mkdir -p build
	$(CC) $(CFLAGS) $(OBJS) tests/novsa_test.c -o build/novsa_test $(LIB)

p10:
	@python3 -c 'import glob,re,sys; bad=0; wh=0; ml=0; files=sorted(glob.glob("src/*.c")); \
	[None for f in files for lines in [open(f).read().splitlines()] for st in [[k for k,l in enumerate(lines) if l=="{"]] for en in [[k for k,l in enumerate(lines) if l=="}"]] for s in st for e in [next((x for x in en if x>s), s)] if (e-s+1>60 and (print(f"P10_LONG_FN {f}:{s+1}: {e-s+1} lines") or True))]; \
	bad=sum(1 for f in files for lines in [open(f).read().splitlines()] for st in [[k for k,l in enumerate(lines) if l=="{"]] for en in [[k for k,l in enumerate(lines) if l=="}"]] for s in st for e in [next((x for x in en if x>s), s)] if e-s+1>60); \
	wh=sum(len(re.findall(r"\bwhile\s*\(", open(f).read())) for f in files); \
	ml=sum(len(re.findall(r"\b(malloc|calloc|realloc|free)\s*\(", open(f).read())) for f in files); \
	print(f"P10_FN_LEN_CHECK bad={bad} while={wh} alloc={ml}"); sys.exit(1 if (bad or wh or ml) else 0)'

bss: $(OBJS)
	@size $(OBJS)

test: build/novsa_test p10 bss
	./build/novsa_test

clean:
	rm -rf build
