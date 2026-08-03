# ---------------------------------------------------------------------
# Makefile: C project with src/ + include/, linked against OpenBLAS
# Optimized build: -O3 + -march=native
#
# Layout assumed:
#   .
#   ├── src/        # .c source files (searched recursively)
#   ├── include/    # .h header files
#   ├── build/      # object files (auto-created)
#   └── bin/        # final binary (auto-created)
#
# Usage:
#   make        # compile and link
#   make clean  # remove build/ and bin/
# ---------------------------------------------------------------------
 
SHELL       := /bin/bash
 
TARGET      := myprogram
 
SRC_DIR     := src
INC_DIR     := include
BUILD_DIR   := build
BIN_DIR     := bin
 
CC          := gcc
CSTD        := c11
 
WARN_FLAGS  := -Wall -Wextra -Wpedantic
CFLAGS      := $(WARN_FLAGS) -std=$(CSTD) -I$(INC_DIR) -MMD -MP -O3 -march=native -DNDEBUG
LDFLAGS     :=
LDLIBS      :=
 
# --- OpenBLAS detection ---
# Prefer pkg-config (handles include/lib paths automatically, including
# non-standard install locations). Falls back to a plain -lopenblas if
# pkg-config or the openblas.pc file isn't available.
PKG_CONFIG_OK := $(shell command -v pkg-config >/dev/null 2>&1 && \
                         pkg-config --exists openblas && echo yes)
 
ifeq ($(PKG_CONFIG_OK),yes)
	OPENBLAS_CFLAGS := $(shell pkg-config --cflags openblas)
	OPENBLAS_LIBS   := $(shell pkg-config --libs openblas)
else
	OPENBLAS_CFLAGS :=
	OPENBLAS_LIBS   := -lopenblas
endif
 
CFLAGS  += $(OPENBLAS_CFLAGS)
LDLIBS  += $(OPENBLAS_LIBS)
 
# --- Source discovery ---
SRCS        := $(shell find $(SRC_DIR) -name '*.c')
OBJS        := $(patsubst $(SRC_DIR)/%.c,$(BUILD_DIR)/%.o,$(SRCS))
DEPS        := $(OBJS:.o=.d)
 
BINARY      := $(BIN_DIR)/$(TARGET)
 
.PHONY: all clean
 
all: $(BINARY)
 
$(BINARY): $(OBJS) | $(BIN_DIR)
	$(CC) $(LDFLAGS) $(OBJS) -o $@ $(LDLIBS)
	@echo "Built $@"
 
$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c | $(BUILD_DIR)
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) -c $< -o $@
 
$(BUILD_DIR) $(BIN_DIR):
	@mkdir -p $@
 
clean:
	@rm -rf $(BUILD_DIR) $(BIN_DIR)
	@echo "Cleaned build artifacts"
 
-include $(DEPS)