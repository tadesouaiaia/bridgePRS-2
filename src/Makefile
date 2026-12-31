# From the directory containing the README, run make -C src -j2.
CXX ?= c++
CC ?= cc
BUILD ?= build
ifeq ($(OS),Windows_NT)
  PROGRAM ?= ../bridgePRS-2.exe
else
  PROGRAM ?= ../bridgePRS-2
endif
CPPFLAGS += -isystem third_party -isystem third_party/glmnetpp/include -Ithird_party/zlib
CXXFLAGS ?= -O2
CFLAGS ?= -O2
CXXFLAGS += -std=c++17 -ffp-contract=off -DEIGEN_DONT_PARALLELIZE
LDLIBS += -pthread
# Native Windows file pickers, including Linux cross-builds with LLVM MinGW.
TARGET_TRIPLE := $(shell $(CXX) -dumpmachine)
ifneq (,$(or $(findstring mingw,$(TARGET_TRIPLE)),$(findstring windows,$(TARGET_TRIPLE))))
  LDLIBS += -lole32 -luuid -lshell32 -lgdi32 -luser32
else ifneq (,$(findstring darwin,$(TARGET_TRIPLE)))
  LDLIBS += -framework AppKit
  $(BUILD)/gui.o: CXXFLAGS += -x objective-c++ -fobjc-arc
else
  LDLIBS += -ldl
endif
ifeq ($(BACKEND),lapack)
  CPPFLAGS += -DBRIDGE_SYSTEM_LAPACK
  LDLIBS += -llapack -lblas
endif
CXXFILES := $(wildcard native/*.cpp)
ZFILES := $(wildcard third_party/zlib/*.c)
OBJECTS := $(CXXFILES:native/%.cpp=$(BUILD)/%.o) $(ZFILES:third_party/zlib/%.c=$(BUILD)/z_%.o)
.PHONY: all clean demo
all: $(PROGRAM)
$(PROGRAM): $(OBJECTS) Makefile
	$(CXX) $(LDFLAGS) $(OBJECTS) $(LDLIBS) -o "$@"
$(BUILD)/%.o: native/%.cpp Makefile
	@mkdir -p "$(BUILD)"
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c "$<" -o "$@"
$(BUILD)/z_%.o: third_party/zlib/%.c zlib_build.h Makefile
	@mkdir -p "$(BUILD)"
	$(CC) $(CPPFLAGS) $(CFLAGS) -include zlib_build.h -MMD -MP -c "$<" -o "$@"
-include $(OBJECTS:.o=.d)
clean:
	rm -f $(OBJECTS) $(OBJECTS:.o=.d)
demo: all
	"$(PROGRAM)" tutorial
