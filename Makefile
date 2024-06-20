PROJECT_NAME := nttrun
CC        := g++
SRCDIR    := src
HEADERDIR := src
BUILDDIR  := build
BINDIR    := bin

GENDIR	  := base_case_generation
GENTARGET_DIR := src/generated_functions
GEN_TEMPLATES := $(shell find $(GENDIR) -type f -name "*.j2")

TARGET    := $(BINDIR)/$(PROJECT_NAME)
SOURCES   := $(shell find $(SRCDIR) -type f -name "*.c*")
HEDEARS   := $(shell find $(HEADERDIR) -type f -name "*.h*")
OBJECTS   := $(patsubst $(SRCDIR)/%,$(BUILDDIR)/%,$(addsuffix .o,$(basename $(SOURCES))))
DEPS      := $(patsubst $(SRCDIR)/%,$(BUILDDIR)/%,$(addsuffix .d,$(basename $(SOURCES))))
CFLAGS    := -std=c++17
LIB       := 
INC       := -I src -I lib

all: debug

debug-noregen: LIB += -fsanitize=address
debug-noregen: debug-lite-noregen

debug-lite-noregen: CFLAGS += -std=c++17 -g -Wall -Wextra
debug-lite-noregen: optimize 
debug-lite-noregen: $(TARGET)

debug-0-noregen: CFLAGS += -g -O0 -march=native -Wall -Wextra
debug-0-noregen: $(TARGET)

release-noregen: optimize 
release-noregen: $(TARGET)

optimize:
	$(eval CFLAGS += -O3 -march=native -fargument-noalias)

debug: regen
debug-lite: regen
debug-0: regen
release: regen

# regen: base_case_generation/generate_base_cases.out


GREEN=`tput setaf 2`
RESET=`tput sgr0`

define print_green
	@echo "$(GREEN)$(1)$(RESET)"
endef

debug:
	$(call print_green,"Building in debug mode...")
	$(MAKE) debug-noregen

debug-lite:
	$(call print_green,"Building in debug-lite mode...")
	$(MAKE) debug-lite-noregen

debug-0:
	$(call print_green,"Building in debug-0 mode...")
	$(MAKE) debug-0-noregen

release: clean
	$(call print_green,"Building in release mode...")
	$(MAKE) release-noregen

clean:
	$(call print_green,"Cleaning up...")
	rm -rf $(BUILDDIR) $(BINDIR) 
	rm -f base_case_generation/*.out
	find src/generated_functions/ -type f \( -name "*.cpp" -o -name "*.h" \) | xargs rm -f

$(TARGET): $(BINDIR) $(BUILDDIR) $(OBJECTS)
	$(call print_green,"Linking object files...")
	@$(CC) $(OBJECTS) -o $(TARGET) $(LIB)
	$(call print_green,"$(TARGET) has been created!")

$(BUILDDIR) :
	mkdir $(BUILDDIR)

$(BINDIR):
	mkdir $(BINDIR)
	
$(BUILDDIR)/%.o: $(SRCDIR)/%.c*
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $(INC) -c -o $@ $<
	@$(CC) $(CFLAGS) $(INC) -M $< -MT $@ > $(@:.o=.td)
	@cp $(@:.o=.td) $(@:.o=.d); 
	@sed -e 's/#.*//' -e 's/^[^:]*: *//' -e 's/ *\\$$//' \
	-e '/^$$/ d' -e 's/$$/ :/' < $(@:.o=.td) >> $(@:.o=.d); 
	@rm -f $(@:.o=.td)


-include $(DEPS)

# regen: base_case_generation/generate_base_cases.cpp
# 	$(call print_green,"Regenerating base cases...")
# 	(cd base_case_generation; g++ -std=c++17 generate_base_cases.cpp -o generate_base_cases.out)
# 	(cd base_case_generation; ./generate_base_cases.out)

regen: $(GENTARGET_DIR)/flag.ignore
	
$(GENTARGET_DIR)/flag.ignore: $(GENDIR)/generate_base_cases.py $(GENDIR)/function_files/* $(GEN_TEMPLATES)
	$(MAKE) regen-force

regen-force: 
	$(call print_green,"Regenerating base cases...")
	(cd base_case_generation; python3 generate_base_cases.py)
	touch $(GENTARGET_DIR)/flag.ignore

.PHONY: clean all regen regen-force optimize