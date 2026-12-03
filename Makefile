# author: Danila "akshin_" Axyonov

.PHONY: all clean run

SRC_DIR := src
INCLUDE_DIR := include
BUILD_DIR := build

SOURCES := $(wildcard $(SRC_DIR)/*.cpp)
OBJECTS := $(patsubst $(SRC_DIR)/%.cpp,$(BUILD_DIR)/%.o,$(SOURCES))
TARGET := $(BUILD_DIR)/frank-kamenetsky.out

DEPS := $(OBJECTS:.o=.d)

COMPILER := clang++
FLAGS := -std=c++14 -O2 -Wall -Wextra -Wpedantic
FLAGS += -I$(INCLUDE_DIR) -I/usr/include/eigen3
COMPILER_COMMANDS_FILE := compiler_commands.json

all: $(TARGET)

$(TARGET): $(OBJECTS)
	$(COMPILER) $(OBJECTS) -o $@

$(BUILD_DIR)/%.o: $(SRC_DIR)/%.cpp | $(BUILD_DIR)
	$(COMPILER) $(FLAGS) -MMD -MP -c $< -o $@

$(BUILD_DIR):
	mkdir -p $@

run: $(TARGET)
	./$(TARGET)

clean:
	rm -rf $(BUILD_DIR)
	rm -f $(COMPILER_COMMANDS_FILE)

-include $(DEPS)
