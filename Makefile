# Compiler and flags  
CC = gcc  
# CFLAGS = -Wall -Wextra -Werror -g -MMD -MP  # -MMD -MP for dependency generation  
CFLAGS = -std=c++17
LDFLAGS = -losqp -lstdc++ -lm

# Directories  
SRC_DIR = src
INCLUDE_DIR = include
BUILD_DIR = obj
BIN_DIR = bin
TARGET = main
 
# Component subdirectories  
PART_DIRS = 

 
# Include paths  
INCLUDES = -I$(INCLUDE_DIR) -I/usr/local/include/osqp -I/usr/include/eigen3 -I/usr/include/python3.13 -I/home/kir/.pyvenv/lib/python3.13/site-packages/numpy/_core/include

# Find all .cpp files  
SOURCES := $(shell find $(SRC_DIR) $(PART_DIRS) -name '*.cpp')  
 
# Generate object file paths  
OBJECTS := $(patsubst $(SRC_DIR)/%.cpp, $(BUILD_DIR)/%.o, $(SOURCES))  
 
# Auto-generated dependency files  
DEPS := $(OBJECTS:.o=.d)  
 
# Phony targets  
.PHONY: all clean  
 
# Default target  
all: $(TARGET)  
 
# Build executable  
$(TARGET): $(OBJECTS)  
	@mkdir -p $(BIN_DIR)  
	$(CC) $(OBJECTS) $(LDFLAGS) -o $(TARGET)  
	@echo "Built target: $@"  
 
# Compile .cpp to .o  
$(BUILD_DIR)/%.o: $(SRC_DIR)/%.cpp  
	@mkdir -p $(@D)  
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@  
 
# Clean artifacts  
clean:  
	@rm -rf $(BUILD_DIR) $(BIN_DIR)  
	@echo "Cleaned build and bin directories"  

	

# Include dependencies  
-include $(DEPS)  
