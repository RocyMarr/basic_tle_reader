
# Name of the final executable
TARGET = tle_search

# Source files
SRCS = tle_reader.c \
	   sgp4_files/sgp_in.c \
	   sgp4_files/sgp4sdp4.c \
	   sgp4_files/sgp_math.c\
	   sgp4_files/sgp_obs.c \
       sgp4_files/sgp_time.c \
	   main.c

# Compiler and flags
CC = gcc
CFLAGS = -O2

# Build rule
$(TARGET): $(SRCS)
	$(CC) $(CFLAGS) -o $(TARGET) $(SRCS)

# Clean rule
clean:
	rm -f $(TARGET)
