CC      = gcc
CFLAGS  = -O2 -Wall -Wextra -pthread -std=c11 -D_POSIX_C_SOURCE=200809L
TARGET  = csv_merger

SRCS    = main.c
HEADERS = clnsig.h bitmap.h hashtable.h filestate.h worker.h output.h

$(TARGET): $(SRCS) $(HEADERS)
	$(CC) $(CFLAGS) -o $(TARGET) $(SRCS)

clean:
	rm -f $(TARGET)
	rm -rf .csv_tmp

.PHONY: clean
