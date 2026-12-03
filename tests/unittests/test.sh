#!/bin/bash
# Stop at the first failing run so that the exit status reflects any failure
set -e

#unittests/test.bin
mpirun --oversubscribe -np 2 test.bin
mpirun --oversubscribe -np 4 test.bin
mpirun --oversubscribe -np 11 test.bin
