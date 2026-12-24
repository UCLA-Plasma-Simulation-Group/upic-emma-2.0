#!/bin/bash
# one GPU per MPI rank; on Polaris the GPU nearest to CPUs 0-7 is number 3
export CUDA_VISIBLE_DEVICES=$((3 - ${PMI_LOCAL_RANK:-0} % 4))
exec "$@"
