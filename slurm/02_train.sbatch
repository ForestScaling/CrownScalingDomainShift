#!/bin/bash
#SBATCH --job-name=cs02_train
#SBATCH --account=PUOM0017
#SBATCH --time=12:00:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --gpus-per-node=1
#SBATCH --cpus-per-task=4     # more cores also means more RAM on OSC
#SBATCH --mem=32G
source slurm/env_python.sh
nvidia-smi || echo "WARNING: no GPU visible; training will run on CPU"
python pipeline/02_train/train.py --product "$PRODUCT" ${EXTRA:-}
