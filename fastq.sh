#! /bin/bash

# The first line (above) is not a comment, it tells the interpreter to use bash to run
# the commands in the rest of the file.

# This is an example job submission script for SLURM
# Note that lines starting #SBATCH are interpreted by bash as comments but act as
# directives for the slurm job submission system


# OPTIONS FOR SLURM ==============================================================
#SBATCH --job-name=bs22oh2-trim-fastqc
#SBATCH --time=02:00:00
#SBATCH --mem-per-cpu=8G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
# OPTIONS FOR SLURM ==============================================================

mkdir -p trimmed

TOOLS=/scratch/leedsomics_tools

trim_galore() {
  cd $1
  mkdir -p trimmed

  for FILE in SRR*;
  do
    echo TrimGalore on $FILE

    # trim galore pass
    $TOOLS/TrimGalore-0.6.6/trim_galore $FILE --path_to_cutadapt $TOOLS/cutadapt -o trimmed -j 16
  done
}

fastqc() {
  cd $1
  mkdir -p fastqc
  mkdir -p temp

  # fastqc pass
  FILES=(SRR*)
  $TOOLS/FastQC/fastqc -o fastqc -t 16 -dir temp "${FILES[@]}"
}

fastqc "/scratch/bs22oh2/group2/"
trim_galore "/scratch/bs22oh2/group2/"
fastqc "/scratch/bs22oh2/group2/trimmed/"
