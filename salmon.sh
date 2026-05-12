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

# assumes fastq.sh has already been run so there will be fastqc and trimmed/fastqc directories from where this script runs

SALMON=/scratch/leedsomics_tools/salmon-latest_linux_x86_64/bin/salmon

# create index if it doesnt exist
if [ ! -d srr_index ]; then
  $SALMON index -t gencode.v49.transcripts.fa.gz -i srr_index
fi

quant() {
  echo Running salmon quant on $1
  $SALMON quant -i srr_index -l A -p 16 --validateMappings -o salmon/$1_quant -r $1
}

# quantify base fastq files
for FILE in *.fastq.gz
do
  quant $FILE
done

# quantify trimmed fastq files from trimgalore
for FILE in trimmed/*fq.gz
do
  quant $FILE
done
