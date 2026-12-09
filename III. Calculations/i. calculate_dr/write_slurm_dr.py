"""
@author: ling-sn
Last updated: December 2026
Use B-PSID conda environment
"""
from pathlib import Path
import traceback
import argparse
import textwrap
import os

def main(
   email: str, slurm_acct: str, walltime: str, mem: int, fa: str, rep: int
):
   """
   PURPOSE:
   1. Goes into each sample group folder and obtains all subfolder names.
   2. Automatically adds new task containing folder and subfolder names
      to SBATCH script, allowing for BAM parallelization downstream 
      (each subfolder = 1 BAM).
   """
   current_path = Path.cwd()
   output = Path("run_calculate_dr.sbatch")
   
   start_dir = current_path/"realignments"
   if not start_dir.exists():
      raise FileNotFoundError(
         "Realignments folder doesn't exist. Did you run realignGap.py?"
      )

   """
   1. Count all subfolders in start_dir
   2. Subtract 1 so count is 0-based
   3. If total jobs in array exceed 8, then limit 
      number of concurrently running tasks to 8.
   """
   num_jobs = len(next(os.walk(start_dir))[1]) - 1
   if num_jobs > (8 - 1):
      num_jobs = str(num_jobs) + "%8"
   
   ## Create SBATCH file if it doesn't exist
   if not output.exists():
      with open(output, "w") as f:
         template_start = textwrap.dedent(
            f"""\
            #!/usr/bin/env bash
            #SBATCH --job-name=CALCULATE
            #SBATCH --mail-user={email}
            #SBATCH --mail-type=BEGIN,END,FAIL
            #SBATCH --output=CALCULATE_%u_%A_%a.out
            #SBATCH --array=0-{num_jobs}
            #SBATCH --account={slurm_acct}
            #SBATCH --time={walltime}
            #SBATCH --mem={mem}m
            #SBATCH --partition=standard
            #SBATCH --ntasks-per-node=1
            #SBATCH --nodes=1
            ################################################################################
            # Edit the strings under 'declare -a tasks=(' to match your experiments.
            #
            # The #SBATCH --array variable above creates an array [0,1,2,3]. Change it so that the length
            # is how many jobs you need (same as number of strings under $tasks).
            #
            # This script is submitted that many times, but only one line from $tasks is
            # evaluated each time.
            #
            # For more info on #SBATCH variables, see https://arc.umich.edu/greatlakes/slurm-user-guide/
            # and https://slurm.schedmd.com/sbatch.html
            #
            # This requires a conda environment with samtools and pysam (B-PSID)
            # 
            # To call this script:
            # sbatch run_calculate_dr.sbatch
            ################################################################################

            module purge
            eval "$(conda shell.bash hook)"
            conda activate ~/miniconda3/envs/B-PSID

            declare -a tasks=(
            """
         )

         f.write(template_start)

      try:
         for index, subfolder in enumerate(start_dir.iterdir()):
            if subfolder.is_dir():
               ## Append new tasks to SBATCH
               folder = str(subfolder.stem)
               with open(output, "a") as f:
                  if index != 0:
                     f.write("\n")
                     
                  task = (
                     f'"python3 calculate_dr.py --folder_name {folder} --fasta {fa} --rep_index {rep}"'
                  )
                  f.write(task)
         
         ## Once all tasks have been added, finish up SBATCH template
         with open(output, "a") as f:
            f.write("\n)\neval ${tasks[$SLURM_ARRAY_TASK_ID]}")
      except Exception as e:
         print("Failed to create SBATCH file: {e}")
         traceback.print_exc()
         raise

if __name__ == "__main__":
   parser = argparse.ArgumentParser(
      description = "Writes SBATCH script for deletion rate calculation."
   )
   parser.add_argument(
      "--email", 
      default = "<uniqname>@umich.edu"
   )
   parser.add_argument(
      "--slurm_acct", 
      default = "<account>"
   )
   parser.add_argument(
      "--walltime", 
      required = True
   )
   parser.add_argument(
      "--mem", help = "Memory for job", 
      required = True
   )
   parser.add_argument(
      "--fa", help = "Directory to FASTA file of reference genome", 
      required = True
   )
   parser.add_argument(
      "--rep", help = "Index number of replicate in file naming structure (0-based)",
      required = True
   )

   args = parser.parse_args()

   print("Writing SBATCH script...")
   main(args.email, args.slurm_acct, args.walltime, args.mem, args.fa, args.rep)
   print("Process finished.")