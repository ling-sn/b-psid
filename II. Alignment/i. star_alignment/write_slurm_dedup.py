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
   input_folder: str, threads: int, 
   email: str, slurm_acct: str, walltime: str, mem: int
):
   """
   PURPOSE:
   * Goes into folder containing all subfolders for STAR alignment outputs,
   then obtains .bam files.
   * Automatically appends new task containing .bam file to SBATCH script,
   which then runs UMI deduplication.
   """
   current_path = Path.cwd()
   output = current_path/"SBATCHSubArr-DEDUP.sbatch"
   
   start_dir = Path(current_path/input_folder)
   if not start_dir.exists():
      raise FileNotFoundError(
         "Please input a folder name that exists "
         "in your current working directory."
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
            #SBATCH --job-name=DEDUP
            #SBATCH --mail-user={email}
            #SBATCH --mail-type=BEGIN,END,FAIL
            #SBATCH --output=DEDUP_%u_%A_%a.out
            #SBATCH --array=0-{num_jobs}
            #SBATCH --account={slurm_acct}
            #SBATCH --time={walltime}
            #SBATCH --mem={mem}m
            #SBATCH --partition=standard
            #SBATCH --cpus-per-task={threads}
            ################################################################################
            # Edit the strings under 'declare -a tasks=(' to match your experiments.
            #
            # This requires the B-PSID conda environment.
            # 
            # To call this script:
            # sbatch SBATCHSubArr-Align-STAR.sbatch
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
               bam_file = next(subfolder.glob("*.bam"), None)
               with open(output, "a") as f:
                  if index != 0:
                     f.write("\n")
                  
                  task = (f'"python3 -u parallel_dedup.py --bam {bam_file} -C {threads}"')

                  f.write(task)

         ## Once all tasks have been added, finish up SBATCH template
         with open(output, "a") as f:
            f.write("\n)\neval ${tasks[$SLURM_ARRAY_TASK_ID]}")
      except Exception as e:
         print("Failed to deduplicate .bam file: {e}")
         traceback.print_exc()
         raise

if __name__ == "__main__":
   parser = argparse.ArgumentParser(
      description = "Writes SBATCH script for UMI deduplication."
   )
   parser.add_argument(
      "--input_folder", 
      help = "Name of folder containing all STAR alignment subfolders", 
      required = True
   )
   parser.add_argument(
      "-C",
      "--threads", 
      type = int, 
      default = 8, 
      help = "Specify the number of CPUs (default: 8)."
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
      default = "<time>"
   )
   parser.add_argument(
      "--mem", 
      help = "Memory for job (in MB)", 
      default = "<memory>"
   )

   args = parser.parse_args()

   print("Writing SBATCH script...")
   main(
      args.input_folder, args.threads,
      args.email, args.slurm_acct, args.walltime, args.mem
   )
   print("Process finished.")
