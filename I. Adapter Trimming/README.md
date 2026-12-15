# PART I: Adapter Trimming
### Starter files
<img src="https://github.com/user-attachments/assets/b281ca65-3535-4770-b361-f69a611ed3e5" width="400"/>

### Overview
* Performs quality control, or adapter trimming and fastq pre-processing (fastp), on raw fastqs.
  
  i. **Adapter trimming**
  
  <img src="https://github.com/user-attachments/assets/9a9979bf-f53c-496f-b6e2-57a0124f8bbc" width="400"/>
  
    * STAR two-pass adapter removal from 3' ends.
      * 1st pass = Targets barcode primer sequences
      * 2nd pass = Targets remaining tn5 chimeric sequences
    * Reads <30 nt after trimming are discarded.
    * Fastq outputs are in the R1 and R2 format (**suffix:** `cutadapt_R#.fastq.gz`), and are retained for debugging purposes.
  
  ii. **Fastp**
  
  <img src="https://github.com/user-attachments/assets/37496efa-8f8b-4897-aacc-ecf34f8a6b86" width="400"/>

    * Extracts UMI from 5' end of both reads.
    * Performs quality trimming from 5' → 3' ends, and corrects mismatches.
    * Orphaned/unpaired reads and reads with >30% remaining bases below Q15 are discarded.
    * Fastq outputs remain in the R1 and R2 format (**suffix:** `cutadapt_fastp_R#.fastq.gz`) because no merging occurs.
      * These files contain sequences and base quality scores.

### Instructions
1. Create the 📁 `raw_fastqs` folder if it doesn't already exist, and upload the remaining starter files to your GLC directory.
2. To bypass manually writing SLURM tasks for each sample in the 📁 `raw_fastqs` directory, create an SBATCH by running `write_slurm_cutadapt.py` in Bash with the following input commands:
   * **--input_folder:** Name of folder containing input raw fastqs.
   * **--output_folder:** Name of folder for trimmed fastqs.
   * **--email:** Email that will be notified when SLURM task begins/ends.
   * **--slurm_acct:** SLURM account.
   * **--walltime:** Amount of time allocated for job.
   * **--mem:** Amount of memory (in MB) allocated for job.
   
   See example:
   ```
   python3 write_slurm_cutadapt.py --input_folder raw_fastqs --output_folder trimmed_reads --email lingsn@umich.edu --slurm_acct cweidman99 --walltime 2:00:00 --mem 20000
   ```
   **Output:** 📄 `SBATCHSubArr-CUT_FASTP.sbatch`
3. In Bash, run the following commands:
   ```
   conda activate B-PSID
   sbatch SBATCHSubArr-CUT_FASTP.sbatch
   ```
   **Output:** 📁 `trimmed_reads`

### When do I use this script?
* Run after creating B-PSID conda environment and moving all sequencing files to a 📁 `raw_fastqs` folder.

### Understanding the SBATCH
```
python3 run_cutadapt_fastp.py --input raw_fastqs --output trimmed_reads -C 2 -U 12 -S KEH-Rep1-WT-HEK293T-Nuc-BS
```
* **#SBATCH --array=0-n:** This indicates that there are `n + 1` sample types being processed.
  * If each sample type has a separate R1 and R2 fastq, then the number of sample types = half the number of files in 📁 `raw_fastqs`.
* **--input:** Name of folder containing raw fastq.gz sequencing files.
* **--output:** Name of output folder for trimmed reads.
* **-C:** Number of CPUs. (Default = 2)
* **-U:** Length of UMI at 5' end of reads.
* **-S:** Only process files with sample prefix within the input directory.
---
### Citations
* `run_cutadapt_fastp.py` by Chase Weidmann. If you have any questions, please reach out to [chaseaw](https://github.com/chaseaw).
* Zhang, L., Ye, C., Ju, C., et al. (2023). BID-seq for transcriptome-wide quantitative sequencing of mRNA pseudouridine at base resolution. _Nature Protocols_, 19, 517-538. https://doi.org/10.1038/s41596-023-00917-5
