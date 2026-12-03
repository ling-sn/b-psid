"""
@author: ling-sn
Last updated: November 2026
Use B-PSID conda environment
"""
from pathlib import Path
import traceback
import argparse
import pandas as pd
import numpy as np
import pysam  # type: ignore
from pysam import FastaFile  # type: ignore
import pysamstats # type: ignore
import re
from multiprocessing import Pool

## Disable .loc indexing warning
pd.options.mode.chained_assignment = None

class BaseDelCounter:
   def create_tsv(
      self, df_calc: pd.DataFrame, 
      key: dict,
      output_tsv_name: str
   ):
      """
      PURPOSE:
      Sort final dataframe and output as .tsv
      """
      ## Initialize class
      prep = PrepData()
      
      ## Remove "rna-" prefix in all transcripts
      df_calc["TranscriptID"] = (
         df_calc["TranscriptID"]
         .str.replace("rna-", "", regex = False)
      )
      
      ## Collect all associated transcripts for each (Chrom, GenomicModBase) pair
      all_transcripts = prep.create_agg_dict(
         df_calc, 
         ["Chrom", "GenomicModBase"], 
         "TranscriptID"
      )
      
      ## Collapse all transcripts into one string separated by commas
      updated_transcripts = [
         # key[0] = Chrom
         # key[1] = GenomicModBase
         # ", ".join(sorted(value)) = All transcripts
         (key[0], key[1], ", ".join(sorted(value))) 
         for key, value in all_transcripts.items()
      ]
      
      ## Convert set of Chrom, GenomicModBase, and transcript list into df
      df_transcripts = pd.DataFrame(
         updated_transcripts, 
         columns = [
            "Chrom", "GenomicModBase", "AllAssocTranscripts"
         ]
      )
      
      ## Ensure that main transcript is included in AllAssocTranscripts
      df_transcripts["AllAssocTranscripts"] = (
         df_transcripts["AllAssocTranscripts"] + 
         ", " + 
         df_transcripts["TranscriptID"]
      )
      df_transcripts.drop(columns = "TranscriptID", inplace = True)

      ## Sort rows by deletion rate
      dr_pattern = key["DeletionRate"]
      df_calc.sort_values(by = dr_pattern, ascending = False, inplace = True)
      
      ## Output final TSV
      df_final = (
         pd.merge(
            df_calc, df_transcripts,
            how = "left",
            on = ["Chrom", "GenomicModBase"]
         )
      ).drop_duplicates(
         subset = ["Chrom", "GenomicModBase"],
         keep = "first"
      )
      df_final.insert(0, "AllAssocTranscripts", df_final.pop("AllAssocTranscripts"))
      
      df_final.to_csv(output_tsv_name, sep = "\t", index = False)

   def calc_rate(
      self, df_original: pd.DataFrame, 
      df_count: pd.DataFrame, 
      key: dict
   ) -> pd.DataFrame:
      """
      PURPOSE:
      Calculate original and converted deletion rates (RealRate) at each UNUAR site
      ---
      INPUTS:
         df_original: Full dataframe with both fwd/rev UNUAR site information
         df_count: Dataframe of base and deletion counts for each UNUAR site (combined fwd/rev)
         key: Dictionary where key = original string (e.g., 'A') & value = output from make_key()
      """
      ## Calculate observed deletion rates
      coverage_list = [
         col for col in df_count.columns
         if re.match("(A|C|G|T|Deletions)$", col)
      ]
      df_count["TotalCoverage"] = df_count[coverage_list].sum(axis = 1)
      df_count["DeletionRate"] = df_count["Deletions"] / df_count["TotalCoverage"]
      
      ## Calculate real deletion rates
      count_cols = (df_count.columns.tolist())[3:]
      df_calc = (
         pd.merge(
            df_original, df_count, how = "left", 
            on = ["Chrom", "GenomicModBase"]
         )
         .dropna(subset = count_cols, how = "all")
      )
      df_calc["Deletions"] = df_calc["Deletions"].fillna(0) 
      num = df_calc["fit_b"] - df_calc["DeletionRate"]
      denom = (
         df_calc["fit_c"] * (
            df_calc["fit_b"] + df_calc["fit_s"] -
            df_calc["fit_s"] * df_calc["DeletionRate"] - 1
         )
      )
      df_calc["RealRate"] = num/denom
      
      ## Rename columns
      df_calc = df_calc.rename(
         columns = {
            "A": key["A"], 
            "C": key["C"], 
            "G": key["G"], 
            "T": key["T"],
            "Deletions": key["Deletions"],
            "TotalCoverage": key["TotalCoverage"],
            "DeletionRate": key["DeletionRate"], 
            "RealRate": key["RealRate"]
         }
      )
      return df_calc

   def has_deletion_at(
      self, read: pysam.AlignedSegment, 
      target_pos: int
   ) -> bool:
      for q_pos, ref_pos, cigar_op in read.get_aligned_pairs(with_cigar = True):
         if ref_pos == target_pos:
            ## Deletion = Query position is None, CIGAR operator is 2
            return q_pos is None and cigar_op == 2
      return False

   def count_single_dels(
      self, chrom: str, 
      pos: int, 
      bamfile: pysam.AlignmentFile
   ) -> int:
      """
      PURPOSE:
      Given a specific UNUAR site...
      1. Filter out reads that have multi-nt deletions spanning CENTRAL_U
         (implicitly, only keep single-nt ones).
      2. Count the number of deletions at CENTRAL_U.
      """
      CENTRAL_U = pos - 1
      MINUS_1_U = CENTRAL_U - 1
      PLUS_1_U = CENTRAL_U + 1
      filtered_reads = [
         pileupread for pileupcolumn 
         in bamfile.pileup(chrom, CENTRAL_U, PLUS_1_U, min_base_quality = 0)
         if pileupcolumn.reference_pos == CENTRAL_U

         ## Access pileupreads from specified column (CENTRAL_U) 
         ## and ensure there is del
         for pileupread in pileupcolumn.pileups
         if pileupread.is_del

         ## Extract AlignmentSegment object from pileupread for
         ## input into get_aligned_pairs()
         and not self.has_deletion_at(pileupread.alignment, MINUS_1_U)
         and not self.has_deletion_at(pileupread.alignment, PLUS_1_U)
      ]

      ## Count up deletions
      deletions = 0
      for pileupread in filtered_reads:
         if (
            pileupread.is_del 
            and not pileupread.is_refskip
            and pileupread.indel == 0 # Ensures splices won't be counted as dels
         ):
            deletions += 1
      return deletions

   def count_base(
      self, unuar_dict: dict, 
      input_bam_name: Path,
      fasta_dir: Path, 
      results: list
   ):
      """
      PURPOSE:
      Counts number of bases and deletions for each UNUAR site 
      in each chromosome.
      ---
      INPUTS:
         unuar_dict: Dictionary where key = (Chrom) & value = {set of GenomicModBase}
         input_bam_name: fwd.sorted.bam or rev.sorted.bam (sorted outputs from .bam splitting)
         fasta_dir: Path to reference fasta
         results: Empty list
      ---
      PYSAMSTATS:
      Description
      * pysamstats.stat_variation() returns an iterator for dict objects,
        where each dict holds data for different sites
      Arguments
      * chrom: Value in "Chrom" column (e.g., NW_018654708.1)
      * start, end: 1-based genomic coordinates (half-open interval)
      * truncate: Ensures only positions within range are returned
      * no_dup: Don't count reads marked as duplicates
      * min_baseq: Minimum base quality to be considered as a count
      """
      bamfile = pysam.AlignmentFile(input_bam_name, "rb")
      del_bamfile = pysam.AlignmentFile(input_bam_name, "rb")
      fastafile = FastaFile(fasta_dir) 

      try:
         if not results:
            for chrom in unuar_dict:
               ## Values in unuar_sites already stored in set (faster)
               positions = unuar_dict[chrom]
               base_keys = ["A", "C", "G", "T"]

               for stats in pysamstats.stat_variation(
                  bamfile,
                  fastafile,
                  chrom,
                  start = min(unuar_dict[chrom]),
                  end = max(unuar_dict[chrom]) + 1,
                  one_based = True,
                  truncate = False,
                  no_dup = True,
                  min_baseq = 0
               ):
                  pos = stats["pos"]

                  if pos not in positions:
                     continue

                  results.append(
                     {
                        "Chrom": chrom,
                        "GenomicModBase": stats["pos"],
                        **{base: stats[base] for base in base_keys}, # Unpack base_ct dict
                        "Deletions": self.count_single_dels(chrom, pos, del_bamfile)
                     }
                  )
            
         bamfile.close()
         del_bamfile.close()
      except Exception as e:
         print(f"Failed to count bases/deletions in UNUAR sites"
               f" within chromosome {chrom}: {e}")
         traceback.print_exc()
         raise

   def process_bam(
      self, bam: Path, 
      unuar_dict: dict, 
      fasta_dir: Path
   ) -> pd.DataFrame:
      """
      PURPOSE:
      Obtain base and deletion counts for every UNUAR site using pysamstats.
      """
      ## Turn string from list back into filepath
      input_bam_name = Path(bam)
      
      ## Count A, C, G, T and deletions @ each UNUAR site
      results = []
      self.count_base(unuar_dict, input_bam_name, fasta_dir, results)

      ## Convert results dict -> df
      counts = pd.DataFrame(results)
      return counts

class PrepData:
   def make_key(self, folder_name: str, rep_index: int, base_key: str) -> str:
      """
      PURPOSE:
      Modifies names of dictionary keys based on the Rep # (detected via RegEx)
      and Sample Type (BS, NBS) in a given folder name.
      ---
      EXAMPLE:
      Inputs:
         folder_name = KEH-Rep1-7KO-HEK293T-Cyto-BS
         base_key = Deletions
      Output: 
         Rep1_Deletions_BS
      """
      rep = re.search(r"\d+", folder_name.split("-")[rep_index])
      prefix = "Rep" + rep.group(0) + "_"
      
      for sample in ["BS", "NBS"]:
         if f"-{sample}" in str(folder_name):
            suffix = "_" + sample
            break
      
      return prefix + base_key + suffix

   def create_agg_dict(
      self, df: pd.DataFrame, 
      group1_col: str|list, 
      group2_col: str
   ) -> dict:
      """
      PURPOSE:
      Creates a dictionary where key = (group1_col) and values = {group2_col}.
      Since multiple values can map to the same key, they are collapsed into a set.
      ---
      EXAMPLE #1: group1_col is a str
      Inputs:
         group1_col = "Chrom"
         group2_col = "GenomicModBase"
      Output:
         {'NC_00000X.10': {12345678, 24681012},
          'NC_00000X.11': {87654321}...}
      ---
      EXAMPLE #2: group1_col is a list
      Inputs:
         group1_col = ["Chrom", "GenomicModBase"]
         group2_col = "TranscriptID"
      Output:
         {('NC_00000X.10', 12345678): {'Transcript1', 'Transcript2'},
          ('NC_00000X.11', 87654321): {'Transcript3'}...}
      """
      if group2_col == "GenomicModBase":
         df = (df[[group1_col, group2_col]])
      genome_coord = df.groupby(group1_col)
      unuar_sites = genome_coord[group2_col].agg(set).to_dict()
      return unuar_sites
   
   def get_sample_group(self, folder_name: str) -> str:
      """
      PURPOSE:
      Given input folder names, extract the group name
      by returning the first capture group in RegEx.
      ---
      EXAMPLE: 
      'KEH-Rep1-7KO-HEK293T-Cyto-BS' -> '7KO-Cyto'
      ---
      REQUIRES:
      * folder_name should contain the text (7KO|7LKO|WT) before (Cyto|Nuc)
      """
      try:
         match = re.search(r"(7KO|7LKO|WT)(?:.*)(Cyto|Nuc)", folder_name)
      except Exception as e:
         print(f"Failed to RegEx match input folder to group: {e}")
         traceback.print_exc()
         raise
      return match.group(1) + "-" + match.group(2)

def main(folder_name: str, fasta: str, rep_index: str):
   """
   PURPOSE: 
   Opens .bam in folder and runs calculations
   """
   current_path = Path.cwd()
   input_dir = current_path/"realignments"/folder_name
   fasta_dir = Path(fasta).expanduser()
   
   fwd = (
      pd.read_csv(
         Path(
            "/nfs/turbo/umms-RNAlabDATA/Software/B-PsiD_tools"
            "/B-PsiD_UNUAR_motif_sites_mRNA_hg38_fwd.tsv"
         ), 
         sep = "\t"
      )
   )
   rev = (
      pd.read_csv(
         Path(
            "/nfs/turbo/umms-RNAlabDATA/Software/B-PsiD_tools"
            "/B-PsiD_UNUAR_motif_sites_mRNA_hg38_rev.tsv"
         ), 
         sep = "\t"
      )
   )
   
   ## Initialize classes
   prep = PrepData()
   counter = BaseDelCounter()
   
   ## Define full dataframe containing sites on both +/- strand
   df_original = pd.concat([fwd, rev], ignore_index = True)

   ## Group sites by chromosome, then convert to dict
   fwd_unuar = prep.create_agg_dict(fwd, "Chrom", "GenomicModBase")
   rev_unuar = prep.create_agg_dict(rev, "Chrom", "GenomicModBase")
   
   try:
      if input_dir.is_dir():
         group_name = prep.get_sample_group(folder_name)
         processed_folder = current_path/"calculations"/group_name
         processed_folder.mkdir(exist_ok = True, parents = True)
         
         rep_index = int(rep_index)
         key = {
            base_key: prep.make_key(folder_name, rep_index, base_key)
            for base_key in [
               "A", "C", "G", "T",
               "Deletions",
               "TotalCoverage",
               "DeletionRate",
               "RealRate"
            ]
         }
         
         types = ["fwd", "rev"]
         unuar_dicts = [fwd_unuar, rev_unuar]
         all_counts = []
         
         ## Obtain base-del counts for fwd/rev separately
         for type, unuar_dict in zip(types, unuar_dicts):
            bam = input_dir/f"{type}_sorted.bam"
            counts = counter.process_bam(bam, unuar_dict, fasta_dir)
            all_counts.append(counts)
         
         ## Concat fwd/rev count dataframes
         df_count = pd.concat(all_counts, ignore_index = True)
         
         """
         Process dataframe:
         1. Calculate DeletionRate and RealRate
         2. Filter out sites based on certain criteria
            and output final dataframe as TSV
         """
         ## Calculate rates and rename columns
         df_calc = counter.calc_rate(df_original, df_count, key)
         
         ## Filter out sites
         output_tsv_name = processed_folder/f"{folder_name}.tsv"
         counter.create_tsv(df_calc, key, output_tsv_name)

   except Exception as e:
      print("Failed to calculate observed & real deletion rates in "
            f"{folder_name} and save as .tsv: {e}")
      traceback.print_exc()
      raise

if __name__ == "__main__":
   parser = argparse.ArgumentParser(
      description = "Calculates observed and real deletion rates" 
      "for every UNUAR site in a BAM file."
   )
   parser.add_argument(
      "--folder_name", 
      help = "Name of realignments folder", 
      required = True
   )
   parser.add_argument(
      "--fasta", 
      help = "Directory to FASTA file", 
      required = True
   )
   parser.add_argument(
      "--rep_index", 
      help = "Index number of replicate in file" 
      "naming structure (0-based)", 
      required = True
   )
   args = parser.parse_args()

   print("Calculating deletion rates...")
   main(args.folder_name, args.fasta, args.rep_index)
   print("Process finished.")
