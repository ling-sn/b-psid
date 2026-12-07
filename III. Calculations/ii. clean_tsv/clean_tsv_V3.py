"""
@author: ling-sn
Last updated: December 2026
Use B-PSID conda environment
MAIN CHANGE: Add toggle for Fisher's Exact Test vs. arcsine difference
"""
from pathlib import Path
import traceback
import argparse
import pandas as pd
import numpy as np
import re
import concurrent.futures
import Bio
from Bio import Entrez
from functools import partial
from scipy.stats import fisher_exact
pd.options.mode.chained_assignment = None

class SearchDB:
   def check_site_in_mane(
      self, transcripts_str: str,
      mane_list: list, 
   ) -> list:
      """
      PART I:
      For each gene, check to see if MANE transcript is in list 
      of all associated transcripts for the UNUAR site.
         * Handle case where no MANE transcript exists.
      """
      all_transcripts = transcripts_str.split(", ")
      mane_dict = mane_list[0] # mane_list will only ever have 1 item (the dict)
      checked_dict = {}
      
      for gene in mane_dict.keys():
         transcript = mane_dict[gene]
         if transcript is not None:
            checked_dict[gene] = (transcript in all_transcripts)
         else:
            checked_dict[gene] = None
            
      """
      PART II:
      Obtain dictionary enclosed in a list
         * Example: {"RB1": True, "LPAR6": False}
      """
      return [checked_dict]
   
   def obtain_mane(
      self, email: str, 
      genes_str: str
   ) -> list:
      """
      PURPOSE:
      Obtain all MANE transcripts given a list of genes.
         * MANE = Transcript that is most representative of a certain gene
      """
      ## Provide identity to access Entrez
      Entrez.email = email
      
      ## Iterate through each gene to obtain all associated MANE transcripts
      all_genes = genes_str.split(", ")
      all_combos = {} # Create dictionary for gene + MANE transcript pairs
      for gene_name in all_genes:
         """
         PART I:
         Query the database
            EXAMPLE:
            Homo sapiens[organism] AND PRPF4[gene] AND MANE_select[keyword]
               * Homo sapiens[organism] = Restrict to transcripts found in humans
               * PRPF4[gene] = Specify name of gene
               * MANE_select[keyword] = Return only the MANE transcript
         """
         query = (
            f"Homo sapiens[organism] AND {gene_name}[gene] AND MANE_select[keyword]"
         )

         """
         PART II:
         Obtain transcript ID number
            * If it exists, MANE will only return one transcript.
         """
         with Entrez.esearch(
            db = "nucleotide",
            term = query
         ) as handle:
            record = Entrez.read(handle)

         ## Handle case where MANE transcript may not exist
         if record["IdList"]:
            transcript_id = record["IdList"][0]
         else:
            all_combos[gene_name] = None
            continue

         """
         PART III:
         Obtain MANE transcript from ID number
            * summary[0] = There is only one item (dict) in the list
            * ["AccessionVersion"] = Key in dict corresponding to MANE transcript
         """
         with Entrez.esummary(
            db = "nucleotide",
            id = transcript_id
         ) as handle:
            summary = Entrez.read(handle)
         mane_transcript = summary[0]["AccessionVersion"]
         all_combos[gene_name] = mane_transcript
         
      """
      PART IV:
      Obtain dictionary enclosed in a list
         * Example: {"RB1": "NM_000321.3", "LPAR6": "NM_001162498.3"}
      """
      return [all_combos]
   
   def obtain_all_genes(
      self, email: str, 
      transcripts_str: str
   ) -> str:
      """
      PURPOSE:
      Use list of transcripts associated with the UNUAR site to find
      all associated genes.
      """
      ## Provide identity to access Entrez
      Entrez.email = email
      
      ## Iterate through each transcript to obtain all associated genes
      all_transcripts = transcripts_str.split(", ")
      all_genes = []
      for transcript in all_transcripts:
         """
         I. Obtain nucleotide ID
         """
         with Entrez.esearch(
            db = "nucleotide", term = transcript
         ) as handle:
            nucleotide_record = Entrez.read(handle)
            nucleotide_id = nucleotide_record["IdList"][0]

         """
         II. Obtain gene ID
            * gene_record[0]: gene_record is a list with one item
            * LinkSetDb[0]: LinkSetDb is a list with one item
            * ["Link"][0]["Id"]: Within the Link dict, select the value for Id
         """
         with Entrez.elink(
            dbfrom = "nucleotide", db = "gene", id = nucleotide_id
         ) as handle:
            gene_record = Entrez.read(handle)
            gene_id = gene_record[0]["LinkSetDb"][0]["Link"][0]["Id"]
            
         """
         III. Query the database
            * gene_summary["DocumentSummarySet"]: Select DocumentSummarySet key from dict
            * ["DocumentSummary"][0]: DocumentSummary key returns a list with one item
            * ["Name"]: Obtain gene name
         """
         with Entrez.esummary(
            db = "gene", id = gene_id
         ) as handle:
            gene_summary = Entrez.read(handle)
            gene_name = gene_summary["DocumentSummarySet"]["DocumentSummary"][0]["Name"]

         if not gene_name in all_genes:
            all_genes.append(gene_name)
         
      combined_genes = ", ".join(all_genes)
      return combined_genes

class MergeData:   
   def clean_tsv(
      self, df: pd.DataFrame, 
      location: str, 
      email: str,
      final_dir: Path
   ):
      try: 
         """
         PURPOSE:
         Explicitly list all genes associated with transcripts at UNUAR site.
         """
         ## Check if dataframe is empty
         if df.empty:
            print(f"No sites passed filtering for {location}.")
            return
         
         ## Initialize class
         searchdb = SearchDB()
         
         ## Obtain all associated genes and MANE transcripts
         MAX_THREADS = 20
         threads = min(MAX_THREADS, len(df["AllAssocTranscripts"]))
         with concurrent.futures.ThreadPoolExecutor(max_workers = threads) as executor:
            df["AllAssocGenes"] = list(
               executor.map(
                  partial(searchdb.obtain_all_genes, email), # Lock in email so it's not looped over
                  df["AllAssocTranscripts"]
               )
            )
            df["MANETranscripts"] = list(
               executor.map(
                  partial(searchdb.obtain_mane, email),
                  df["AllAssocGenes"]
               )
            )
            df["SiteInMANE"] = list(
               executor.map(
                  searchdb.check_site_in_mane,
                  df["AllAssocTranscripts"],
                  df["MANETranscripts"]
               )
            )
         df.insert(0, "AllAssocGenes", df.pop("AllAssocGenes"))
         df.insert(1, "MANETranscripts", df.pop("MANETranscripts"))
         df.insert(2, "SiteInMANE", df.pop("SiteInMANE"))
         
         ## Save merged dataframe as TSV
         merged_dir = final_dir/f"{location}.tsv"
         df.to_csv(merged_dir, sep = "\t", index = False)
         
      except Exception as e:
         print(f"Failed to conduct NCBI lookup: {e}")
         traceback.print_exc()
         raise
      
   def iteratively_merge(
      self, df_list: list, 
      selected_colnames: list,
      merge_type: str
   ):
      merged = df_list[0]
      for df in df_list[1:]:
         if not df.empty:
            merged = pd.merge(
               merged, df,
               on = selected_colnames,
               how = merge_type
            )
      return merged

   def merge_reps(
      self, suffix: str, 
      tsv_list: list,
      selected_colnames: list
   ) -> pd.DataFrame:
      """
      1. Search TSVs for matching suffix in filename
      2. Put them in list
      3. Read in as pandas dataframes
      4. Iteratively merge dataframes with outer join (do not drop rows yet)
      5. Drop rows that are completely identical
      """
      matches = [tsv for tsv in tsv_list if re.search(suffix, tsv.stem)]
      df_list = [pd.read_csv(str(file), sep = "\t") for file in matches]
      merged = self.iteratively_merge(
         df_list, selected_colnames, "outer"
      ).drop_duplicates()
      return merged
      
class ArcsineDiff:
   """
   STAT METHOD #1: Filtering sites by arcsine difference [AD]
   1. Calculate AD test statistic for each site in 7KO distribution (null data),
      then determine 95th percentile cutoff.
   2. In WT distribution, filter for sites that exceed this cutoff.
   """
   def arcsin_transform(self, number: float):
      return np.asin(np.sqrt(number))
   
   def calc_AD(self, df: pd.DataFrame):
      """
      PURPOSE:
      Calculate arcsine difference (AD) of proportions for each UNUAR site, 
      and return the updated dataframe.
      ---
      PART I:
      Collect lists of corresponding count columns and store them
      in a dictionary.
         * BS Deletions
         * BS TotalCoverage
         * NBS Deletions
         * NBS TotalCoverage
      """
      all_cols = {}
      
      for treatment in ["BS", "NBS"]:
         for count_type in ["Deletions", "TotalCoverage"]:
            key_name = (f"{treatment}_{count_type}_cols").lower()
            selected_cols = [
               col for col in df.columns
               if re.search(
                  rf"^Rep(\d+)_{count_type}_{treatment}$", 
                  col
               )
            ] 
            all_cols[key_name] = selected_cols
      
      """
      PART II: 
      Create columns required for calculating AD of proportions:
      AD = arcsin[sqrt(bs_ratio)] - arcsin[sqrt(nbs_ratio)]
         * (Positive) AD > 0: BS deletion ratio is greater than NBS deletion ratio
         * (Negative) AD < 0: BS deletion ratio is less than NBS deletion ratio
      """
      ## If denominator of either ratio is 0, then code ratio as NA.
      # (i) BS deletion ratio
      df["num_bs_dels"] = df[all_cols["bs_deletions_cols"]].sum(axis = 1)
      df["total_bs"] = df[all_cols["bs_totalcoverage_cols"]].sum(axis = 1)
      df["bs_ratio"] = (
         df["num_bs_dels"] / df["total_bs"]
      ).where(df["total_bs"] != 0, np.nan)
      
      # (ii) NBS deletion ratio
      df["num_nbs_dels"] = df[all_cols["nbs_deletions_cols"]].sum(axis = 1)
      df["total_nbs"] = df[all_cols["nbs_totalcoverage_cols"]].sum(axis = 1)
      df["nbs_ratio"] = (
         df["num_nbs_dels"] / df["total_nbs"]
      ).where(df["total_nbs"] != 0, np.nan)
      
      ## Calculate AD for sites where total_bs & total_nbs >= 20 reads
      MIN_COV = 20
      df["ArcsineDiff"] = (
         self.arcsin_transform(df["bs_ratio"]) - self.arcsin_transform(df["nbs_ratio"])
      ).where(
         (df["total_bs"] >= MIN_COV) & (df["total_nbs"] >= MIN_COV), 
         np.nan
      )
      
      """
      PART III:
      Sort dataframe by AD (highest -> lowest)
      """
      df.sort_values(
         by = "ArcsineDiff",
         ascending = False, 
         inplace = True
      )
      return df
   
   def filter_sites(
      self, all_merged: dict, 
      mergedata: MergeData,
      email: str,
      final_dir: Path
   ):
      """
      PURPOSE:
      Obtain WT dataframes with filtered arcsine differences (ADs)
      """
      for location in ["Cyto", "Nuc"]:
         ## Only handle 7KO and WT data
         # (i) Open up 7KO dataframe 
         # (ii) Calculate ADs
         knockout_df = self.calc_AD(all_merged["7KO-" + location])
         top5_perc = knockout_df["ArcsineDiff"].quantile(0.95)
         
         # (i) Open up WT dataframe
         # (ii) Calculate ADs
         # (iii) Only keep AD >= 95th percentile from 7KO distribution
         wt_df = self.calc_AD(all_merged["WT-" + location])
         filtered_wt_df = wt_df[wt_df["ArcsineDiff"] >= top5_perc]
         
         ## After AD filtering, create final outputs
         mergedata.clean_tsv(filtered_wt_df, location, email, final_dir)

class FisherExactTest:
   pass ## DELETE LATER

def main(stat_method: str, email: str):
   """
   PURPOSE:
   Filters dataframes with deletion rates by sample type.
   """
   current_path = Path.cwd()
   start_dir = current_path/"calculations"

   ## Initialize classes
   mergedata = MergeData()
   AD = ArcsineDiff()

   try: 
      ## Create output folder directories
      final_dir = current_path/"final_outputs"
      final_dir.mkdir(exist_ok = True, parents = True)

      all_merged = {}
      for subfolder in start_dir.iterdir():
         if subfolder.is_dir():
            ## Collect paths of .tsv files and put in list
            tsv_list = sorted(
               subfolder.glob("*.tsv"),
               # Order by replicate integer
               key = lambda x: int(re.search(r"(\d+)-", x.name).group(1))
            )

            ## Merge replicates (Rep 1-3)
            """
            EXAMPLE:
            Rep1-WT-Cyto-BS + Rep2-WT-Cyto-BS + Rep3-WT-Cyto-BS -> WT-Cyto-BS
            """
            merged_bs_nbs = []
            selected_colnames = ["AllAssocTranscripts", "Chrom", "GenomicModBase"]
            for suffix in ["-BS", "-NBS"]:
               merged = mergedata.merge_reps(suffix, tsv_list, selected_colnames)
               merged_bs_nbs.append(merged)
            
            ## Merge BS-NBS
            """
            EXAMPLE: 
            WT-Cyto-BS + WT-Cyto-NBS -> WT-Cyto
            """
            df1 = merged_bs_nbs[0]
            df2 = merged_bs_nbs[1]
            
            if not df1.empty and not df2.empty:
               df_merged = pd.merge(df1, df2, on = selected_colnames, how = "outer")
            elif df1.empty:
               df_merged = df2
            else:
               df_merged = df1
            
            """
            EXAMPLE:
            subfolder.name = 7KO-Cyto
            """
            all_merged[subfolder.name] = df_merged
      
      if stat_method == "arcsine":
         AD.filter_sites(all_merged, mergedata, email, final_dir)
      elif stat_method == "fisher":
         pass ## DELETE LATER

   except Exception as e:
      print(f"Failed to find high-confidence sites: {e}")
      traceback.print_exc()
      raise
    
if __name__ == "__main__":
   parser = argparse.ArgumentParser(
      description = "Filters for high-confidence modified sites after deletion rate calculation."
   )
   parser.add_argument(
      "--stat_method", 
      help = (
         "Specify which statistical method you want to use for filtering "
         "high-confidence modified sites. Options: Arcsine difference of "
         "proportions, Fisher's Exact Test"
      ),
      choices = ["arcsine", "fisher"], 
      default = "arcsine"
   )
   parser.add_argument(
      "--email", 
      default = "uniqname@umich.edu"
   )
   args = parser.parse_args()
   
   print("Determining high-confidence modified sites...")
   main(args.stat_method, args.email)
   print("Process finished.")