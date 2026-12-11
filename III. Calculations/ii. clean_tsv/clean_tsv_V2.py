"""
@author: ling-sn
Last updated: December 2026
Use B-PSID conda environment
MAIN CHANGE: Add user toggle for filtering by arcsine difference or Fisher's Exact Test
"""
from pathlib import Path
import traceback
import argparse
import pandas as pd
import numpy as np
import re
from scipy.stats import fisher_exact
import concurrent.futures
import Bio
from Bio import Entrez
from functools import partial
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
      try:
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
      
      except Exception as e:
         print(f"Failed to obtain MANE transcripts: {e}")
         traceback.print_exc()
         raise
   
   def obtain_all_genes(
      self, email: str, 
      transcripts_str: str
   ) -> str:
      """
      PURPOSE:
      Use list of transcripts associated with the UNUAR site to find
      all associated genes.
      """
      try:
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
      
      except Exception as e:
         print(f"Failed to obtain genes: {e}")
         traceback.print_exc()
         raise

class MergeData:   
   def clean_tsv(
      self, df: pd.DataFrame, 
      output_name: str,
      email: str,
      final_dir: Path
   ):
      try: 
         """
         PURPOSE:
         Add columns to filtered dataframe:
            * List all genes associated with transcripts at UNUAR site.
            * Identify MANE transcript for each gene.
            * Determine if MANE transcript is in list of associated transcripts.
         Afterwards, output as TSV.
         """
         ## Check if dataframe is empty
         if df.empty:
            print(f"No sites passed filtering for {output_name}.")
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
         df.to_csv(final_dir/f"{output_name}.tsv", sep = "\t", index = False)
         
      except Exception as e:
         print(f"Failed to conduct NCBI lookup: {e}")
         traceback.print_exc()
         raise
      
   def iteratively_merge(
      self, df_list: list, 
      selected_colnames: list,
      merge_type: str
   ):
      try:
         ## If df_list is empty, return early
         if not df_list:
            return pd.DataFrame()
         
         ## Otherwise, iteratively merge dataframes
         merged = df_list[0]
         for df in df_list[1:]:
            if not df.empty:
               rep_cols = [col for col in df.columns if re.match(r"Rep\d+_", col)]
               merged = pd.merge(
                  merged, df[selected_colnames + rep_cols],
                  on = selected_colnames,
                  how = merge_type
               )
         return merged
      
      except Exception as e:
         print(f"Failed to merge files in directory: {e}")
         traceback.print_exc()
         raise

   def merge_dfs(
      self, model_type: str, 
      tsv_list: list,
      selected_colnames: list
   ) -> pd.DataFrame:
      """
      PURPOSE:
      Merge replicate and BS/NBS files for each sample type:
         1. Define regex pattern based on model_type ∈ {Dox, NoDox}
         2. Search TSVs for matching pattern in filename
         3. Put them in list
         4. Read in as pandas dataframes
         5. Iteratively merge dataframes with outer join (do not drop rows yet)
         6. Drop rows that are completely identical
      ---
      EXAMPLE:
      The following files will be merged into one dataframe:
         * Rep1-Dox-7KO-Cyto-BS
         * Rep1-Dox-7KO-Cyto-NBS
         * Rep2-Dox-7KO-Cyto-BS
         * Rep2-Dox-7KO-Cyto-NBS
      The output will be:
         * Dox-7KO-Cyto
      """
      pattern = f"-{model_type}-.*"
      matches = [tsv for tsv in tsv_list if re.search(pattern, tsv.stem)]
      df_list = [pd.read_csv(str(file), sep = "\t") for file in matches]
      merged = self.iteratively_merge(
         df_list, selected_colnames, "outer"
      ).drop_duplicates()
      return merged
      
class FilterTSV:
   """
   BOTH METHODS
   """
   def obtain_all_cols(self, df: pd.DataFrame, count_list: list[str]):
      """
      PURPOSE:
      Collect BS/NBS count column names and store them in a dictionary.
      ---
      EXAMPLE:
      Input:
         count_list = ["Deletions", "TotalCoverage"]
      Output:
         * BS Deletions
         * BS TotalCoverage
         * NBS Deletions
         * NBS TotalCoverage
      """
      all_cols = {}
      for treatment in ["BS", "NBS"]:
         for type in count_list:
            key_name = (f"{treatment}_{type}_cols").lower()
            selected_cols = [
               col for col in df.columns
               if re.search(
                  rf"^Rep(\d+)_{type}_{treatment}$", 
                  col
               )
            ] 
            all_cols[key_name] = selected_cols
      return all_cols
   
   """ 
   METHOD 1: FILTER BY CUTOFF
   """
   def arcsin_transform(self, number: float):
      return np.arcsin(np.sqrt(number))
   
   def calc_AD(self, df: pd.DataFrame):
      """
      PURPOSE:
      Calculate arcsine difference (AD) of proportions for each UNUAR site, 
      and return the updated dataframe.
      ---
      PART I: 
      Create columns required for calculating AD of proportions:
      AD = arcsin[sqrt(bs_ratio)] - arcsin[sqrt(nbs_ratio)]
         * (Positive) AD > 0: BS deletion ratio is greater than NBS deletion ratio
         * (Negative) AD < 0: BS deletion ratio is less than NBS deletion ratio
      """
      ## Dictionary with collected column names based on regex
      all_cols = self.obtain_all_cols(df, ["Deletions", "TotalCoverage"])
      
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
      PART II:
      Sort dataframe by AD (highest -> lowest)
      """
      df.sort_values(
         by = "ArcsineDiff",
         ascending = False, 
         inplace = True
      )
      return df
   
   def apply_cutoff(
      self, output_name: str,
      all_merged: dict,
      top5_perc: float
   ):
      """
      PURPOSE:
      Filter rescue, wild-type, OR overexpression data.
      """
      df = self.calc_AD(all_merged[output_name])
      return df[df["ArcsineDiff"] >= top5_perc]
   
   def filter_by_null_cutoff(
      self, all_merged: dict, 
      method: str,
      email: str,
      final_dir: Path
   ):
      """
      PURPOSE:
      Filter UNUAR sites by 95th percentile from null (PUS7KO) distribution.
      1. Treat NoDox PUS7KO dataset as null distribution and calculate
         arcsine difference in proportions (test statistic) for each
         UNUAR site.
      2. Find 95th percentile cutoff in null distribution.
      3. For each of the models listed below (b-d):
         * Open up their corresponding dataframe.
         * Calculate the test statistics.
         * Filter for sites that exceed the null 95th percentile.
         * Output TSV.
      ---
      MODELS:
      a. PUS7 knockout (PUS7KO) -> null
      b. Rescue (PUS7KO + Dox)
      c. Wild-type (WT)
      d. Overexpression (WT + Dox)      
      """
      try:
         ## Initialize class
         mergedata = MergeData()
         
         for location in ["Cyto", "Nuc"]:
            ## Obtain 95th percentile from null distribution
            # (a) PUS7 knockout
            null_name = f"NoDox-7KO-{location}"
            knockout_df = self.calc_AD(all_merged[null_name])
            top5_perc = knockout_df["ArcsineDiff"].quantile(0.95)
            knockout_df.to_csv(
               final_dir/f"{method}/{location}/{null_name}_cutoff.tsv", 
               sep = "\t", 
               index = False
            )
            
            ## Filter dataframes and output TSV
            # (b) Rescue, (c) Wild-type, (d) Overexpression
            for model_type in ["Dox-7KO", "NoDox-WT", "Dox-WT"]:
               output_name = f"{model_type}-{location}"
               filtered_df = self.apply_cutoff(output_name, all_merged, top5_perc)
               mergedata.clean_tsv(
                  filtered_df, 
                  f"{method}/{location}/{output_name}_cutoff", 
                  email, 
                  final_dir
               )
               
      except Exception as e:
         print(f"Failed to filter UNUAR sites by PUS7KO cutoff: {e}")
         traceback.print_exc()
         raise
      
   """
   METHOD #2: FILTER BY FISHER'S EXACT TEST
   """
   def get_pooled_rep_cols(self, df: pd.DataFrame):
      """
      PURPOSE:
      * Add columns needed for Fisher's Exact Test to dataframe.
      * Filter out rows where pooled BS or NBS reads are <20.
      ---
      T counts (for fwd UNUAR sites)
         * Pooled BS T counts
         * Pooled NBS T counts
      A counts (for rev UNUAR sites)
         * Pooled BS A counts
         * Pooled NBS A counts
      Deletions
         * Pooled BS deletion counts
         * Pooled NBS deletion counts
      """
      ## Obtain column names
      # Example: all_cols["bs_deletions_cols"] = ["Rep1_Deletions_BS", "Rep2_Deletions_BS"]
      all_cols = self.obtain_all_cols(df, ["Deletions", "A", "T", "TotalCoverage"])
      
      ## Pool counts from replicates
      # (i) T counts
      df["all_bs_t"] = df[all_cols["bs_t_cols"]].sum(axis = 1)
      df["all_nbs_t"] = df[all_cols["nbs_t_cols"]].sum(axis = 1)
      # (ii) A counts
      df["all_bs_a"] = df[all_cols["bs_a_cols"]].sum(axis = 1)
      df["all_nbs_a"] = df[all_cols["nbs_a_cols"]].sum(axis = 1)
      # (iii) Deletion counts
      df["all_bs_deletions"] = df[all_cols["bs_deletions_cols"]].sum(axis = 1)
      df["all_nbs_deletions"] = df[all_cols["nbs_deletions_cols"]].sum(axis = 1)
      
      ## Filter out rows where TotalCoverage < 20
      df["all_bs_reads"] = df[all_cols["bs_totalcoverage_cols"]].sum(axis = 1)
      df["all_nbs_reads"] = df[all_cols["nbs_totalcoverage_cols"]].sum(axis = 1)
      condition = (df["all_bs_reads"] >= 20) & (df["all_nbs_reads"] >= 20)
      df = df[condition].copy()
      
      return df
   
   def calc_pval(self, all_merged: dict, output_name: str):
      ## Split dataframe by strand (+/-)
      df = self.get_pooled_rep_cols(all_merged[output_name])
      fwd = df[df["Strand"] == "+"]
      rev = df[df["Strand"] == "-"]
      
      ## Adjust p-value calculate based on which strand UNUAR site is on
      all_strands = []
      for df, strand in zip([fwd, rev], ["+", "-"]):
         fisher_cols = [
            "all_bs_t",                    # BS
            "all_bs_deletions",            # BS
            "all_nbs_t",                   # NBS
            "all_nbs_deletions"            # NBS
         ] 
         
         if strand == "-":
            # If UNUAR site on (-) strand, use A counts instead of T
            fisher_cols[0] = "all_bs_a"    # BS
            fisher_cols[2] = "all_nbs_a"   # NBS
         
         ## Create copy of df and Filter out NA values in fisher_cols
         df_copy = df.dropna(subset = fisher_cols)
         
         ## Reshape columns into 2x2 tables, then calculate p-values
         array = df_copy[fisher_cols].to_numpy(dtype = int).reshape(-1, 2, 2) 
         pvals = [
            fisher_exact(table, alternative = "less")[1] 
            for table in array
         ]
         df_copy["Pvalue"] = pvals
         all_strands.append(df_copy)
         
      ## Combine data from both strands back into one dataframe
      df_pval = pd.concat(all_strands, ignore_index = True)
      return df_pval
      
   def filter_by_fisher(
      self, all_merged: dict,
      selected_colnames: list[str],
      method: str,
      email: str,
      final_dir: Path 
   ):
      """
      PURPOSE:
      Filter UNUAR sites by p-value.
      1. Filter out sites with <20 BS and NBS reads pooled across all replicates. 
      2. Set-up 2x2 table of pooled deletion and T/A counts for each UNUAR site.
         * For sites on fwd strand, use T counts.
         * For sites on rev strand, use A counts.
      3. Run Fisher's Exact test to obtain p-values, and filter for p <= 0.0001.
      4. Filter out sites in Rescue, WT, and OE dataframes that were significant
         in the PUS7KO dataframe.
      """
      try:
         ## Initialize class
         mergedata = MergeData()
         
         for location in ["Cyto", "Nuc"]:
            for model_type in ["NoDox-7KO", "Dox-7KO", "NoDox-WT", "Dox-WT"]:
               output_name = f"{model_type}-{location}"
               df_pval = self.calc_pval(all_merged, output_name)
               ALPHA = 0.0001
               
               if model_type == "NoDox-7KO":
                  # Filter by p-value
                  knockout_df = df_pval[df_pval["Pvalue"] <= ALPHA]
                  
                  # Do not obtain genes or MANE transcripts for null distribution
                  knockout_df.to_csv(
                     final_dir/f"{method}/{location}/{output_name}_fisher.tsv", 
                     sep = "\t", 
                     index = False
                  )
                  continue
               
               else:
                  # Filter by p-value
                  filtered_df = df_pval[df_pval["Pvalue"] <= ALPHA]
                  print(f"Dataframe: {model_type}")
                  print(f"Rows after p-value filtering: {len(filtered_df)}")
                  
                  # Filter out sites that were significant in null (NoDox-7KO)
                  knockout_df = pd.read_csv(
                     final_dir/f"{method}/{location}/NoDox-7KO-{location}_fisher.tsv", 
                     sep = "\t"
                  )
                  filtered_df = pd.merge(
                     filtered_df, knockout_df[selected_colnames],
                     on = selected_colnames,
                     how = "left_anti"
                  )
                  print(f"Rows after left anti-join: {len(filtered_df)}\n")
               
               ## Obtain genes and MANE transcripts for modified sites
               mergedata.clean_tsv(
                  filtered_df, 
                  f"{method}/{location}/{output_name}_fisher", 
                  email, 
                  final_dir
               )
         
      except Exception as e:
         print(f"Failed to filter UNUAR sites by Fisher's Exact Test: {e}")
         traceback.print_exc()
         raise
      
def main(method: str, email: str):
   """
   PURPOSE:
   Filters TSV files in subfolders.
   """
   current_path = Path.cwd()
   start_dir = current_path/"calculations"

   ## Initialize classes
   mergedata = MergeData()
   filtertsv = FilterTSV()

   try: 
      ## Create output folder directories
      final_dir = current_path/"final_outputs"
      cyto_dir = final_dir/f"{method}/Cyto"
      nuc_dir = final_dir/f"{method}/Nuc"
      for dirname in [final_dir, cyto_dir, nuc_dir]:
         dirname.mkdir(exist_ok = True, parents = True)
   
      ## Merge dataframes
      all_merged = {}
      selected_colnames = ["AllAssocTranscripts", "Chrom", "GenomicModBase"]
      
      for subfolder in start_dir.iterdir():
         if subfolder.is_dir():
            ## Collect paths of TSV files and put in list
            tsv_list = sorted(
               subfolder.glob("*.tsv"),
               # Order by replicate integer
               key = lambda x: int(re.search(r"(\d+)-", x.name).group(1))
            )

            ## Merge TSVs from subfolder
            for model_type in ["Dox", "NoDox"]:
               # Merge replicates and BS/NBS together
               merged = mergedata.merge_dfs(
                  model_type, tsv_list, selected_colnames
               )
               
               # Add final merged dataframe to dictionary
               """
               EXAMPLE:
               name = "Dox-7KO-Cyto"
               """
               name = f"{model_type}-{subfolder.name}"
               all_merged[name] = merged
            
      ## Find modified sites
      if method == "cutoff":
         # (a) Filter by 95th percentile from null (PUS7KO) distribution
         filtertsv.filter_by_null_cutoff(
            all_merged, method, email, final_dir
         )
         
      elif method == "fisher":
         # (b) Run Fisher's Exact Test
         filtertsv.filter_by_fisher(
            all_merged, selected_colnames, method, email, final_dir
         )
         
      elif method == "both":
         # (c) Run both
         filtertsv.filter_by_null_cutoff(
            all_merged, method, email, final_dir
         )
         filtertsv.filter_by_fisher(
            all_merged, selected_colnames, method, email, final_dir
         )

   except Exception as e:
      print(f"Failed to filter for modified sites in TSVs: {e}")
      traceback.print_exc()
      raise
    
if __name__ == "__main__":
   parser = argparse.ArgumentParser(
      description = (
         "Filter datasets with (i) PUS7KO 95th percentile or "
         "(ii) Fisher's Exact Test to identify modified sites."
      )
   )
   parser.add_argument(
      "--method", 
      choices = ["both", "cutoff", "fisher"], 
      default = "both",
      help = (
         "Specify statistical method for filtering sites: "
         "(i) cutoff = Filter sites by 95th percentile from null distribution; "
         "(ii) fisher = Filter by p-values from Fisher's Exact Test; "
         "(iii) both = Run both methods. "
         "Default is both."
      )
   )
   parser.add_argument(
      "--email", 
      default = "uniqname@umich.edu"
   )
   args = parser.parse_args()
   
   print("Cleaning TSV files...")
   main(args.method, args.email)
   print("Process finished.")