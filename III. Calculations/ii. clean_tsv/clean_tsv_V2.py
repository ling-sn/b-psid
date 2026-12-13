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
from scipy.stats import fisher_exact, false_discovery_control
import pyranges as pr # type: ignore

class SearchDB:
   def check_site_in_mane(
      self, transcripts_str: str,
      all_mane_transcripts: list, 
   ) -> list:
      """
      PURPOSE:
      For each gene, check to see if MANE transcript is in list 
      of all associated transcripts for the UNUAR site.
      ---
      OUTPUT:
      Obtain dictionary enclosed in a list.
         * Example: {"RB1": True, "LPAR6": False}
      """
      ## Strip version number from associated transcripts
      assoc_transcripts = [t.split(".")[0] for t in transcripts_str.split(", ")]
      all_mane_dict = all_mane_transcripts[0] # This will only ever have 1 item (the dict)
      checked_dict = {}
      
      for gene in all_mane_dict.keys():
         mane_transcript = all_mane_dict.get(gene)
         if mane_transcript is not None:
            checked_dict[gene] = (mane_transcript in assoc_transcripts)
         else:
            checked_dict[gene] = None
            
      return [checked_dict]
   
   def obtain_mane(
      self, mane_dict: dict, 
      genes_str: str
   ) -> list:
      """
      PURPOSE:
      Find all MANE transcripts given a list of genes.
         * MANE = Transcript that is most representative of a certain gene
      ---
      OUTPUT:
      Obtain dictionary enclosed in a list.
         * Example: [{"RB1": "NM_000321.3", "LPAR6": "NM_001162498.3"}]
      """
      try:         
         ## Create dictionary for gene + MANE transcript pairs
         all_combos = {}
         
         ## Iterate through each gene to obtain all associated MANE transcripts
         all_genes = genes_str.split(", ")
         for gene in all_genes:
            mane_transcript = mane_dict.get(gene)
            if mane_transcript:
               all_combos[gene] = mane_transcript
            else:
               all_combos[gene] = None
            
         return [all_combos]
      
      except Exception as e:
         print(f"Failed to obtain MANE transcripts: {e}")
         traceback.print_exc()
         raise
   
   def obtain_all_genes(
      self, gene_dict: dict, 
      transcripts_str: str
   ) -> str:
      """
      PURPOSE:
      Use list of transcripts associated with the UNUAR site to find
      all associated genes.
      """
      try:
         ## Iterate through each transcript to obtain all associated genes
         all_transcripts = transcripts_str.split(", ")
         all_genes = []
         for transcript in all_transcripts:
            gene_name = gene_dict.get(transcript)
            
            ## Only add to all_genes if gene exists and hasn't been added already
            if (gene_name) and (gene_name not in all_genes):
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
      gene_dict: dict,
      mane_dict: dict
   ):
      try: 
         """
         PURPOSE:
         Add these columns to the filtered dataframe:
            * (a) List of genes associated with transcripts at UNUAR site
            * (b) Dictionary of MANE transcripts for each gene
            * (c) Boolean check to see if MANE transcript is in transcript list
         Afterwards, output as TSV.
         """         
         ## Initialize class
         searchdb = SearchDB()
         
         ## Obtain all associated genes and MANE transcripts
         # (a) List of genes associated with transcripts at UNUAR site
         df["AllAssocGenes"] = df["AllAssocTranscripts"].map(
            lambda x: searchdb.obtain_all_genes(gene_dict, x)
         )
         # (b) Dictionary of MANE transcripts for each gene
         df["MANETranscripts"] = df["AllAssocGenes"].map(
            lambda x: searchdb.obtain_mane(mane_dict, x)
         )
         # (c) Boolean check to see if MANE transcript is in transcript list
         df["SiteInMANE"] = [
            searchdb.check_site_in_mane(x, y)
            for x, y in zip(df["AllAssocTranscripts"], df["MANETranscripts"])
         ]
         df.insert(0, "AllAssocGenes", df.pop("AllAssocGenes"))
         df.insert(1, "MANETranscripts", df.pop("MANETranscripts"))
         df.insert(2, "SiteInMANE", df.pop("SiteInMANE"))
         
         ## Save merged dataframe as TSV
         df.to_csv(final_dir/f"{output_name}.tsv", sep = "\t", index = False)
         
      except Exception as e:
         print(f"Failed to search for genes and MANE transcripts: {e}")
         traceback.print_exc()
         raise
      
   def iteratively_merge(
      self, df_list: list,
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
         df_list, "outer"
      ).drop_duplicates()
      return merged
      
class FilterTSV:
   """
   BOTH METHODS
   """
   def obtain_all_cols(self, df: pd.DataFrame, count_list: list[str]):
      """
      PURPOSE:
      Collect all replicate and BS/NBS count column names, 
      then store them in a dictionary.
      ---
      EXAMPLE:
      Input:
         count_list = ["Deletions", "TotalCoverage"]
      Example output:
         * Rep1_Deletions_BS
         * Rep1_TotalCoverage_BS
         * Rep1_Deletions_NBS
         * Rep1_TotalCoverage_NBS
         * Rep2_Deletions_BS
         etc.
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
      sorted_df = (
         df.dropna(subset = ["ArcsineDiff"])
         .sort_values(
            by = "ArcsineDiff",
            ascending = False
         )
      )
      return sorted_df
   
   def convert_AD_to_pval(
      self, output_name: str,
      all_merged: dict,
      null_dist: np.ndarray
   ):
      """
      PURPOSE:
      Convert ranked ADs to BH-corrected p-values in observed data 
      (rescue, wild-type, OR overexpression).
      ---
      FORMULA:
      Use the formula (r + 1)/(n + 1), which controls for Type I error and prevents p = 0.
         * n = Total ADs in null distribution
         * r = Amount of ADs in null distribution that are ≥ AD rank in observed data
           ➜ np.searchsorted(): Returns integer index where observed AD would be 
              inserted into null dist, based on ascending rank
      """
      try:         
         ## Calculate ADs
         df = self.calc_AD(all_merged[output_name])
         if df.empty:
            return df
         
         ## Calculate empirical p-value
         n = len(null_dist)
         r = n - np.searchsorted(null_dist, df["ArcsineDiff"])
         df["EmpiricalP"] = (r + 1) / (n + 1)
         
         ## Apply Benjamini-Hochberg (BH) multiple testing correction
         ALPHA = 0.05
         df["FDR"] = false_discovery_control(df["EmpiricalP"])
         print(f"\n>> Current dataframe: {output_name}")
         print(
            f">> Total sites before BH correction: "
            f"{len(df)}"
         )
         print(
            f">> Significant sites before BH correction: "
            f"{len(df[df['EmpiricalP'] <= ALPHA])}"
         )
         
         filtered_df = df[df["FDR"] <= ALPHA]
         print(
            f">> Significant sites after BH correction: "
            f"{len(filtered_df)}"
         )
         
         return filtered_df
      
      except Exception as e:
         print(f"Failed to calculate BH-corrected p-values: {e}")
         traceback.print_exc()
         raise
   
   def filter_by_arcsine(
      self, all_merged: dict, 
      method: str,
      gene_dict: dict,
      mane_dict: dict
   ):
      """
      PURPOSE:
      Filter UNUAR sites by arcsine differences from null (PUS7KO) distribution.
      1. Treat NoDox PUS7KO dataset as null distribution and calculate
         arcsine difference in proportions (test statistic) for each
         UNUAR site.
         * Convert resulting dataframe to array sorted in ascending order, so that
           each UNUAR site has a corresponding rank according to their index.
      2. For each of the models listed below (b-d):
         * Open up their corresponding dataframe.
         * Calculate the AD test statistics.
         * Convert them to BH-corrected p-values by comparing them to the 
           null distribution.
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
         print("\nMETHOD: arcsine")
         
         for location in ["Cyto", "Nuc"]:
            ## Sort null distribution in ascending order of ADs
            # (a) Null distribution
            null_name = f"NoDox-7KO-{location}"
            knockout_df = self.calc_AD(all_merged[null_name])
            knockout_df.to_csv(
               final_dir/f"{method}/{location}/{null_name}_arcsine.tsv", 
               sep = "\t", 
               index = False
            )
            null_dist = np.sort(knockout_df["ArcsineDiff"].dropna())
            
            ## Filter dataframes and output TSV
            # (b) Rescue, (c) Wild-type, (d) Overexpression
            for model_type in ["Dox-7KO", "NoDox-WT", "Dox-WT"]:
               output_name = f"{model_type}-{location}"
               filtered_df = self.convert_AD_to_pval(output_name, all_merged, null_dist)
               
               ## Return early if dataframe is empty
               if filtered_df.empty:
                  print(
                     f"(!) No sites passed filtering for {output_name}."
                  )
                  continue
               
               mergedata.clean_tsv(
                  filtered_df, 
                  f"{method}/{location}/{output_name}_arcsine", 
                  gene_dict,
                  mane_dict
               )
               
      except Exception as e:
         print(f"Failed to filter UNUAR sites by comparing ADs to null distribution: {e}")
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
   
   def calc_fisher_pval(self, all_merged: dict, output_name: str):
      ## Split dataframe by strand (+/-)
      df = self.get_pooled_rep_cols(all_merged[output_name])
      fwd = df[df["Strand"] == "+"]
      rev = df[df["Strand"] == "-"]
      
      ## Adjust p-value calculation based on which strand UNUAR site is on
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
         
         ## Create copy of df and filter out NA values in fisher_cols
         df_copy = df.dropna(subset = fisher_cols)
         
         ## Reshape columns into 2x2 tables, then calculate p-values
         array = df_copy[fisher_cols].to_numpy(dtype = int).reshape(-1, 2, 2) 
         pvals = [
            fisher_exact(table, alternative = "less")[1] 
            for table in array
         ]
         df_copy["FisherP"] = pvals
         all_strands.append(df_copy)
         
      ## Combine data from both strands back into one dataframe
      df_pval = pd.concat(all_strands, ignore_index = True)
      return df_pval
      
   def filter_by_fisher(
      self, all_merged: dict,
      method: str,
      gene_dict: dict,
      mane_dict: dict
   ):
      """
      PURPOSE:
      Filter UNUAR sites by Fisher's Exact Test.
      1. Filter out sites with <20 BS or NBS reads pooled across all replicates. 
      2. Set-up 2x2 table of pooled deletion and T or A counts for each UNUAR site.
         * For sites on fwd strand, use T counts.
         * For sites on rev strand, use A counts.
      3. Run Fisher's Exact test to obtain p-values, and filter for p ≤ 0.0001.
      4. Filter out sites in Rescue, WT, and OE dataframes that were significant
         in the PUS7KO dataframe.
      """
      try:
         ## Initialize class
         mergedata = MergeData()
         ALPHA = 0.0001
         print("\nMETHOD: fisher")
         
         for location in ["Cyto", "Nuc"]:
            for model_type in ["NoDox-7KO", "Dox-7KO", "NoDox-WT", "Dox-WT"]:
               output_name = f"{model_type}-{location}"
               df_pval = self.calc_fisher_pval(all_merged, output_name)
               
               if model_type == "NoDox-7KO":
                  # Filter by p-value
                  knockout_df = df_pval[df_pval["FisherP"] <= ALPHA]
                  
                  # Do not obtain genes or MANE transcripts for null distribution
                  knockout_df.to_csv(
                     final_dir/f"{method}/{location}/{output_name}_fisher.tsv", 
                     sep = "\t", 
                     index = False
                  )
                  continue
               
               # Filter by p-value
               filtered_df = df_pval[df_pval["FisherP"] <= ALPHA]
               print(f"\n>> Current dataframe: {output_name}")
               print(f">> Total sites before Fisher p-value filtering: {len(df_pval)}")
               print(f">> Significant sites after Fisher p-value filtering: {len(filtered_df)}")
               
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
               
               print(f">> Significant sites after left anti-join: {len(filtered_df)}")
               
               ## Return early if dataframe is empty
               if filtered_df.empty:
                  print(
                     f"(!) No sites passed filtering for {output_name}."
                  )
                  continue
               
               ## Obtain genes and MANE transcripts for modified sites
               mergedata.clean_tsv(
                  filtered_df, 
                  f"{method}/{location}/{output_name}_fisher", 
                  gene_dict,
                  mane_dict
               )
         
      except Exception as e:
         print(f"Failed to filter UNUAR sites by Fisher's Exact Test: {e}")
         traceback.print_exc()
         raise
      
def main(method: str):
   """
   PURPOSE:
   Filters TSV files in subfolders.
   """
   ## Initialize classes
   mergedata = MergeData()
   filtertsv = FilterTSV()

   try:
      """
      PART I:
      Load in GTF dataframe for GRCh38 (human) genes
      """
      gtf_df = (
         pr.read_gtf(
            Path(
               "/nfs/turbo/umms-RNAlabDATA/Software/B-PsiD_tools"
               "/GCF_000001405.40_GRCh38.p14_transcripts.gtf"
            )
         ).df
      )
      
      ## Convert Transcript:Gene columns to lookup dictionary
      gene_dict = dict(zip(gtf_df["transcript_id"], gtf_df["gene"]))
   
      """
      PART II:
      Load in dataframe for NCBI MANE transcripts
      """
      mane_df = (
         pd.read_csv(
            Path(
               "/nfs/turbo/umms-RNAlabDATA/Software/B-PsiD_tools"
               "/MANE.GRCh38.v1.5.summary.txt"
            ), 
            sep = "\t"
         )
      )
      
      ## (i) Ensure only MANE transcripts are kept
      filtered_mane_df = mane_df[mane_df["MANE_status"] == "MANE Select"]
      
      ## (ii) Strip version numbers from transcripts
      filtered_mane_df["RefSeq_nuc"] = (
         filtered_mane_df["RefSeq_nuc"].str.replace(r"\.\d+$", "", regex = True)
      )
      
      ## Convert Gene:MANETranscript columns to lookup dictionary
      mane_dict = dict(zip(filtered_mane_df["symbol"], filtered_mane_df["RefSeq_nuc"]))
   
      """
      PART III:
      Merge dataframes
      """
      start_dir = current_path/"calculations"
      all_merged = {}
      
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
                  model_type, tsv_list
               )
               
               # Add final merged dataframe to dictionary
               """
               EXAMPLE:
               name = "Dox-7KO-Cyto"
               """
               name = f"{model_type}-{subfolder.name}"
               all_merged[name] = merged
            
      """
      PART IV:
      Find modified sites
      """
      if method == "arcsine":
         # (a) Filter by arcsine differences from null (PUS7KO) distribution
         filtertsv.filter_by_arcsine(
            all_merged, method, gene_dict, mane_dict
         )
         
      elif method == "fisher":
         # (b) Filter by Fisher's Exact Test
         filtertsv.filter_by_fisher(
            all_merged, method, gene_dict, mane_dict
         )
         
      elif method == "both":
         # (c) Run both separately
         filtertsv.filter_by_arcsine(
            all_merged, method, gene_dict, mane_dict
         )
         filtertsv.filter_by_fisher(
            all_merged, method, gene_dict, mane_dict
         )

   except Exception as e:
      print(f"Failed to filter for modified sites in TSVs: {e}")
      traceback.print_exc()
      raise
    
if __name__ == "__main__":
   ## Add arguments
   parser = argparse.ArgumentParser(
      description = (
         "Filter datasets with (i) arcsine differences from PUS7KO (null) distribution "
         "or (ii) Fisher's Exact Test to identify modified sites."
      )
   )
   parser.add_argument(
      "--method", 
      choices = ["arcsine", "fisher", "both"], 
      default = "both",
      help = (
         "Specify statistical method for filtering sites: "
         "(i) arcsine = Filter sites by arcsine differences from null distribution; "
         "(ii) fisher = Filter by p-values from Fisher's Exact Test; "
         "(iii) both = Run both methods. "
         "Default is both."
      )
   )
   args = parser.parse_args()
   
   ## Define global variables
   selected_colnames = ["AllAssocTranscripts", "Chrom", "GenomicModBase"]
   current_path = Path.cwd()
   
   ## Create output directories
   final_dir = current_path/"final_outputs"
   cyto_dir = final_dir/f"{args.method}/Cyto"
   nuc_dir = final_dir/f"{args.method}/Nuc"
   for dirname in [final_dir, cyto_dir, nuc_dir]:
      dirname.mkdir(exist_ok = True, parents = True)
   
   print("Cleaning TSV files...")
   main(args.method)
   print("Process finished.")