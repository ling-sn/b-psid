# PART III: Calculations
> ### Table of contents
> 1. [Calculating deletion rates](https://github.com/ling-sn/b-psid/tree/main/III.%20Calculations/i.%20calculate_dr#table-of-contents)
> 2. [Cleaning TSVs](https://github.com/ling-sn/b-psid/blob/main/III.%20Calculations/ii.%20clean_tsv/README.md#table-of-contents) :star: **YOU ARE HERE!**
## Cleaning TSVs
### Starter files
<img src="https://github.com/user-attachments/assets/9d3f6eef-65df-42f3-9490-203167539b1d" width="400"/>

### Overview
Filters UNUAR sites using either (i) arcsine differences from the null distribution or (ii) Fisher's Exact Test, with the goal of identifying PUS7 target sites with statistically significant bisulfite modification.

1. Iterate through each subfolder group in 📁 `calculations` (7KO-Cyto, 7KO-Nuc, WT-Cyto, and WT-Nuc) and merge files.
   * Specifically, merge data within each group by replicate and BS/NBS (but not by Dox/NoDox) to obtain the following sample dataframes:

     | Cytoplasm (Cyto) | Nucleus (Nuc) | 
     | --- | --- |
     | NoDox-7KO-Cyto | NoDox-7KO-Nuc |
     | Dox-7KO-Cyto | Dox-7KO-Nuc |
     | NoDox-WT-Cyto | NoDox-WT-Nuc |
     | Dox-WT-Cyto | Dox-WT-Nuc |

   * Overall, the same model frameworks are used for both Cyto and Nuc files.

     | Filename | Shorthand | Meaning | 
     | --- | --- | --- | 
     | NoDox&#8209;7KO | PUS7KO | PUS7 knockout; empirical null distribution where we do not expect BS treatment to have an effect on modification rates. |
     | Dox-7KO | Rescue | Rescue from PUS7KO; expect modification rates to be similar to wild-type (WT) samples. |
     | NoDox-WT | WT | Wild-type samples. |
     | Dox-WT | OE | Wild-type samples with PUS7 overexpression; expect modification rates to be higher than all previous models. |
       
2. Filter merged dataframes for significantly modified sites based on the statistical method chosen. Both methods test for the same thing, namely, if the proportion of bisulfite (BS) deletions significantly differs from the proportion of non-bisulfite (NBS) deletions for a particular UNUAR site. In high-confidence modified sites, we'd expect this to be the case.
   * Options for user input in SBATCH:
     * `--method arcsine` = Calculate arcsine difference test statistic for all UNUAR sites, then convert these test statistics to $p$-values after comparing them against the null distribution. Filter sites for $p \le 0.05$ after Benjamini-Hochberg correction. 
       ##### See "[Arcsine difference](http://github.com/ling-sn/b-psid/tree/main/III.%20Calculations/ii.%20clean_tsv#arcsine-difference)" section for more information.
       
     * `--method fisher` = Use Fisher's Exact Test to reshape pooled BS and NBS counts into 2x2 tables, then calculate $p$-values and filter sites for $p \le$ 0.0001 (_Zhang et al., 522_).
       ##### See "[Fisher's Exact Test](https://github.com/ling-sn/b-psid/tree/main/III.%20Calculations/ii.%20clean_tsv#fishers-exact-test)" section for more information.
     
     * `--method both` (_default_) = Use both methods outlined in `arcsine` and `fisher`.

3. For each significantly modified site, obtain the following information.
   * Genes corresponding to associated transcripts
   * MANE transcripts corresponding to each gene
   * Boolean values indicating whether each MANE transcript is in the current list of associated transcripts
   ##### See "[Database lookup](https://github.com/ling-sn/b-psid/tree/main/III.%20Calculations/ii.%20clean_tsv#database-lookup)" section for more information.

4. Output final dataframe as TSV.
   * Corresponding SLURM `.out` file will contain a summary of dataframe sizes before and after filtering.

### Instructions
1. Excluding the 📁 `calculations` folder (which should already exist), upload the remaining starter files to your GLC directory.
   
3. Edit the following lines in 📄 `run_clean_tsv.sbatch` to match your experiment, or keep as is:
   * `#SBATCH --mail-user=uniqname@umich.edu`
   * `#SBATCH --time=5:00`
   * `#SBATCH --mem=5000m`
     
   Additionally, replace the highlighted part with `arcsine`, `fisher`, or keep as `both`:

   <img src="https://github.com/user-attachments/assets/d9fa017a-3005-4e8d-be84-e0d5b87346bc" width="350"/>
  
5. In Bash, run the following commands to obtain the output TSVs:
   ```
   conda activate B-PSID
   sbatch run_clean_tsv.sbatch
   ```
   **Output:** 📁 `merged` > 📁 `final_outputs` > 📁 `{method}`* > 📁 `Cyto` and 📁`Nuc`
   
   ##### \*The name of `{method}` will either be `arcsine`, `fisher`, or `both`.

### When do I use this script?
* After obtaining the deletion rate calculations, run this in the same directory.

### Arcsine difference
* The arcsine difference (AD) in proportions test statistic is defined as:
  
  $\large\arcsin\left(\sqrt{p_1}\right) - \arcsin\left(\sqrt{p_0}\right)$

  * Variables:

    * $p_1$ = Proportion of deletions in BS reads* (BS deletion rate)
    * $p_0$ = Proportion of deletions in NBS reads* (NBS deletion rate)
    
    ##### \*Reads are pooled across all replicates.

  * Advantages of the AD test statistic:
    * It is suitable when analyzing rare events, which are sparse and often result in a dataset with many 0 counts (_Kuss, 1102_).
    * As a result, it is more robust compared to ratio measures, which are unstable when data is sparse or NBS reads have no deletions ($p_0 = 0$). In such cases, rate ratios could be adjusted using continuity correction, but this would produce arbitrary estimates.
    * ADs avoid this problem entirely because they are defined when $p_0 = 0$. However, they still require total BS and NBS reads to be non-zero, so the pipeline addresses this by enforcing a min. threshold of ≥ 20 BS and NBS reads.

  * Misc:
    * It is difficult to directly interpret AD values. Regardless, a positive sign generally means that the BS deletion rate is higher than the NBS deletion rate, and vice versa.
    * Sites with AD values of `None` are dropped, which could occur if the (i) denominator of either deletion rate is 0 and/or (ii) the min. threshold of BS and NBS reads is not met.
    
* In order to use ADs to filter for high-confidence modified sites:
  1. Calculate ADs for null (PUS7KO) and observed data (Rescue, WT, or OE).
  2. Use ADs to rank UNUAR sites from the null distribution in ascending order.
  3. Convert ADs in observed data to empirical $p$-values by comparing them against ranks in the null. Each $p$-value measures the proportion of ADs in the null that are ranked higher than the observed AD.
     * Empirical $p$-values are calculated with a "+1 adjustment" to control for Type I error and prevent $p$ = 0 from occurring (_North et al., 439_):
       
       $\Large p=\frac{r+1}{n+1}$

       * $r =$ Amount of ADs in null distribution that are greater than or equal to AD in observed data
       * $n =$ Total ADs in null distribution
  4. Apply Benjamini-Hochberg (BH) multiple-testing correction to these empirical $p$-values, and filter sites for $p \le 0.05$.


### Fisher's Exact Test
<img src="https://github.com/user-attachments/assets/1daa2ebb-9dcd-46d3-88b8-2bb7bac28ecf" width="250"/>

* Fisher's Exact Test uses a 2x2 frequency table to evaluate if there is a significant difference between the proportion of BS and NBS deletions for a given UNUAR site.
  * The amount of T bases* in BS samples were used as the critical value to test if deletions were higher in BS samples. As such, a "less-than" hypothesis test was conducted since in BS samples, we'd expect T base counts to be minimized.
    ##### \*T bases were used for UNUAR sites on the forward strand, while A bases were used for sites on the reverse strand.

* In order to use Fisher's Exact Test to filter for high-confidence modified sites:
  1. For each UNUAR site, pool BS and NBS counts across replicate for T bases, A bases, and deletions.
     * Filter out rows where total BS or NBS reads are < 20, in which total reads are defined as the sum of all bases and deletions.
  2. Set up 2x2 tables for pooled reads.
  3. Run Fisher's Exact Test to obtain $p$-values, and filter sites for $p \le$ 0.0001 (_Zhang et al., 522_).
     * Obtain significant sites in null data (PUS7KO) and observed data (Rescue, WT, and OE).
  5. Filter out sites in observed data that were significant in the null using an anti-left join.
     * **Example:** If an anti-left join is used to merge dataframes (A, B), the only rows kept in A are rows that weren't in B.


### Database lookup
* Database sources:
  1. Human (GRCh38) gene lookup by transcript ➜ **GCF_000001405.40_GRCh38.p14_transcripts.gtf**
     * This was obtained by converting the original GTF file from
       
       `/nfs/turbo/umms-RNAlabDATA/Software/genome_indices/hisat2_hg38/hg38p14_tran/GCF_000001405.40_GRCh38.p14_genomic.gtf`
     
       to a transcript-only file:
       ```
       grep -v '^#' GCF_000001405.40_GRCh38.p14_genomic.gtf | awk -F'\t' 'NF == 9 && $3 == "transcript"' | tr -d '#' > GCF_000001405.40_GRCh38.p14_transcripts.gtf
       ```
       * This command filters out lines that start with # and keeps transcript-only lines.
       * The `pyranges` library is used to read in the GTF file as a Pandas dataframe.
     * This file is automatically accessed through its permanent directory below, but can be manually redownloaded from this GitHub if missing.
       
       `/nfs/turbo/umms-RNAlabDATA/Software/B-PsiD_tools/GCF_000001405.40_GRCh38.p14_transcripts.gtf`
  
  2. NCBI MANE transcript lookup by gene ➜ **MANE.GRCh38.v1.5.summary.txt.gz**
     * Sourced from NCBI's online FTP: [/refseq/MANE/MANE_human/current](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/). (_Access date: December 14, 2026_)
     * This file is automatically accessed through its permanent directory below, but can be manually redownloaded from this GitHub if missing.
       
       `/nfs/turbo/umms-RNAlabDATA/Software/B-PsiD_tools/MANE.GRCh38.v1.5.summary.txt`
      
* In order to produce the final dataframe after site filtering, the following columns are created:
  1. `AllAssocGenes` = Uses the GTF file to identify human genes associated with each site's associated transcripts. 
  2. `MANETranscripts` = Uses the NCBI file to find MANE transcripts for each gene, and stores them in a dictionary.
     * If no MANE transcript is found, the value `None` is input.
  3. `SiteInMANE` = Determines if each MANE transcript is in the list of associated transcripts for the site.
     * Ignores version number of MANE transcript (_e.g._, NM_000321.3 will be treated like NM_000321).
       
---

### Citations
* `clean_tsv.py` by Sonia Ling. If you have any questions, please reach out to [ling-sn](https://github.com/ling-sn).
* Kuss, O. (2015). Statistical methods for meta-analyses including information from studies without any events—add nothing to nothing and succeed nevertheless. _Statistics in Medicine_, _34_, 1097-1116. https://doi.org/10.1002/sim.6383
* North, B., Curtis, D., & Sham, P. (2002). A note on the calculation of empirical P values from Monte Carlo procedures. _American Journal of Human Genetics_, _71_(2), 439-441. https://doi.org/10.1086/341527
* Zhang, L., Ye, C., Ju, C., et al. (2023). BID-seq for transcriptome-wide quantitative sequencing of mRNA pseudouridine at base resolution. _Nature Protocols_, 19, 517-538. https://doi.org/10.1038/s41596-023-00917-5
