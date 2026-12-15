# PART III: Calculations
> ### Table of contents
> 1. [Calculating deletion rates](https://github.com/ling-sn/b-psid/tree/main/III.%20Calculations/i.%20calculate_dr#table-of-contents)
> 2. [Cleaning TSVs](https://github.com/ling-sn/b-psid/blob/main/III.%20Calculations/ii.%20clean_tsv/README.md#table-of-contents) :star: **YOU ARE HERE!**
## Cleaning TSVs
### Starter files
<img src="https://github.com/user-attachments/assets/9d3f6eef-65df-42f3-9490-203167539b1d" width="400"/>

### Overview
Filters UNUAR sites using either (i) arcsine differences from the null distribution or (ii) Fisher's Exact Test, with the goal of identifying PUS7 target sites with statistically significant modification.

1. Iterate through each subfolder group in 📁 `calculations` (7KO-Cyto, 7KO-Nuc, WT-Cyto, and WT-Nuc) and merge files.
   * Within each group, merge data by replicate and BS/NBS (but not by Dox/NoDox) to obtain the following sample dataframes:

     | Cytoplasm (Cyto) | Nucleus (Nuc) | 
     | --- | --- |
     | NoDox-7KO-Cyto | NoDox-7KO-Nuc |
     | Dox-7KO-Cyto | Dox-7KO-Nuc |
     | NoDox-WT-Cyto | NoDox-WT-Nuc |
     | Dox-WT-Cyto | Dox-WT-Nuc |

   * As seen from above, the same model frameworks are used for both Cyto and Nuc:

     | Filename | Shorthand | Meaning | 
     | --- | --- | --- | 
     | NoDox&#8209;7KO | PUS7KO | PUS7 knockout; null data where we do not expect BS treatment to have an effect on modification rates. |
     | Dox-7KO | Rescue | Rescue from PUS7KO; expect modification rates to be similar to wild-type (WT) samples. |
     | NoDox-WT | WT | Wild-type samples. |
     | Dox-WT | OE | Wild-type samples with PUS7 overexpression; expect modification rates to be higher than all previous models. |
       
2. Filter merged dataframes for significantly modified sites based on the statistical method chosen by the user. Both methods test for the same thing, namely, if the proportion of bisulfite (BS) deletions significantly differs from the proportion of non-bisulfite (NBS) deletions for a particular UNUAR site. In high-confidence modified sites, we expect this to be the case.
   * Options for user input in SBATCH:
     * `--method arcsine` = Calculate arcsine difference in proportions test statistic for all UNUAR sites, then convert these test statistics to $p$-values when compared against the null distribution. Filter for sites $p \le 0.05$ after Benjamni-Hochberg correction.
       * See "Arcsine difference" section for more information.
     * `--method fisher` = Use Fisher's Exact Test to reshape pooled BS and NBS counts into 2x2 tables, then calculate $p$-values and filter sites for $p \le 0.0001$ (Zhang et al., 522).
       * See "Fisher's Exact Test" section for more information.
     * `--method both` (_default_) = Use both methods outlined in `arcsine` and `fisher`.

### Arcsine difference
* The arcsine difference in proportions test statistic is defined as:

$$\text{arcsin}(\sqrt{p_1})-\text{arcsin}(\sqrt{p_0})$$\
   * $p_1$ = 
   * $p_0$ =

### Instructions
1. Excluding the 📁 `calculations` folder (which should already exist), upload the remaining starter files to your GLC directory.
   
3. Edit the following lines in 📄 `run_clean_tsv.sbatch` to match your experiment:
   * `#SBATCH --mail-user=uniqname@umich.edu`
   * `#SBATCH --time=30:00`
   * `#SBATCH --mem=30000m`
     
   Additionally, replace the highlighted part with `arcsine`, `fisher`, or keep as `both`:

   <img src="https://github.com/user-attachments/assets/d9fa017a-3005-4e8d-be84-e0d5b87346bc" width="350"/>
  
5. In Bash, run the following commands to obtain the output TSVs:
   ```
   conda activate B-PSID
   sbatch run_clean_tsv.sbatch
   ```
   **Output:** 📁 `merged` > 📁 `final_outputs` > 📁 `Cyto` and 📁`Nuc`

### When do I use this script?
* After obtaining the deletion rate calculations, run this in the same directory.

### Explanation of merging
**Example:** From 📁 `calculations`, start from the 📁 `7KO-Cyto` subfolder.

<img src="https://github.com/user-attachments/assets/d5abe6a1-9b5e-4134-ba77-47c581f9006d" width="400"/>

1. Merge replicates with a full join to obtain separate files for the $\color{darkseagreen}BS$ and $\color{lightcoral}NBS$ samples.
   
   <img src="https://github.com/user-attachments/assets/57eea18d-98c5-4bc8-ab32-c4a89fb27139" width="400"/>

   * For each file (7KO-Cyto-BS & 7KO-Cyto-NBS), calculate StdDeletionRate and TotalAvgDeletionRate (weighted average) columns.
     
     $$\text{Weighted avg.} = \frac{\text{Sum of replicate deletions}}{\text{Sum of replicate total coverage}}$$
2. Merge BS and NBS files with a full join to obtain one file per sample group (_e.g.,_7KO-Cyto).
   * For each sample group, calculate and filter by WT $p$-values ($p \le 0.05$).
3. Merge WT, 7KO, and 7LKO files with an inner join to obtain separate outputs `Cyto.tsv` and `Nuc.tsv`.
   <img src="https://github.com/user-attachments/assets/0e191601-86e1-4cb0-beb5-946267bc97e1" width="400"/>

### Fisher's Exact Test
<img src="https://github.com/user-attachments/assets/1daa2ebb-9dcd-46d3-88b8-2bb7bac28ecf" width="250"/>

* We used Fisher's Exact Test to determine if modifications at each UNUAR site were significant $(p \le 10^{-4})$.
  * For each site, we used frequency counts in a 2x2 table (see above) to determine if there were significant differences between $\color{#699271} \verb|%| \textbf{ deletions in BS}$ vs. $\color{#B4584E}\verb|%|\textbf{ deletions in NBS}$. Specifically, was there a significantly higher proportion of deletions, and thus modifications, in the BS-treated sample?
  * The critical value was the amount of T bases in the BS sample.
    * As such, the test was in the "less-than" direction because we wanted to minimize T bases and implicitly maximize deletions in those samples.
* For sites on the reverse strand (-), T bases were counted as A bases.
  * If a site was on the reverse strand, the A count was used for the test.
  * If a site was on the forward strand, the T count was used for the test.

---

### Citations
* `clean_tsv.py` by Sonia Ling. If you have any questions, please reach out to [ling-sn](https://github.com/ling-sn).
* Zhang et al. BID-seq for transcriptome-wide quantitative sequencing of mRNA pseudouridine at base resolution. _Nature Protocols_ 19, 517–538 (2024). https://doi.org/10.1038/s41596-023-00917-5
