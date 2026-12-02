# Example data

The example genotypes `test.bed/bim/fam` (427 individuals, 256,868 SNPs) are not distributed with fastGxE. They are derived from the PLINK files `example/HLC.bed/bim/fam` of the GEMMA repository (https://github.com/genetics-statistics/GEMMA, commit d9556d0, 14 August 2017; included in GEMMA releases v0.97 to v0.98.5; 427 individuals and 358,499 SNPs). GEMMA is distributed under the GNU General Public License v3. The GEMMA repository does not document where these data come from.

Create them before running the tutorial (needs curl and PLINK 1.9; set `PLINK=/path/to/plink` if PLINK is not on your `PATH`):

    bash fetch_human_example.sh

The script downloads the GEMMA files, runs

    plink --bfile HLC --maf 0.05 --geno 0.05 --hwe 1e-6 --make-bed --out test

and checks the MD5 sums of the downloaded and the derived files. Unplaced SNPs keep chromosome 0 and position 0, as in the GEMMA files.

`test_simu_pheno.txt` and `test_simu_truth.txt` hold a simulated phenotype and environments and the simulation truth (written by `simu.py`); they contain no measured phenotype.
