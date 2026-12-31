# gwas-plotter

A script for generating Manhattan plots, QQ plots, and a list of significant variants.

Requires R with `data.table`, `qqman`, and `R.utils` installed:

```r
install.packages(c("data.table", "qqman", "R.utils"))
```

To run:

```
Rscript gwas_plotter.R <input_file> <output_dir> [title]
```

The script accepts GWAS summary-statistics files containing chromosome, position, variant ID, and p-value columns. Common column-name variations are also supported.

When a TEST column is present, only additive tests (ADD) are retained.

It calculates a Bonferroni threshold using the number of valid rows and estimates genomic inflation (λGC), assuming a 1-degree-of-freedom test.

For plots, zero p-values use 1e-300 or your smallest nonzero p-value.

Output: 
- `manhattan.png`
- `qq_plot.png`
- `significant_snps.csv`
- `summary.txt`

## Testing

Tested with 2,032,252 variants from the DIAGRAM T2D summary statistics dataset, yielding λGC = 1.097 and 180 variants below the Bonferroni threshold of 2.460e-08.

**Manhattan**

<img height="250" alt="Manhattan plot" src="output/manhattan.png" />

**QQ plot**

<img height="250" alt="QQ plot" src="output/qq_plot.png" />

Dataset: [Formatted Public GWAS Summary Statistics](https://zenodo.org/records/7097794), compiled by Jean Morrison.

Original study: [DIAGRAM Consortium](http://diagram-consortium.org/downloads.html).
