# MultiAdmix: R package for f-statistics analysis with multi-allelic markers

## Info and citation

MultiAdmix allows to use f-statistics (f3, f4, D-statistics and f4-ratio) with multi-allelic markers like STRs in user-friendly R environment.
SNPs can be used as well if recoded in a numerical way (e.g., A = 1, C = 2, etc.).

Complete information on how to use this package and hoe to structure the input file can be found in `/tutorial/tutorial.md`. 

If you're using MultiAdmix please cite the original publication:

## Installation

MultiAdmix is an R package with no dependencies outside base R. Install it
from GitHub with the `remotes` package:

```r
install.packages("remotes")                  # if you do not have it already
remotes::install_github("fravasini/MultiAdmix")
```

## Input files

Input files can be in the .stru/.loci format as used in [Pemberton et al., 2013](https://academic.oup.com/g3journal/article/3/5/891/6025675) and that can also be accessed [here](https://rosenberglab.stanford.edu/diversity.html),
see the *HGDP+other 2013 microsatellites* dataset. See also the files `example.stru` and `example.loci` in the `examples` folder of this repository. 

Alternatively, data can be structured in a *genotype table* format, with one row per individual, one column per locus, and both alleles in each cell separated by "/".
See `example_genotypes.txt` in the `examples` folder of this repository. 

Additional information for the input files and how to read them can be found in `/tutorial/tutorial.md`

## Use

Statistics can be simply computed calling the relative function (`f3_str`, `f4_str`, `D_str` and `f4ratio_str`) specifying the dataset and the population to include, for example:

```r
f4_str(ms, c("Han", "French", "Uygur", "Sindhi"))
```

where `ms` is the dataset. 

Complete information on how to run different analyses can be found in `/tutorial/tutorial.md`. 


