# MultiAdmix tutorial

This tutorial walks through MultiAdmix on the microsatellite data of
Pemberton et al. (2013): reading the data, running the four statistics
(D, f4, f3 and the f4-ratio), and working on subsets of populations,
markers and individuals.

The running example is the **Uygur**, a population of Central Asia with
both West Eurasian and East Asian ancestry. Each statistic asks a different
question about it:

| statistic | question |
|---|---|
| D and f4 | are the Uygur closer to the Han than another Central Asian group is? |
| f3 | do the Uygur look like a mixture of Han-like and French-like populations? |
| f4-ratio | what fraction of the Uygur ancestry is East Asian? |

Everything below takes a few seconds to run, apart from reading the
genotype file (about 10 seconds).


## 1. Installation

MultiAdmix is an R package with no dependencies outside base R. Install it
from GitHub with the `remotes` package:

```r
install.packages("remotes")                  # once, if you do not have it
remotes::install_github("USER/MultiAdmix")   # replace USER with the GitHub account
```

and load it in every session with

```r
library(MultiAdmix)
```

The statistics are `D_str()`, `f4_str()`, `f3_str()` and `f4ratio_str()`.
The `_str` ending avoids clashes with the R package admixtools 2, which has
functions called `f4()`, `f3()` and so on: the two packages can be loaded
together.


## 2. The data

The tutorial uses two files of the combined microsatellite data set of
Pemberton et al. (2013), 5795 individuals from 266 populations typed at 645
loci, available from the data archive of the
[Rosenberg lab](https://web.stanford.edu/group/rosenberglab/diversity.html):

- `pembertonEtAl2013.MS5795.stru`: the genotypes;
- `pembertonEtAl2013.MS5795.loci`: the chromosome and position of each locus.

**The `.stru` file** has one line with the locus names, then two lines per
individual, one per allele. Every genotype line starts with five
*information columns* and then has one column per locus, with the allele
(the length of the repeat, in base pairs) or `-9` when it is missing:

```
                                   MFD424.TTTA003_1  GATA23G09_1  D1S1612 ...
795  20  Orcadian  OrkneyIslands  EUROPE   288         138          168   ...
795  20  Orcadian  OrkneyIslands  EUROPE   292         142          172   ...
```

The five information columns are: 1 = individual ID, 2 = population number,
3 = population name, 4 = geographic location, 5 = region.

**The `.loci` file** has one row per locus. Four of its columns are used,
and must be named exactly like this: `Chromosome`, `Name`, `position_bp` and
`position_cM`. The positions are needed to group nearby loci into blocks for
the jackknife, the method that gives the standard errors (section 4).


## 3. Reading the data

`read_stru()` needs to know which information column holds the individual
ID and which the population name:

```r
ms <- read_stru("pembertonEtAl2013.MS5795.stru",
                loci    = "pembertonEtAl2013.MS5795.loci",
                id_col  = 1,    # individual ID
                pop_col = 3)    # population name
```

```
information columns (first individual): 1=795  2=20  3=Orcadian  4=OrkneyIslands  5=EUROPE
read 5795 individuals, 266 populations, 645 loci, 10322 alleles
positions: 612 loci with cM, 628 with bp, 645 with a chromosome; jackknife blocks not possible yet, only 612 of 645 loci have cM: run drop_unplaced() to drop the others
```

The first message shows the information columns of the first individual,
so the choice of `id_col` and `pop_col` can be checked on any file. The last
message says that the jackknife blocks cannot be built yet: 33 of the 645
loci have no genetic position (cM) in the `.loci` file, and the jackknife
needs a position for every locus. `drop_unplaced()` removes them:

```r
ms <- drop_unplaced(ms)
```

```
dropped 33 of 645 loci without a genetic position (cM): ATA43C09M_1, GATA193D02_1, ATA2E04_1, GATA72A06_3, ATA44F05P_4, ... (28 more)
```

The object holds the **allele counts**: for every locus, allele and
population, how many copies of that allele were seen. This is all the
statistics need. Typing its name prints, for each population, the number of
individuals, the loci with data and the average number of allele copies
typed per locus (about twice the number of individuals). With 266
populations the list is long; these are its first lines:

```r
ms
```

```
Allele counts: 612 loci, 266 populations
                     individuals loci_with_data mean_alleles_typed
Orcadian                      16            612               31.1
Adygei                        17            612               33.0
Russian                       25            612               47.9
Basque                        24            612               45.9
...
```

The number of individuals of the four populations of the examples:

```r
ms$n_ind[c("Uygur", "Han", "French", "Sindhi")]
```

```
 Uygur    Han French Sindhi 
    10     34     29     25 
```

Microsatellites have many alleles. `ms$loci` has one row per locus, and its
column `n_alleles` gives how many distinct alleles were seen at that locus
in the whole data set (all individuals read, missing genotypes excluded):

```r
head(ms$loci)
summary(ms$loci$n_alleles)
```

```
                id chr     gpos      pos n_alleles
1 MFD424.TTTA003_1   1 0.161352  6387298        16
2      GATA23G09_1   1 0.175126  7065101        11
3          D1S1612   1 0.190853  8040658        16
4         AAT238_1   1 0.234682 10910194        17
5          D1S1597   1 0.298343 13656859        15
6       TTTA063P_1   1 0.367372 16412817        20
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
   5.00   12.00   14.00   15.89   18.00   54.00 
```

**Reading takes about 10 seconds.** To avoid repeating it, save the object
and read it back later in a fraction of a second:

```r
saveRDS(ms, "MS5795.rds")
ms <- readRDS("MS5795.rds")
```


## 4. D: are the Uygur closer to the Han than the Sindhi are?

`D(A, B; C, X)` compares the pair (A, B) with the pair (C, X). If the four
populations are related by a simple tree with A and B on one side and C and
X on the other, D is zero. It departs from zero when gene flow joins the two
sides:

- **D > 0**: C shares more with A than X does (or X more with B than C does);
- **D < 0**: C shares more with B than X does (or X more with A).

Here A = Han, B = French, C = Uygur, X = Sindhi (from Pakistan, mostly West
Eurasian ancestry). The Uygur have East Asian ancestry that the Sindhi do
not, so D should be positive. The populations are given in the order of the
formula:

```r
D_str(ms, c("Han", "French", "Uygur", "Sindhi"))
```

```
  pop1   pop2  pop3   pop4 stat        est          se        z            p          p_t n_loci n_blocks
1  Han French Uygur Sindhi    D 0.01292244 0.001658083 7.793604 6.512433e-15 6.549045e-14    612      374
```

**How to read the result.** Every statistic returns a table with these
columns:

| column | meaning |
|---|---|
| `pop1` ... `pop4` | the populations, in the order of the formula |
| `stat` | which statistic this row is: `D`, `f4`, `f3` or `alpha` |
| `est` | the estimate |
| `se` | its standard error, from the weighted block jackknife: the estimate is recomputed leaving out one block of nearby loci at a time, and the spread of those estimates gives the error |
| `z` | `est / se`. The usual rule is that \|z\| > 3 is significant |
| `p` | two-sided p-value from the normal distribution |
| `p_t` | the same from Student's t with `n_blocks - 1` degrees of freedom: more cautious, and the one to use when the blocks are few, as they often are with microsatellites |
| `n_loci` | loci used: those typed in all the populations of the test |
| `n_blocks` | jackknife blocks |

Here z is close to 8: the Uygur share clearly more with the Han than the
Sindhi do.

A test that should give zero is just as useful as a check. Yoruba and
Mandenka are both West African, French and Han are both outside Africa, and
nothing joins the two pairs:

```r
D_str(ms, c("Yoruba", "Mandenka", "French", "Han"))
```

```
    pop1     pop2   pop3 pop4 stat          est           se        z         p       p_t n_loci n_blocks
1 Yoruba Mandenka French  Han    D 0.0004021198 0.0009679394 0.415439 0.6778206 0.6780594    612      374
```


## 5. f4: the same question, without the normalisation of D

f4 has the same numerator as D, but it is not divided by anything that
depends on the populations. Its value is therefore in units of
allele-frequency differences and can be added and compared across tests,
which is what the f4-ratio and admixture graphs use. D is scaled to lie
between -1 and 1. The two always have the same sign, and their z are usually
very close:

```r
f4_str(ms, c("Han", "French", "Uygur", "Sindhi"))
```

```
  pop1   pop2  pop3   pop4 stat         est           se        z           p          p_t n_loci n_blocks
1  Han French Uygur Sindhi   f4 0.007218475 0.0009297093 7.764228 8.21442e-15 7.997054e-14    612      374
```


## 6. f3: are the Uygur a mixture of Han-like and French-like populations?

`f3(X; A, B)` asks whether X lies "between" A and B. A clearly **negative**
value (z < -3) means that X is a mixture of populations related to A and to
B. The target X comes first:

```r
f3_str(ms, c("Uygur", "Han", "French"))
```

```
  target source1 source2 stat          est         se      z            p          p_t n_loci n_blocks
1  Uygur     Han  French   f3 -0.006570111 0.00116802 -5.625 1.855075e-08 3.645212e-08    612      374
```

z is about -5.6: the Uygur are a mixture of East Asian and West Eurasian
ancestry. The columns are the same as for D, except that the populations
are called `target`, `source1` and `source2`. The value is the one ADMIXTOOLS
`qp3Pop` prints: normalised by the heterozygosity of the target, and
corrected for its sample size.

Two cautions:

- **a positive f3 is not evidence that X is unmixed.** Drift in X after the
  mixture pushes f3 up, and so does mutation at microsatellites;
- for that reason **f3 is the least powerful of the four statistics with
  microsatellites**, and a non-significant f3 says little. D and f4 do not
  have this problem.

With `inbreed = TRUE` the sample-size correction is computed only from
pairs of allele copies in *different* individuals, as ADMIXTOOLS does with
`inbreed: YES`. Use it for inbred targets, or for loci with null alleles,
where the two copies of one individual are not two independent draws:

```r
f3_str(ms, c("Uygur", "Han", "French"), inbreed = TRUE)
```

```
  target source1 source2 stat          est          se        z           p          p_t n_loci n_blocks
1  Uygur     Han  French   f3 -0.006401293 0.001234827 -5.18396 2.17223e-07 3.567978e-07    612      374
```


## 7. f4-ratio: what fraction of the Uygur ancestry is East Asian?

If X is a mixture of a fraction alpha from a source related to B and 1 -
alpha from a source related to C, then

```
alpha = f4(A, O; X, C) / f4(A, O; B, C)
```

where A is a population related to B (but not itself a source of X) and O is
an outgroup to all the others. The five populations are given in the order
they appear in the formula, **A, O, X, C, B**:

| | population | role |
|---|---|---|
| A | Japanese | related to the Han, not a source of the Uygur |
| O | MbutiPygmy | outgroup, from Central Africa |
| X | Uygur | the mixed population |
| C | French | the West Eurasian source |
| B | Han | the East Asian source: alpha is the fraction from here |

```r
f4ratio_str(ms, c("Japanese", "MbutiPygmy", "Uygur", "French", "Han"))
```

```
         A          O     X      C   B  stat       est         se        z           p          p_t n_loci n_blocks
1 Japanese MbutiPygmy Uygur French Han alpha 0.5306517 0.05524326 9.605727 7.56224e-22 1.146202e-19    612      374
```

alpha (column `est`) is about 0.53: roughly half of the Uygur ancestry is
East Asian. **Careful with z here: it tests alpha = 0, not alpha = 1.** To
compare alpha with another value, use the standard error: an approximate 95%
interval is `est ± 2 * se`, here about 0.42 to 0.64.


## 8. Several tests at once

Every statistic accepts a matrix with one test per row. When running many
tests it is worth computing the jackknife blocks once with `locus_blocks()`
and passing them in: each function would otherwise compute them again on
every call (the result is the same, it only takes longer).

```r
blocks <- locus_blocks(ms)

quads <- rbind(c("Han",    "French",   "Uygur",  "Sindhi"),
               c("Yoruba", "Mandenka", "French", "Han"))
res_D <- D_str(ms, quads, blocks = blocks)
res_D

ratios <- rbind(c("Japanese", "MbutiPygmy", "Uygur",    "French",    "Han"),
                c("Mandenka", "Han",        "Mozabite", "Sardinian", "Yoruba"))
res_alpha <- f4ratio_str(ms, ratios, blocks = blocks)
res_alpha
```

```
    pop1     pop2   pop3   pop4 stat          est           se        z            p          p_t n_loci n_blocks
1    Han   French  Uygur Sindhi    D 0.0129224432 0.0016580831 7.793604 6.512433e-15 6.549045e-14    612      374
2 Yoruba Mandenka French    Han    D 0.0004021198 0.0009679394 0.415439 6.778206e-01 6.780594e-01    612      374
         A          O        X         C      B  stat       est         se        z            p          p_t n_loci n_blocks
1 Japanese MbutiPygmy    Uygur    French    Han alpha 0.5306517 0.05524326 9.605727 7.562240e-22 1.146202e-19    612      374
2 Mandenka        Han Mozabite Sardinian Yoruba alpha 0.2574069 0.03102941 8.295576 1.080604e-16 1.993265e-15    612      374
```

The second f4-ratio estimates the fraction of Mozabite ancestry related to
the Yoruba (sub-Saharan African): about a quarter.

The results are ordinary data frames and can be saved with `write.table()`.
Tab-separated text opens directly in a spreadsheet:

```r
write.table(res_D, "D_results.txt", sep = "\t", quote = FALSE, row.names = FALSE)
```

**The block length.** By default a block spans 5 cM (`blgsize = 0.05`, in
Morgans), as in ADMIXTOOLS. Longer blocks give fewer blocks and a more
conservative standard error:

```r
D_str(ms, c("Han", "French", "Uygur", "Sindhi"), blgsize = 0.1)
```

```
  pop1   pop2  pop3   pop4 stat        est          se        z            p          p_t n_loci n_blocks
1  Han French Uygur Sindhi    D 0.01292244 0.001652069 7.821974 5.200119e-15 1.645695e-13    612      241
```


## 9. Working on a subset of populations

`subset_pops()` keeps only some populations. The loci are not touched, so
**every test among the kept populations gives exactly the same result as on
the full data set**. It is useful to work on a smaller object, or to save
only the populations of a study:

```r
pops <- c("Han", "French", "Uygur", "Sindhi", "Yoruba", "Mandenka",
          "MbutiPygmy", "Japanese", "Mozabite", "Sardinian")
ms10 <- subset_pops(ms, pops)
ms10

identical(D_str(ms10, c("Han", "French", "Uygur", "Sindhi")),
          D_str(ms,   c("Han", "French", "Uygur", "Sindhi")))
```

```
Allele counts: 612 loci, 10 populations
           individuals loci_with_data mean_alleles_typed
Han                 34            612               65.9
French              29            612               55.6
Uygur               10            612               19.2
Sindhi              25            612               48.5
Yoruba              50            612               96.7
Mandenka            24            612               46.3
MbutiPygmy          15            612               29.0
Japanese            29            612               56.0
Mozabite            30            612               57.9
Sardinian           28            612               54.0
[1] TRUE
```

One thing to know: `ms10$loci$n_alleles` is not recomputed. It still
counts the alleles seen in all the populations that were read, including the
ones removed.


## 10. Working on a subset of markers

`subset_loci()` keeps only some loci: give it either a `TRUE`/`FALSE` value
for each locus, or the row numbers of the loci to keep. The conditions can
use any column of `ms$loci`.

**Only the loci of chromosome 1:**

```r
chr1 <- subset_loci(ms, ms$loci$chr == "1")
D_str(chr1, c("Han", "French", "Uygur", "Sindhi"))
```

```
  pop1   pop2  pop3   pop4 stat        est          se        z            p          p_t n_loci n_blocks
1  Han French Uygur Sindhi    D 0.01491666 0.003921581 3.803737 0.0001425295 0.0007094236     48       29
```

With 48 loci instead of 612 the standard error is larger, but z is still
above 3.

**Loci with many alleles against loci with few.** The median number of
alleles per locus is 14, so this splits the panel roughly in half:

```r
many <- subset_loci(ms, ms$loci$n_alleles >= 15)
few  <- subset_loci(ms, ms$loci$n_alleles <  15)
rbind(D_str(many, c("Han", "French", "Uygur", "Sindhi")),
      D_str(few,  c("Han", "French", "Uygur", "Sindhi")))
```

```
  pop1   pop2  pop3   pop4 stat        est          se        z            p          p_t n_loci n_blocks
1  Han French Uygur Sindhi    D 0.01423101 0.002178563 6.532292 6.477091e-11 4.265319e-10    285      226
2  Han French Uygur Sindhi    D 0.01163333 0.002369756 4.909082 9.150352e-07 1.699625e-06    327      239
```

The loci with 15 or more alleles give a higher z although they are fewer
(285 against 327): a locus with more alleles carries more information.

**Random panels of 100 loci.** Drawing the same number of loci several
times shows how much the result depends on which loci happen to be used:

```r
set.seed(1)
panels <- lapply(1:5, function(i) {
  keep <- sample(nrow(ms$loci), 100)        # 100 random row numbers
  D_str(subset_loci(ms, keep), c("Han", "French", "Uygur", "Sindhi"))
})
do.call(rbind, panels)
```

```
  pop1   pop2  pop3   pop4 stat         est          se        z            p          p_t n_loci n_blocks
1  Han French Uygur Sindhi    D 0.012391897 0.003468894 3.572290 3.538732e-04 5.628626e-04    100       94
2  Han French Uygur Sindhi    D 0.014773137 0.004272961 3.457353 5.455089e-04 8.313310e-04    100       92
3  Han French Uygur Sindhi    D 0.013646697 0.003988027 3.421917 6.218134e-04 9.453252e-04    100       89
4  Han French Uygur Sindhi    D 0.006842928 0.003639084 1.880398 6.005380e-02 6.351951e-02    100       85
5  Han French Uygur Sindhi    D 0.017707970 0.004220716 4.195489 2.722832e-05 6.266831e-05    100       93
```

Four of the five panels give z above 3, one does not.

**Blocks after subsetting.** The blocks belong to a set of loci. After
`subset_loci()`, either let the statistic compute them (as above) or call
`locus_blocks()` again on the new object. Blocks computed on the full data
set do not fit the subset, and the statistic stops with
`incorrect length for 'group'`.


## 11. Working on a subset of individuals

`read_stru()` can keep only some individuals while reading, with `inds`: a
vector of IDs as they appear in the ID column of the `.stru` file. In the
Pemberton file these are numbers, so an HGDP individual is `795`, not
`HGDP00795`; IDs that are not found are silently skipped, and the message
says how many individuals were kept.

For example, keeping at most 10 individuals per population, chosen at
random. The IDs and populations come from the genotype lines of the file
(every second line, columns 1 and 3):

```r
set.seed(1)
lines <- readLines("pembertonEtAl2013.MS5795.stru")[-1]
info  <- do.call(rbind, strsplit(trimws(lines[c(TRUE, FALSE)]), "[ \t]+"))[, c(1, 3)]
keep  <- unlist(lapply(split(info[, 1], info[, 2]),
                       function(id) if (length(id) > 10) sample(id, 10) else id))

ms_10ind <- read_stru("pembertonEtAl2013.MS5795.stru",
                      loci = "pembertonEtAl2013.MS5795.loci",
                      id_col = 1, pop_col = 3, inds = keep, verbose = FALSE)
ms_10ind <- drop_unplaced(ms_10ind, verbose = FALSE)
ms_10ind$n_ind[c("Uygur", "Han", "French", "Sindhi")]
D_str(ms_10ind, c("Han", "French", "Uygur", "Sindhi"))
```

```
 Uygur    Han French Sindhi 
    10     10     10     10 
  pop1   pop2  pop3   pop4 stat        est          se        z            p          p_t n_loci n_blocks
1  Han French Uygur Sindhi    D 0.01333316 0.002267708 5.879574 4.113231e-09 9.140023e-09    612      374
```


## 12. Other input: a genotype table

Microsatellite genotypes often come as a table with one row per individual,
one column per locus, and both alleles in each cell. `read_str()` reads this
format, from a file or from a data frame already in R:

```r
geno <- data.frame(ind = c("s1", "s2", "s3", "s4", "s5", "s6"),
                   pop = c("P1", "P1", "P2", "P2", "P3", "P3"),
                   D8S1179 = c("12/14", "12/12", "14/16", "16/16", "12/16", "14/14"),
                   TH01    = c("9/9",   "9/10",  "10/10", "9/10",  "10/11", "11/11"))
geno
small <- read_str(geno)
small
```

```
  ind pop D8S1179  TH01
1  s1  P1   12/14   9/9
2  s2  P1   12/12  9/10
3  s3  P2   14/16 10/10
4  s4  P2   16/16  9/10
5  s5  P3   12/16 10/11
6  s6  P3   14/14 11/11
read 6 individuals, 3 populations, 2 loci, 6 alleles
Allele counts: 2 loci, 3 populations
   individuals loci_with_data mean_alleles_typed
P1           2              2                  4
P2           2              2                  4
P3           2              2                  4
```

The first column is the individual, the column `pop` the population, and
every other column a locus. The order of the two alleles does not matter
(`14/12` is the same as `12/14`), and empty cells, `NA`, `0`, `?`, `-` and
`OL` (off-ladder) are read as missing. Locus positions can be given with
`locus_info`, a file with the same four columns as the `.loci` file.


## Reference

Pemberton, T. J., DeGiorgio, M., & Rosenberg, N. A. (2013). Population
structure in a comprehensive genomic data set on human microsatellite
variation. *G3: Genes, Genomes, Genetics*, 3(5), 891–907.
