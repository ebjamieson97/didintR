# didintR: examples

The examples below use the example data of DiDInt.jl: individual-level
survey data on college attendance (`coll`), state identifiers (`state`),
survey year (`year`), and demographic covariates (`male`, `asian`,
`black`). The data cover the U.S. states from 1989 to 2000 and are used
to study the effect of merit scholarships on college attendance. Each
state is a region in the terminology of **didintR**, so the `state`
column is passed as the `region` argument.

``` r

library(didintR)

merit <- read.csv("https://raw.githubusercontent.com/ebjamieson97/DiDInt.jl/main/test/data/merit.csv")
merit <- merit[c("coll", "male", "black", "asian", "year", "state")]
head(merit, 5)
#>   coll male black asian year state
#> 1    0    1     0     0 1993    11
#> 2    1    1     0     0 1997    11
#> 3    1    0     0     0 1992    11
#> 4    0    1     0     0 1989    11
#> 5    0    1     0     0 1991    11
```

The formulas behind the estimates, the standard errors, the p-values and
the plots are in
[`vignette("details")`](https://ebjamieson97.github.io/didintR/articles/details.md).

## Staggered adoption

This example illustrates a staggered adoption setting in which ten
regions adopted merit-aid programmes at different points between 1991
and 2000.

### Running `didint()`

``` r

# treated_regions and the state column could also be character vectors; here they happen to be
# numeric codes instead of state names
treated_regions <- c(34, 57, 58, 59, 61, 64, 71, 72, 85, 88)
treated_times   <- c(2000, 1998, 1993, 1997, 1999, 1996, 1991, 1998, 1997, 2000)

result <- didint(
  "coll", "state", "year", merit,
  treatment_times = treated_times,
  treated_regions = treated_regions,
  seed       = 1234,
  ccc        = "region",
  covariates = c("male", "asian", "black"),
  agg        = "cohort",
  nperm      = 399
)
result
#> DID-INT results
#>   Outcome:          coll
#>   Model:            Region-Varying DID-INT (ccc = "region")
#>   Covariates:       male, asian, black
#>   Aggregation:      "cohort" (by treatment time)
#>   Weighting:        "both"
#>   Controls:         never-treated regions
#>   Periods:          1 year, from 1989 to 2000
#>   Standard errors:  HC1 (se) and jackknife (jknife_se)
#>   Permutations:     399 (seed 1234)
#> 
#> Aggregate ATT
#>       estimate      att        se       pval jknife_se jknife_pval ri_pval
#>  Aggregate ATT 0.046241 0.0076988 0.00095924  0.012352  0.00046902   0.105
#> 
#> Sub-aggregate ATTs by treatment time (7)
#>  treatment_time        att        se     pval jknife_se jknife_pval ri_pval
#>      1991-01-01  0.0553354 0.0222024 0.034291        NA          NA  0.4475
#>      1993-01-01  0.0504489 0.0161905 0.016939        NA          NA  0.5250
#>      1996-01-01  0.0424116 0.0255707 0.172536        NA          NA  0.5625
#>      1997-01-01  0.0606879 0.0236147 0.037012  0.032876    0.070819  0.2775
#>      1998-01-01  0.0398137 0.0406649 0.372511  0.081340    0.626647  0.5925
#>      1999-01-01  0.0017362 0.0035057 0.707256        NA          NA  0.9825
#>      2000-01-01 -0.0253317 0.0333203 0.586179  0.097144    0.795346  0.7750
#>    weight
#>  0.201796
#>  0.191535
#>  0.075673
#>  0.321077
#>  0.108593
#>  0.035485
#>  0.065840
```

[`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md)
returns an object of class `didint`. Printing it, as above, shows a
summary of the specification, the aggregate ATT, and the sub-aggregate
ATTs (here, one per treatment time). Jackknife standard errors are `NA`
for cohorts with a single treated region (see the
[Jackknife](https://ebjamieson97.github.io/didintR/articles/details.html#jackknife)
section of
[`vignette("details")`](https://ebjamieson97.github.io/didintR/articles/details.md)).

### Working with the results

The estimates are stored as data frames in the elements of the result.
The aggregate ATT with its standard errors and p-values:

``` r

result$agg
#>        estimate        att          se         pval  jknife_se  jknife_pval
#> 1 Aggregate ATT 0.04624138 0.007698811 0.0009592368 0.01235155 0.0004690204
#>   ri_pval
#> 1   0.105
```

The sub-aggregate ATTs, with the weight of each in the aggregate ATT:

``` r

result$sub
#>   treatment_time          att         se       pval  jknife_se jknife_pval
#> 1     1991-01-01  0.055335369 0.02220239 0.03429144         NA          NA
#> 2     1993-01-01  0.050448902 0.01619045 0.01693908         NA          NA
#> 3     1996-01-01  0.042411555 0.02557074 0.17253619         NA          NA
#> 4     1997-01-01  0.060687925 0.02361468 0.03701201 0.03287562  0.07081863
#> 5     1998-01-01  0.039813730 0.04066492 0.37251056 0.08133978  0.62664657
#> 6     1999-01-01  0.001736223 0.00350574 0.70725580         NA          NA
#> 7     2000-01-01 -0.025331744 0.03332034 0.58617931 0.09714446  0.79534580
#>   ri_pval     weight
#> 1  0.4475 0.20179564
#> 2  0.5250 0.19153484
#> 3  0.5625 0.07567336
#> 4  0.2775 0.32107738
#> 5  0.5925 0.10859342
#> 6  0.9825 0.03548525
#> 7  0.7750 0.06584010
```

The ATT for each treated region in each period from its treatment time
on, which is what every other estimate is computed from:

``` r

head(result$att_rt, 5)
#>   region       gvar          t         g1 periods_post_treat         att
#> 1     34 2000-01-01 2000-01-01 1999-01-01                  0 -0.04553384
#> 2     57 1998-01-01 1998-01-01 1997-01-01                  0  0.05574994
#> 3     57 1998-01-01 1999-01-01 1997-01-01                  1 -0.04536825
#> 4     57 1998-01-01 2000-01-01 1997-01-01                  2 -0.13435968
#> 5     58 1993-01-01 1993-01-01 1992-01-01                  0  0.03111759
#>           se         pval n_t   n n_controls
#> 1 0.01689269 1.023021e-02 127 257         41
#> 2 0.01729917 2.527331e-03  37  72         41
#> 3 0.01702960 1.107379e-02  34  69         41
#> 4 0.01364157 2.987118e-12  25  60         41
#> 5 0.01566898 5.392357e-02  58 103         41
```

The estimates and standard errors are also available as named vectors:

``` r

coef(result)
#> Aggregate ATT 
#>    0.04624138
stderror(result)
#> Aggregate ATT 
#>   0.007698811
stderror(result, type = "jackknife")
#> Aggregate ATT 
#>    0.01235155
coef(result, level = "sub")
#>   1991-01-01   1993-01-01   1996-01-01   1997-01-01   1998-01-01   1999-01-01 
#>  0.055335369  0.050448902  0.042411555  0.060687925  0.039813730  0.001736223 
#>   2000-01-01 
#> -0.025331744
```

Finally, [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)
collects every result in a single wide table, which can be written to a
file, for example with
`write.csv(as.data.frame(result), "results.csv")`:

``` r

names(as.data.frame(result))
#>  [1] "treatment_time"        "att_cohort"            "agg_att"              
#>  [4] "se_agg_att"            "pval_agg_att"          "jknifese_agg_att"     
#>  [7] "jknifepval_agg_att"    "ri_pval_agg_att"       "nperm"                
#> [10] "se_att_cohort"         "pval_att_cohort"       "jknifese_att_cohort"  
#> [13] "jknifepval_att_cohort" "ri_pval_att_cohort"    "weights"              
#> [16] "adoption"              "period"                "start_date"           
#> [19] "end_date"
```

### Other aggregations

The `agg` argument controls how the ATTs for each treated region and
period are grouped into sub-aggregate ATTs (see
[Aggregation](https://ebjamieson97.github.io/didintR/articles/details.html#aggregation)).
For example, `agg = "time"` groups them by the number of periods since
treatment:

``` r

result_time <- didint(
  "coll", "state", "year", merit,
  treatment_times = treated_times,
  treated_regions = treated_regions,
  seed       = 1234,
  ccc        = "region",
  covariates = c("male", "asian", "black"),
  agg        = "time",
  nperm      = 399
)

result_time$sub
#>    periods_post_treat         att          se         pval  jknife_se
#> 1                   0  0.03705083 0.027622807 2.126821e-01 0.03271854
#> 2                   1  0.02158690 0.019073073 2.949959e-01 0.02316038
#> 3                   2  0.04738397 0.023733618 9.287672e-02 0.02666128
#> 4                   3  0.07080912 0.029034157 7.129901e-02 0.04186088
#> 5                   4  0.10290139 0.036378679 1.055607e-01 0.04823975
#> 6                   5  0.11087335 0.004480607 2.571305e-02 0.01609362
#> 7                   6  0.06165314 0.021367818 2.123928e-01 0.03454814
#> 8                   7  0.01441385 0.075828974 8.804156e-01 0.11406530
#> 9                   8 -0.07335380 0.015486019 2.728489e-05         NA
#> 10                  9  0.04360308 0.016952037 1.392648e-02         NA
#>     jknife_pval ri_pval     weight
#> 1  2.628632e-01  0.3025 0.25951261
#> 2  3.557836e-01  0.5725 0.20051304
#> 3  8.160866e-02  0.2275 0.17828132
#> 4  9.695938e-02  0.1325 0.13894827
#> 5  3.784614e-02  0.1100 0.05899957
#> 6  8.942852e-09  0.1925 0.04745618
#> 7  8.040098e-02  0.4250 0.04189825
#> 8  8.999499e-01  0.8725 0.03762292
#> 9            NA  0.4875 0.01752886
#> 10           NA  0.7350 0.01923899
```

### Running `didint_plot()`

[`didint_plot()`](https://ebjamieson97.github.io/didintR/reference/didint_plot.md)
prepares the data for parallel trends plots and event study plots, and
returns them as an object of class `didint_plot`. One call prepares the
data for every kind of plot:

``` r

plot_data <- didint_plot(
  "coll", "state", "year", merit,
  treatment_times = treated_times,
  treated_regions = treated_regions,
  covariates = c("asian", "black", "male")
)
plot_data
#> DID-INT plot data
#>   Outcome:          coll
#>   Covariates:       asian, black, male
#>   ccc options:      none, hom, time, region, add, int
#>   Treated regions:  34 (2000), 57 (1998), 58 (1993), 59 (1997), 61 (1999), 64 (1996),
#>                     71 (1991), 72 (1998), 85 (1997), 88 (2000)
#>   Controls:         never-treated regions
#>   Periods:          1 year, from 1989 to 2000
#> 
#> Tables of plot data, each drawn with plot(x, plot_type = ...) (see ?plot.didint_plot)
#>   event          126 rows: ccc, time_since_treatment, y, se, ci_lower, ci_upper, ngroup
#>   conditional    3060 rows: region, time, period, ccc, lambda, n
#>   conditional2   23100 rows: region, time, period, ccc, delta, n, treated_region, base_period, treat_period
#>   integrated     4620 rows: region, time, period, delta, n, treated_region_covars, treat_period
#>   integrated2    4620 rows: region, time, period, delta, n, treated_region_covars, base_period, treat_period
```

With ggplot2 installed, `plot(plot_data, plot_type = ...)` draws each of
these: the [Plotting examples](#plotting-examples) below show every
plot, and the section [Plotting with
`didint_plot()`](https://ebjamieson97.github.io/didintR/articles/details.html#plotting-with-didint_plot)
of
[`vignette("details")`](https://ebjamieson97.github.io/didintR/articles/details.md)
gives the formulas behind them. The data of each kind of plot are in the
table of the same name. The `plot_type` argument of
[`didint_plot()`](https://ebjamieson97.github.io/didintR/reference/didint_plot.md)
selects the kinds to prepare, and `ccc` the options.

#### Conditional parallel trends data

The `conditional` table has the mean outcome of each region and period,
residualised by the covariates as each `ccc` option other than `"int"`
specifies (`lambda`), and the number of observations behind it (`n`).
`"none"` is the option without covariates.

``` r

head(plot_data$conditional, 4)
#>   region time period ccc    lambda  n
#> 1     11 1989      0 hom 0.4678955 39
#> 2     11 1990      1 hom 0.3169124 35
#> 3     11 1991      2 hom 0.4459362 33
#> 4     11 1992      3 hom 0.5799970 32
```

How the series of a treated region changes over time relative to the
series of its controls is exactly the comparison that
[`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md)
bases its estimates on under these options. The *level* of a series
rests on a convention (the adjusted means are evaluated at covariates
equal to zero), but another choice of covariate values would shift the
series together and leave their parallelism unaffected.

The `conditional2` table has those changes themselves: for each treated
region (`treated_region`), the change in `lambda` of that region and of
each of its control regions (`region`) since the period before its
treatment (`base_period`).

``` r

head(plot_data$conditional2, 4)
#>   region time period ccc      delta   n treated_region base_period treat_period
#> 1     34 1989      0 hom 0.02092448 324             34          10           11
#> 2     11 1989      0 hom 0.23695709  84             34          10           11
#> 3     12 1989      0 hom 0.09242388  65             34          10           11
#> 4     13 1989      0 hom 0.04038981  60             34          10           11
```

#### Integrated parallel trends data

Under `ccc = "int"` another choice of covariate values would change each
point of a series by its own amount, so the levels cannot be compared.
The `integrated` table therefore has, for each treated region
(`treated_region_covars`), the change in the predicted outcome since the
previous period (`delta`) of that region and of each of its control
regions (`region`), with every region evaluated at the covariate means
of `treated_region_covars`. `treat_period` is the period in which that
treated region is first treated, and `n` the number of observations of
`region` in the two periods.

``` r

head(plot_data$integrated, 4)
#>   region time period       delta   n treated_region_covars treat_period
#> 1     34 1990      1 -0.07915233 375                    34           11
#> 2     11 1990      1 -0.12594083  74                    34           11
#> 3     12 1990      1  0.02230951  72                    34           11
#> 4     13 1990      1 -0.16049467  64                    34           11
```

The `integrated2` table has the same changes measured from the period
before the treated region’s treatment (`base_period`). In both tables
the control regions are the never-treated regions; `notyet = TRUE` adds
the regions of later cohorts while they are not yet treated.

#### Event study data

The `event` table has the treated-region means by period relative to
treatment, with standard errors and confidence interval bounds.

``` r

head(plot_data$event, 4)
#>   ccc time_since_treatment         y         se   ci_lower  ci_upper ngroup
#> 1 add                  -11 0.5172800 0.10455204 -0.8111796 1.8457396      2
#> 2 add                  -10 0.4391954 0.05496423  0.2027033 0.6756874      3
#> 3 add                   -9 0.4721264 0.02897626  0.3916754 0.5525774      5
#> 4 add                   -8 0.4382998 0.03012804  0.3645791 0.5120205      7
```

The `ccc` column indicates which model was used (`"hom"`, `"time"`,
`"region"`, `"add"`, `"int"`, or `"none"` for no covariates), and
`time_since_treatment = 0` marks the treatment period; negative values
are pre-treatment and positive values are post-treatment.

## Separate ATTs by policy

When treated regions adopt different policies, the policy aggregation
options report an ATT for each policy. The merit data do not record
different types of merit-aid programmes, so purely for illustration the
ten treated regions are split here into two made-up policy types, `"A"`
and `"B"`, using the `treated_policies` argument (the `pvar` argument
can be used instead when the policy is stored in a column of the data).

``` r

treated_policies <- c("A", "A", "B", "A", "B", "A", "B", "B", "A", "B")

result_policy <- didint(
  "coll", "state", "year", merit,
  treatment_times  = treated_times,
  treated_regions  = treated_regions,
  treated_policies = treated_policies,
  seed       = 1234,
  ccc        = "region",
  covariates = c("male", "asian", "black"),
  agg        = "policy",
  combine_policies = TRUE,
  nperm      = 399
)
result_policy
#> DID-INT results
#>   Outcome:          coll
#>   Model:            Region-Varying DID-INT (ccc = "region")
#>   Covariates:       male, asian, black
#>   Aggregation:      "policy" (by policy)
#>   Weighting:        "both"
#>   Controls:         never-treated regions
#>   Periods:          1 year, from 1989 to 2000
#>   Standard errors:  HC1 (se) and jackknife (jknife_se)
#>   Permutations:     399 (seed 1234)
#> 
#> Pooled ATT and ATT by policy
#>    estimate      att        se       pval jknife_se jknife_pval ri_pval
#>  Pooled ATT 0.046123 0.0074939 0.10253990  0.017809  1.2546e-02  0.1225
#>    Policy A 0.038629 0.0198199 0.06905030  0.033741  2.5772e-01  0.2975
#>    Policy B 0.053617 0.0124119 0.00025375  0.010284  3.5386e-06  0.2250
#>  policy_weight
#>             NA
#>            0.5
#>            0.5
```

Setting `combine_policies = TRUE` also reports the pooled ATT across
policies, here weighting the two policies equally (the `policy_weight`
column). See
[Policies](https://ebjamieson97.github.io/didintR/articles/details.html#policies)
for the other policy aggregation options and for the weighting of
policies in the pooled ATT.

### Cohort ATTs with and without policies

`agg = "cohort"` reports one ATT per treatment time and ignores the
policies, whereas `agg = "policy_cohort"` reports one ATT per treatment
time *within each policy*. With the made-up policies above, the two
treated regions of the 1998 cohort have different policies, as do the
two treated regions of the 2000 cohort; the two regions of the 1997
cohort both have policy `"A"`, and every other cohort consists of a
single region.

Under `agg = "cohort"` there are seven cohort ATTs, whether or not
policies are given:

``` r

result_cohort <- didint(
  "coll", "state", "year", merit,
  treatment_times  = treated_times,
  treated_regions  = treated_regions,
  treated_policies = treated_policies,
  seed       = 1234,
  ccc        = "region",
  covariates = c("male", "asian", "black"),
  agg        = "cohort",
  nperm      = 399
)

result_cohort$sub[, c("treatment_time", "att", "se", "jknife_se", "weight")]
#>   treatment_time          att         se  jknife_se     weight
#> 1     1991-01-01  0.055335369 0.02220239         NA 0.20179564
#> 2     1993-01-01  0.050448902 0.01619045         NA 0.19153484
#> 3     1996-01-01  0.042411555 0.02557074         NA 0.07567336
#> 4     1997-01-01  0.060687925 0.02361468 0.03287562 0.32107738
#> 5     1998-01-01  0.039813730 0.04066492 0.08133978 0.10859342
#> 6     1999-01-01  0.001736223 0.00350574         NA 0.03548525
#> 7     2000-01-01 -0.025331744 0.03332034 0.09714446 0.06584010
```

Under `agg = "policy_cohort"` the cohorts are formed within each policy:

``` r

result_policy_cohort <- didint(
  "coll", "state", "year", merit,
  treatment_times  = treated_times,
  treated_regions  = treated_regions,
  treated_policies = treated_policies,
  seed       = 1234,
  ccc        = "region",
  covariates = c("male", "asian", "black"),
  agg        = "policy_cohort",
  nperm      = 399
)
result_policy_cohort
#> DID-INT results
#>   Outcome:          coll
#>   Model:            Region-Varying DID-INT (ccc = "region")
#>   Covariates:       male, asian, black
#>   Aggregation:      "policy_cohort" (by policy and treatment time)
#>   Weighting:        "both"
#>   Controls:         never-treated regions
#>   Periods:          1 year, from 1989 to 2000
#>   Standard errors:  HC1 (se) and jackknife (jknife_se)
#>   Permutations:     399 (seed 1234)
#> 
#> ATT by policy
#>  estimate      att        se       pval jknife_se jknife_pval ri_pval
#>  Policy A 0.038629 0.0208515 0.16101261  0.033741  2.5772e-01  0.2975
#>  Policy B 0.053617 0.0060607 0.00090142  0.010284  3.5386e-06  0.2250
#> 
#> Sub-aggregate ATTs by policy and treatment time (9)
#>  policy treatment_time        att        se       pval jknife_se jknife_pval
#>       A     1996-01-01  0.0424116 0.0255707 0.17253619        NA          NA
#>       A     1997-01-01  0.0606879 0.0236147 0.03701201  0.032876    0.070819
#>       A     1998-01-01 -0.0295705 0.0527826 0.63170257        NA          NA
#>       A     2000-01-01 -0.0455338 0.0168927 0.01023021        NA          NA
#>       B     1991-01-01  0.0553354 0.0222024 0.03429144        NA          NA
#>       B     1993-01-01  0.0504489 0.0161905 0.01693908        NA          NA
#>       B     1998-01-01  0.0819712 0.0533283 0.26408748        NA          NA
#>       B     1999-01-01  0.0017362 0.0035057 0.70725580        NA          NA
#>       B     2000-01-01  0.0696929 0.0168927 0.00018179        NA          NA
#>  ri_pval   weight
#>   0.5625 0.153779
#>   0.2775 0.652476
#>   0.8175 0.083406
#>   0.7125 0.110339
#>   0.4475 0.397306
#>   0.5250 0.377104
#>   0.3575 0.132997
#>   0.9825 0.069865
#>   0.5575 0.022727
```

Comparing the two sets of results:

- The 1998 and 2000 cohorts, which contain both policies, are each split
  in two: one ATT for the region with policy `"A"` and one for the
  region with policy `"B"`. Each of these is now based on a single
  treated region, so it has no jackknife standard error. The split can
  matter: the 2000 cohort has an ATT of about -0.025 as a whole, which
  is made up of about -0.046 under policy `"A"` and 0.070 under policy
  `"B"`.
- The cohorts that contain a single policy (1991, 1993, 1996, 1997
  and 1999) appear once, under that policy, with the same ATT and
  standard errors as under `agg = "cohort"`.
- The `weight` column now gives the weight of each cohort ATT *within
  its policy*, and the ATT of each policy (the first table of the
  output) is the weighted mean of the cohort ATTs of that policy. There
  is no single aggregate ATT; setting `combine_policies = TRUE` adds the
  pooled ATT across policies, as in the example above.

## The aggregate ATT across aggregation options

With the default weighting (`weighting = "both"`), and also with
`weighting = "att"`, the aggregate ATT does not depend on the `agg`
option (see [Aggregate ATT
Equivalency](https://ebjamieson97.github.io/didintR/articles/details.html#aggregate-att-equivalency)).
Running the staggered adoption example above with every (non-policy)
`agg` option and the default weighting:

``` r

aggs <- c("cohort", "simple", "region", "rgt", "time", "calendar")

results <- lapply(aggs, function(agg) {
  didint(
    "coll", "state", "year", merit,
    treatment_times = treated_times,
    treated_regions = treated_regions,
    seed       = 1234,
    ccc        = "region",
    covariates = c("male", "asian", "black"),
    agg        = agg,
    nperm      = 399
  )
})

# The aggregate ATT and its inference, one row per agg option
columns <- c("att", "se", "pval", "jknife_se", "jknife_pval", "ri_pval")
data.frame(agg = aggs, do.call(rbind, lapply(results, function(result) result$agg[columns])))
#>        agg        att          se         pval  jknife_se  jknife_pval ri_pval
#> 1   cohort 0.04624138 0.007698811 9.592368e-04 0.01235155 0.0004690204   0.105
#> 2   simple 0.04624138 0.010070990 6.486582e-05 0.01235155 0.0004690204   0.105
#> 3   region 0.04624138 0.009552150 9.198241e-04 0.01235155 0.0004690204   0.130
#> 4      rgt 0.04624138 0.011430662 2.318805e-04 0.01235155 0.0004690204   0.130
#> 5     time 0.04624138 0.008733874 4.974711e-04 0.01235155 0.0004690204   0.105
#> 6 calendar 0.04624138 0.007184110 1.200057e-04 0.01235155 0.0004690204   0.105
```

The aggregate ATT (`att`) is identical in every row. Its HC standard
error and p-value (`se`, `pval`) differ, as they are computed from the
spread of the sub-aggregate ATTs of each option. The jackknife standard
error and p-value do not differ: each removal of a region recomputes the
same aggregate ATT, whatever the grouping. Neither does the
randomization inference p-value, except under `"region"` and `"rgt"`,
whose randomization inference draws an additional stand-in region for
each treated region (see [Randomization
Inference](https://ebjamieson97.github.io/didintR/articles/details.html#randomization-inference)).

## Common adoption

When every treated region is treated at the same time,
[`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md)
is called in the same way, but the ATT comes from a single regression of
the first-stage estimates on region effects, period effects and a
treatment indicator, which compares the periods from treatment on with
all the pre-treatment periods (see [Estimation Under Common
Adoption](https://ebjamieson97.github.io/didintR/articles/details.html#estimation-under-common-adoption)).
The result is the aggregate ATT alone: there are no sub-aggregate ATTs,
and the `agg` argument is ignored unless it is a policy aggregation,
which gives an ATT for each policy. This example keeps the two regions
that adopted merit-aid programmes in 1998 along with the never-treated
regions. A single treatment time applies to every treated region.

``` r

merit_common <- subset(merit, state %in% c(57, 72) | !(state %in% treated_regions))

result_common <- didint(
  "coll", "state", "year", merit_common,
  treated_regions = c(57, 72),
  treatment_times = 1998,
  seed       = 1234,
  ccc        = "hom",
  covariates = c("male", "asian", "black"),
  nperm      = 399
)
result_common
#> DID-INT results
#>   Outcome:          coll
#>   Model:            Homogeneous DID-INT (ccc = "hom")
#>   Covariates:       male, asian, black
#>   Adoption:         common (one regression on region and period effects)
#>   Weighting:        "both"
#>   Controls:         never-treated regions
#>   Periods:          1 year, from 1989 to 2000
#>   Standard errors:  HC1 (se) and jackknife (jknife_se)
#>   Permutations:     399 (seed 1234)
#> 
#> Aggregate ATT
#>       estimate      att       se    pval jknife_se jknife_pval ri_pval
#>  Aggregate ATT 0.042832 0.033999 0.20838  0.031122     0.17603   0.345
```

The `sub` and `att_rt` tables of the result are empty, and
`result_common$specs$adoption` is `"common"`.

### Trying a different CCC assumption

The `ccc` argument controls the assumption made about how covariate
effects vary across regions and time. Swapping `ccc = "hom"` for any of
`"time"`, `"region"`, `"add"`, or `"int"` changes whether covariate
effects are allowed to vary by time, by region, additively by both, or
interactively by both, respectively. For example:

``` r

result_common_int <- didint(
  "coll", "state", "year", merit_common,
  treated_regions = c(57, 72),
  treatment_times = 1998,
  seed       = 1234,
  ccc        = "int",
  covariates = c("male", "asian", "black"),
  nperm      = 399
)
#> Warning: Under ccc = "int", the ATT estimate rests on the assumption that some
#> covariates have no effect in 261 region-period cells: asian, black. These
#> covariates do not vary within those cells, so their effects there cannot be
#> estimated, yet the cells are evaluated at covariate means of the treated
#> regions, where the covariates take other values.

result_common_int$agg
#>        estimate        att         se      pval  jknife_se jknife_pval ri_pval
#> 1 Aggregate ATT 0.04304854 0.03135096 0.1703835 0.03607521   0.2394493  0.3325
```

## A single control region

This example compares two treated regions (region `71`, treated in 1991,
and region `58`, treated in 1993) against a single untreated control
region (region `73`). With `agg = "rgt"`, an ATT is reported for each
treated region in each period from its treatment time onwards. With only
one control region, the usual standard error of each of these ATTs
cannot be computed; setting `edgecase = TRUE` recovers it from the
first-stage estimates instead.

``` r

merit_trio <- subset(merit, state %in% c(58, 71, 73))

result_trio <- didint(
  "coll", "state", "year", merit_trio,
  treated_regions = c(71, 58),
  treatment_times = c(1991, 1993),
  seed       = 1234,
  ccc        = "hom",
  covariates = c("male", "asian", "black"),
  agg        = "rgt",
  edgecase   = TRUE
)
#> Warning: Need at least 2 treated regions and 2 control regions to do jackknife
#> procedure.
#> Warning: 'nperm' was set to 999 but only 5 unique permutations exist.
#> Setting 'nperm' to 5.
#> Warning: 'nperm' is less than 399!

result_trio$sub[, c("region", "t", "att", "se")]
#>    region          t          att        se
#> 1      58 1993-01-01  0.173456945 0.1413345
#> 2      58 1994-01-01  0.149966686 0.1399303
#> 3      58 1995-01-01  0.152524566 0.1423303
#> 4      58 1996-01-01  0.140480088 0.1414030
#> 5      58 1997-01-01  0.316994733 0.1394318
#> 6      58 1998-01-01  0.331094365 0.1459599
#> 7      58 1999-01-01  0.266864893 0.1397370
#> 8      58 2000-01-01 -0.001743565 0.1430511
#> 9      71 1991-01-01 -0.052589012 0.1363770
#> 10     71 1992-01-01 -0.175693358 0.1335412
#> 11     71 1993-01-01 -0.092596114 0.1304228
#> 12     71 1994-01-01 -0.133946057 0.1340637
#> 13     71 1995-01-01  0.055217122 0.1328456
#> 14     71 1996-01-01 -0.028460590 0.1290060
#> 15     71 1997-01-01  0.088656339 0.1324255
#> 16     71 1998-01-01  0.107286053 0.1415907
#> 17     71 1999-01-01 -0.109428970 0.1278509
#> 18     71 2000-01-01 -0.142255193 0.1378642
```

No p-value accompanies these standard errors, as the regression behind
each ATT has no residual degrees of freedom. With a single control
region there is also nothing for the jackknife to compute and only five
alternative treatment assignments for the randomization inference, so
[`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md)
issues warnings to that effect. For more information on these standard
errors, including a caveat for panel data, see [Computation of Edge Case
Standard
Errors](https://ebjamieson97.github.io/didintR/articles/details.html#computation-of-edge-case-standard-errors).

Under common adoption the edge case only arises with one treated region,
one control region, one period before treatment and one from treatment
on: with more periods the single regression that gives the ATT has
residual degrees of freedom, and `edgecase` changes nothing.

## Plotting examples

This section shows each kind of plot and its options, for the
`plot_data` prepared above. The `plot_type` argument of
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) chooses the
plot:

| `plot_type` | Plot |
|:---|:---|
| `"event"` | Event study, one panel per `ccc` option |
| `"conditional"` | Conditional parallel trends: the outcome means by period, per `ccc` option or per treated region |
| `"conditional2"` | Conditional parallel trends: changes since the pre-treatment period, per treated region and `ccc` option |
| `"integrated"` | Integrated parallel trends: changes since the previous period, per treated region |
| `"integrated2"` | Integrated parallel trends: changes since the pre-treatment period, per treated region |

In every plot a dotted vertical line marks the first treated period, the
`treated_regions` argument selects the treated regions to show, and
panels of treated regions are ordered from the earliest treated region
to the latest. The pre-treatment period of a treated region is the
period before its first treated period.

The data of each plot are in the table of the same name
(`plot_data$conditional`, `plot_data$integrated2`, and so on). To
prepare only some of them, pass their names to the `plot_type` argument
of
[`didint_plot()`](https://ebjamieson97.github.io/didintR/reference/didint_plot.md),
for example `plot_type = c("event", "integrated2")`.

When every treated region has the same treatment time (common adoption),
`"conditional2"` and `"integrated2"` are not prepared:
[`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md)
then compares the periods from treatment on with all the pre-treatment
periods, not with the pre-treatment period alone (see [Estimation Under
Common
Adoption](https://ebjamieson97.github.io/didintR/articles/details.html#estimation-under-common-adoption)),
so the gaps in those two plots would not be its estimates.

### Event study plots

The event study plot shows the mean of the treated regions’
covariate-adjusted outcomes by period relative to treatment, with its
confidence interval, in one panel per `ccc` option.

``` r

plot(plot_data, plot_type = "event")
```

![Event study, one panel per ccc option](didintR-event-1.png)

A confidence interval is drawn where at least three treated regions are
behind an estimate; the estimates without one are marked by squares. The
`groupmin` argument changes that number. The `ccc` argument selects the
options to show and `window` the periods:

``` r

plot(plot_data, plot_type = "event", ccc = c("none", "int"), window = c(-6, 4))
```

![Event study under two ccc options, six periods before to four after
treatment](didintR-event-window-1.png)

With `treated_regions`, the means and intervals are computed for the
selected regions only, and `weights = FALSE` weights the treated regions
equally instead of by their numbers of observations:

``` r

plot(plot_data, plot_type = "event", ccc = "region",
     treated_regions = c(57, 59, 72, 85), weights = FALSE, groupmin = 2)
```

![Event study of four treated regions, weighted
equally](didintR-event-regions-1.png)

### Conditional parallel trends plots

The conditional parallel trends plots are those of the `ccc` options
other than `"int"`. `plot_type = "conditional"`, the default plot, shows
the covariate-adjusted mean outcome of each region and period (the
`lambda` column of `plot_data$conditional`).
`plot_type = "conditional2"` shows changes in those means since the
pre-treatment period.

#### Outcome means, one panel per `ccc` option

By default there is one panel per `ccc` option, including `"none"` for
the unadjusted means, with a line for every region. Each treated region
has its own colour and the never-treated regions are grey.

``` r

plot(plot_data)
```

![Conditional parallel trends, one panel per ccc
option](didintR-conditional-1.png)

The `ccc` and `treated_regions` arguments select the options and the
treated regions to show.

``` r

plot(plot_data, treated_regions = 72)
```

![Conditional parallel trends of treated region
72](didintR-conditional-one-1.png)

Three treated regions under two of the options:

``` r

plot(plot_data, ccc = c("none", "region"), treated_regions = c(71, 58, 64))
```

![Conditional parallel trends of three treated regions under two ccc
options](didintR-conditional-some-1.png)

#### Outcome means, one panel per treated region

With `facet = "region"` there is one panel per treated region and `ccc`
option, a row of panels per treated region; `ccc` selects the options,
here a single one. Each panel compares the treated region with the
average of its control regions. Parallel trends under that option means
that the two lines move in parallel before the dotted line.

``` r

plot(plot_data, facet = "region", ccc = "region")
```

![Conditional parallel trends, one panel per treated
region](didintR-conditional-region-1.png)

The average weights the control regions by their numbers of
observations; `weights = FALSE` weights them equally.
`controls = "separate"` draws a line for each control region instead of
their average:

``` r

plot(plot_data, facet = "region", ccc = "region", controls = "separate",
     treated_regions = c(71, 58))
```

![Conditional parallel trends of two treated regions with each control
region](didintR-conditional-region-separate-1.png)

`ncols` sets the number of columns of panels, here for three selected
regions:

``` r

plot(plot_data, facet = "region", ccc = "hom", weights = FALSE,
     treated_regions = c(71, 64, 72), ncols = 1)
```

![Conditional parallel trends of three treated regions in one
column](didintR-conditional-region-column-1.png)

With several `ccc` options (or without `ccc`, which shows them all),
each treated region has a row of panels, one per option:

``` r

plot(plot_data, facet = "region", ccc = c("hom", "region", "add"),
     treated_regions = c(71, 72))
```

![Conditional parallel trends of two treated regions under three ccc
options](didintR-conditional-region-ccc-1.png)

#### Changes since the pre-treatment period

[`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md)
compares the change in a treated region’s adjusted mean outcome since
its pre-treatment period with the average change of its control regions
over the same periods. `plot_type = "conditional2"` draws exactly those
changes, one panel per treated region and `ccc` option. Both lines are
zero in the pre-treatment period. Here under a single option:

``` r

plot(plot_data, plot_type = "conditional2", ccc = "region")
```

![Conditional parallel trends as changes since the pre-treatment
period](didintR-conditional2-1.png)

- In a treated period, the gap between the two lines is the ATT that
  [`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md)
  estimates for that region and period.
- Before treatment, the gap is a placebo estimate: the same comparison
  where no effect is expected yet. Gaps close to zero support parallel
  trends. Gaps that drift steadily towards or away from zero as
  treatment approaches suggest that the treated region was on a
  different trend, and a jump just before treatment suggests
  anticipation.

Without `ccc`, every option is shown, with a row of panels per treated
region and a column per option. For one treated region this compares the
options side by side:

``` r

plot(plot_data, plot_type = "conditional2", treated_regions = 72)
```

![Changes since the pre-treatment period of treated region 72 under each
ccc option](didintR-conditional2-ccc-1.png)

`controls = "separate"` draws each control region, here for one treated
region:

``` r

plot(plot_data, plot_type = "conditional2", ccc = "region",
     controls = "separate", treated_regions = 72)
```

![Changes since the pre-treatment period of treated region 72 and of
each of its control regions](didintR-conditional2-separate-1.png)

#### Not-yet-treated regions as controls

The control regions of a treated region are the never-treated regions.
Calling
[`didint_plot()`](https://ebjamieson97.github.io/didintR/reference/didint_plot.md)
with `notyet = TRUE` adds the regions of later cohorts while they are
not yet treated, as
[`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md)
does with the same argument. A not-yet-treated region is a control up to
the period before its own treatment.

``` r

plot_notyet <- didint_plot(
  "coll", "state", "year", merit,
  treatment_times = treated_times,
  treated_regions = treated_regions,
  covariates = c("asian", "black", "male"),
  notyet     = TRUE
)

plot(plot_notyet, plot_type = "conditional2", ccc = "region",
     controls = "separate", treated_regions = c(71, 64))
```

![Changes since the pre-treatment period with not-yet-treated control
regions](didintR-notyet-1.png)

### Integrated parallel trends plots

The integrated parallel trends plots are those of `ccc = "int"`. There
is one panel per treated region, in which every region’s outcome is
predicted at the treated region’s covariate means.

#### Changes since the previous period

`plot_type = "integrated"` draws the plot of Karim & Webb (2025): the
change in the treated region’s predicted outcome since the previous
period (the `delta` column of `plot_data$integrated`) next to the
average change of its control regions. If the two lines stay close to
each other in the periods before the dotted line, integrated parallel
trends is plausible for that region. Under staggered adoption, the gap
between them in the period at the dotted line is the ATT that
[`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md)
estimates for that region’s first treated period.

``` r

plot(plot_data, plot_type = "integrated")
```

![Integrated parallel trends, changes since the previous
period](didintR-integrated-1.png)

As for the conditional plots, `weights = FALSE` weights the control
regions equally, `controls = "separate"` draws each control region, and
`notyet = TRUE` in
[`didint_plot()`](https://ebjamieson97.github.io/didintR/reference/didint_plot.md)
adds the not-yet-treated regions to the controls:

``` r

plot(plot_data, plot_type = "integrated", controls = "separate",
     treated_regions = c(71, 58))
```

![Integrated parallel trends of two treated regions with each control
region](didintR-integrated-separate-1.png)

#### Changes since the pre-treatment period, integrated

`plot_type = "integrated2"` draws a similar comparison, but with every
change measured from the pre-treatment period of the treated region (as
opposed to just measuring the change from the prior period), as
[`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md)
measures it. Both lines are zero in that period.

``` r

plot(plot_data, plot_type = "integrated2")
```

![Integrated parallel trends, changes since the pre-treatment
period](didintR-integrated2-1.png)

As in `"conditional2"`, the gap between the two lines is the ATT that
[`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md)
estimates in a treated period, and a placebo estimate before treatment.
The data behind this plot are in `plot_data$integrated2`:

``` r

head(plot_data$integrated2, 4)
#>   region time period      delta   n treated_region_covars base_period
#> 1     34 1989      0 0.01914377 324                    34          10
#> 2     11 1989      0 0.22308453  84                    34          10
#> 3     12 1989      0 0.06276559  65                    34          10
#> 4     13 1989      0 0.09131531  60                    34          10
#>   treat_period
#> 1           11
#> 2           11
#> 3           11
#> 4           11
```

### Saving and customising a plot

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
`ggplot` object, which can be saved with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
or modified like any other ggplot2 plot. The `title` and `ncols`
arguments change its appearance (`title = ""` leaves the title out), and
`theme` takes a ggplot2 theme that replaces the default look. The size
of the figure is that of the device it is drawn on; the `size` argument
tells [`plot()`](https://rdrr.io/r/graphics/plot.default.html) the
intended size, so that it can choose the number of date labels and lay
out the legend to fit.

``` r

figure <- plot(plot_data, plot_type = "integrated2", treated_regions = c(72, 57),
               title = "Merit aid and college attendance", size = c(7, 3.5))
figure
```

![An integrated parallel trends plot with a title of its
own](didintR-custom-1.png)

``` r

ggplot2::ggsave("trends.png", figure, width = 7, height = 3.5)
```
