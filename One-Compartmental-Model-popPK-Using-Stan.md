One-Compartmental Model popPK Using Stan in R
================

``` r
library(deSolve)
library(cmdstanr)
```

    ## Warning: package 'cmdstanr' was built under R version 4.5.3

    ## This is cmdstanr version 0.9.0

    ## - CmdStanR documentation and vignettes: mc-stan.org/cmdstanr

    ## - CmdStan path: /Users/hariniramanan/.cmdstan/cmdstan-2.39.0

    ## - CmdStan version: 2.39.0

``` r
library(posterior)
```

    ## Warning: package 'posterior' was built under R version 4.5.3

    ## This is posterior version 1.7.1

    ## 
    ## Attaching package: 'posterior'

    ## The following objects are masked from 'package:stats':
    ## 
    ##     mad, sd, var

    ## The following objects are masked from 'package:base':
    ## 
    ##     %in%, match

``` r
library(bayesplot)
```

    ## This is bayesplot version 1.15.0

    ## - Online documentation and vignettes at mc-stan.org/bayesplot

    ## - bayesplot theme set to bayesplot::theme_default()

    ##    * Does _not_ affect other ggplot2 plots

    ##    * See ?bayesplot_theme_set for details on theme setting

    ## 
    ## Attaching package: 'bayesplot'

    ## The following object is masked from 'package:posterior':
    ## 
    ##     rhat

``` r
library(ggplot2)
library(dplyr)
```

    ## 
    ## Attaching package: 'dplyr'

    ## The following objects are masked from 'package:stats':
    ## 
    ##     filter, lag

    ## The following objects are masked from 'package:base':
    ## 
    ##     intersect, setdiff, setequal, union

``` r
library(tidyr)
```


    This R code is the driver script. It tells R to load Stan, read your .stan model, give it data, run inference, and print estimated parameters. The model iteratively fits the given model,  c_obs ~ normal(dose / vol_d_true * exp(-k * t_obs), sigma), inputted from bolus.stan file, to find k, Vd, and sigma.


    ``` r
    library(cmdstanr)

    model <- cmdstan_model("bolus.stan")

    ## Warning in readLines(stan_file): incomplete final line found on 'bolus.stan'

``` r
#data creation containing guessed volume of distribution, 6 observed time points, 6 observed concentration values. 

bolus_data <- list(
  dose = 50,
  vol_d = 5.5,
  n_obs = 6,
  t_obs = c(0.1, 0.5, 1.0, 1.5, 2.0, 3.0),
  c_obs = c(8.4, 3.1, 1.9, 0.6, 0.2, 0.02)
)

#

fit <- model$sample(
  data = bolus_data,
  seed = 123,
  chains = 4,
  parallel_chains = 4,
  refresh = 500
)
```

    ## Running MCMC with 4 parallel chains...
    ## 
    ## Chain 1 Iteration:    1 / 2000 [  0%]  (Warmup) 
    ## Chain 1 Iteration:  500 / 2000 [ 25%]  (Warmup) 
    ## Chain 1 Iteration: 1000 / 2000 [ 50%]  (Warmup) 
    ## Chain 1 Iteration: 1001 / 2000 [ 50%]  (Sampling) 
    ## Chain 1 Iteration: 1500 / 2000 [ 75%]  (Sampling) 
    ## Chain 1 Iteration: 2000 / 2000 [100%]  (Sampling) 
    ## Chain 2 Iteration:    1 / 2000 [  0%]  (Warmup) 
    ## Chain 2 Iteration:  500 / 2000 [ 25%]  (Warmup) 
    ## Chain 2 Iteration: 1000 / 2000 [ 50%]  (Warmup) 
    ## Chain 2 Iteration: 1001 / 2000 [ 50%]  (Sampling) 
    ## Chain 2 Iteration: 1500 / 2000 [ 75%]  (Sampling) 
    ## Chain 2 Iteration: 2000 / 2000 [100%]  (Sampling) 
    ## Chain 3 Iteration:    1 / 2000 [  0%]  (Warmup) 
    ## Chain 3 Iteration:  500 / 2000 [ 25%]  (Warmup) 
    ## Chain 3 Iteration: 1000 / 2000 [ 50%]  (Warmup) 
    ## Chain 3 Iteration: 1001 / 2000 [ 50%]  (Sampling) 
    ## Chain 3 Iteration: 1500 / 2000 [ 75%]  (Sampling) 
    ## Chain 3 Iteration: 2000 / 2000 [100%]  (Sampling) 
    ## Chain 4 Iteration:    1 / 2000 [  0%]  (Warmup) 
    ## Chain 4 Iteration:  500 / 2000 [ 25%]  (Warmup) 
    ## Chain 4 Iteration: 1000 / 2000 [ 50%]  (Warmup) 
    ## Chain 4 Iteration: 1001 / 2000 [ 50%]  (Sampling) 
    ## Chain 4 Iteration: 1500 / 2000 [ 75%]  (Sampling) 
    ## Chain 4 Iteration: 2000 / 2000 [100%]  (Sampling) 
    ## Chain 1 finished in 0.0 seconds.
    ## Chain 2 finished in 0.0 seconds.
    ## Chain 3 finished in 0.0 seconds.
    ## Chain 4 finished in 0.0 seconds.
    ## 
    ## All 4 chains finished successfully.
    ## Mean chain execution time: 0.0 seconds.
    ## Total execution time: 0.2 seconds.

    ## Warning: 1 of 4000 (0.0%) transitions ended with a divergence.
    ## See https://mc-stan.org/misc/warnings for details.

``` r
fit$summary()
```

    ## # A tibble: 4 × 10
    ##   variable    mean median    sd   mad    q5   q95  rhat ess_bulk ess_tail
    ##   <chr>      <dbl>  <dbl> <dbl> <dbl> <dbl> <dbl> <dbl>    <dbl>    <dbl>
    ## 1 lp__       3.24   3.62  1.53  1.27  0.226 4.96   1.00    1070.    1169.
    ## 2 sigma      0.542  0.493 0.229 0.184 0.276 0.978  1.00    1232.    1687.
    ## 3 k          2.08   2.05  0.360 0.282 1.60  2.67   1.00    1443.    1520.
    ## 4 vol_d_true 5.03   4.99  0.429 0.367 4.40  5.77   1.00    1358.    1609.

Lets visualize the observed data by organizing relevent variables into
dataframes and make a scatterplot.

``` r
library(ggplot2)
df <- data.frame(
  time = bolus_data$t_obs,
  conc = bolus_data$c_obs
)
ggplot(df, aes(time, conc)) + 
  geom_point(size = 2) + 
  labs(x = "time", y = "concentration")
```

![](One-Compartmental-Model-popPK-Using-Stan_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->
its found that k=2.08, with standard deviation of mean 0.541. Stan
outputs many plausible answers.Each row is one possible set of
parameters. \$draws() pulls out posterior samples, or the distribution
of plausible values. Given this data, we can then plot it.

``` r
bolus_samples <- fit$draws(format = "draws_df")
bolus_samples
```

    ## # A draws_df: 1000 iterations, 4 chains, and 4 variables
    ##    lp__ sigma   k vol_d_true
    ## 1   4.0  0.53 1.8        5.4
    ## 2   2.6  0.42 1.6        5.5
    ## 3   1.1  0.36 2.7        4.3
    ## 4   3.6  0.58 2.4        4.6
    ## 5   4.6  0.40 1.8        5.3
    ## 6   4.6  0.48 2.2        4.8
    ## 7   4.3  0.39 1.8        5.3
    ## 8   4.2  0.44 1.8        5.4
    ## 9   4.5  0.53 2.2        4.8
    ## 10  3.3  0.57 2.6        4.6
    ## # ... with 3990 more draws
    ## # ... hidden reserved variables {'.chain', '.iteration', '.draw'}

This data only fits a very simple model of observed time vs
concentration, but its more realistic to work with predicted
concentrations at a range of times. I create a new .stan file containing
n_fit, t_fit and generated quantities function to generate c_fit from
estimated paramters, so c_fit is from a predicted concentration curve.

``` r
mcmc_hist(fit$draws("k"))
```

    ## `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

![](One-Compartmental-Model-popPK-Using-Stan_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

``` r
t_fit <- seq(0, 3, 0.05)
bolus2_data <- list(
  n_obs = 6,
  n_fit = length(t_fit),
  dose = 50,
  vol_d = 5.5,
  t_obs = c(0.1, 0.5, 1.0, 1.5, 2.0, 3.0),
  c_obs = c(8.4, 3.1, 1.9, 0.6, 0.2, 0.02),
  t_fit = t_fit
)
```

``` r
bolus2 <- cmdstan_model("bolus2.stan")
```

    ## Warning in readLines(stan_file): incomplete final line found on 'bolus2.stan'

``` r
bolus2_fitted <- bolus2$sample(
  data = bolus2_data, 
  seed = 123, 
  chains = 4,
  refresh = 1000
)
```

    ## Running MCMC with 4 sequential chains...
    ## 
    ## Chain 1 Iteration:    1 / 2000 [  0%]  (Warmup) 
    ## Chain 1 Iteration: 1000 / 2000 [ 50%]  (Warmup) 
    ## Chain 1 Iteration: 1001 / 2000 [ 50%]  (Sampling) 
    ## Chain 1 Iteration: 2000 / 2000 [100%]  (Sampling) 
    ## Chain 1 finished in 0.0 seconds.
    ## Chain 2 Iteration:    1 / 2000 [  0%]  (Warmup) 
    ## Chain 2 Iteration: 1000 / 2000 [ 50%]  (Warmup) 
    ## Chain 2 Iteration: 1001 / 2000 [ 50%]  (Sampling) 
    ## Chain 2 Iteration: 2000 / 2000 [100%]  (Sampling) 
    ## Chain 2 finished in 0.0 seconds.
    ## Chain 3 Iteration:    1 / 2000 [  0%]  (Warmup) 
    ## Chain 3 Iteration: 1000 / 2000 [ 50%]  (Warmup) 
    ## Chain 3 Iteration: 1001 / 2000 [ 50%]  (Sampling) 
    ## Chain 3 Iteration: 2000 / 2000 [100%]  (Sampling) 
    ## Chain 3 finished in 0.1 seconds.
    ## Chain 4 Iteration:    1 / 2000 [  0%]  (Warmup) 
    ## Chain 4 Iteration: 1000 / 2000 [ 50%]  (Warmup) 
    ## Chain 4 Iteration: 1001 / 2000 [ 50%]  (Sampling) 
    ## Chain 4 Iteration: 2000 / 2000 [100%]  (Sampling) 
    ## Chain 4 finished in 0.0 seconds.
    ## 
    ## All 4 chains finished successfully.
    ## Mean chain execution time: 0.0 seconds.
    ## Total execution time: 0.5 seconds.

    ## Warning: 1 of 4000 (0.0%) transitions ended with a divergence.
    ## See https://mc-stan.org/misc/warnings for details.

Now the process looks like: 1. Calling for Stan which produces posterior
samples for V, K, sigma, 2. The generated quantities have no unknowns.
Since Stan already knows k an Vd from one posterior draw, it computes
predicted concentration at every time in t_fit.

So if k=2.7, plug it into ODE equation, predict concentration curve,

``` r
bolus2_generated <- bolus2$generate_quantities(
  fitted_params = bolus2_fitted,
  data = bolus2_data,
  seed = 666
)
```

    ## Running standalone generated quantities after 4 MCMC chains, 1 chain at a time ...
    ## 
    ## Chain 1  Elapsed Time: 0.013 seconds (Generated Quantities) 
    ## Chain 1 finished in 0.0 seconds.
    ## Chain 2  Elapsed Time: 0.015 seconds (Generated Quantities) 
    ## Chain 2 finished in 0.0 seconds.
    ## Chain 3  Elapsed Time: 0.014 seconds (Generated Quantities) 
    ## Chain 3 finished in 0.0 seconds.
    ## Chain 4  Elapsed Time: 0.016 seconds (Generated Quantities) 
    ## Chain 4 finished in 0.0 seconds.
    ## 
    ## All 4 chains finished successfully.
    ## Mean chain execution time: 0.0 seconds.
    ## Total execution time: 0.5 seconds.

``` r
bolus2_summary <- bolus2_generated$summary()
bolus2_summary
```

    ## # A tibble: 61 × 7
    ##    variable   mean median    sd   mad    q5   q95
    ##    <chr>     <dbl>  <dbl> <dbl> <dbl> <dbl> <dbl>
    ##  1 c_fit[1]  10.0   10.0  0.842 0.737  8.66 11.4 
    ##  2 c_fit[2]   9.02   9.04 0.664 0.588  7.90 10.1 
    ##  3 c_fit[3]   8.13   8.15 0.543 0.475  7.19  8.98
    ##  4 c_fit[4]   7.32   7.36 0.472 0.404  6.51  8.05
    ##  5 c_fit[5]   6.60   6.63 0.439 0.365  5.82  7.24
    ##  6 c_fit[6]   5.95   5.99 0.431 0.353  5.19  6.56
    ##  7 c_fit[7]   5.37   5.41 0.435 0.348  4.60  5.97
    ##  8 c_fit[8]   4.84   4.88 0.443 0.352  4.07  5.46
    ##  9 c_fit[9]   4.37   4.41 0.451 0.356  3.58  5.01
    ## 10 c_fit[10]  3.94   3.98 0.456 0.363  3.16  4.61
    ## # ℹ 51 more rows

``` r
bolus2_summary$time <- bolus2_data$t_fit
bolus2_summary
```

    ## # A tibble: 61 × 8
    ##    variable   mean median    sd   mad    q5   q95  time
    ##    <chr>     <dbl>  <dbl> <dbl> <dbl> <dbl> <dbl> <dbl>
    ##  1 c_fit[1]  10.0   10.0  0.842 0.737  8.66 11.4   0   
    ##  2 c_fit[2]   9.02   9.04 0.664 0.588  7.90 10.1   0.05
    ##  3 c_fit[3]   8.13   8.15 0.543 0.475  7.19  8.98  0.1 
    ##  4 c_fit[4]   7.32   7.36 0.472 0.404  6.51  8.05  0.15
    ##  5 c_fit[5]   6.60   6.63 0.439 0.365  5.82  7.24  0.2 
    ##  6 c_fit[6]   5.95   5.99 0.431 0.353  5.19  6.56  0.25
    ##  7 c_fit[7]   5.37   5.41 0.435 0.348  4.60  5.97  0.3 
    ##  8 c_fit[8]   4.84   4.88 0.443 0.352  4.07  5.46  0.35
    ##  9 c_fit[9]   4.37   4.41 0.451 0.356  3.58  5.01  0.4 
    ## 10 c_fit[10]  3.94   3.98 0.456 0.363  3.16  4.61  0.45
    ## # ℹ 51 more rows

Now we can plot this:

``` r
df <- data.frame(
  t_obs = bolus2_data$t_obs, 
  c_obs = bolus2_data$c_obs
)
ggplot(bolus2_summary) + 
  geom_ribbon(aes(time, ymin = q5, ymax = q95), fill = "grey70") +
  geom_line(aes(time, mean)) + 
  geom_point(aes(t_obs, c_obs), data = df, size = 2) + 
  labs(x = "time", y = "concentration")
```

![](One-Compartmental-Model-popPK-Using-Stan_files/figure-gfm/unnamed-chunk-11-1.png)<!-- -->
The solid line gives our best point estimate of the true
concentration-time curve, and the shaded region shows a 90% credible
interval that expresses our uncertainty about what part of the space the
true curve might actually occupy.

This is done by assuming the body can clear a constant amount of drug in
a given time, and this does make sense if we consider the kidneys
working at a fixed rate.

``` r
library(ggplot2)

# differential equation for MM kinetics: it returns a list because
# that's what ode() expects to receive when it calls this function
mmk <- function(t, y, parms) {
  dydt <- - y * parms["vm"] / (parms["km"] + y) 
  return(list(dydt))
}

# parameters
dose <- 120 # (in milligrams)
circulation_vol <- 5.5  # (in litres)
max_elimination <- 8 
halving_point <- 4
times <- seq(0, 8, .05) # (in hours)

# use the desolve package
out <- ode(
  y = c("conc" = dose/circulation_vol),
  times = times,
  func = mmk,
  parms = c(
    "vm" = max_elimination, 
    "km" = halving_point
  )
)

# convert matrix to tibble and plot
out <- as.data.frame(out)
ggplot(out, aes(time, conc)) + 
  geom_line() + 
  labs(x = "time", y = "concentration")
```

![](One-Compartmental-Model-popPK-Using-Stan_files/figure-gfm/unnamed-chunk-12-1.png)<!-- -->

``` r
times <- seq(.05, 8, .05)
mmk_data <- list(
  c0 = 21.8, 
  t0 = 0, 
  ts = times, 
  vm = 8,
  km = 4,
  nt = length(times)
)
```

For saturable elimination constants, we can use Michaelis-Menten
kinetics, which has the equation:

dC/dt = -(Vmax × C)/(Km + C)

Here, Vmax denotes maximum velocity of elimination, and the drug
concentration cannot decrease faster than this rate.

Km is Michaelis constant, where when the drug concentration equalts
elimination rate, dC(t)/dt is equal to Vmax/2

The concentration decreases linearly over time when the drug
concentration is very high, because C(t)/dt will be roughly constant and
close to Vmax.

At low concentrations the concentration decreases exponentially over
time, as (Vmax )/Km+C will behave as a constant, and dC(t)/dt will be
proportional to concentration C(t)

Passing this into Stan will look like:

Writing a user-defined function called mmk() that takes arguments for
the time, current state of the system (in our case concentration), and
any other parameters (the maximum elimination rate and the Michaelis
constant), and returns the derivatives.

Call the ODE solver function, in this case ode_rk45(), passing it the
user-defined function and other required quantities.

``` r
library(cmdstanr)

mmk <- cmdstan_model("mmk.stan")
```

    ## Warning in readLines(stan_file): incomplete final line found on 'mmk.stan'

``` r
mmk_fitted <- mmk$sample(
  data = mmk_data,
  fixed_param = TRUE, 
  chains = 1, 
  iter_sampling = 1
)
```

    ## Running MCMC with 1 chain...
    ## 
    ## Chain 1 Iteration: 1 / 1 [100%]  (Sampling) 
    ## Chain 1 finished in 0.0 seconds.

``` r
mmk_draws <- mmk_fitted$draws(format = "draws_df")
mmk_draws <- mmk_draws |>
  tidyr::pivot_longer(
    cols = tidyr::starts_with("conc"), 
    names_to = "variable", 
    values_to = "conc"
  ) |>
  dplyr::mutate(time = mmk_data$ts)
```

    ## Warning: Dropping 'draws_df' class as required metadata was removed.

``` r
mmk_draws
```

    ## # A tibble: 160 × 6
    ##    .chain .iteration .draw variable    conc  time
    ##     <int>      <int> <int> <chr>      <dbl> <dbl>
    ##  1      1          1     1 conc[1,1]   21.5  0.05
    ##  2      1          1     1 conc[2,1]   21.1  0.1 
    ##  3      1          1     1 conc[3,1]   20.8  0.15
    ##  4      1          1     1 conc[4,1]   20.5  0.2 
    ##  5      1          1     1 conc[5,1]   20.1  0.25
    ##  6      1          1     1 conc[6,1]   19.8  0.3 
    ##  7      1          1     1 conc[7,1]   19.5  0.35
    ##  8      1          1     1 conc[8,1]   19.1  0.4 
    ##  9      1          1     1 conc[9,1]   18.8  0.45
    ## 10      1          1     1 conc[10,1]  18.5  0.5 
    ## # ℹ 150 more rows

``` r
ggplot(mmk_draws, aes(time, conc)) + 
  geom_line() +
  labs(x = "time", y = "concentration")
```

![](One-Compartmental-Model-popPK-Using-Stan_files/figure-gfm/unnamed-chunk-18-1.png)<!-- -->

``` r
t_obs <- 1:8
c_obs <- c(14.8, 11.0, 4.5, 1.6, 0.2, 0.01, 0, 0)
t_fit <- seq(.05, 8, .05)
mmk_bolus_data <- list(
  dose = 120,
  vol_d = 5.5,
  t0 = 0, 
  c_obs = c_obs,
  t_obs = t_obs,
  t_fit = t_fit,
  n_obs = length(t_obs),
  n_fit = length(t_fit)
)
```

``` r
df <- data.frame(
  time = mmk_bolus_data$t_obs,
  conc = mmk_bolus_data$c_obs
)
ggplot(df, aes(time, conc)) + 
  geom_point(size = 2) + 
  lims(x = c(0, 8), y = c(0, 25)) +
  labs(x = "time", y = "concentration")
```

![](One-Compartmental-Model-popPK-Using-Stan_files/figure-gfm/unnamed-chunk-20-1.png)<!-- -->

``` r
library(cmdstanr)

mmk_bolus <- cmdstan_model("mmk_bolus.stan")
```

    ## Warning in readLines(stan_file): incomplete final line found on
    ## 'mmk_bolus.stan'

``` r
mmk_bolus_fitted <- mmk_bolus$sample(
  data = mmk_bolus_data, 
  seed = 100, 
  chains = 4,
  parallel_chains = 2,  
  refresh = 1000
)
```

    ## Running MCMC with 4 chains, at most 2 in parallel...
    ## 
    ## Chain 1 Iteration:    1 / 2000 [  0%]  (Warmup) 
    ## Chain 2 Iteration:    1 / 2000 [  0%]  (Warmup) 
    ## Chain 2 Iteration: 1000 / 2000 [ 50%]  (Warmup) 
    ## Chain 2 Iteration: 1001 / 2000 [ 50%]  (Sampling) 
    ## Chain 1 Iteration: 1000 / 2000 [ 50%]  (Warmup) 
    ## Chain 1 Iteration: 1001 / 2000 [ 50%]  (Sampling) 
    ## Chain 1 Iteration: 2000 / 2000 [100%]  (Sampling) 
    ## Chain 2 Iteration: 2000 / 2000 [100%]  (Sampling) 
    ## Chain 1 finished in 2.2 seconds.
    ## Chain 2 finished in 2.2 seconds.
    ## Chain 3 Iteration:    1 / 2000 [  0%]  (Warmup) 
    ## Chain 4 Iteration:    1 / 2000 [  0%]  (Warmup) 
    ## Chain 3 Iteration: 1000 / 2000 [ 50%]  (Warmup) 
    ## Chain 3 Iteration: 1001 / 2000 [ 50%]  (Sampling) 
    ## Chain 4 Iteration: 1000 / 2000 [ 50%]  (Warmup) 
    ## Chain 4 Iteration: 1001 / 2000 [ 50%]  (Sampling) 
    ## Chain 3 Iteration: 2000 / 2000 [100%]  (Sampling) 
    ## Chain 3 finished in 2.2 seconds.
    ## Chain 4 Iteration: 2000 / 2000 [100%]  (Sampling) 
    ## Chain 4 finished in 2.4 seconds.
    ## 
    ## All 4 chains finished successfully.
    ## Mean chain execution time: 2.3 seconds.
    ## Total execution time: 4.8 seconds.

``` r
mmk_bolus_fitted$summary()
```

    ## # A tibble: 168 × 10
    ##    variable     mean median    sd   mad     q5   q95  rhat ess_bulk ess_tail
    ##    <chr>       <dbl>  <dbl> <dbl> <dbl>  <dbl> <dbl> <dbl>    <dbl>    <dbl>
    ##  1 lp__        3.86   4.20  1.67  1.53   0.700  5.89  1.00    1133.    1566.
    ##  2 sigma       0.704  0.658 0.240 0.208  0.403  1.16  1.01    1291.    1716.
    ##  3 v0          6.07   5.90  0.988 0.866  4.80   7.94  1.00    1198.    1257.
    ##  4 km          3.71   2.76  3.32  2.18   0.511 10.6   1.00    1264.    1515.
    ##  5 vol_d_true  5.67   5.68  0.339 0.328  5.09   6.22  1.00    1362.    1510.
    ##  6 c0[1]      21.2   21.1   1.29  1.21  19.3   23.6   1.00    1362.    1510.
    ##  7 vm          7.22   6.69  2.10  1.49   5.00  11.4   1.00    1182.    1448.
    ##  8 c_fit[1,1] 20.9   20.8   1.25  1.17  19.1   23.2   1.00    1375.    1469.
    ##  9 c_fit[2,1] 20.6   20.5   1.20  1.13  18.8   22.8   1.00    1389.    1487.
    ## 10 c_fit[3,1] 20.3   20.2   1.16  1.09  18.6   22.4   1.00    1405.    1459.
    ## # ℹ 158 more rows

``` r
mmk_bolus_draws <- mmk_bolus_fitted$draws(format = "draws_df")
ggplot(mmk_bolus_draws, aes(km, vm)) + 
  geom_point(alpha = .5) + 
  labs(
    x = "Michaelis constant, km", 
    y = "Maximum elimination rate, vm"
  )
```

![](One-Compartmental-Model-popPK-Using-Stan_files/figure-gfm/unnamed-chunk-24-1.png)<!-- -->
