R package `brms`:

_Author_: Paul Bürkner
_Publication_: [Journal of Statistical Software 2017, 80(1):1-28](https://www.jstatsoft.org/article/view/v080i01)

[More information about brms](https://github.com/paul-buerkner/brms)

# Example scripts for analyses on different organisational levels


[before getting started](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/brms-examples#before-getting-started)

[organisational level 1: genomic](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/brms-examples#organisational-level-1)

[organisational level 2: quantitative genetic](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/brms-examples#organisational-level-2)

[organisational level 3: individual](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/brms-examples#organisational-level-3)

[organisational level 4: phylogenetic](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/brms-examples#organisational-level-4)


## before getting started

In this wiki, we provide and explain example scripts implementing multivariate mixed models in a number of R packages. These models are basics multivariate mixed models where random effects are assumed to stem from unstructured (i.e. full) multi-variate distributions. The models thus infer the full variance-covariance matrices for each random effect. Analyses are divided into four sections each focusing on an "organisational level" referring to the level of biological interest. If you wish to skip the "explained" version of the script, you can use the link to the full (annotated) script. Before running the scripts, you should:

1) download and save the RData file to your working directory naming it "MMM_wiki_data.Rdata"

[download MMM_wiki_data.Rdata](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/blob/master/data/MMM_wiki_data.RData)

2) Install the package "breedR"
`install.packages(brms)`

3) Include at the start of your script the following lines of code
```
require(brms)
load("MMM_wiki_data.RData")
```

## organisational level 1
### Genomic data analysis

`brms` does not allow analysis of genomic data

## organisational level 2
### Quantitative genetic analysis (animal model)

`brms` does not include built-in construction of the pedigree. We here use the package `MCMCglmm` for this purpose, but - as usual in R - different approaches can be used

```
library(MCMCglmm)

##Prepare the relationship matrix
inv.A <- MCMCglmm::inverseA(gryphonped)
A <- solve(inv.A$Ainv)
rownames(A) <- rownames(inv.A$Ainv)
```
The object `A` is a matrix denoting the relatedness between all individuals in the pedigree. Unlike several other implementations, `brms` does **not** use the inverse of relatedness matrices.

We can run two univariate animal models using the function `brm()`. The first model (`m1`) only includes the birth year of the gryphons as a random effect. The second model also includes the "animal" effect which is a random effect linked to the `A` matrix modeling the additive genetic effect calculated by the phenotypic resemblance across relatives (as derived from the pedigree). Note the use of `ANIMAL` as a random effect signalling that the levels occurring in the random effect `ANIMAL` are found in the `A` matrix of genetic relationships between individuals.

```
#set to factors
gryphondata$ANIMAL<-as.factor(gryphondata$ANIMAL)
gryphondata$MOTHER<-as.factor(gryphondata$MOTHER)
gryphondata$BYEAR<-as.factor(gryphondata$BYEAR)
gryphondata$SEX<-as.factor(gryphondata$SEX)

#run model

m1 <- brm(BWT ~ (1|BYEAR), data = gryphondata, 
                 family = "gaussian", cov_ranef = list(ANIMAL = A))
summary(m1)

m2 <- brm(BWT ~ (1|BYEAR)+ (1|ANIMAL), data = gryphondata, 
                 family = "gaussian", cov_ranef = list(ANIMAL = A))
summary(m2)
```

Note that fitting multiple random effects when one of these is a large relationship matrix will increase the running time of the model from several minutes to hours. For example, the second model took 45 minutes to run. As written by the author of the package "In the above examples, we have only used a single group-level effect (i.e., a varying intercept) for the phylogenetic grouping factors. In brms, it is also possible to estimate multiple group-level effects (e.g., a varying intercept and a varying slope) for these grouping factors. However, it requires repeatedly computing Kronecker products and Cholesky factors of covariance matrices while fitting the model. This will be very slow especially when the grouping factors have many levels and matrices are thus large. I hope to increase efficiency for such models in the future."

In the above, we do not specify a prior, but let brms automatically construct priors as well as burn-in, thinning interval and length of the iterations to run. In general, specifying these yourself (especially for publication-quality runs) is a good idea). 

The output of the second model looks like this:

```
Family: gaussian(identity) 
Formula: BWT ~ (1 | BYEAR) + (1 | ANIMAL) 
Data: gryphondata (Number of observations: 854) 
Samples: 4 chains, each with iter = 2000; warmup = 1000; thin = 1; 
total post-warmup samples = 4000
ICs: LOO = NA; WAIC = NA; R2 = NA

Group-Level Effects: 
  ~ANIMAL (Number of levels: 854) 
Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
sd(Intercept)     1.69      0.15     1.40     1.99        258 1.02

~BYEAR (Number of levels: 34) 
Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
sd(Intercept)     1.16      0.18     0.85     1.55       1710 1.00

Population-Level Effects: 
  Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
Intercept     7.67      0.25     7.20     8.17       1393 1.00

Family Specific Parameters: 
  Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
sigma     1.72      0.12     1.49     1.95        265 1.02

Samples were drawn using sampling(NUTS). For each parameter, Eff.Sample 
is a crude measure of effective sample size, and Rhat is the potential 
scale reduction factor on split chains (at convergence, Rhat = 1).
```
Which shows standard deviations instead of variances and their 95% credible intervals. Here,"Group-level Effects" refers to random effects, "Family specific Parameters" refer to residuals, and "Population-level Effects" to fixed  effects.
`brms` allows to plot the posteriors of the model using `plot()` producing both the trace of and a smoothed density plot. We here the variance components (`sd` for `ANIMAL` and `YEAR` and `sigma` for the residuals) of the object `m2 `produced by `brms`
```
plot(m2, pars =c("^sd_","sigma"))
``` 
![Trace and density plot of posteriors of brms model m2](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/blob/master/figures/m2_output_brms.png)

The posteriors can be extracted using the function `posterior_samples()` and the variances of each component as well as the phenotypic variance which results from their sum can be calculated as follows.

```
var.animal<-posterior_samples(m2, "^sd_")[1]^2
var.year<-posterior_samples(m2, "^sd_")[2]^2
var.res<-(posterior_samples(m2, "sigma"))^2

var.phen<-var.animal+var.year+var.res
```
Then, using MCMCglmm built-in functions, the mode and 95% credible intervals of the different variance components can be obtained (here for the additive genetic variance):
```
as.numeric(posterior.mode(as.mcmc((var.animal))))
HPDinterval(as.mcmc((var.animal)),0.95)
```
The proportions of each variance component to the phenotypic variance and their 95% credible interval can also be estimated:
```
h2<-var.animal/var.phen
year2<-var.year/var.phen
res2<-var.res/var.phen

as.numeric(posterior.mode(as.mcmc((h2))))
[1] 0.3828497
> HPDinterval(as.mcmc((h2)),0.95)
          lower     upper
sigma 0.2749722 0.5308006

> as.numeric(posterior.mode(as.mcmc((year2))))
[1] 0.1758584
> HPDinterval(as.mcmc((year2)),0.95)
          lower     upper
sigma 0.1013787 0.2797941

> as.numeric(posterior.mode(as.mcmc((res2))))
[1] 0.4002379
> HPDinterval(as.mcmc((res2)),0.95)
          lower     upper
sigma 0.2825593 0.5260927
```
Thus, the heritability is estimated at approximately 38%, lying with 95% probability between 0.275 and 0.530, and proportions with 95% CRI are also given for the other components.


### multivariate mixed model
We now want to implement a multivariate model for the traits `BWT`and `TARSUS` and we want to infer covariance matrices for the additive genetic (`ANIMAL`) and birth year (`BYEAR`) levels. This should in theory be done as follows:
```
m.gen.biv <- brm(cbind(BWT,TARSUS) ~ (1|2|BYEAR)+ (1|3|ANIMAL), data = gryphondata, 
                 family = "gaussian", cov_ranef = list(ANIMAL = A))
```
Where the indexes 2 and 3 in `(1|2|BYEAR)` and `(1|3|ANIMAL)` allow estimating the correlations between `TARSUS `and `BYEAR` on both levels. If not added, only the correlation on the residual level will be estimated. Any other numbers can be used but they have to differ between the two random effects. At the moment, running this model would take an unreasonable amount of time because of the large relationship matrix, the additional random effect and the estimation of the correlation on the two levels. As written above, future developments of `brms `will hopefully allow running such models.

## organisational level 3
### Replicated measures taken on the level of the subject, typically individual

For this example, we use the simulated data illustrated at the [home page](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/home) of this wiki. Here, the between-subject covariance was positive, but a low (slighty negative) residual covariance meant that at the phenotypic level there was no appreciable covariance. `brms` can analyse this data in a multivariate mixed model. The data from one realisation is stored in the data.frame `df.z` in the `.RData` file (see [before getting started](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/sommer#before-getting-started)).
```
m.biv <- brm(cbind(z1,z2) ~ 1 + (1|2|ID), data = df.z, family = "gaussian")
summary(m.biv)
```
Where the index 2 in `(1|2|ID)` allow estimating the correlation between `z1`and `z2` on the individual level. If not added, only the correlation on the residual level will be estimated.`summary` produces the output

```
Group-Level Effects: 
~ID (Number of levels: 200) 
                               Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
sd(z1_Intercept)                   1.57      0.21     1.13     1.96        676 1.00
sd(z2_Intercept)                   1.73      0.18     1.36     2.09        946 1.01
cor(z1_Intercept,z2_Intercept)     0.51      0.16     0.20     0.82        408 1.01

Population-Level Effects: 
             Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
z1_Intercept     0.05      0.17    -0.28     0.39       2103 1.00
z2_Intercept     0.07      0.17    -0.25     0.39       2190 1.00

Family Specific Parameters: 
              Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
sigma(z1)         2.41      0.13     2.18     2.67        828 1.01
sigma(z2)         2.25      0.11     2.03     2.49       1358 1.00
rescor(z1,z2)    -0.09      0.07    -0.23     0.06       1078 1.00

```

Which shows standard deviations and correlations instead of variances and covariances and their 95% credible intervals. Here,"Group-level Effects" refers to random effects, "Family specific Parameters" refer to residuals, and "Population-level Effects" to fixed  effects.

## organisational level 4
### Phylogenetic analyses

We consider an example based on data from supplement of [Adams (2008)](http://onlinelibrary.wiley.com/doi/10.1111/j.1558-5646.2007.00314.x/full).
In the .RData file these supplementary files are stored in objects `Adams.data` and `phylo.nexus.adams` where the latter object is phylogenetic tree in `ape` format. sommer does not include functions to converts and fit a phylogeney, but the package is flexible in allowing user-defined relationship matrices to be included in models. We thus need to construct the relationship matrix for the phylogeny considered.

[Hadfield & Nakagawa (2010)](http://onlinelibrary.wiley.com/doi/10.1111/j.1420-9101.2009.01915.x/abstract) note that in a phylogenetic context the equivalent matrix to the A matrix in animal models is equal in dimension to the number of species at the tips of the phylogeny. The elements Aij in the A matrix are equal to the length of the path from the most recent common ancestor of species i and j to the root of the phylogeny. Generally, the length of the path from the tips to the root of the phylogeny is scaled to unity so that the matrix is the correlation matrix with all the diagonal elements being 1. Hadfield & Nakagawa focus on methodology to construct the inverse of the phylogenetic relationship matrix.

`brms` uses the relationship matrix (A matrix) directly, and not its inverse. We thus need to construct the A matrix for the phylogeny. 

```
library(MCMCglmm)
##Prepare the relationship matrix
inv.phylo <- MCMCglmm::inverseA(phylo.nexus.adams, nodes = "TIPS", scale = TRUE)
A <- solve(inv.phylo$Ainv)
rownames(A) <- rownames(inv.phylo$Ainv)
```
We here show the script for how to fit in `brms` the basic phylogenetic model specified by [Lynch (1991)](http://onlinelibrary.wiley.com/doi/10.1111/j.1558-5646.1991.tb04375.x/full) and [Pagel (1999)](https://www.nature.com/nature/journal/v401/n6756/full/401877a0.html).  
This is model 7 (`m7`) in the overview given in the Appendix of [Hadfield & Nakagawa (2010)](http://onlinelibrary.wiley.com/doi/10.1111/j.1420-9101.2009.01915.x/abstract), where a number of other models are listed where both phylogeny and meta-analysis are combined. `brms `can also be used for other types of phylogenetic models including meta-analytic models (see [the brms vignette](https://cran.r-project.org/web/packages/brms/vignettes/brms_phylogenetics.html#a-phylogenetic-meta-analysis)), but we here only illustrate the scripting of `m7`.

```
m7 <- brm(Z ~ (1|tips), data = Adams.data, 
                    family = "gaussian", cov_ranef = list(tips = A))

summary(m7)
```
which produces

```
Group-Level Effects: 
~tips (Number of levels: 40) 
              Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
sd(Intercept)     0.57      0.27     0.08     1.15        574 1.01

Population-Level Effects: 
          Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
Intercept     0.43      0.26    -0.06     0.97       1614 1.00

Family Specific Parameters: 
      Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
sigma     0.67      0.12     0.46     0.92        742 1.00

```
Which shows standard deviations instead of variances and their 95% credible intervals. Here,"Group-level Effects" refers to random effects, "Family specific Parameters" refer to residuals, and "Population-level Effects" to fixed effects. In this model, the variance across species (`tips`) is 0.57^2=0.324 and the residual variance (i.e. within-species variance) is 0.67^2=0.448 with a trait mean Z score (`Intercept`) of 0.43 (cf. Hadfield & Nakagawa 2010, appendix S1, p.4).



## multivariate mixed model with phylogeny

To extend the above univariate model, a random second variable was created and called `Z2`. Thus, this example is merely to illustrate the script:
 
A bivariate phylogenetic model in `brms` is specified as follows

``` 
m7.biv <- brm(cbind(Z,Z2) ~ (1|2|tips), data = Adams.data, 
                 family = "gaussian", cov_ranef = list(tips = A))
summary(m7.biv)
```
Where the index 2 in `(1|2|tips)` allow estimating the correlation between `Z`and `Z2` on the species level. If not added, only the correlation on the residual level will be estimated. The last line produces the summary containing the inferred variance components:

```
 Group-Level Effects: 
~tips (Number of levels: 40) 
                              Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
sd(Z_Intercept)                   0.59      0.28     0.07     1.17        692 1.01
sd(Z2_Intercept)                  0.87      0.66     0.04     2.38        988 1.00
cor(Z_Intercept,Z2_Intercept)    -0.10      0.54    -0.95     0.93       1834 1.00

Population-Level Effects: 
             Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
Z_Intercept      0.42      0.27    -0.11     0.99       1784 1.00
Z2_Intercept    -0.10      0.51    -1.13     0.90       2563 1.00

Family Specific Parameters: 
             Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
sigma(Z)         0.68      0.12     0.47     0.94        998 1.01
sigma(Z2)        1.97      0.28     1.48     2.57       4000 1.00
rescor(Z,Z2)    -0.08      0.20    -0.44     0.33       2000 1.00
```
Which shows standard deviations and correlations instead of variances and covariances and their 95% credible intervals. Thus, in this (simulated) example, there is little evidence of different correlations on the various hierarchical levels considered. 

