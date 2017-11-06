R package `brms`:

_Author_: Paul Bürkner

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

We can run two univariate animal models using the function `brm()`. This is the convenience function in `brms` for  running multivariate mixed models using a function-style scripting. The function `brm()` is used for lower-level specification of the multivariate mixed model equations.  
The first model (`m1`) only includes the birth year of the gryphons as a random effect. The second model also includes the "animal" effect which is a random effect linked to the `A` matrix modeling the additive genetic effect calculated by the phenotypic resemblance across relatives (as derived from the pedigree). Note the use of `ANIMAL` as a random effect signalling that the levels occurring in the random effect `ANIMAL` are found in the `A` matrix of genetic relationships between individuals.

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

Note that fitting multiple random effects when one of these is a large relationship matrix will increase the running time of the model from several minutes to hours. For example, the second model tool 45 minutes to run. As written by the author of the package "In the above examples, we have only used a single group-level effect (i.e., a varying intercept) for the phylogenetic grouping factors. In brms, it is also possible to estimate multiple group-level effects (e.g., a varying intercept and a varying slope) for these grouping factors. However, it requires repeatedly computing Kronecker products and Cholesky factors of covariance matrices while fitting the model. This will be very slow especially when the grouping factors have many levels and matrices are thus large. I hope to increase efficiency for such models in the future."

`summary(m1)`provides the output:

```
 Family: gaussian(identity) 
Formula: BWT ~ (1 | BYEAR) 
   Data: gryphondata (Number of observations: 854) 
Samples: 4 chains, each with iter = 2000; warmup = 1000; thin = 1; 
         total post-warmup samples = 4000
    ICs: LOO = NA; WAIC = NA; R2 = NA
 
Group-Level Effects: 
~BYEAR (Number of levels: 34) 
              Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
sd(Intercept)     1.19      0.18     0.88     1.59       1174 1.00

Population-Level Effects: 
          Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
Intercept     7.41      0.22     6.97     7.85       1249 1.00

Family Specific Parameters: 
      Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
sigma     2.42      0.06     2.30     2.54       4000 1.00

Samples were drawn using sampling(NUTS). For each parameter, Eff.Sample 
is a crude measure of effective sample size, and Rhat is the potential 
scale reduction factor on split chains (at convergence, Rhat = 1).
```
Which shows standard deviations instead of variances and their 95% credible intervals. Here,"Group-level Effects" refers to random effects, "Family specific Parameters" or sigma refer to residuals, and "Population-level Effects" to fixed  effects.