# going from UnStructured (US) to Structured matrices

Our examples concern inferences of so-called unstructured (or unconstrained) covariance matrices for the random effects in the multivariate mixed models. These US matrices are a good starting and often end point for many analyses. Introducing structure in the covariance matrix is, however, not uncommon in multivariate mixed models. Packages differ in their capacity to accomodate such structures. In this wiki, we provide a very basic overview of implementation of structured covariance matrices in the different packages. We throughout illustrate structured covariance matrices based on organisational level 2 (quantitative genetic models) and working through this section for the focal package of interest should be used as a basis for running the script presented below.

## content
[structured covariance matrices in `breedR`](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/Structured-covariance-matrices#structured-covariance-matrices-in-breedR)  
[structured covariance matrices in `sommer`](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/Structured-covariance-matrices#structured-covariance-matrices-in-sommer)

[structured covariance matrices in `sommer`](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/Structured-covariance-matrices#structured-covariance-matrices-in-brms)

# structured covariance matrices in breedR

In breedR, any covariance term (in this example, the genetic covariance between `TARSUS` and `BWT`) can be set to zero using initial values:

```
#Set some initial values of the covariance matrix to zero . 

initial_covs <- list(
  genetic = matrix(c(3, 0, 0, 7), nrow = 2),
  residual = matrix(c(3, 3, 3, 17), nrow = 2),
  BYEAR = matrix(c(2, 1, 1, 2), nrow = 2))

#Run the model

m.biv.gen.diag <-
  remlf90(
    fixed = cbind(BWT,TARSUS) ~ 1,
    random= ~BYEAR,
    genetic = list(
      model = 'add_animal',
      pedigree = pedigree,
      id = "code",
      var.ini = initial_covs$genetic),
    data = data,
    var.ini = list(residual = initial_covs$residual, BYEAR= initial_covs$BYEAR)
  )
```
 `summary(m.biv.gen.diag)` produces:
```
Variance components:
                                         Estimated variances   S.E.
BYEAR.BWT                                             1.2525 0.3659
BYEAR.BWT_BYEAR.TARSUS                                0.1558 0.4465
BYEAR.TARSUS                                          3.0652 1.0739
genetic.direct.BWT                                    2.1659 0.4104
genetic.direct.BWT_genetic.direct.TARSUS              0.0000 0.0000
genetic.direct.TARSUS                                 7.6529 2.1143
Residual.BWT                                          3.5048 0.3778
Residual.BWT_Residual.TARSUS                          4.9541 0.4735
Residual.TARSUS                                      18.4670 2.1101
```
Where the covariance between `TARSUS` and `BWT` on the genetic level is set to 0 and therefore not estimated.
This model can then be compared using a likelihood ratio test (LRT) with one degree of freedom with `m.biv.gen `, a model in which the [covariance matrix is unstructured](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/breedR-examples#organisational-level-2)
```
(1-pchisq(m-biv.gen. diag$fit$`-2logL`-m.biv.gen$fit$`-2logL`, 1))
```

# structured covariance matrices in brms
In brms, the covariance term  between two responses on any level (except the residual level) can be set to zero by fitting a "diagonal" matrix. In this example, the individual covariance between `z1` and `z2` is not estimated because we fitted ``(1|ID)`` instead of ``(1|2|ID)``

````

m.biv <- brm(cbind(z1,z2) ~ 1 + (1|ID), data = df.z, family = "gaussian")

summary(m.biv, waic = TRUE)

Group-Level Effects: 
~ID (Number of levels: 200) 
                 Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
sd(z1_Intercept)     1.57      0.21     1.13     1.95        952 1.00
sd(z2_Intercept)     1.73      0.18     1.38     2.09       1216 1.00

Population-Level Effects: 
             Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
z1_Intercept     0.06      0.16    -0.26     0.38       3059 1.00
z2_Intercept     0.07      0.17    -0.24     0.40       2836 1.00

Family Specific Parameters: 
              Estimate Est.Error l-95% CI u-95% CI Eff.Sample Rhat
sigma(z1)         2.41      0.13     2.18     2.67       1391 1.00
sigma(z2)         2.25      0.11     2.04     2.48       1526 1.00
rescor(z1,z2)     0.02      0.07    -0.11     0.14       3272 1.00
````

# structured covariance matrices in MCMCglmm

# structured covariance matrices in sommer

`sommer` function `mmer2()` has a built-in specification for a diagonal matrix structure (only variances are inferred ), called `diag`. We can use this structured covariance matrix to construct a likelihood ratio test between a multivariate model allowing additive genetic covariance and one that does not. 
  
```
m.biv.gen<-mmer2(cbind(BWT,TARSUS)~SEX,random=~us(trait):g(ANIMAL)+us(trait):BYEAR, G=list(ANIMAL=A),rcov = ~ us(trait):units,data=gryphondata) #unstructred covariance matrices
m.biv.gen.diag<-mmer2(cbind(BWT,TARSUS)~SEX,random=~diag(trait):g(ANIMAL)+us(trait):BYEAR, G=list(ANIMAL=A),rcov = ~ us(trait):units,data=gryphondata) #diagonal structure in g(ANIMAL)
#LRT
chi.LRT=2*(m.biv.gen$LL-m.biv.gen.diag$LL)
p.LRT=1-pchisq(2*(m.biv.gen$LL-m.biv.gen.diag$LL),1)
```
where the Likelihood Ratio Test (LRT) is performed with 1 degree of freedom as the models differ in one parameter (additive genetic covariance). `summary(m.biv.gen.diag)` produces
```
==================================================
Variance-Covariance components:
                        VarComp VarCompSE Zratio
g(ANIMAL).BWT-BWT        2.1105    0.4356 4.8446
g(ANIMAL).BWT-TARSUS     0.0000       NaN 0.0000
g(ANIMAL).TARSUS-TARSUS  4.9785    1.7032 2.9229
BYEAR.BWT-BWT            0.9117    0.2777 3.2829
BYEAR.BWT-TARSUS         0.2688    0.3260 0.8247
BYEAR.TARSUS-TARSUS      1.9866    0.7201 2.7589
units.BWT-BWT            2.7788    0.3675 7.5606
units.BWT-TARSUS         3.9793    0.6025 6.6051
units.TARSUS-TARSUS     16.5922    1.6856 9.8432
```
where the covariance for `g(ANIMAL)` is not inferred.

The above will also generalise to more than 2 traits, where the test in those cases is for significance of a "general" covariance structure (as opposed to any specific covariance term as in this 2-trait example).

The `diag` structured covariance matrix can be used also for the other random effects and dor the residual covariance matrix.

`sommer` function `mmer2()` furthermore has the capacity for user-defined specification of covariance matrices using the `at`, `and` and `grp` specifications.

