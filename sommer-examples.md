R package `sommer`:  
_Author_: Giovanny Covarrubias-Pazaran  
_Publication_: [PLoS ONE 2016, 11(6):1-15](http://journals.plos.org/plosone/article?id=10.1371/journal.pone.0156744)  

# Example scripts for analyses on different organisational levels


[before getting started](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/sommer-examples#before-getting-started)

[organisational level 1: genomic](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/sommer-examples#organisational-level-1)

[organisational level 2: quantitative genetic](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/sommer-examples#organisational-level-2)

[organisational level 3: individual](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/sommer-examples#organisational-level-3)

[organisational level 4: phylogenetic](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/sommer-examples#organisational-level-4)


## before getting started

In this wiki, we provide and explain example scripts implementing multivariate mixed models in a number of R packages. These models are basics multivariate mixed models where random effects are assumed to stem from unstructured (i.e. full) multi-variate distributions. The models thus infer the full variance-covariance matrices for each random effect. Analyses are divided into four sections each focusing on an "organisational level" referring to the level of biological interest. If you wish to skip the "explained" version of the script, you can use the link to the full (annotated) script. Before running the scripts, you should:

1) download and save the RData file to your working directory naming it "MMM_wiki_data.Rdata"

[download MMM_wiki_data.Rdata](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/blob/master/data/MMM_wiki_data.RData)

2) Install the package "sommer"
`install.packages(sommer)`

3) Include at the start of your script the following lines of code
```
require(sommer)
load("MMM_wiki_data.RData")
```

## organisational level 1
Genomic data analysis

## organisational level 2
### Quantitative genetic analysis (animal model)

`sommer` does not include built-in construction of the pedigree. We here use the package `pedigreemm` for this purpose, but - as usual in R - different approaches can be used

```
require(pedigreemm)
ped <- pedigree(sire = gryphonped[,"FATHER"],dam  = gryphonped[,"MOTHER"], label= gryphonped[,"ID"])
A<-as.matrix(getA(ped))
```
The object `A` is a matrix denoting the relatedness between all individuals in the pedigree. Unlike several other implementations, `sommer` does **not** use the inverse of relatedness matrices.

We can run two univariate animal models using the function `mmer2()`. This is the convenience function in `sommer` for  running multivariate mixed models using a function-style scripting. The function `mmer()` is used for lower-level specification of the multivariate mixed model equations.  
The first model (`m1`) only includes the birth year of the gryphons as a random effect. The second model also includes the "animal" effect which is a random effect linked to the `A` matrix modeling the additive genetic effect calculated by the phenotypic resemblance across relatives (as derived from the pedigree). Note the use of `g(ANIMAL)` as a random effect signalling that the levels occurring in the random effect `ANIMAL` are found in the `A` matrix of genetic relationships between individuals

```
#set to factors
gryphondata$ANIMAL<-as.factor(gryphondata$ANIMAL)
gryphondata$MOTHER<-as.factor(gryphondata$MOTHER)
gryphondata$BYEAR<-as.factor(gryphondata$BYEAR)
gryphondata$SEX<-as.factor(gryphondata$SEX)
#run model
m1<-mmer2(BWT~1,random=~BYEAR, G=list(ANIMAL=A),data=gryphondata)
summary(m1)
summary(m1)$w #only prints the variance components
m2<-mmer2(BWT~1,random=~g(ANIMAL)+BYEAR, G=list(ANIMAL=A),data=gryphondata)
anova(m2,m1)
```

The above likelihood ratio test (LRT) performed by running the command `anova(m2,m1)` assumes that twice the absolute difference in log-likelihood between models is tested against a chi-square distribution with 1 degree of freedom. Another school of thought is that the degrees of freedom for testing a non-zero variance component is in fact a mixture of multiple chi-square distributions, because the test is performed at the boundary of the parameters space (variances cannot be negative). In this case, this mixture would be a chi-square distribution with 1 and a chi-square distribution with 0 degrees of freedom ([Self & Liang 1987](http://www.stat.cmu.edu/~brian/763/week06/papers/self-liang-1987.pdf)). The probability (_p_) value for such a test between the models implemented above is

`(1-pchisq(2*(m2$LL-m1$LL),1)+1-pchisq(2*(m2$LL-m1$LL),0))/2`

We can use the `pin()` function to calculate functions of the variance components. This function also provides the standard error using the delta method. This function is generic; it allows the analyst to specify the function of the variance components of interest, where the variance components are indexed by "V" followed by their number. It is handy to copy-paste and number the output of variance components  

```
summary(m2)
#==================================================
#Variance-Covariance components:
#                  VarComp VarCompSE Zratio
#1.g(ANIMAL).BWT-BWT   2.838    0.5396  5.261
#2.BYEAR.BWT-BWT       1.234    0.3673  3.360
#3. units.BWT-BWT       2.962    0.4360  6.793
#==================================================
```
`sommer` produces the output for (V1) the additive genetic variance in BWT, (V2) the variance between birth years and (V3) the residuals (termed "units"). For example, we want to calculate the phenotypic variance  (sum of all variance components `V1+V2+V3`). Simply apply the `pin()` function 
```
pin(m2, Vp.BWT~(V1+V2+V3)) #phenotypic variance conditional on fixed effects in the model

```
The first argument to `pin()` is the object (the model) `m1`, the second the formula for the function to be calculated may be named, as in this example. The `pin()` function is useful for all kinds of functions of inferred (co)variance components, such as for calculating heritability
```
pin(m2, h2.BWT~V1/(V1+V2+V3))
```
which returns
```
        Estimate         SE
h2.BWT 0.4034899 0.07089025
```


### multivariate mixed model
We now want to implement a multivariate model for the traits `BWT`and `TARSUS` and we want to infer covariance matrices for the additive genetic (`g(ANIMAL)`) and birth year (`BYEAR`) levels. This is done as follows:

```
m.biv.gen<-mmer2(cbind(BWT,TARSUS)~1,random=~us(trait):g(ANIMAL)+us(trait):BYEAR, G=list(ANIMAL=A),rcov = ~ us(trait):units,data=gryphondata)
summary(m.biv.gen)
```
where `us(trait)` specifies an unstructured covariance matrix of the same dimension as the number of traits considered (here 2 x 2). Thus, the model above specifies unstructured covariance matrices on all levels (additive genetic, birth-year and residuals).  
The summary output produces, among others, the full list of the variances and covariances inferred with their standard error and Z ratio (estimate divided by SE; if above 2 can be taken as providing support for being non-zero)

```
==================================================
    Multivariate Linear Mixed Model fit by REML    
******************  sommer 3.0  ****************** 
==================================================
        logLik      AIC      BIC Method Converge
Value -661.579 1327.158 1338.044    MNR     TRUE
==================================================
Variance-Covariance components:
                         VarComp VarCompSE Zratio
g(ANIMAL).BWT-BWT        2.76955    0.5346 5.1808
g(ANIMAL).BWT-TARSUS     1.49218    0.7564 1.9729
g(ANIMAL).TARSUS-TARSUS  7.13805    1.8675 3.8223
BYEAR.BWT-BWT            1.24039    0.3684 3.3666
BYEAR.BWT-TARSUS         0.08291    0.3663 0.2264
BYEAR.TARSUS-TARSUS      1.98210    0.7159 2.7686
units.BWT-BWT            3.01411    0.4353 6.9248
units.BWT-TARSUS         2.88036    0.6547 4.3996
units.TARSUS-TARSUS     14.70274    1.7019 8.6388
==================================================
...
```

We can use the inferred variance components and the `pin()` function of `sommer`. As the correlation between X and Y is the covariances between X and Y scaled by the product of the standard deviations of X and Y, we can 
write:

```
#using the pin: what are the numbers? (get var components from summary(m.biv.gen)) and number them
#Variance-Covariance components:
#                         VarComp VarCompSE Zratio
#1. g(ANIMAL).BWT-BWT        2.76955    0.5346 5.1808
#2. g(ANIMAL).BWT-TARSUS     1.49218    0.7564 1.9729
#3. g(ANIMAL).TARSUS-TARSUS  7.13805    1.8675 3.8223
#4. BYEAR.BWT-BWT            1.24039    0.3684 3.3666
#5. BYEAR.BWT-TARSUS         0.08291    0.3663 0.2264
#6. BYEAR.TARSUS-TARSUS      1.98210    0.7159 2.7686
#7. units.BWT-BWT            3.01411    0.4353 6.9248
#8. units.BWT-TARSUS         2.88036    0.6547 4.3996
#9. units.TARSUS-TARSUS     14.70274    1.7019 8.6388
#==================================================
```

The `pin()` function produces the ratios and correlations on the different random-effect levels and gives the following 
```
> #heritabilities
> pin(m.biv.gen,h2.BWT~V1/(V1+V4+V6))
        Estimate         SE
h2.BWT 0.6002909 0.07272526
> pin(m.biv.gen,h2.TARS~V3/(V3+V6+V9))
         Estimate        SE
h2.TARS 0.2996406 0.0737652
> # genetic correlation
> pin(m.biv.gen,r.A~V2/sqrt(V1*V3))
    Estimate        SE
r.A 0.335611 0.1392742
> # corr on the level of birth year
> pin(m.biv.gen,r.BY~V5/sqrt(V4*V6))
       Estimate        SE
r.BY 0.05286878 0.2308698
> # corr on the level of residuals
> pin(m.biv.gen,r.res~V8/sqrt(V7*V9))
       Estimate       SE
r.res 0.4326788 0.076037
> # corr on the level of phenotypes
> pin(m.biv.gen,r.pheno~(V2+V5+V8)/sqrt((V1+V4+V7)*(V3+V6+V9)))
         Estimate        SE
r.pheno 0.3444299 0.0385446
```
Gryphons thus have a positive genetic correlation between `TARS` and `BWT`, but gryphons born in a certain year producing - say - a large value in `TARS` do not also have a large value for `BWT`. Overall, there is a clear positive phenotypic correlation between these traits.

Again, the `pin()` function can be used for other functions of the variance components as well. For example, to sum all inferred variance components to obtain the phenotypic variance and its standard error or to infer the phenotypic covariance between `TARS` and `BWT`

```
#phenotypic variances
pin(m.biv.gen, V.pheno.BWT~V1+V4+V7)
pin(m.biv.gen, V.pheno.TARSUS~V3+V6+V9)
#phenotypic covariance
pin(m.biv.gen, C.pheno.BWT.TARS~(V2+V5+V8))

```

## organisational level 3
### Replicated measures taken on the level of the subject, typically individual

For this example, we use the simulated data illustrated at the [home page](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/home) of this wiki. Here, the between-subject covariance was positive, but a low (slighty negative) residual covariance meant that at the phenotypic level there was no appreciable covariance. sommer can analyse this data in a multivariate mixed model. The data from one realisation is stored in the data.frame `df.z` in the `.RData` file (see [before getting started](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/sommer#before-getting-started).  
```
m.biv<-mmer2(cbind(z1,z2)~1,random=~us(trait):ID, rcov=~us(trait):units, data=df.z)
summary(m.biv)
``` 
where `us(trait)` specifies an unstructured covariance matrix of the same dimension as the number of traits (response variables), thus 2 x 2 in this case. `summary` produces the output  
```
==================================================
    Multivariate Linear Mixed Model fit by REML    
******************  sommer 3.1  ****************** 
==================================================
         logLik     AIC      BIC Method Converge
Value -367.6085 739.217 748.5862    MNR     TRUE
==================================================
Variance-Covariance components:
            VarComp VarCompSE Zratio
ID.z1-z1     2.5607    0.6088  4.206
ID.z1-z2     1.3744    0.4374  3.142
ID.z2-z2     3.0701    0.6070  5.058
units.z1-z1  5.6422    0.5642 10.000
units.z1-z2 -0.4478    0.3742 -1.197
units.z2-z2  4.9277    0.4928 10.000
==================================================
...
```
where covariance on the level of the subject `ID` is the second term (`ID.z1-z2`) and the between-subject variances  in `z1` and `z2` are `ID.z1-z1` and `ID.z2-z2` respectively. The term `units` stands for the residual, again these are given in the order variance in `z1`, covariance `z1-z2` and variance in `z2`. (If you feel the notation is confusing, remember that cov of a variable with itself is its variance).

We can use the `pin()` function to calculate functions of the variance components. This function also provides the standard error using the delta method. This function is generic; it allows the analyst to specify the function of the variance components of interest, where the variance components are indexed by "V" followed by their number. It is handy to copy-paste and number the output of variance components  

```
summary(m2)
#Variance-Covariance components:
#            VarComp VarCompSE Zratio
#1. ID.z1-z1     2.5607    0.6088  4.206
#2. ID.z1-z2     1.3744    0.4374  3.142
#3. ID.z2-z2     3.0701    0.6070  5.058
#4. units.z1-z1  5.6422    0.5642 10.000
#5. units.z1-z2 -0.4478    0.3742 -1.197
#6. units.z2-z2  4.9277    0.4928 10.000
```
We can use the `pin()` function to infer the proportion of phenotypic variance explained by the random effect `ID`. This is the repeatability

```
#proportion explained by between-individual variance
pin(m.biv,prop.ID~V1/(V1+V4))
pin(m.biv,prop.ID~V3/(V3+V6))
```
or the correlation (scaled covariance) on the different levels
```
#correlation on the between-individual level
pin(m.biv,r.ID~V2/sqrt(V1*V3))
#correlation on the residual level
pin(m.biv,r.res~V5/sqrt(V4*V6))
#correlation on the phenotypic level
pin(m.biv,r.pheno~(V2+V5)/sqrt((V1+V4)*(V3+V6)))
``` 
which produces
``` 
      Estimate        SE
r.ID 0.4902075 0.1521335
         Estimate         SE
r.res -0.08492777 0.07020048
        Estimate         SE
r.pheno 0.114404 0.05248722
``` 
The multivariate mixed model has thus captured the positive and reasonably large between-subject correlation, the low residual correlation and the low resulting phenotypic correlation which was simulated.  
The `pin()` function works on all kinds of functions of variance components. We may be interested in the phenotpyic (co)variances, which are calculated as the sum of the inferred components and are thus - importantly - conditional upon the fixed effects. In other words, if fixed effects explain much of the variance in the raw data, phenotypic variance conditional upon fixed effects will be smaller. Also comparison of REML-inferred variance components across models must be interpreted carefully. In any case, the `pin()` function allows summing to obtain
```
#phenotypic variances
pin(m.biv,V.pheno.z1~V1+V4)
pin(m.biv,V.pheno.z2~V3+V6)
```
produces the total (conditional on fixed effect) variances inferred by the model and its s.e.

```
           Estimate       SE
V.pheno.z1 8.202887 0.608833
           Estimate        SE
V.pheno.z2 7.997842 0.6070378
``` 

and
```
#phenotypic covariances
pin(m.biv,C.pheno.z1.z2~V2+V5)
```
produces the total (conditional on fixed effect) covariance inferred by the model and its s.e.


## organisational level 4
### Phylogenetic analyses

We consider an example based on data from supplement of Adams, D. C., 2008. Phylogenetic meta-analysis. Evolution 62: 567–572.
In the .RData file these supplementary files are stored in objects `Adams.data` and `phylo.nexus.adams` where the latter object is phylogenetic tree in `ape` format. sommer does not include functions to converts and fit a phylogeney, but the package is flexible in allowing user-defined relationship matrices to be included in models. We thus need to construct the relationship matrix for the phylogeny considered.

HADFIELD, J. D. and NAKAGAWA, S. (2010), General quantitative genetic methods for comparative biology: phylogenies, taxonomies and multi-trait models for continuous and categorical characters. Journal of Evolutionary Biology, 23: 494–508. 
note that in a phylogenetic context the equivalent matrix to the A matrix in animal models is equal in dimension to the number of species at the tips of the phylogeny. The elements Aij in the A matrix are equal to the length of the path from the most recent common ancestor of species i and j to the root of the phylogeny. Generally, the length of the path from the tips to the root of the phylogeny is scaled to unity so that the matrix is the correlation matrix with all the diagonal elements being 1. Hadfield & Nakagawa focus on methdology to construct the inverse of the phylogenetic relationship matrix.

`sommer` uses the relationship matrix (A matrix) directly, and not its inverse. We thus need to construct the A matrix for the phylogeney. First, we scale the ultrametric tree so the maximum length is 1 (Adams uses 100)  
```
phylo.nexus.adams2<-phylo.nexus.adams
phylo.nexus.adams2$edge.length<-phylo.nexus.adams2$edge.length/100
plot(phylo.nexus.adams2)
axisPhylo()
```
above script also plots the tree.  
We then use a function from the `ape` package to calculate the distance of the node of common ancestor of two tips to the root  
```
A.phylo<- 1-(cophenetic(phylo.nexus.adams2)/2)
```
We now have the A matrix for this phylogeny (again, the phylogeny needs to be ultrametric).  

`sommer` does not have the capacity for including weights in the mixed models. Hence, `sommer` cannot at present be used for meta-analytical models. `sommer` can therefore fit the basic phylogenetic model specified by Lynch, M., 1991. Methods for the analysis of comparative data in evolutionary biology. Evolution 45: 1065–1080. and Pagel, M., 1999. Inferring the historical patterns of biological evolution. Nature 401: 877–884.  
This is model 7 (`m7`) in the overview of Hadfield & Nakagawa (2010), who list a large number of other models where both phylogeny and meta-analysis are combined. These models can hence not be fitted in `sommer` at present.

Model 7 (Lynch 1991, Pagel 1999) can be specified by
```
m7<-mmer2(Z~1, random=~g(tips), G=list(tips=A.phylo), data=Adams.data) 
summary(m7)
```
which produces

```
==================================================
    Multivariate Linear Mixed Model fit by REML    
******************  sommer 3.1  ****************** 
==================================================
         logLik      AIC      BIC Method Converge
Value -18.01741 38.03481 39.72369    MNR     TRUE
==================================================
Variance-Covariance components:
            VarComp VarCompSE Zratio
g(tips).Z-Z  0.3241    0.2549  1.271
units.Z-Z    0.4014    0.1330  3.019
==================================================
Fixed effects:

$Z
          Estimate Std. Error  t value
Intercept 0.445459  0.2439087 1.826335

==================================================
```

Here, the variance across species (`g(tips.Z-Z`) is 0.324 and the residual variance (`units.Z-Z`, i.e. within-species variance) is 0.401 with a trait mean Z score (`Intercept`) of 0.44 (cf. Hadfield & Nakagawa 2010, appendix S1, p.4).

The proportion of variance which is between-species variance over all variance can be calculated using the `pin()` function which allows the analyst to specify a function of the inferred (co)variances, indicating which ones by using "V" and the running number of the variances inferred as produced by `summary()`. In the example, we only have two variances as outlined above, and thus
```
pin(m7, propV.spec~V1/(V1+V2)) 
```
produces
```
            Estimate       SE
propV.spec 0.4466659 0.245891
```
indicating that a sizeable part of the variance in the response variable occurs between species although the uncertainty (SE) is large. 

## multivariate mixed model with phylogeny

To extend the above univariate model, a random second variable was created and called `Z2`. Thus, this example is merely to illustrate the script:
 
A bivariate phylogenetic model in `sommer` is specified as follows
```
m7.biv<-mmer2(cbind(Z,Z2)~1, random=~us(trait):g(tips), G=list(tips=A.phylo), rcov = ~ us(trait):units, data=Adams.data) summary(m7.biv)
```
where the last line produces the summary containing the inferred variance components 
```
...
==================================================
Variance-Covariance components:
               VarComp VarCompSE  Zratio
g(tips).Z-Z    0.29017    0.2417  1.2003
g(tips).Z-Z2   0.04198    0.2992  0.1403
g(tips).Z2-Z2  0.08891    0.6570  0.1353
units.Z-Z      0.41555    0.1347  3.0861
units.Z-Z2    -0.18019    0.2618 -0.6882
units.Z2-Z2    3.85209    0.9923  3.8821
==================================================
...
```
Here, the `g(tips).Z-Z` indicates the variance between the species; `g(tips).Z-Z2` the covariance and `g(tips).Z2-Z2` the variance in `Z2`. The term `units` is used for the residual (within-species) (co)variances following the same logic.

It is handy to number the above components by adding the number in the script
```
#Variance-Covariance components:
#               VarComp VarCompSE  Zratio
#1. g(tips).Z-Z    0.29017    0.2417  1.2003
#2. g(tips).Z-Z2   0.04198    0.2992  0.1403
#3. g(tips).Z2-Z2  0.08891    0.6570  0.1353
#4. units.Z-Z      0.41555    0.1347  3.0861
#5. units.Z-Z2    -0.18019    0.2618 -0.6882
#6. units.Z2-Z2    3.85209    0.9923  3.8821
#==================================================
```
The numbering helps us to pick the right (co)variances when using the `pin` function to infer proportions and correlations and other functions. For example,  the proportion of all variance between species
```
pin(m7.biv, propV.spec.Z1~V1/(V1+V4))
pin(m7.biv, propV.spec.Z2~V3/(V3+V6))
```
Or the correlation on different levels:
```
#between species
pin(m7.biv, corr.spec.Z1.Z2~V2/sqrt(V1*V3))
#within species 
pin(m7.biv, corr.res.Z1.Z2~V5/sqrt(V4*V6))
#overall (phenotypic)
pin(m7.biv, corr.pheno.Z1.Z2~(V2+V5)/sqrt((V1+V4)*(V3+V6)))
```
The latter lines produces the output:
```
> #between species
> pin(m7.biv, corr.spec.Z1.Z2~V2/sqrt(V1*V3))
                 Estimate       SE
corr.spec.Z1.Z2 0.2613263 2.097899
> #within species 
> pin(m7.biv, corr.res.Z1.Z2~V5/sqrt(V4*V6))
                 Estimate        SE
corr.res.Z1.Z2 -0.1424199 0.2024128
> #overall (phenotypic)
> pin(m7.biv, corr.pheno.Z1.Z2~(V2+V5)/sqrt((V1+V4)*(V3+V6)))
                    Estimate        SE
corr.pheno.Z1.Z2 -0.08287722 0.1752606
```
Thus, in this (simulated) example, there is some evidence of different correlations on the various hierarchical levels considered, although there clearly is large uncertainty (SE) for the between-species correlation, likely due to the low number of species considered.



