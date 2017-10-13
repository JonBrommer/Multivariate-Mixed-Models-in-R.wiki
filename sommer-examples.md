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

In this wiki, we provide and explain example scripts implementing multivariate mixed models in a number of R packages. Analyses are divided into four sections each focusing on an "organisational level" referring to the level of biological interest. Within each "organisational level", examples are divided into increasing "demand levels". Not all packages allow one to carry out analyses on all organisational or demand levels. If you do not wish to read the "explained" version of the script, you can use the link to the full (annotated) script. Before running the scripts, you should:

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
## Quantitative genetic analysis (animal model)
### demand level 1 (US covariance matrix)

`sommer` does not include built-in construction of the pedigree. We here use the package `pedigreemm` for this purpose, but - as usual in R - different approaches can be used

```
require(pedigreemm)
ped <- pedigree(sire = gryphonped[,"FATHER"],dam  = gryphonped[,"MOTHER"], label= gryphonped[,"ID"])
A<-as.matrix(getA(ped))
```
The object `A` is a matrix denoting the relatedness between all individuals in the pedigree.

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

### multivariate mixed model
Based on the above, we now want to implement a mutlivariate model for the traits `BWT`and `TARSUS` and we want to infer covariance matrices for the additive genetic (`g(ANIMAL)`) and birth year (`BYEAR`) levels. This is done as follows:

```
m.biv.gen<-mmer2(cbind(BWT,TARSUS)~1,random=~g(ANIMAL)+BYEAR, G=list(ANIMAL=A),data=gryphondata, MVM=TRUE)
summary(m.biv.gen)
```

The summary output produces, among others, the covariance matrices (variances in diagonal and covariances in off-diagonal, as well as the full list of the variances and covariances inferred with their standard error

```
Variance-Covariance components:

Var-Covar(g(ANIMAL)) 
         BWT TARSUS
BWT    2.031  1.097
TARSUS 1.097  4.722

Var-Covar(BYEAR) 
           BWT  TARSUS
BWT    0.83984 0.07436
TARSUS 0.07436 1.21564

Var-Covar(Residual) 
         BWT TARSUS
BWT    2.760  2.375
TARSUS 2.375 12.853

Standard errors for variance components:
                         VarComp VarCompSE  Zratio
g(ANIMAL).BWT-BWT        2.03098    0.3673  5.5291
g(ANIMAL).BWT-TARSUS     1.09726    0.5043  2.1757
g(ANIMAL).TARSUS-TARSUS  4.72175    1.2081  3.9083
BYEAR.BWT-BWT            0.83984    0.2482  3.3835
BYEAR.BWT-TARSUS         0.07436    0.2369  0.3139
BYEAR.TARSUS-TARSUS      1.21564    0.4441  2.7376
Residual.BWT-BWT         2.76021    0.3020  9.1405
Residual.BWT-TARSUS      2.37461    0.4438  5.3503
Residual.TARSUS-TARSUS  12.85295    1.1393 11.2819
```

As always in R, we can use `str()` to find out where in the object `m.biv` the variance components are stored. We can use the variance components to calculate the correlations

```
#point estimate of correlation derived directly from covariance matrix
# genetic correlation
m.biv.gen$var.comp$`g(ANIMAL)`[1,2]/sqrt(m.biv.gen$var.comp$`g(ANIMAL)`[1,1]*m.biv.gen$var.comp$`g(ANIMAL)`[2,2])
# corr on the level of birth year
m.biv.gen$var.comp$BYEAR[1,2]/sqrt(m.biv.gen$var.comp$BYEAR[1,1]*m.biv.gen$var.comp$BYEAR[2,2])
# corr on the level of residuals
m.biv.gen$var.comp$Residual[1,2]/sqrt(m.biv.gen$var.comp$Residual[1,1]*m.biv.gen$var.comp$Residual[2,2])
```

However, the same can be accomplished using the `pin()` function of `sommer` which also provides the standard error using the delta method. This function is generic; it allows the analyst to specify the function of the variance components of interest, where the variance components are indexed by "V" followed by their number. As the correlation between X and Y is the covariances between X and Y scaled by the product of the standard deviations of X and Y, we can 
write:

```
#using the pin: what are the numbers? (get var components from summary(m.biv.gen)) and number them
#                         VarComp VarCompSE  Zratio
#1. g(ANIMAL).BWT-BWT        2.03098    0.3673  5.5291
#2. g(ANIMAL).BWT-TARSUS     1.09726    0.5043  2.1757
#3. g(ANIMAL).TARSUS-TARSUS  4.72175    1.2081  3.9083
#4. BYEAR.BWT-BWT            0.83984    0.2482  3.3835
#5. BYEAR.BWT-TARSUS         0.07436    0.2369  0.3139
#6. BYEAR.TARSUS-TARSUS      1.21564    0.4441  2.7376
#7. Residual.BWT-BWT         2.76021    0.3020  9.1405
#8. Residual.BWT-TARSUS      2.37461    0.4438  5.3503
#9. Residual.TARSUS-TARSUS  12.85295    1.1393 11.2819
# genetic correlation
pin(m.biv.gen,r.A~V2/sqrt(V1*V3))
# corr on the level of birth year
pin(m.biv.gen,r.BY~V5/sqrt(V4*V6))
# corr on the level of residuals
pin(m.biv.gen,r.res~V8/sqrt(V7*V9))
```

The last lines in the above script produces the correlations on the different random-effect levels 
```
> pin(m.biv.gen,r.A~V2/sqrt(V1*V3))
     Estimate        SE
r.A 0.3538687 0.1326352
> pin(m.biv.gen,r.BY~V5/sqrt(V4*V6))
       Estimate        SE
r.BY 0.07368545 0.2306914
> pin(m.biv.gen,r.res~V8/sqrt(V7*V9))
       Estimate         SE
r.res 0.3988711 0.05917231
```
Gryphons thus have a positive genetic correlation between `TARS` and `BWT`, but gryphons born in a certain year producing - say - a large value in `TARS` do not also have a large value for `BWT`.

The nice feature of the `pin()` function is that it can be used for other functions of the variance components as well. For example, to sum all inferred variance components to obtain the phenotypic variance and its standard error or to infer the phenotypic correlation between `TARS` and `BWT`

**THIS DOES NOW NOT WORK PROPERLY FOR THE V AND C**

```
#phenotypic variances
pin(m.biv.gen, V.pheno.BWT~V1+V4+V7)
pin(m.biv.gen, V.pheno.BWT~V3+V6+V9)
#phenotypic covariance
pin(m.biv.gen, C.pheno.BWT.TARS~(V2+V5+V8))
# corr on the phenotypic level
pin(m.biv.gen,r.pheno~(V2+V5+V8)/sqrt((V1+V4+V7)*(V3+V6+V9)))

```

It is also possible to link more than one random effect to the pedigree. We here illustrate it by first estimating the maternal (between-mother) variance, which is statistically different from zero. We then proceed by further partitioning the maternal effect into a maternal genetic and a maternal environmental effect. This latter partitioning is not significant.

```
#maternal effect (differences between mothers)
m.BWT.mat<-mmer2(BWT~1,random=~BYEAR+g(ANIMAL)+MOTHER, G=list(ANIMAL=A),data=gryphondata)
summary(m.BWT.mat)
anova(m.BWT.mat,m2) #test of the inclusion of maternal effect
#maternal genetic and maternal environmental effects (but note the covariance between g(ANIMAL) and g(MOTHER) cannot be included
m.BWT.mat.gen<-mmer2(BWT~1,random=~BYEAR+g(ANIMAL)+MOTHER+g(MOTHER), G=list(ANIMAL=A,MOTHER=A),data=gryphondata)
summary(m.BWT.mat.gen)
anova(m.BWT.mat.gen,m.BWT.mat) #test for the maternal genetic effect
```


## organisational level 3
Replicated measures taken on the level of the subject, typically individual

## organisational level 4
Phylogenetic analyses

