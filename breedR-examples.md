R package `breedR`:

_Author_: Facundo Muñoz

[More information about breedR](https://github.com/famuvie/breedR/wiki/Overview#multiple-traits)

# Example scripts for analyses on different organisational levels


[before getting started](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/breedR-examples#before-getting-started)

[organisational level 1: genomic](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/breedR-examples#organisational-level-1)

[organisational level 2: quantitative genetic](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/breedR-examples#organisational-level-2)

[organisational level 3: individual](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/breedR-examples#organisational-level-3)

[organisational level 4: phylogenetic](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/breedR-examples#organisational-level-4)


## before getting started

In this wiki, we provide and explain example scripts implementing multivariate mixed models in a number of R packages. These models are basics multivariate mixed models where random effects are assumed to stem from unstructured (i.e. full) multi-variate distributions. The models thus infer the full variance-covariance matrices for each random effect. Analyses are divided into four sections each focusing on an "organisational level" referring to the level of biological interest. If you wish to skip the "explained" version of the script, you can use the link to the full (annotated) script. Before running the scripts, you should:

1) download and save the RData file to your working directory naming it "MMM_wiki_data.Rdata"

[download MMM_wiki_data.Rdata](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/blob/master/data/MMM_wiki_data.RData)

2) Install the package "breedR"
`install.packages(breedR)`

3) Include at the start of your script the following lines of code
```
require(breedR)
load("MMM_wiki_data.RData")
```

## organisational level 1
### Genomic data analysis

`breedR` does not allow analysis of genomic data

## organisational level 2
### Quantitative genetic analysis (animal model)

`breedR` does not include built-in construction of the pedigree. Unlike the other packages, the pedigree in breedR consists in a 3 column dataframe or matrix in which individual codes are numbers, with the parents' codes smaller than the their offsprings'. Thus, alphanumeric ID codes (A001, A002,...) are not allowed. Below is a function which converts a "classical" pedigree into a format that can be used in breedR

```
#This function converts factorial IDS to numbers, smaller numbers for parents than for offspring
#These IDs link the pedigree to the phenotypic data 

convert.pedigree<-function(data, ped, ANIMAL, FATHER, MOHER){
  
  require(pedigreemm)
  pedigree<- editPed(sire=ped$FATHER, dam=ped$MOTHER, label=ped$ANIMAL)
  pedigree$label<-as.numeric(pedigree$label)
  pedigree$sire<-as.numeric(pedigree$sire)
  pedigree$dam<-as.numeric(pedigree$dam)
  check_pedigree(pedigree[,1:3])#checks if some error
  
  #Create new id codes but keep the link with old ids in pedigree and data file
  pedigree$code<-seq(1:nrow(ped))
  pedigree$father<-NA
  pedigree$mother<-NA
  
  for (i in 1:nrow(ped)){
    if (is.na(pedigree[i,2])==FALSE){    
      pedigree[i,6]<-pedigree[pedigree$label==as.character(pedigree[i,2]),5]     
    }
  }
  
  for (i in 1:nrow(ped)){
    if (is.na(pedigree[i,3])==FALSE){ 
      pedigree[i,7]<-pedigree[pedigree$label==as.character(pedigree[i,3]),5]    
    }
  }
  
  codes<-data.frame("ANIMAL"=as.integer(pedigree[,1]), "code"=as.integer(pedigree[,5]))
  datacodes<-merge(data,codes)
  
  pedigree$code<-as.numeric(pedigree$code)
  pedigree$father<-as.numeric(pedigree$father)
  pedigree$mother<-as.numeric(pedigree$mother)
  datacodes$code<-as.numeric(datacodes$code)
  
  pedigree<-pedigree[,c(5:7)]
  
  check_pedigree(pedigree)##checks if some error: ok
  return(list(pedigree=pedigree, datacodes=datacodes))
 
}
```
This function can be used to transform individual identitites in `gryphondata` and `gryphonped`

```
names(gryphonped)[1]<-c("ANIMAL")
converted<-convert.pedigree(gryphondata,gryphonped,MOTHER, FATHER, ANIMAL)
pedigree<-converted$pedigree
data<-converted$datacodes
```

In the file containing phenotypic data, there are two columns for the individual identity: `code` is the numerical identity of the individual that can be linked to the pedigree and used to estimate additive genetic variance whereas `ANIMAL` (the original individual identity) is a factor that can be used for estimating individual variance or permanent environment variance.

We can run two univariate animal models using the function `remlf90()` which is the function in `breedR` for  running (multivariate) mixed models using a function-style scripting. The first model (`m1`) only includes the birth year of the gryphons as a random effect. The second model (`m2`) also includes additive genetic effects with the individuals'identity or "code" linking phenotypic data to the pedigree.

```
#set to factors
data$ANIMAL<-as.factor(data$ANIMAL)
data$BYEAR<-as.factor(data$BYEAR)
data$MOTHER<-as.factor(data$MOTHER)

#Run model
m1 <-
  remlf90(
    fixed = BWT ~ 1,
    random= ~BYEAR,
    genetic = NULL,
    data = data
  )
summary(m1)

m2 <-
  remlf90(
    fixed = BWT ~ 1,
    random= ~BYEAR,
    genetic = list(
      model = 'add_animal',
      pedigree = pedigree,
      id = "code"),
    data = data
  )

summary(m2)
```
A likelihood ratio test (LRT) can be performed to compare both models assuming that twice the absolute difference in log-likelihood between models is tested against a chi-square distribution with 1 degree of freedom. Another school of thought is that the degrees of freedom for testing a non-zero variance component is in fact a mixture of multiple chi-square distributions, because the test is performed at the boundary of the parameters space (variances cannot be negative). In this case, this mixture would be a chi-square distribution with 1 and a chi-square distribution with 0 degrees of freedom ([Self & Liang 1987](http://www.stat.cmu.edu/~brian/763/week06/papers/self-liang-1987.pdf)). The probability (_p_) value for such a test between the models implemented above is

```
(1-pchisq(m1$fit$`-2logL`-m2$fit$`-2logL`, 0))/2
```

`BreedR` automatically estimates the heritability of the trait and its standard error, which is shown in the model's `summary`. 

```
> summary(m2)
Formula: BWT ~ 0 + Intercept + BYEAR + pedigree 
   Data: data 
  AIC  BIC logLik
 4360 4375  -2177

Parameters of special components:

Variance components:
         Estimated variances   S.E.
BYEAR                  1.234 0.3622
genetic                2.838 0.5125
Residual               2.962 0.4150

             Estimate    S.E.
Heritability   0.4034 0.06851

Fixed effects:
           value   s.e.
Intercept 7.6825 0.2338
```

Estimates of the other variance components divided by the phenotypic variance and their standard error are not provided and there is currently no function available in `breedR` allowing further processing of the inferred (co)variances. 

### multivariate mixed model
We now want to implement a multivariate model for the traits `BWT`and `TARSUS` and we want to infer covariance matrices for the additive genetic and birth year levels. Because the model does not converge using the default initial values in this example, we need to specify initial values `initial_covs` for the covariance matrices. This is done as follows:

```
#Set initial values

initial_covs <- list(
  genetic = matrix(c(3, 2, 2, 7), nrow = 2),
  residual = matrix(c(3, 3, 3, 17), nrow = 2),
  BYEAR = matrix(c(2, 1, 1, 2), nrow = 2))

#Run the bivariate model
m.biv.gen <-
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
summary(m.biv.gen)
```
The model above specifies unstructured covariance matrices on all levels (additive genetic, birth-year and residuals). The initial values are specified separately for the additive genetic level and the other levels. 
 
The summary output produces, among others, the full list of the variances and covariances inferred with their standard error and the heritabilities of both traits.

```
> summary(m.biv.gen)

Variance components:
                                         Estimated variances   S.E.
BYEAR.BWT                                             1.2379 0.3622
BYEAR.BWT_BYEAR.TARSUS                                0.1386 0.4417
BYEAR.TARSUS                                          3.0308 1.0613
genetic.direct.BWT                                    2.7841 0.5091
genetic.direct.BWT_genetic.direct.TARSUS              2.1806 0.9211
genetic.direct.TARSUS                                11.2420 2.7195
Residual.BWT                                          3.0030 0.4155
Residual.BWT_Residual.TARSUS                          3.3208 0.7800
Residual.TARSUS                                      15.4350 2.3478

                    Estimate    S.E.
Heritability:BWT      0.3954 0.06672
Heritability:TARSUS   0.3786 0.08500

Fixed effects:
                   value   s.e.
Intercept.BWT     7.6886 0.2335
Intercept.TARSUS 20.5421 0.4172
```

The variance-covariance matrix for each level can be obtained by running:
```
>m.biv.gen$var[["genetic", "Estimated variances"]]
              direct.BWT direct.TARSUS
direct.BWT        2.7841        2.1806
direct.TARSUS     2.1806       11.2420

> m.biv.gen$var[["Residual", "Estimated variances"]]
          BWT  TARSUS
BWT    3.0030  3.3208
TARSUS 3.3208 15.4350

> m.biv.gen$var[["BYEAR", "Estimated variances"]]
           BWT  TARSUS
BWT    1.23790 0.13863
TARSUS 0.13863 3.03080
```

Using these covariance matrices, the correlations can be obtained using `cov2cor()`:
```
> cov2cor(m.biv.gen$var[["genetic", "Estimated variances"]])
              direct.BWT direct.TARSUS
direct.BWT      1.000000      0.389773
direct.TARSUS   0.389773      1.000000

> cov2cor(m.biv.gen$var[["Residual", "Estimated variances"]])
             BWT    TARSUS
BWT    1.0000000 0.4877662
TARSUS 0.4877662 1.0000000

> cov2cor(m.biv.genv$var[["BYEAR", "Estimated variances"]])
              BWT     TARSUS
BWT    1.00000000 0.07157079
TARSUS 0.07157079 1.00000000
```
where the correlations are in the off-diagonal. Gryphons thus have a positive genetic correlation between `TARS `and `BWT`, but gryphons born in a certain year producing - say - a large value in `TARS `do not also have a large value for `BWT`. Point estimates for the phenotypic covariance and correlation can be obtained by summing up the matrices for the `genetic`, `Residual `and `BYEAR `levels. Overall, there is a clear positive phenotypic correlation between these traits.

```
> m.biv.gen$var[["genetic", "Estimated variances"]]+m.biv.gen$var[["Residual", "Estimated variances"]]+m.biv.gen$var[["BYEAR", "Estimated variances"]]

              direct.BWT direct.TARSUS
direct.BWT       7.02500       5.64003
direct.TARSUS    5.64003      29.70780

> cov2cor(m.biv.gen$var[["BYEAR", "Estimated variances"]]+m.biv.gen$var[["Residual", "Estimated variances"]]+m.biv.gen$var[["genetic", "Estimated variances"]])

             BWT    TARSUS
BWT    1.0000000 0.3904119
TARSUS 0.3904119 1.0000000

```
Because of the absence of a function for further processing of the uncertainty of functions of inferred (co)variances, `breedR` does not readily allow calculation of standard errors of correlations or of other functions of inferred (co)variances. Thus, only these point estimates are readily obtainable.


## organisational level 3
### Replicated measures taken on the level of the subject, typically individual

For this example, we use the simulated data illustrated at the [home page](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/home) of this wiki. Here, the between-subject covariance was positive, but a low (slighty negative) residual covariance meant that at the phenotypic level there was no appreciable covariance. breedR can analyse this data in a multivariate mixed model. The data from one realisation is stored in the data.frame `df.z` in the `.RData` file (see [before getting started](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/sommer#before-getting-started)).

```
model.biv <-
  remlf90(
    fixed = cbind(z1,z2) ~ 1,
    random= ~ID,
    genetic= NULL,
    data = df.z)
```
Where the variance-covariance matrix is estimated on the `ID` and residual levels while `genetic` effects are specified as `NULL`. `summary(model.biv)` produces:

```
Variance components:
                        Estimated variances   S.E.
ID.z1                                2.5606 0.6088
ID.z1_ID.z2                          1.3745 0.4374
ID.z2                                3.0701 0.6070
Residual.z1                          5.6423 0.5642
Residual.z1_Residual.z2             -0.4478 0.3742
Residual.z2                          4.9277 0.4928

Fixed effects:
                value   s.e.
Intercept.z1 0.054506 0.1640
Intercept.z2 0.075636 0.1663
```

The variance-covariance matrix for each level can be obtained by running:
```
> model.biv$var[["ID", "Estimated variances"]]
       z1     z2
z1 2.5606 1.3745
z2 1.3745 3.0701

> model.biv$var[["Residual", "Estimated variances"]]
         z1       z2
z1  5.64230 -0.44782
z2 -0.44782  4.92770
```

and the correlations can be obtained from these matrices using the function `cov2cor()`:
```
> cov2cor(model.biv$var[["ID", "Estimated variances"]])
          z1        z2
z1 1.0000000 0.4902274
z2 0.4902274 1.0000000

> cov2cor(model.biv$var[["Residual", "Estimated variances"]])
            z1          z2
z1  1.00000000 -0.08492846
z2 -0.08492846  1.00000000
```

where the correlations are in the off-diagonal. Clearly, the model infers a positive correlation on the between-individual `ID` level and a low `Residual `correlation, as simulated. Point estimates for the phenotypic covariance and correlation can be obtained by summing up the matrices for between-individual and residual covariances.
```
> model.biv$var[["ID", "Estimated variances"]] +model.biv$var[["Residual", "Estimated variances"]]
        z1      z2
z1 8.20290 0.92668
z2 0.92668 7.99780

> cov2cor(model.biv$var[["ID", "Estimated variances"]] +model.biv$var[["Residual", "Estimated variances"]])
          z1        z2
z1 1.0000000 0.1144092
z2 0.1144092 1.0000000
```

As breedR currently has no function for further processing of uncertainty of function of inferred (co)variances the standard error around these point estimates cannot be readily obtained.

## organisational level 4

`breedR` does not allow performing phylogenetic analyses