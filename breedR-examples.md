R package `breedR`:

_Author_: Facundo Muñoz

[More information about breedR](https://github.com/famuvie/breedR/wiki/Overview#multiple-traits)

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

`breedR` does not include built-in construction of the pedigree. Unlike the other packages, the pedigree in breedR consists in a 3 column dataframe or matrix in which individual codes are numbers, with the parents' codes smaller than the their offsprings'. Below is a function which converts a "classical" pedigree into a format that can be used in breedR

```
#This function converts factorial IDS to numbers, smaller numbers for parents, higher for offspring

library(breedR)

#ID needs to have similar names in pedigree and data files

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
This function can be used to transform individual identitites in the `gryphondata` and `gryphonped`

```
names(gryphonped)[1]<-c("ANIMAL")
converted<-convert.pedigree(gryphondata,gryphonped,MOTHER, FATHER, ANIMAL)
pedigree<-converted$pedigree
data<-converted$datacodes
```

In the file containing phenotypic data, there are two columns for the individual identity: `code` is the numerical identity of the individual that can be linked to the pedigree and used to estimate additive genetic variance whereas `ANIMAL` (the original individual identity) is a factor that can be used for estimating individual variance or permanent environment variance.

We can run two univariate animal models using the function `remlf90()`. This is the convenience function in `breedR` for  running multivariate mixed models using a function-style scripting. The function `remlf90()` is used for lower-level specification of the multivariate mixed model equations. The first model (`m1`) only includes the birth year of the gryphons as a random effect. The second model (`m2`) also includes additive genetic effects with the individuals'identity or "code" linking phenotypic data to the pedigree.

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
A likelihood ratio test (LRT) can performed to compare both models assuming that twice the absolute difference in log-likelihood between models is tested against a chi-square distribution with 1 degree of freedom. Another school of thought is that the degrees of freedom for testing a non-zero variance component is in fact a mixture of multiple chi-square distributions, because the test is performed at the boundary of the parameters space (variances cannot be negative). In this case, this mixture would be a chi-square distribution with 1 and a chi-square distribution with 0 degrees of freedom ([Self & Liang 1987](http://www.stat.cmu.edu/~brian/763/week06/papers/self-liang-1987.pdf)). The probability (_p_) value for such a test between the models implemented above is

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

Estimates of the other variance components divided by the phenotypic variance and their standard error are not provided and there is currently no pin function available for this package.