# MCMCglmm

R package `MCMCglmm`:  
_Author_: Jarrod D Hadfield
_Publication_: [Journal of Statistical Software 2010, 33(2):1-22](https://www.jstatsoft.org/article/view/v033i02)  

# Example scripts for analyses on different organisational levels


[before getting started](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/MCMCglmm-examples#before-getting-started)

[organisational level 1: genomic](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/MCMCglmm-examples#organisational-level-1)

[organisational level 2: quantitative genetic](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/MCMCglmm-examples#organisational-level-2)

[organisational level 3: individual](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/MCMCglmm-examples#organisational-level-3)

[organisational level 4: phylogenetic](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/sommer-examples#organisational-level-4)


## before getting started

In this wiki, we provide and explain example scripts implementing multivariate mixed models in a number of R packages. These models are basics multivariate mixed models where random effects are assumed to stem from unstructured (i.e. full) multi-variate distributions. The models thus infer the full variance-covariance matrices for each random effect. Analyses are divided into four sections each focusing on an "organisational level" referring to the level of biological interest. If you wish to skip the "explained" version of the script, you can use the link to the full (annotated) script. Before running the scripts, you should:

1) download and save the RData file to your working directory naming it "MMM_wiki_data.Rdata"

[download MMM_wiki_data.Rdata](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/blob/master/data/MMM_wiki_data.RData)

2) Install the package "MCMCglmm"
`install.packages(MCMCglmm)`

3) Include at the start of your script the following lines of code
```
require(MCMCglmm)
load("MMM_wiki_data.RData")
```

## organisational level 1
### Genomic data analysis

Genomic data analysis cannot be performed on MCMCglmm

## organisational level 2
### Quantitative genetic analysis (animal model)

`MCMCglmm` includes a built-in function for the construction of the inverse of the relatedness matrix (A matrix) from the pedigree. 

```
#construct the inverse of A matrix
ped <- gryphonped[,c("ID","MOTHER","FATHER")]
Ainv<-inverseA(ped)$Ainv
```
The object `Ainv` is the inverse of a matrix denoting the relatedness between all individuals in the pedigree.

We can run two univariate animal models using the function `MCMCglmm`. The first model (`m1`) only includes the birth year of the gryphons as a random effect. The second model also includes the "animal" effect which is a random effect linked to the `A` matrix modeling the additive genetic effect calculated by the phenotypic resemblance across relatives (as derived from the pedigree). Note the use of `ANIMAL` as well as `ANIMAL` being listed in the `ginverse` argument signalling that the levels occurring in the random effect `ANIMAL` are found in the `invA` matrix of genetic relationships between individuals

```
#set to factors
gryphondata$ANIMAL<-as.factor(gryphondata$ANIMAL)
gryphondata$MOTHER<-as.factor(gryphondata$MOTHER)
gryphondata$BYEAR<-as.factor(gryphondata$BYEAR)
gryphondata$SEX<-as.factor(gryphondata$SEX)
#run models
m1<-MCMCglmm(BWT~1,random=~BYEAR, data=gryphondata, verbose=FALSE)
summary(m1)
m2<-MCMCglmm(BWT~1,random=~ANIMAL+BYEAR, ginverse=list(ANIMAL=Ainv),data=gryphondata, verbose=FALSE)
summary(m2)
```

In the above, we do not specify a prior, but let MCMCglmm automatically construct priors as well as burn-in, thinning interval and length of the iterations to run. In general, specifying these yourself (especially for publication-quality runs) is a good idea). The  [MCMCglmm course notes](https://cran.r-project.org/web/packages/MCMCglmm/vignettes/CourseNotes.pdf) present a good overview of priors and diagnostic model checks.  
The output of the second model looks like this:

```
> summary(m2)

 Iterations = 3001:12991
 Thinning interval  = 10
 Sample size  = 1000 

 DIC: 3729.677 

 G-structure:  ~ANIMAL

       post.mean l-95% CI u-95% CI eff.samp
ANIMAL     2.808    1.876     3.78    197.4

               ~BYEAR

      post.mean l-95% CI u-95% CI eff.samp
BYEAR      1.31   0.6906    2.146     1054

 R-structure:  ~units

      post.mean l-95% CI u-95% CI eff.samp
units     3.013    2.272    3.816    218.4

 Location effects: BWT ~ 1 

            post.mean l-95% CI u-95% CI eff.samp  pMCMC    
(Intercept)     7.682    7.234    8.137     1000 <0.001 ***
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```
`MCMCglmm` produces as summary the mean and credible interval for the additive genetic variance in BWT (`ANIMAL`), the variance between birth years (`BYEAR`) and the residuals (termed "units"). In addition, the fixed effects are reported with a probability of the posteriors including zero (`pMCMC`).  
`MCMCglmm` allows to plot the posteriors of the model using `plot()` producing both the trace of and a smoothed density plot. We here the variance components (`VCV`) of the object `m2 `produced by `MCMCglmm`

```
plot(m2$VCV)
``` 

![Trace and density plot of posteriors of MCMCglmm model m2](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/blob/master/figures/m2_output.png)

The posteriors can be used directly to calculate the phenotypic variance  (sum of all variance components). `m2$VCV` hold the posterior values for each of the variance components column wise. We can thus first define a new mcmc object for the posteriors of the sum of these variance components (which is the phenotypic variance) and use MCMCglmm built-in functions to calculate the posterior mode and Highest Posterior Density Interval, which are the point estimate and 95% credible interval respectively. 
 
```
#calculate posterior mode of phenotypic variance 
V.pheno.m1=as.mcmc(rowSums(m2$VCV))
posterior.mode(V.pheno.m1)
#and its 95% CRI
HPDinterval(V.pheno.m1)
```
Similarly, we can now calculate functions of variance components using the full posterior distributions
```
#calculate proportions (point estimates)
posterior.mode(m2$VCV/V.pheno.m2)
#calculate 95% CRI
HPDinterval(m2$VCV/V.pheno.m2
```
which returns
```
>#calculate proportions (point estimates)
   ANIMAL     BYEAR     units 
0.4042099 0.1813447 0.4411475 
>#calculate 95% CRI
           lower     upper
ANIMAL 0.2774152 0.5305061
BYEAR  0.1026327 0.2691785
units  0.3116873 0.5461652
attr(,"Probability")
[1] 0.95
```
Thus, the heritability is estimated at approximately 40%, lying with 95% probability between 0.277 and 0.530, and proportions with 95% CRI are also given for the other components.

### multivariate mixed model
We now want to implement a multivariate model for the traits `BWT`and `TARSUS` and we want to infer covariance matrices for the additive genetic (`ANIMAL`) and birth year (`BYEAR`) levels. This is done as follows:

```
m.biv.gen<-MCMCglmm(cbind(BWT,TARSUS)~trait,random=~us(trait):ANIMAL+us(trait):BYEAR, ginverse=list(ANIMAL=Ainv),rcov = ~ us(trait):units,family=c("gaussian","gaussian"),data=gryphondata)
summary(m.biv.gen)
```
where `us(trait)` specifies an unstructured covariance matrix of the same dimension as the number of traits considered (here 2 x 2). Thus, the model above specifies unstructured covariance matrices on all levels (additive genetic, birth-year and residuals). Trait-specific means are also included by fitting trait as fixed effect. Again, we did not here specify the priors but in general it is a good idea to specify priors.   
The summary output produces, among others, the full list of the variances and covariances

```
> summary(m.biv.gen)

 Iterations = 3001:12991
 Thinning interval  = 10
 Sample size  = 1000 

 DIC: 7590.671 

 G-structure:  ~us(trait):ANIMAL

                               post.mean l-95% CI u-95% CI eff.samp
traitBWT:traitBWT.ANIMAL           2.843   1.8959    3.875   150.24
traitTARSUS:traitBWT.ANIMAL        2.243   0.3671    4.267    92.64
traitBWT:traitTARSUS.ANIMAL        2.243   0.3671    4.267    92.64
traitTARSUS:traitTARSUS.ANIMAL    11.509   6.7219   17.625    85.09

               ~us(trait):BYEAR

                              post.mean l-95% CI u-95% CI eff.samp
traitBWT:traitBWT.BYEAR          1.3605   0.5928    2.163     1000
traitTARSUS:traitBWT.BYEAR       0.1569  -0.7890    1.246     1000
traitBWT:traitTARSUS.BYEAR       0.1569  -0.7890    1.246     1000
traitTARSUS:traitTARSUS.BYEAR    3.3401   1.3153    5.871     1000

 R-structure:  ~us(trait):units

                              post.mean l-95% CI u-95% CI eff.samp
traitBWT:traitBWT.units           3.017    2.092    3.742    180.5
traitTARSUS:traitBWT.units        3.329    1.687    4.945    114.1
traitBWT:traitTARSUS.units        3.329    1.687    4.945    114.1
traitTARSUS:traitTARSUS.units    15.445   10.160   19.695    107.0

 Location effects: cbind(BWT, TARSUS) ~ trait 

            post.mean l-95% CI u-95% CI eff.samp  pMCMC    
(Intercept)     7.697    7.299    8.239   1000.0 <0.001 ***
traitTARSUS    12.871   12.025   13.893    823.9 <0.001 ***
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

```

We can use the `MCMCglmm` function `posterior.cor()` to convert the posterior (co)variance components to posteriors of the correlation. To this end, we need to identify the columns holding the posteriors (varX covXY, covYX, varY). The following output illustrates the principle 

```
> #genetic correlations
> colnames(m.biv.gen$VCV) #to see where the genetic covariance matrix elements are -> 1:4
 [1] "traitBWT:traitBWT.ANIMAL"       "traitTARSUS:traitBWT.ANIMAL"    "traitBWT:traitTARSUS.ANIMAL"    "traitTARSUS:traitTARSUS.ANIMAL" "traitBWT:traitBWT.BYEAR"       
 [6] "traitTARSUS:traitBWT.BYEAR"     "traitBWT:traitTARSUS.BYEAR"     "traitTARSUS:traitTARSUS.BYEAR"  "traitBWT:traitBWT.units"        "traitTARSUS:traitBWT.units"    
[11] "traitBWT:traitTARSUS.units"     "traitTARSUS:traitTARSUS.units" 
> #mode and 95% CRI
> posterior.mode(posterior.cor(m.biv.gen$VCV[,1:4]))[2]
     var2 
0.3838272 
> HPDinterval(posterior.cor(m.biv.gen$VCV[,1:4]))[2,]
    lower     upper 
0.1069089 0.6207100 
> #birth year correlations -> 5:8
> #mode and 95% CRI
> posterior.mode(posterior.cor(m.biv.gen$VCV[,5:8]))[2]
       var2 
0.007959659 
> HPDinterval(posterior.cor(m.biv.gen$VCV[,5:8]))[2,]
     lower      upper 
-0.3228114  0.5180920 
> #residual correlations -> 9:12
> #mode and 95% CRI
> posterior.mode(posterior.cor(m.biv.gen$VCV[,9:12]))[2]
     var2 
0.5121564 
> HPDinterval(posterior.cor(m.biv.gen$VCV[,9:12]))[2,]
    lower     upper 
0.3158298 0.6487439 
```
Gryphons thus have a positive genetic correlation between `TARS` and `BWT`, but gryphons born in a certain year producing - say - a large value in `TARS` do not also have a large value for `BWT`. 


Overall, there is a clear positive phenotypic correlation between these traits. Again, getting the phenotypic covariance matrix requires adding the posteriors for the variance components. The following output illustrates the principle
```
> #phenotypic correlation
> d=seq(from=1,to=9,by=4)
> VCV.Vp<-as.mcmc(cbind(rowSums(m.biv.gen$VCV[,d]),rowSums(m.biv.gen$VCV[,1+d]),rowSums(m.biv.gen$VCV[,2+d]),rowSums(m.biv.gen$VCV[,3+d])))
> posterior.mode(posterior.cor(VCV.Vp))[2]
     var2 
0.4010123 
> HPDinterval(posterior.cor(VCV.Vp))[2,]
    lower     upper 
0.2933724 0.4646955 
```



## organisational level 3
### Replicated measures taken on the level of the subject, typically individual

For this example, we use the simulated data illustrated at the [home page](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/home) of this wiki. Here, the between-subject covariance was positive, but a low (slighty negative) residual covariance meant that at the phenotypic level there was no appreciable covariance. sommer can analyse this data in a multivariate mixed model. The data from one realisation is stored in the data.frame `df.z` in the `.RData` file (see [before getting started](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/wiki/sommer#before-getting-started). 
For this particular dataset, we need to first specify priors. 
```
# model needs priors
phen.var<-apply(df.z[,c("z1","z2")],2,function(m) var(m,na.rm=T))
#phenotypic variance divided 80% residual and 20% between-subject as prior, uninformative
prior.biv<-list(R=list(V=diag(2)*phen.var*0.8, nu=2), G=list(G1=list(V=diag(2)*0.2*phen.var, nu=2)))
```
The above specifies uninformative priors where most weight is divided such that 20% of the variance in each trait is placed on the between-subject level and the remaining on the residual variance. As always in Bayesian analysis, one needs to verify that prior specifications do not determine the result by evaluating the sensitivity of inferences to different priors.  
To run the bivariate mixed model and investigate briefly its output, we specify   
```
m.biv<-MCMCglmm(cbind(z1,z2)~trait-1,random=~us(trait):ID, rcov=~us(trait):units, family=c("gaussian","gaussian"),data=df.z, prior=prior.biv)
summary(m.biv)
plot(m.biv$VCV)
``` 
This model uses default setting for the number of iterations, thinning and burn-in. These default settings are unliekly to be sufficient for publication-quality analyses, see please consult the extensive documentation in `MCMCglmmm` for further details. Model specified has `us(trait)` which tells that we fit an unstructured covariance matrix of the same dimension as the number of traits (response variables), thus 2 x 2 in this case. `summary` produces the output  

```
 Iterations = 3001:12991
 Thinning interval  = 10
 Sample size  = 1000 

 DIC: 3804.39 

 G-structure:  ~us(trait):ID

                   post.mean l-95% CI u-95% CI eff.samp
traitz1:traitz1.ID     2.450   1.3339    3.559    514.2
traitz2:traitz1.ID     1.348   0.5831    2.276    632.1
traitz1:traitz2.ID     1.348   0.5831    2.276    632.1
traitz2:traitz2.ID     3.005   1.7985    4.149    706.3

 R-structure:  ~us(trait):units

                      post.mean l-95% CI u-95% CI eff.samp
traitz1:traitz1.units    5.8252    4.699   6.9218    609.2
traitz2:traitz1.units   -0.4581   -1.208   0.3798    861.6
traitz1:traitz2.units   -0.4581   -1.208   0.3798    861.6
traitz2:traitz2.units    5.0721    4.095   6.1313    712.7

 Location effects: cbind(z1, z2) ~ trait - 1 

        post.mean l-95% CI u-95% CI eff.samp pMCMC
traitz1   0.05991 -0.23389  0.39221     1000 0.704
traitz2   0.08230 -0.21253  0.43893     1000 0.630
```
The posterior mean and 95% credible intervals are provided for the inferred variances and covariances given in the order  
* varX
* covXY
* covYX
* varY
For the fixed effect, also a probability that the posteriors encompass zero (pMCMC) is provided as a statistical test.  
Figures produced show the trace as well as density curves of the inferred (co)variances

![Plot of the posteriors for between-subject (co)variances](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/blob/master/figures/PosteriorsO3_ID.png)
![Plot of the posteriors for residual (co)variances](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/blob/master/figures/PosteriorsO3_Res.png)

From the above, we infer that between-subject covariance is positive (95% CRI does not include zero), whereas the residual covariance is approximately zero. We can use the `MCMCglmm` functions `posterior.mode()` and `posterior.cor()` to calculate the expected point value of the correlations and their 95% CRI
```
#correlation between-indivudual level
posterior.mode(posterior.cor(m.biv$VCV[,1:4]))[2]
HPDinterval(posterior.cor(m.biv$VCV[,1:4]))[2,]
# residual level correlation
posterior.mode(posterior.cor(m.biv$VCV[,5:8]))[2]
HPDinterval(posterior.cor(m.biv$VCV[,5:8]))[2,]
```
which produces
```
> posterior.mode(posterior.cor(m.biv$VCV[,1:4]))[2]
     var2 
0.4690598 
> HPDinterval(posterior.cor(m.biv$VCV[,1:4]))[2,]
    lower     upper 
0.2350995 0.8211653 
> posterior.mode(posterior.cor(m.biv$VCV[,5:8]))[2]
       var2 
-0.08466602 
> HPDinterval(posterior.cor(m.biv$VCV[,5:8]))[2,]
      lower       upper 
-0.21815021  0.06397825 
```
We can further use the posteriors to infer the phenotypic (co)variances by summing up the (co)variances on the hierarchically lower levels
```
# phenotypic level (co)variances
posterior.mode((m.biv$VCV[,1:4]+m.biv$VCV[,5:8]))
HPDinterval((m.biv$VCV[,1:4]+m.biv$VCV[,5:8]))
# correlation
posterior.mode(posterior.cor(m.biv$VCV[,1:4]+m.biv$VCV[,5:8]))[2]
HPDinterval(posterior.cor(m.biv$VCV[,1:4]+m.biv$VCV[,5:8]))[2,]
``` 
which produces
```
> # phenotypiclevel (co)variances
> posterior.mode((m.biv$VCV[,1:4]+m.biv$VCV[,5:8]))
traitz1:traitz1.ID traitz2:traitz1.ID traitz1:traitz2.ID traitz2:traitz2.ID 
         8.0621330          0.7651253          0.7651253          8.0795150 
> HPDinterval((m.biv$VCV[,1:4]+m.biv$VCV[,5:8]))
                        lower    upper
traitz1:traitz1.ID 7.05965242 9.364844
traitz2:traitz1.ID 0.02566574 1.761108
traitz1:traitz2.ID 0.02566574 1.761108
traitz2:traitz2.ID 6.88554994 9.204527
attr(,"Probability")
[1] 0.95
> # correlation
> posterior.mode(posterior.cor(m.biv$VCV[,1:4]+m.biv$VCV[,5:8]))[2]
     var2 
0.0930777 
> HPDinterval(posterior.cor(m.biv$VCV[,1:4]+m.biv$VCV[,5:8]))[2,]
      lower       upper 
0.003114829 0.208681216 
```
The multivariate mixed model has thus captured the positive and reasonably large between-subject correlation, the low residual correlation and the low resulting phenotypic correlation which was simulated.  
The `pin()` function works on all kinds of functions of variance components. We may be interested in the phenotpyic (co)variances, which are calculated as the sum of the inferred components and are thus - importantly - conditional upon the fixed effects. In other words, if fixed effects explain much of the variance in the raw data, phenotypic variance conditional upon fixed effects will be smaller. Also comparison of REML-inferred variance components across models must be interpreted carefully. 


## organisational level 4
### Phylogenetic analyses

We consider an example based on data from supplement of [Adams (2008)](http://onlinelibrary.wiley.com/doi/10.1111/j.1558-5646.2007.00314.x/full).
In the .RData file these supplementary files are stored in objects `Adams.data` and `phylo.nexus.adams` where the latter object is phylogenetic tree in `ape` format. sommer does not include functions to converts and fit a phylogeney, but the package is flexible in allowing user-defined relationship matrices to be included in models. We thus need to construct the relationship matrix for the phylogeny considered.

[Hadfield & Nakagawa (2010)](http://onlinelibrary.wiley.com/doi/10.1111/j.1420-9101.2009.01915.x/abstract) note that in a phylogenetic context the equivalent matrix to the A matrix in animal models is equal in dimension to the number of species at the tips of the phylogeny. The elements Aij in the A matrix are equal to the length of the path from the most recent common ancestor of species i and j to the root of the phylogeny. Generally, the length of the path from the tips to the root of the phylogeny is scaled to unity so that the matrix is the correlation matrix with all the diagonal elements being 1. Hadfield & Nakagawa focus on methdology to construct the inverse of the phylogenetic relationship matrix.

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

`sommer` does not have the capacity for including weights in the mixed models. Hence, `sommer` cannot at present be used for meta-analytical models. `sommer` can therefore fit the basic phylogenetic model specified by [Lynch (1991)](http://onlinelibrary.wiley.com/doi/10.1111/j.1558-5646.1991.tb04375.x/full) and [Pagel (1999)](https://www.nature.com/nature/journal/v401/n6756/full/401877a0.html).  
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



