# Welcome to the Multivariate Mixed Models in R wiki!

This wiki is associated with the article "Multivariate mixed models: making inference and implementation in R" by Jon E. Brommer, Barbara Class and Giovanny E. Covarrubias-Pazaran

## What are multivariate mixed models?

Multivariate mixed models have
1. multiple response variables
1. both one or more fixed effect (including intercept) and one or more random effects
1. random effects are zero-mean deviations from the overall fixed-effect mean and the response variables may or may not covary for each random effect
1. typically random effects represent different hierarchical levels, thereby partitioning the variances and covariances that are conditional on the fixed effects into its constituent parts 


## Use of multivariate mixed models

The analyst's main interest when implementing multivariate mixed models is to infer the variances and covariance associated to the random effect(s). Thus, the random effect part of the model, and especially the partitioning of these (co)variances is focal to most multivariate mixed models applications in a variety of fields. Such partitioning is interesting because variances and covariances need not align on the different random-effect levels.

## An example using equations 

Suppose we have measured traits _z1_ and _z2_ on a number of subjects _i_ (_i_ = 1,2, .., _n_) two times per subject during two trials _t_ (_t_ = 1,2). We now assume each subject has a subject-specific value _s_ for traits 1 and 2, but also a residual (error) value each time the trait is measured on a subject, such that

_z1_(i,t) = _s1_(i) + _e1_(i,t)    
_z2_(i,t) = _s2_(i) + _e2_(i,t)

The variance-covariance matrix for _z_1 and _z_2 can now be partitioned. To see this, we can write V for variance and C for covariance 

V(_z1_) = V(_s1_) + V(_e1_)   
V(_z2_) = V(_s2_) + V(_e2_)

C(_z1_,_z2_) = C(_s1_,_s2_) + C(_s1_,_e2_) + C(_e1_,_e2_) + C(_s2_,_e1_)  
             = C(_s1_,_s2_) + 0 + C(_e1_,_e2_) + 0

where C(_s1_,_e2_) and C(_s2_,_e1_) are zero because the residual error for one trait does not covary with the subject-specific value of another trait

The above thus assumes that values for _s_ and the values for _e_ are drawn from two multivariate (in this case bivariate) normal distributions, each having a covariance matrix specific to either _s_ or _e_.

## example illustrated 

[R script](https://github.com/JonBrommer/Multivariate-Mixed-Models-in-R/blob/master/example1)

![different levels](https://www.utu.fi/en/units/sci/units/biology/research/projects/verg/PublishingImages/figureWikiCorrDifferentLEvels.png)


