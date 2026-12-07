################################################################################
################################################################################
### file checkEffects.R
################################################################################
################################################################################


################################################################################
### Procedure used for checking:
### use an internally available data set (two waves) without missings.
### See if estimation with default algorithm will converge,
### and check the target statistic.
### Note: this does not check the effect itself, only the statistic.
### Checks of later effects are appended at the end.
################################################################################

# library(RSiena)

################################################################################
### check from.w.ind
################################################################################

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mynet3 <- as_dependent_rsiena(array(c(s503, s501), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet1, mynet2, mynet3)
mymodel <- make_specification(mydata)

mymodel <- set_effect(mymodel, from.w.ind, depvar="mynet2", covar1="mynet1",
             covar2="mynet1")
alg_alg <- set_algorithm_saom(seed=1234)
ans2  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg)
ans2
ans2$targets

tp <- s501 %*% t(s501)
diag(s501) <- 0
outd <- diag(rowSums(s501))
ind <- diag(colSums(s501))
tpw <- s501 %*% outd %*% t(s501)
tpw2 <- s501 %*% ind %*% t(s501)
diag(tpw) <- 0
diag(tpw2) <- 0
sum(tpw*s503)
sum(tpw2*s503) # OK

(mymodel <- set_effect(mymodel, from.w.ind, depvar="mynet2", covar1="mynet1",
             covar2="mynet1", parameter=2))
alg_alg <- set_algorithm_saom(seed=1234)
ans2  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg)
ans2
ans2$targets
ind3 <- diag(sqrt(colSums(s501)))
tpw3 <- s501 %*% ind3 %*% t(s501)
diag(tpw3) <- 0
sum(tpw3*s503) # OK

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, from.w.ind, depvar="mynet2", covar1="mynet1",
             covar2="mynet1", parameter=-1))
alg_alg <- set_algorithm_saom(seed=1234)
(ans2  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans2$targets
ind3 <- diag(1/(colSums(s501) + 1))
tpw3 <- s501 %*% ind3 %*% t(s501)
diag(tpw3) <- 0
sum(tpw3*s503) # OK

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, from.w.ind, depvar="mynet2", covar1="mynet1",
             covar2="mynet3", parameter=-1))
alg_alg <- set_algorithm_saom(seed=1234)
(ans3  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans3$targets
ind3 <- diag(1/(colSums(s503) + 1))
tpw3 <- s501 %*% ind3 %*% t(s501)
diag(tpw3) <- 0
sum(tpw3*s503) # OK

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, from.w.ind, depvar="mynet2", covar1="mynet1",
             covar2="mynet3", parameter=1))
alg_alg <- set_algorithm_saom(seed=1234)
(ans3  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans3$targets
ind3 <- diag(colSums(s503))
tpw3 <- s501 %*% ind3 %*% t(s501)
diag(tpw3) <- 0
sum(tpw3*s503) # OK

################################################################################
### check transtripX
################################################################################

mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))

# construct actor covariate
(five <- rep(1:5,10))
five <- as_covariate_rsiena(five, centered=FALSE)

mydata <- make_data_rsiena(mynet, five)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, transTrip)
mymodel <- set_effect(mymodel, transTripX, covar1="five")
mymodel
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(s502)
sum(s502*t(s502))
twop <- s502 %*% s502
diag(twop) <- 0
sum(twop*s502) # OK
twopc <- s502 %*% diag(rep(1:5,10)) %*% (s502)
diag(twopc) <- 0
sum(twopc*s502) # OK

################################################################################
### check homXTransTrip, homXTransRecTrip
################################################################################

mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))

# construct actor covariate
(two <- rep(1:2,25))
two <- as_covariate_rsiena(two, centered=FALSE)

mydata <- make_data_rsiena(mynet, two)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, transTrip)
mymodel <- set_effect(mymodel, homXTransTrip, covar1="two")
mymodel
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(s502)
sum(s502*t(s502))
twop <- s502 %*% s502
diag(twop) <- 0
sum(twop*s502) # OK

eq <- 1*outer(two, two, "==") # same two
twop.eq <- (s502*eq) %*% s502
tt.eq <- s502 * eq * twop.eq
sum(tt.eq) # OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, transRecTrip)
mymodel <- set_effect(mymodel, homXTransRecTrip, covar1="two")
mymodel
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(s502)
sum(s502*t(s502))
twop <- s502 %*% s502
diag(twop) <- 0
sum(twop*(s502 * t(s502))) # OK

eq <- 1*outer(two, two, "==") # same two
twop.eq <- (s502*eq) %*% s502
tt.eq.r <- s502 * t(s502) * eq * twop.eq
sum(tt.eq.r) # OK

################################################################################
### check to, toU
################################################################################



advice <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
trust <- as_dependent_rsiena(array(c(s503, s501), dim=c(50, 50, 2)))
# dyadic covariate
suppressWarnings(mat <- matrix(c(0,1,0,0,4,0,2,0,0), 50,50))
dcov <- as_covariate_rsiena(mat, type='oneMode', centered=FALSE)
mydata <- make_data_rsiena(advice,trust,dcov)

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, to, depvar="trust", covar1="advice")
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(myans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
myans$targets

# for to effect:
# W=advice , X=trust
WX <- s501 %*% s501
diag(WX) <- 0
WXX <- WX * s501
sum(diag(WXX)) # 0 OK
sum(WXX) # 86 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, to, depvar="trust", covar1="advice", parameter=2)
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(myans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
myans$targets

# for to effect, parameter=2:
# W=advice , X=trust
WX <- s501 %*% s501
diag(WX) <- 0
SWXX <- sqrt(WX) * s501
sum(diag(SWXX)) # 0 OK
sum(SWXX) # 78.38478 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, to, depvar="trust", covar1="advice", parameter=3)
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(myans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
myans$targets

# for to effect, parameter=3:
# W=advice , X=trust
WX <- s501 %*% s501
diag(WX) <- 0
tWXX <- 1*(WX >= 1) * s501
sum(diag(tWXX)) # 0 OK
sum(tWXX) # 73 OK

# toU effect

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, toU, depvar="trust", covar1="advice",
             covar2="dcov")
alg_alg <- set_algorithm_saom(seed=123)
(myans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
myans$targets # 115 116  70 133 113  78  90


# for toU effect:
# W=advice, X=trust, U=dcov
WUX <- (dcov*s501) %*% s501
diag(WUX) <- 0
WUXX <- WUX * s501
sum(diag(WUXX)) # 0 OK
sum(WUXX) # 90 OK

# now for two-mode


senders <- as_nodeset_rsiena(50, nodeSetName="senders")
recipients <- as_nodeset_rsiena(30, nodeSetName="recipients")

advice <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)), nodeSet="senders")
trust <- as_dependent_rsiena(array(c(s503[,1:30], s501[,1:30]), dim=c(50, 30, 2)),
                         type="bipartite", nodeSet=c("senders","recipients"),
                         allowOnly=FALSE)
# dyadic covariate
suppressWarnings(mat2 <- matrix(c(0,1,0,0,4,3,2,0,0), 50,50))
dcov2 <- as_covariate_rsiena(mat2, type='oneMode', centered=FALSE, nodeSet="senders")
(mydata2 <- make_data_rsiena(advice,trust,dcov2, nodeSets=list(senders,recipients)))


mymodel1 <- make_specification(mydata2)
mymodel1 <- set_effect(mymodel1, to, depvar="trust", covar1="advice")
(myans1  <- siena(data=mydata2, effects=mymodel1, control_algo=alg_alg))
myans1$targets # 115 116  70  89  68  48

# for to effect:
# W=advice , X=trust
WX <- s501 %*% s501[,1:30]
XWX <- s501[,1:30] * WX
sum(XWX)  # 48 OK

mymodel2 <- make_specification(mydata2)
mymodel2 <- set_effect(mymodel2, toU, depvar="trust", covar1="advice",
             covar2="dcov2")
(myans2  <- siena(data=mydata2, effects=mymodel2, control_algo=alg_alg))
myans2$targets # 115 116  70  89  68  80


# for toU effect:
# W=advice, X=trust, U=dcov2

WUX <- (s501 * (dcov2)) %*% s501[,1:30]
XWUX <- s501[,1:30] * WUX
sum(XWUX)  # 80 OK

rm(WX, XWX, WUX, XWUX)

# now without duplication of matrix use for to effect

s504 <- s501 * s502
advice <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
trust <- as_dependent_rsiena(array(c(s503, s504), dim=c(50, 50, 2)))
# dyadic covariate
suppressWarnings(mat <- matrix(c(0,1,0,0,7,0,2,0,0), 50,50))
dcov <- as_covariate_rsiena(mat, type='oneMode', centered=FALSE)
mydata <- make_data_rsiena(advice,trust,dcov)

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, to, depvar="trust", covar1="advice")
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(myans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
myans$targets

# for to effect:
# W=advice , X=trust
WX <- s501 %*% s504
diag(WX) <- 0
WXX <- WX * s504
sum(diag(WXX)) # 0 OK
sum(WXX) # 26 OK

################################################################################
### check toBack, MixedInXW
################################################################################

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s503, s502), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet1, mynet2)

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, list(mixedInXW, toBack), depvar="mynet2",
             covar1="mynet1")
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

# mixedInXW
twop <- (s502) %*% (s502)
sum(twop * s501) # 65 OK
# toBack
inst <- (s502) %*% t(s502)
sum(inst * s501) # 60 OK


mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, mixedInXW, depvar="mynet2", covar1="mynet1",
             parameter=2)
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# mixedInXW, parameter 2
mixos <- t(s502) %*% s501
sum(s502 * sqrt(mixos)) #  58.45997 OK

################################################################################
### check cl.XWX, cl.XWX1, cl.XWX2
################################################################################

advice <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
trust <- as_dependent_rsiena(array(c(s503, s501), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(advice,trust)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, cl.XWX, depvar="trust", covar1="advice")
alg_alg <- set_algorithm_saom(seed=123)
myans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg)
myans
myans$targets

# for cl.XWX effect:
XW <- s501 %*% s501
diag(XW) <- 0
XWX <- XW * s501
diag(XWX)
2*sum(XWX) # 172 OK

# for cl.XWX1 effect:
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, cl.XWX1, depvar="trust", covar1="advice")
alg_alg <- set_algorithm_saom(seed=123)
(myans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
myans$targets
sum(XWX) # 86 OK

# for cl.XWX2 effect:
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, cl.XWX2, depvar="trust", covar1="advice")
alg_alg <- set_algorithm_saom(seed=123)
(myans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
myans$targets
sum(XWX) # 86 OK

rm(XW, XWX)

################################################################################
### check avSim, totSim, avInSim, totInSim, avInSimPopAlt, totInSimPopAlt
################################################################################

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avSim, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=54321)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# linear shape and quadratic shape
(mbh <- mean(mybeh))
sum(mybeh[,,2] - mbh) # OK linear shape
sum((mybeh[,,2] - mbh)^2) # OK quadratic shape

# for avSim effect:
# behavior at wave 2:
zz <- mybeh[,,2]
rangez <- attr(mydata$depvars[[2]], 'range')
# similarity at wave 2:
simi2 <- outer(zz, zz, function(x,y){1 - abs(x-y)/rangez})
simi2 <- simi2 - attr(mydata$depvars[[2]], 'simMean')
diag(simi2) <- 0
divi <- function(a,b){ifelse(b==0, 0, a/b)}
outdeg <- rowSums(s502)
outdegs <- outer(outdeg, outdeg, function(x,y){divi(1,x)})
diag(outdegs) <- 0
sum(s502 * simi2*outdegs) # OK avSim
# This can also be calculated by pre-multiplication by a diagonal matrix:
sum(diag(divi(1,outdeg)) %*% s502 * simi2 ) # OK avSim

# totSim effect:
mymodel <- make_specification(mydata)
# It turns out that for this data set, to get an estimate for totSim
# you first have to include the outdeg effect.
mymodel <- set_effect(mymodel, outdeg, depvar="mybeh", covar1="mynet")
alg_alg <- set_algorithm_saom(seed=54321)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
mymodel <- set_effect(mymodel, totSim, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=54321)
(ans  <- siena(data=mydata, effects=mymodel, prevAns=ans, control_algo=alg_alg))
ans$targets
sum(s502 * simi2 ) # OK totSim
# Now try to get a model including totSim but without outdeg
mymodel <- set_effect(mymodel, outdeg, depvar="mybeh", covar1="mynet",
             include=FALSE)
alg_alg <- set_algorithm_saom(seed=54321)
(ans  <- siena(data=mydata, effects=mymodel, prevAns=ans, control_algo=alg_alg))
mymodel <- update_theta(mymodel, ans)
alg_alg <- set_algorithm_saom(seed=54321)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))

# for avSimPopAlt effect:
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avSimPopAlt, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=54321)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

indeg <- colSums(s502)
sum(diag(divi(1,outdeg)) %*% (s502 * simi2) %*% diag(indeg)) # avSimPopAlt OK

# for avSimPopEgo effect:
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avSimPopEgo, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=54321)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
indeg <- colSums(s502)
sum(diag(divi(indeg,outdeg)) %*% s502 * simi2 ) #  OK avSimPopEgo

# for totSimPopAlt effect:
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, totSimPopAlt, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=54321)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
indeg <- colSums(s502)
sum((s502 * simi2) %*% diag(indeg)) # avSimPopAlt OK

# for avInSim effect:
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avInSim, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=54321)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

indeg <- colSums(s502)
indegs <- outer(indeg, indeg, function(x,y){divi(1,x)})
diag(indegs) <- 0
sum(t(s502) * simi2*indegs) # OK avInSim
# alternative:
sum(diag(divi(1,indeg)) %*% t(s502) * simi2 ) # OK avInSim

# for avInSimPopAlt effect:
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avInSimPopAlt, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=54321)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(diag(divi(1,indeg)) %*% t(s502) * simi2  %*% diag(indeg)) # OK avInSimPopAlt

# for totInSim effect:
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, totInSim, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=54321)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(t(s502) * simi2 ) # OK totInSim

# for totInSimPopAlt effect:
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, totInSimPopAlt, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=54321)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum( t(s502) * simi2  %*% diag(indeg)) # OK totInSimPopAlt


################################################################################
### check avAttHigher, avAttLower, totAttHigher, totAttLower
################################################################################

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
# for avAttHigher effect:
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avAttHigher, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

# behavior at wave 2:
zz <- mybeh[,,2]
rangez <- attr(mydata$depvars[[2]], 'range')
# higher similarity at wave 2:
simim <- outer(zz, zz, function(x,y){1 - pmax(x-y,0)/rangez})
diag(simim) <- 0
divi <- function(a,b){ifelse(b==0, 0, a/b)}
outdeg <- rowSums(s502)
sum(diag(divi(1,outdeg)) %*% s502 * t(simim) ) # OK avAttHigher

# for avAttLower effect:
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avAttLower, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(diag(divi(1,outdeg)) %*% s502 * (simim) ) # OK avAttLower

# for totAttHigher effect:
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, totAttHigher, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(s502 * t(simim) ) # OK totAttHigher

# for totAttLower effect:
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, totAttLower, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(s502 * (simim) ) # OK totAttLower


################################################################################
### check crprodInActIntn
################################################################################

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s503, s502), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet1, mynet2)

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, crprodInActIntn, depvar="mynet2",
             covar1="mynet1")
mymodel

# for crprodInActIntn effect (parameter = 2):
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
ctr <- mean(c(colSums(s501), colSums(s502)))
sum(rowSums(s502 * s501) * (sqrt(colSums(s501)) - sqrt(ctr))) # -4.937096 OK

# for crprodInActIntn effect (parameter = 1):
mymodel <- set_effect(mymodel, crprodInActIntn, depvar="mynet2",
             covar1="mynet1", parameter=1)
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(rowSums(s502 * s501) * (colSums(s501) - ctr)) # -3.53 OK


################################################################################
### check rateX
################################################################################


mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mycov <- as_covariate_rsiena(s50s[,2])
mydata <- make_data_rsiena(mynet, mybeh, mycov)
mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, RateX, type="rate", depvar="mybeh",
             covar1="mycov"))
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(abs(mybeh[,,1]-mybeh[,,2])) # OK rate
mco <- mean(mycov)
sum((mycov-mco)*abs(mybeh[,,1]-mybeh[,,2])) # OK RateX

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, RateX, type="rate", depvar="mybeh",
             covar1="mybeh"))
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(abs(mybeh[,,1]-mybeh[,,2])) # OK rate
mbh <- mean(mybeh)
sum((mybeh[,,1])*abs(mybeh[,,1]-mybeh[,,2])) # OK RateX non-centered

################################################################################
### check totExposure and other diffusion effects
################################################################################


mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
sm1 <- 1*(s50s[,2] >= 2)
sm2 <- 1*(s50s[,3] >= 2)
sm2 <- pmax(sm1,sm2)
sm2[c(33,28,29,44)] <- 1
sminfl1 <- apply(s501,1,function(x){sum(x*sm1)})
table(sminfl1*((sm2-sm1))) # no values larger than 2.
sm1r <- sm1
sm1r[11] <- 0
table(sminfl1*((sm2-sm1r))) # one value larger than 2.
mybeh <- as_dependent_rsiena(cbind(sm1,sm2), type="behavior")
mybeh.r <- as_dependent_rsiena(cbind(sm1r,sm2), type="behavior")
mycov <- as_covariate_rsiena(s50a[,1])
(mydata <- make_data_rsiena(mynet, mybeh, mycov))
(mydata.r <- make_data_rsiena(mynet, mybeh.r, mycov))
# mydata.r for testing negative parameters


mymodel <- make_specification(mydata)
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.1)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
mymodel0 <- update_theta(mymodel, ans)

mymodel.r <- make_specification(mydata.r)
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.1)
(ans.r  <- siena(data=mydata.r, effects=mymodel.r, control_algo=alg_alg))
mymodel0.r <- update_theta(mymodel.r, ans.r)

mymodel <- set_effect(mymodel0, avExposure, type="rate", depvar="mybeh",
             covar1="mynet")
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.001)
(ans1  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans1$targets
sum(sm2-sm1) # OK rate

divi <- function(x,y){ifelse(y==0, 0, x/y)}
amean <- function(x,z){ifelse((sum(x)>0), sum(x*z)/sum(x), 0)}
eff <- apply(s501,1,function(x){amean(x,sm2)})
eff00 <- apply(s501,1,function(x){amean(x,sm1)})
sum((sm2-sm1)*eff) #  this is not the target statistic for avExposure
sum((sm2-sm1)*eff00) # OK  avExposure

(mymodel5 <- set_effect(mymodel0, avExposure, type="rate", depvar="mybeh",
             covar1="mynet", parameter=2))
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.001)
(ans5  <- siena(data=mydata, effects=mymodel5, prevAns=ans1,
             control_algo=alg_alg))
ans5$targets
eff3 <- apply(s501,1,function(x){sum(x*sm1)})
eff35 <- eff3
eff35[eff35==1] <- 0
outd <- rowSums(s501)
sum((sm2-sm1)*divi(eff35, outd)) #  OK avExposure p=2

(mymodel6.r <- set_effect(mymodel.r, avExposure, type="rate", depvar="mybeh.r",
             covar1="mynet", parameter=-2))
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.001)
(ans6.r  <- siena(data=mydata.r, effects=mymodel6.r, prevAns=ans5,
             control_algo=alg_alg))
ans6.r$targets
eff3.r <- apply(s501,1,function(x){sum(x*sm1r)})
eff56 <- eff3.r
eff56[eff56==1] <- 0
eff56[eff56>2] <- 2
sum((sm2-sm1r)*divi(eff56, outd)) #   OK avExposure p=-2

(mymodel2 <- set_effect(mymodel0, totExposure, type="rate", depvar="mybeh",
             covar1="mynet"))
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.001)
(ans2  <- siena(data=mydata, effects=mymodel2, control_algo=alg_alg))
ans2$targets
sum(sm2-sm1) # OK rate
eff3 <- apply(s501,1,function(x){sum(x*sm1)})
sum((sm2-sm1)*eff3) # OK totExposure

(mymodel3 <- set_effect(mymodel0, totExposure, type="rate", depvar="mybeh",
             covar1="mynet", parameter=2))
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.001)
(ans3  <- siena(data=mydata, effects=mymodel3, prevAns=ans2,
             control_algo=alg_alg))
ans3$targets
eff3 <- apply(s501,1,function(x){sum(x*sm1)})
eff32 <- eff3
eff32[eff32==1] <- 0
sum((sm2-sm1)*eff32) # OK totExposure p=2

(mymodel4.r <- set_effect(mymodel0.r, totExposure, type="rate",
             depvar="mybeh.r", covar1="mynet", parameter=-2))
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.001)
(ans4.r  <- siena(data=mydata.r, effects=mymodel4.r, prevAns=ans3,
             control_algo=alg_alg))
ans4.r$targets
eff3.r <- apply(s501,1,function(x){sum(x*sm1r)})
eff34.r <- eff3.r
eff34.r[eff34.r==1] <- 0
eff34.r[eff34.r>2] <- 2
sum((sm2-sm1r)*eff34.r) # OK totExposure p=-2

(mymodel6 <- set_effect(mymodel, infectIn, type="rate", depvar="mybeh",
             covar1="mynet"))
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.001)
(ans6  <- siena(data=mydata, effects=mymodel6, control_algo=alg_alg))
ans6$targets
ind <- colSums(s501)
eff3 <- apply(s501,1,function(x){sum(x*sm1)})
eff7 <- vapply(1:50, function(i){sum(s501[i,]*ind*sm1)}, FUN.VALUE=1)
sum((sm2-sm1)*eff7) #  OK infectIn

(mymodel7 <- set_effect(mymodel, infectIn, type="rate", depvar="mybeh",
             covar1="mynet", parameter=2))
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.001)
(ans7  <- siena(data=mydata, effects=mymodel7, prevAns=ans6,
             control_algo=alg_alg))
ans7$targets
eff72 <- eff7
eff72[eff3<2] <- 0
sum((sm2-sm1)*eff72) #  OK infectIn p=2

(mymodel8 <- set_effect(mymodel0, infectOut, type="rate", depvar="mybeh",
             covar1="mynet", parameter=2))
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.001)
(ans8  <- siena(data=mydata, effects=mymodel8, control_algo=alg_alg))
ans8$targets
outd <- rowSums(s501)
eff3 <- apply(s501,1,function(x){sum(x*sm1)})
eff8 <- vapply(1:50, function(i){sum(s501[i,]*outd*sm1)}, FUN.VALUE=1)
eff82 <- eff8
eff82[eff3<2] <- 0
sum((sm2-sm1)*eff82) #  OK infectOut p=2

(mymodel9 <- set_effect(mymodel0, infectCovar, type="rate", depvar="mybeh",
             covar1="mynet", covar2="mycov"))
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.001)
(ans9  <- siena(data=mydata, effects=mymodel9, control_algo=alg_alg))
ans9$targets
(mcm <- mean(mycov))
eff9 <- vapply(1:50, function(i){sum(s501[i,]*(mycov-mcm)*sm1)}, FUN.VALUE=1)
sum((sm2-sm1)*eff9) #   infectCovar OK

(mymodelA <- set_effect(mymodel.r, infectCovar, type="rate", depvar="mybeh.r",
             covar1="mynet", covar2="mycov", parameter=2))
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.001)
(ansA  <- siena(data=mydata.r, effects=mymodelA, prevAns=ans9,
             control_algo=alg_alg))
ansA$targets #
eff3 <- apply(s501,1,function(x){sum(x*sm1r)})
(mcm <- mean(mycov))
effA <- vapply(1:50, function(i){sum(s501[i,]*(mycov-mcm)*sm1r)}, FUN.VALUE=1)
effA2 <- effA
effA2[eff3==1] <- 0
sum((sm2-sm1r)*effA2) # OK infectCovar p=2

(mymodelB <- set_effect(mymodel0.r, susceptAvIn, type="rate", depvar="mybeh.r",
             covar1="mynet"))
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.001)
(ansB  <- siena(data=mydata.r, effects=mymodelB, control_algo=alg_alg))
ansB$targets
eff3 <- apply(s501,1,function(x){sum(x*sm1r)})
outd <- rowSums(s501)
sum((sm2-sm1r)*colSums(s501)*divi(eff3, outd)) #  OK susceptAvIn

(mymodelC <- set_effect(mymodel0.r, susceptAvIn, type="rate", depvar="mybeh.r",
             covar1="mynet", parameter=2))
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.001)
(ansC  <- siena(data=mydata.r, effects=mymodelC, prevAns=ansB,
             control_algo=alg_alg))
ansC$targets
eff35 <- eff3
eff35[eff3==1] <- 0
sum((sm2-sm1r)*colSums(s501)*divi(eff35, outd)) #  OK susceptAvIn p=2

(mymodelD <- set_effect(mymodel0.r, susceptAvIn, type="rate", depvar="mybeh.r",
             covar1="mynet", parameter=-2))
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.001)
(ansD  <- siena(data=mydata.r, effects=mymodelD, prevAns=ansC,
             control_algo=alg_alg))
ansD$targets
eff35[eff3>2] <- 2
outd <- rowSums(s501)
sum((sm2-sm1r)*colSums(s501)*divi(eff35, outd)) #  OK susceptAvIn p=-2

(mymodelE <- set_effect(mymodel0.r, susceptAvCovar, type="rate",
             depvar="mybeh.r", covar1="mynet", covar2="mycov", parameter=0))
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.001)
(ansE  <- siena(data=mydata.r, effects=mymodelE, control_algo=alg_alg))
ansE$targets
eff3 <- apply(s501,1,function(x){sum(x*sm1r)})
eff35 <- eff3
(mcm <- mean(mycov))
outd <- rowSums(s501)
sum((sm2-sm1r)*(mycov-mcm)*divi(eff35, outd)) # susceptAvCovar OK

(mymodelE1 <- set_effect(mymodel0.r, susceptAvCovar, type="rate",
             depvar="mybeh.r", covar1="mynet", covar2="mycov", parameter=2))
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.001)
(ansE1  <- siena(data=mydata.r, effects=mymodelE1, prevAns=ansE,
             control_algo=alg_alg))
ansE1$targets
eff35[eff3==1] <- 0
sum((sm2-sm1r)*(mycov-mcm)*divi(eff35, outd)) # susceptAvCovar p=2 OK.

(mymodelF <- set_effect(mymodel0.r, susceptAvCovar, type="rate",
             depvar="mybeh.r", covar1="mynet", covar2="mycov", parameter=-2))
alg_alg <- set_algorithm_saom(seed=1234, firstg=0.001)
(ansF  <- siena(data=mydata.r, effects=mymodelF, prevAns=ansE1,
             control_algo=alg_alg))
ansF$targets
eff35[eff3>2] <- 2
sum((sm2-sm1r)*(mycov-mcm)*divi(eff35, outd)) # susceptAvCovar p=-2 OK


################################################################################
### check outOutActIntn and outOutAvIntn
################################################################################

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet1, mynet2)

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, outOutActIntn, depvar="mynet1", covar1="mynet2",
             parameter=1)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(rowSums(s502)) # ok outdegree
sum(rowSums(s502 * t(s502))) # OK recip
(avdeg <- mean(rowSums(s502) + rowSums(s501))/2)
sum(rowSums(s502)* (s502 %*% (rowSums(s502) - avdeg))) # OK outOutActIntn

mymodel2 <- make_specification(mydata)
mymodel2 <- set_effect(mymodel2, outOutActIntn, depvar="mynet1",
             covar1="mynet2", parameter=2)
alg_alg <- set_algorithm_saom(seed=1234)
(ans2  <- siena(data=mydata, effects=mymodel2, control_algo=alg_alg))
ans2$targets
sum(rowSums(s502)* (s502 %*% (sqrt(rowSums(s502)) - sqrt(avdeg)))) # OK outOutActIntn p=2

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, outOutAvIntn, depvar="mynet1", covar1="mynet2",
             parameter=1)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
(avdeg <- mean(rowSums(s502) + rowSums(s501))/2)
sum((s502 %*% (rowSums(s502) - avdeg)) ) # OK outOutAvIntn, note that rowSums(s502) cancel

mymodel2 <- make_specification(mydata)
mymodel2 <- set_effect(mymodel2, outOutAvIntn, depvar="mynet1", covar1="mynet2",
             parameter=2)
alg_alg <- set_algorithm_saom(seed=1234)
(ans2  <- siena(data=mydata, effects=mymodel2, control_algo=alg_alg))
ans2$targets
sum( (s502 %*% (sqrt(rowSums(s502)) - sqrt(avdeg)))) # OK outOutAvIntn p=2


################################################################################
### check inRateInv and inRateLog
################################################################################


mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet)
mymodel <- make_specification(mydata)
effectsDocumentation(mymodel)
mymodel <- set_effect(mymodel, inRate, type="rate")
alg_alg <- set_algorithm_saom(cond=FALSE, seed=534, firstg=0.01)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
alg_alg <- set_algorithm_saom(cond=FALSE, seed=534, firstg=0.02)
(ans1  <- siena(data=mydata, effects=mymodel, prevAns=ans,
             control_algo=alg_alg))
ans$targets
sum(abs(s501-s502)) ## OK Rate
sum(colSums(s501)* rowSums(abs(s501-s502))) # OK inRate
sum(s502) ## OK density
sum(s502*t(s502)) ## OK recip

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, inRateInv, type="rate")
alg_alg <- set_algorithm_saom(cond=FALSE, seed=534)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(abs(s501-s502)) ## OK Rate
sum((1/(colSums(s501)+1))* rowSums(abs(s501-s502))) # OK inRateInv

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, inRateLog, type="rate")
alg_alg <- set_algorithm_saom(cond=FALSE, seed=534)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(abs(s501-s502)) ## OK Rate
sum((log(colSums(s501)+1))* rowSums(abs(s501-s502))) # OK inRateLog


################################################################################
### check absOutDiffIntn
################################################################################

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet1, mynet2)

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, absOutDiffIntn, depvar="mynet2", covar1="mynet1",
             parameter=1)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(rowSums(s503)) # OK outdegree
sum(rowSums(s503 * t(s503))) # OK recip
ad <- abs(outer(rowSums(s501),rowSums(s501),"-"))
sum(s503*ad) # OK absOutDiffIntn

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, absOutDiffIntn, depvar="mynet2", covar1="mynet1",
             parameter=2)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
ad2 <- abs(outer(sqrt(rowSums(s501)),sqrt(rowSums(s501)),"-"))
sum(s503*ad2) # OK absOutDiffIntn

################################################################################
### check recipRateInv and recipRateLog
################################################################################

mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet)
mymodel <- make_specification(mydata)
effectsDocumentation(mymodel)
mymodel <- set_effect(mymodel, recipRate, type="rate")
alg_alg <- set_algorithm_saom(cond=FALSE, seed=534, firstg=0.01)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
alg_alg <- set_algorithm_saom(cond=FALSE, seed=534, firstg=0.02)
(ans1  <- siena(data=mydata, effects=mymodel, prevAns=ans,
             control_algo=alg_alg))
ans$targets
sum(abs(s501-s502)) ## OK Rate
sum(colSums(s501*t(s501))* rowSums(abs(s501-s502))) # OK recipRate
sum(s502) ## OK density
sum(s502*t(s502)) ## OK recip

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, recipRateInv, type="rate")
alg_alg <- set_algorithm_saom(cond=FALSE, seed=534)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(abs(s501-s502)) ## OK Rate
sum((1/(colSums(s501*t(s501))+1))* rowSums(abs(s501-s502))) # OK recipRateInv

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, recipRateLog, type="rate")
alg_alg <- set_algorithm_saom(cond=FALSE, seed=534)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
alg_alg <- set_algorithm_saom(cond=FALSE, seed=534)
(ans  <- siena(data=mydata, effects=mymodel, prevAns=ans, control_algo=alg_alg))
ans$targets
sum(abs(s501-s502)) ## OK Rate
sum((log(colSums(s501*t(s501))+1))* rowSums(abs(s501-s502))) # OK recipRateLog

##########################################################################
### check  SimAllNear,SimAllFar
##########################################################################

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
z1 <- 1+.29*(1:50)
set.seed(143)
z2 <- z1 + rnorm(50) +0.2
z1 <- trunc(z1)
z2 <- trunc(z2)
table(z2-z1)
trunc(cbind(z1,z2))
z2 <- pmax(1,pmin(z2,15))
table(z2,z1)
mybeh <- as_dependent_rsiena(cbind(z1,z2), type="behavior") # range 1:15
(mydata <- make_data_rsiena(mynet, mybeh))
mymodel <- make_specification(mydata)
effectsDocumentation(mymodel)
# for SimAllNear effect:
(mymodel <- set_effect(mymodel, simAllNear, depvar="mybeh", parameter=2))
mymodel
alg_alg <- set_algorithm_saom(seed=514)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

(mbh <- mean(mybeh))
sum(abs(z2-z1)) # OK rate
sum((z2-mbh)) # OK linear
sum((z2-mbh)^2) # OK quad

aot <- abs(outer(z2,z2,"-"))
NN <- 1*(aot <= 2)
diag(NN) <- 0
sum(NN*(2-aot)) # OK simAllNear

# for SimAllFar effect:
mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, simAllFar, depvar="mybeh", parameter=4))
alg_alg <- set_algorithm_saom(seed=514, firstg=0.05, diagonalize=0.5)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

# p <- 4
aot <- abs(outer(z2,z2,"-"))
FF <- 1*(aot >= 4)
diag(FF) <- 0
sum(FF*(4-aot)) # OK simAllFar

################################################################################
### check avDegIntn
################################################################################

mynet1 <- as_dependent_rsiena(array(c(s501, s502, s503), dim=c(50, 50, 3)))
mynet2 <- as_dependent_rsiena(array(c(s503, s502, s501), dim=c(50, 50, 3)))
(mydata <- make_data_rsiena(mynet1, mynet2))

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, avDegIntn, depvar="mynet2", covar1="mynet1"))
alg_alg <- set_algorithm_saom(seed=514)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
alg_alg <- set_algorithm_saom(seed=514)
(ans  <- siena(data=mydata, effects=mymodel, prevAns=ans, control_algo=alg_alg))
# convergence is very slow, which is natural for this effect with only 3 waves
ans$targets
################################################################################
### check avDeg
################################################################################

mynet <- as_dependent_rsiena(array(c(s501, s502, s503), dim=c(50, 50, 3)))
(mydata <- make_data_rsiena(mynet))

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, avDeg))
alg_alg <- set_algorithm_saom(seed=514, diagonalize=0.6)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
alg_alg <- set_algorithm_saom(seed=514, diagonalize=0.6)
(ans  <- siena(data=mydata, effects=mymodel, prevAns=ans, control_algo=alg_alg))
# convergence is very slow, which is natural for this effect with only 3 waves
ans$targets

(ad2 <- sum(s502)/50)
(ad3 <- sum(s503)/50)
p <- 2
sum((ad2-p)*s502 + (ad3-p)*s503) # OK avDeg

sum(s502 + s501) # OK density
sum(s502*t(s502) + s501*t(s501)) # OK recip
(ad1 <- sum(s501)/50)
(ad2 <- sum(s502)/50)
p <- 2
sum((ad1-p)*s502 + (ad2-p)*s501) # OK avDegIntn

################################################################################
### check avDeg
################################################################################

mynet <- as_dependent_rsiena(array(c(s501, s502, s503, s502, s501), dim=c(50, 50, 5)))
(mydata <- make_data_rsiena(mynet))

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, avDeg))
alg_alg <- set_algorithm_saom(seed=514, nsub=5, diagonalize=0.6)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
alg_alg <- set_algorithm_saom(seed=514, nsub=5, diagonalize=0.6)
(ans  <- siena(data=mydata, effects=mymodel, prevAns=ans, control_algo=alg_alg))
alg_alg <- set_algorithm_saom(seed=514, nsub=5, diagonalize=0.6)
(ans  <- siena(data=mydata, effects=mymodel, prevAns=ans, control_algo=alg_alg))
# convergence is very slow, which is natural for this effect with only 5 waves
ans$targets

(ad2 <- sum(s502)/50)
(ad3 <- sum(s503)/50)
(ad1 <- sum(s501)/50)
p <- 2
sum(2*(ad2-p)*s502 + (ad3-p)*s503 + (ad1-p)*s501) # OK avDeg

mymodel <- set_effect(mymodel, density, initialValue=ans$theta[1], fix=TRUE,
             test=TRUE)
mymodel <- set_effect(mymodel, recip, initialValue=ans$theta[2], fix=TRUE,
             test=TRUE)
alg_alg <- set_algorithm_saom(seed=514, nsub=5, diagonalize=0.6)
(ans1  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
mymodel$fix <- FALSE
mymodel$test <- FALSE
alg_alg <- set_algorithm_saom(seed=514, nsub=5, diagonalize=0.6)
(ans2  <- siena(data=mydata, effects=mymodel, prevAns=ans1,
             control_algo=alg_alg))
alg_alg <- set_algorithm_saom(seed=514, nsub=5, diagonalize=0.6)
(ans3  <- siena(data=mydata, effects=mymodel, prevAns=ans2,
             control_algo=alg_alg))

################################################################################
### check sharedTo
################################################################################

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet1, mynet2)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sharedTo, depvar="mynet2", covar1="mynet1",
             parameter=1)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115 116  70 106 122  90 154
intwostars1 <- (s501) %*% t(s501)
intwostars3 <- (s503) %*% t(s503)
diag(intwostars1) <- 0
diag(intwostars3) <- 0
sum(intwostars1 * intwostars3) # 154 OK

###
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sharedTo, depvar="mynet2", covar1="mynet1",
             parameter=2)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115 116  70 106 122  90 139.7484
sum(sqrt(intwostars1) * intwostars3) # 139.7484 OK

###
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sharedTo, depvar="mynet2", covar1="mynet1",
             parameter=3)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115 116  70 106 122  90 122.3959
n <- 50
intwostars2 <- (s502) %*% t(s502)
diag(intwostars2) <- 0
(cc <- (n/(2*(n-1)))*mean(intwostars1 + intwostars2))
sum((intwostars1-cc) * intwostars3) # 122.3959  OK

###
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sharedTo, depvar="mynet2", covar1="mynet1",
             parameter=4)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115 116  70 106 122  90 44.01341
sum((sqrt(intwostars1)-sqrt(cc)) * intwostars3) # 44.01341 OK

################################################################################
### check totInAltW, avInAltW, totWInAlt, avWInAlt
################################################################################

beh2 <- s50a[,2] - mean(s50a[,1:2])
set.seed(123)
dcova <- matrix(runif(2500),50,50)
s3 <- dcova
diag(s3) <- NA
dcov_c <- dcova - mean(s3,na.rm = TRUE)

mynet <- as_dependent_rsiena(array(c(s501, s502), dim = c(50, 50, 2)))
beh <- as_dependent_rsiena(s50a[,1:2],type = 'behavior')
dcov <- as_covariate_rsiena(dcova, type='oneMode')
mydata <- make_data_rsiena(mynet,dcov,beh)

# avInAltW p1
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avInAltW, depvar="beh", covar1="mynet",
             covar2="dcov", parameter=1)
alg_alg <- set_algorithm_saom(seed=1234)
(ans1  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans1$targets

(mbh <- mean(beh))
divi <- function(a,b){ifelse(b==0, 0, a/b)}
mdc <- attr(mydata$dycCovars[[1]],'mean')
avinwalt <-  divi( ((dcova - mdc)*t(s501)) %*% (beh[,,2] - mbh), colSums(s501))
sum( (beh[,,2] - mbh) * avinwalt ) # avInAltW OK

# avInAltW p2
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avInAltW, depvar="beh", covar1="mynet",
             covar2="dcov", parameter=2)
alg_alg <- set_algorithm_saom(seed=1234)
(ans1  <- siena(data=mydata, effects=mymodel, thetaBound=100,
             control_algo=alg_alg))
ans1$targets
avinwalt <-  divi( ((dcova - mdc)*t(s501)) %*% (beh[,,2] - mbh),
                    rowSums(t(s501)*(dcova-mdc)))
sum( (beh[,,2] - mbh) * avinwalt ) # avInAltW OK

# avWInAlt
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avWInAlt, depvar="beh", covar1="mynet",
             covar2="dcov")
alg_alg <- set_algorithm_saom(seed=1234)
(ans1  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans1$targets
sum(divi(rowSums(t(s501) * dcov_c), colSums(s501)) * beh2) # avWInAlt OK

# totInAltW
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, totInAltW, depvar="beh", covar1="mynet",
             covar2="dcov")
alg_alg <- set_algorithm_saom(seed=1234)
(ans1  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans1$targets
sum(rowSums(t(s501) * dcov_c %*% diag(beh2)) * beh2) # totInAltW OK

# totWInAlt
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, totWInAlt, depvar="beh", covar1="mynet",
             covar2="dcov")
alg_alg <- set_algorithm_saom(seed=1234)
(ans1  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans1$targets
sum(rowSums(t(s501) * dcov_c) * beh2) # totWInAlt OK


################################################################################
### check toAny
################################################################################

advice <- as_dependent_rsiena(array(c(s502, s501), dim=c(50, 50, 2)))
trust <- as_dependent_rsiena(array(c(s503, s501), dim=c(50, 50, 2)))
# dyadic covariate
suppressWarnings(mat <- matrix(c(0,1,0,0,4,0,2,0,0), 50,50))
dcov <- as_covariate_rsiena(mat, type='oneMode', centered=FALSE)
mydata <- make_data_rsiena(advice,trust,dcov)

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, toAny, depvar="trust", covar1="advice")
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(myans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
myans$targets

# for toAny effect:
# W=advice , X=trust
XX <- s501 %*% t(s501)
diag(XX) <- 0
tXX <- 1*(XX >= 1)
sum(tXX * s502) # 56 OK


################################################################################
### check outAct_ego, reciAct_ego, inPop_dya
################################################################################

mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet)
mymodel <- make_specification(mydata)
effectsDocumentation(mymodel)
mymodel <- set_effect(mymodel, outAct)
alg_alg <- set_algorithm_saom(seed=534)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(rowSums(s502)^2) # OK
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, outAct_ego)
alg_alg <- set_algorithm_saom(seed=534)
(ans1  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans1$targets
(xbar <- (mean(rowSums(s501)) + mean(rowSums(s502)))/2)
sum(rowSums(s502)*(rowSums(s502)-xbar)) # OK
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, outAct_ego, parameter=2)
alg_alg <- set_algorithm_saom(seed=534)
(ans2  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans2$targets
sum(rowSums(s502)*(sqrt(rowSums(s502))-sqrt(xbar))) # OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, reciAct_ego)
alg_alg <- set_algorithm_saom(seed=534)
(ans1  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans1$targets
(xbar <- (mean(rowSums(s501*t(s501))) + mean(rowSums(s502*t(s502))))/2)
sum(rowSums(s502)*(rowSums(s502*t(s502))-xbar)) # OK
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, reciAct_ego, parameter=2)
alg_alg <- set_algorithm_saom(seed=534)
(ans2  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans2$targets
sum(rowSums(s502)*(sqrt(rowSums(s502*t(s502)))-sqrt(xbar))) # OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, inPop_dya)
alg_alg <- set_algorithm_saom(seed=534)
(ans1  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans1$targets
(xbar <- (mean(colSums(s501)) + mean(colSums(s502)))/2)
sum(colSums(s502)*(colSums(s502)-xbar)) # OK
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, inPop_dya, parameter=2)
alg_alg <- set_algorithm_saom(seed=534)
(ans2  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans2$targets
sum(colSums(s502)*(sqrt(colSums(s502))-sqrt(xbar))) # OK



################################################################################
### check sameXInPop, diffXInPop
################################################################################

mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))

# construct actor covariate
(five <- rep(1:5,10))
five <- as_covariate_rsiena(five, centered=FALSE)

mydata <- make_data_rsiena(mynet, five)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, inPop)
mymodel <- set_effect(mymodel, sameXInPop, covar1="five")
mymodel
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# check target statistics: indegree popularity
sum((colSums(s502))^2) # 386 OK
# check target statistics: sameXInPop
samef <- 1*outer(five,five,FUN="==")
sum(diag(t(s502) %*% samef %*% s502))
sum(s502 * (samef %*% s502)) # OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sameXInPop, covar1="five", parameter=2)
mymodel
alg_alg <- set_algorithm_saom(seed=1234)
(ans1  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans1$targets
sum(s502 * sqrt(samef %*% s502)) # OK


mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, diffXInPop, covar1="five")
mymodel
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
difff <- 1*outer(five,five,FUN="!=")
sum(s502 * (difff %*% s502)) # OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, diffXInPop, covar1="five", parameter=2)
mymodel
alg_alg <- set_algorithm_saom(seed=1234)
(ans1  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans1$targets
sum(s502 * sqrt(difff %*% s502)) # OK


################################################################################
### check altInDist2, totInDist2
################################################################################

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s503, s502), dim=c(50, 50, 2)))
# construct actor covariate
in1 <- colSums(s501)
out1 <- rowSums(s501)
center <- in1 + out1
table(center)
center <- round(center/5)
table(center)

central <- as_covariate_rsiena(center)
mydata <- make_data_rsiena(mynet1, mynet2, central)

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, altInDist2, depvar="mynet2", covar1="central")

alg_alg <- set_algorithm_saom(seed=1234, n3=200, nsub=2)
ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg)
ans$targets
# 115.00 116.00  70.00 106.00 116.00  70.00  11.64

sum(mynet1[,,2]) # OK
sum(mynet1[,,2]*t(mynet1[,,2])) # OK
sum(mynet2[,,2]) # OK
sum(mynet2[,,2]*t(mynet2[,,2])) # OK
ind <- colSums(mynet2[,,2])

# for altInDist2
cova <- central - mean(central)
divi <- function(x,y){ifelse(y==0, 0, x/y)}
vv <- matrix(NA, length(central),length(central))
for (i in seq_along(central)) {
  for(j in seq_along(central)){vv[i,j] <-
      divi((sum(mynet2[,j,2]*cova) - mynet2[i,j,2]*cova[i]),(ind[j] - mynet2[i,j,2]))}}

sum(mynet2[,,2]*vv) # OK

# for totInDist2
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, totInDist2, depvar="mynet2", covar1="central")
alg_alg <- set_algorithm_saom(seed=1234, n3=200, nsub=2)
ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg)
ans$targets
# [1] 115.0 116.0  70.0 106.0 116.0  70.0  35.6
for (i in seq_along(central)) {
  for(j in seq_along(central)){vv[i,j] <-
      (sum(mynet2[,j,2]*cova) - mynet2[i,j,2]*cova[i])}}

sum(mynet2[,,2]*vv) # OK

################################################################################

# Now for two-mode

# Create fake network data
set.seed(12321)
wave1 <- matrix(0,12,10)
for(i in 1:120){
  wave1[i] <- sample(c(0,1),1, prob=c(0.7,0.3))
}
wave2 <- wave1
for (i in 1:120){
  wave2[i] <- abs(wave1[i] - 0.5 + sample(c(-0.5,0.5),1, prob=c(0.3,0.7)))
}

# Create fake ego and alter covariate data
covego1 <- sample(0:8, 12, replace=T)
covego2 <- sample(0:8, 12, replace=T)
covalt <- sample(0:8, 10, replace=T)
covego3 <- c(1,1,1,1,2,2,2,2,3,3,3,3)

# Identify nodesets
senders <- as_nodeset_rsiena(12, nodeSetName="senders")
recipients <- as_nodeset_rsiena(10, nodeSetName="recipients")

# Make dependent networks and behaviour
network <- as_dependent_rsiena(array(c(wave1, wave2), dim=c(12,10,2)),
                          type="bipartite", nodeSet=c("senders","recipients"),
                          allowOnly=FALSE)

# Make covariates
covaralt <- as_covariate_rsiena(covalt, nodeSet="recipients")
covarego <- as_covariate_rsiena(covego1, nodeSet="senders")
covarego3 <- as_covariate_rsiena(covego3, nodeSet="senders")

# Put it all together
nbdata <- make_data_rsiena(network, covaralt, covarego,
                nodeSets=list(senders,recipients))
nbdata

nbEffects <- make_specification(nbdata)
nbEffects <- set_effect(nbEffects, altInDist2, covar1="covarego")
alg_alg <- set_algorithm_saom(seed=1234, n3=200, nsub=2)
(ans  <- siena(data=nbdata, effects=nbEffects, control_algo=alg_alg))
ans$targets
length(covarego)
ind <- colSums(wave2)
cova <- covarego - mean(covarego)
divi <- function(x,y){ifelse(y==0, 0, x/y)}
vv <- matrix(NA, 12,10)
for (i in 1:12) {
  for(j in 1:10){vv[i,j] <-
      divi((sum(wave2[,j]*cova) - wave2[i,j]*cova[i]),(ind[j] - wave2[i,j]))}}

sum(wave2*vv) # OK

################################################################################
### check altDist2, totDist2
################################################################################

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
myvar <- as_covariate_rsiena(s50a[,2])
mydata <- make_data_rsiena(mynet, myvar)


# outdist
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, altDist2, covar1="myvar", parameter=1)
alg_alg <- set_algorithm_saom(seed=12345)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

# calculation of target for altDist2:
divi <- function(x,y){ifelse(y==0, 0, x/y)}
mat <- s503
diag(mat) <- 0
table(mat, useNA='always')
cova <- as.double( myvar - mean(myvar))
#mat
totv <- mat %*% cova
avv <- divi(totv,rowSums(mat))
ef <- mat %*% (avv) # effect
sum(ef) # 12.35 OK

################################################################################
### check unequalX, sameWXClosure, diffWXClosure, sameXWClosure, diffCWClosure,
###       sameWWClosure, diffWWClosure
################################################################################

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s503, s502), dim=c(50, 50, 2)))
# construct actor covariate
in1 <- colSums(s501)
out1 <- rowSums(s501)
center <- in1 + out1
table(center)
center <- round(center/5)
table(center)
eq <- 1*outer(center, center, "==")# matrix I{center[i] = center[j]}
diag(eq) <- 0
table(eq)
sum(center) # 46

central <- as_covariate_rsiena(center)
mydata <- make_data_rsiena(mynet1, mynet2, central)


mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, unequalX, depvar="mynet1", covar1="central")
alg_alg <- set_algorithm_saom(seed=12345)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum((1-eq)*s502) # 49 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sameWXClosure, depvar="mynet2", covar1="mynet1",
             covar2="central")
alg_alg <- set_algorithm_saom(seed=12345)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# sameWXClosure
mtwop <- (s501*eq) %*% s502
diag(mtwop) <- 0
sum(mtwop * s502)
# 36 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, diffWXClosure, depvar="mynet2", covar1="mynet1",
             covar2="central")
alg_alg <- set_algorithm_saom(seed=12345)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# diffWXClosure
mtwop <- (s501*(1-eq)) %*% s502
diag(mtwop) <- 0
sum(mtwop * s502)
# 24 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sameXWClosure, depvar="mynet1", covar1="mynet2",
             covar2="central")
alg_alg <- set_algorithm_saom(seed=12345)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# sameXWClosure
mtwop <- (s502*eq) %*% s503
diag(mtwop) <- 0
sum(mtwop * s502)
# 54 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, diffXWClosure, depvar="mynet1", covar1="mynet2",
             covar2="central")
alg_alg <- set_algorithm_saom(seed=12345)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# diffXWClosure
mtwop <- (s502*(1-eq)) %*% s503
diag(mtwop) <- 0
sum(mtwop * s502)
# 38 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sameWWClosure, depvar="mynet2", covar1="mynet1",
             covar2="central")
alg_alg <- set_algorithm_saom(seed=12345)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# sameWWClosure
mtwop <- (s501*eq) %*% s501
diag(mtwop) <- 0
sum(mtwop * s502)
# 36 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, diffWWClosure, depvar="mynet2", covar1="mynet1",
             covar2="central")
alg_alg <- set_algorithm_saom(seed=12345)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# diffWWClosure
mtwop <- (s501*(1-eq)) %*% s501
diag(mtwop) <- 0
sum(mtwop * s502)
# 20 OK


################################################################################
### check outdeg for continuous behavior and two-mode network
################################################################################

# Create fake network data
set.seed(12321)
wave1 <- matrix(0,30,10)
for(i in 1:300){
  wave1[i] <- sample(c(0,1),1, prob=c(0.7,0.3))
}
wave2 <- wave1
for (i in 1:300){
  wave2[i] <- abs(wave1[i] - 0.5 + sample(c(-0.5,0.5),1, prob=c(0.3,0.7)))
}

# Identify nodesets
senders <- as_nodeset_rsiena(30, nodeSetName="senders")
recipients <- as_nodeset_rsiena(10, nodeSetName="recipients")

# Make dependent network
network <- as_dependent_rsiena(array(c(wave1, wave2), dim=c(30,10,2)),
                          type="bipartite", nodeSet=c("senders","recipients"),
                          allowOnly=FALSE)
# Make behavior
w1 <- 1:30
w12 <- 1:30 + runif(30, 0, 0.5) - 0.25
beh <- as_dependent_rsiena(cbind(w1,w12), type="continuous", nodeSet="senders")

# Make data set
(nbdata <- make_data_rsiena(network, beh, nodeSets=list(senders,recipients)))

nbEffects <- make_specification(nbdata, onePeriodSde=TRUE)
nbEffects <- set_effect(nbEffects, outdeg, depvar="beh", covar1="network")
alg_alg <- set_algorithm_saom(seed=12345)
(ans  <- siena(data=nbdata, effects=nbEffects, control_algo=alg_alg))
ans$targets
sum((beh[,1,2] - mean(beh)) * rowSums(wave1))  # This would be it for non-continuous behavior
sum((beh[,1,2] ) * rowSums(wave1)) # 1625.097, OK

# Note: for continuous behavior effects, behavior is not centered.


################################################################################
### check sameXInPop, diffXInPop, sameXOutAct, diffXOutAct parameter 1-2-3-4
################################################################################


mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
sets <- c(rep(1,10), rep(2,15), rep(3,12), rep(4,13))
covsets <- as_covariate_rsiena(sets, center=FALSE)
(mydata <- make_data_rsiena(mynet, covsets))

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sameXInPop, covar1="covsets")
mymodel <- set_effect(mymodel, inPop)
mymodel
alg_alg <- set_algorithm_saom(seed=844)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets #  116  70 386 218

# check target statistics: indegree popularity
sum((colSums(s502))^2) # 386 OK
# check target statistics: sameXInPop
mat <- 1*outer(1:50,1:50,function(i,j){sets[i]==sets[j]})
mat1 <- t(s502) %*% mat %*% s502
sum(diag((mat1))) # 218 OK
sum(s502 * (mat %*% s502)) # 218 OK


mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, sameXInPop, covar1="covsets", parameter=2))
alg_alg <- set_algorithm_saom(seed=844)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets #  1116.0000  70.0000 154.4111

# check target statistics: sameXInPop parameter=2
mat <- 1*outer(1:50,1:50,function(i,j){sets[i]==sets[j]})
mat1 <- sqrt(mat %*% s502)
sum(s502*mat1) # 154.4111 OK

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, sameXInPop, covar1="covsets", parameter=3))
alg_alg <- set_algorithm_saom(seed=844)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets #   116.00000  70.00000   16.94103

matr <- solve(diag(rowSums(mat))) %*% mat
sum(s502 * (matr %*% s502)) #  16.94103 OK


mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, sameXInPop, covar1="covsets", parameter=4))
alg_alg <- set_algorithm_saom(seed=844)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets #  116.0000  70.0000   43.08516

sum(s502 * sqrt(matr %*% s502)) #   43.08516 OK

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, diffXInPop, covar1="covsets", parameter=2))
alg_alg <- set_algorithm_saom(seed=844)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# check target statistics: diffXInPop parameter=2
mat <- outer(1:50,1:50,function(i,j){sets[i]!=sets[j]})
mat1 <- sqrt(mat %*% s502)
sum(s502*mat1) #  116.1538  OK


mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, diffXInPop, covar1="covsets", parameter=3))
alg_alg <- set_algorithm_saom(seed=844)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets #  116.000000  70.000000   4.559724
# check target statistics: diffXInPop parameter=3
mat <- outer(1:50,1:50,function(i,j){sets[i]!=sets[j]})
matr <- solve(diag(rowSums(mat))) %*% mat
sum(s502 * (matr %*% s502)) #   4.559724 OK


mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, diffXInPop, covar1="covsets", parameter=4))
alg_alg <- set_algorithm_saom(seed=844)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets #  116.000000  70.000000   19.13484

# check target statistics: diffXInPop parameter=4
sum(s502 * sqrt(matr %*% s502)) #    19.13484 OK



mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sameXOutAct, covar1="covsets")
(mymodel <- set_effect(mymodel, outAct))
alg_alg <- set_algorithm_saom(seed=844)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets #  116  70 350 118
# check target statistics: outdegree activity
sum(rowSums(s502)) # 116 OK
sum((rowSums(s502))^2) # 350 OK
# check target statistics: sameXOutAct
mat <- outer(1:50,1:50,function(i,j){sets[i]==sets[j]})
diag(mat) <- 0
sum((rowSums(s502 * mat))^2) # 118 OK


mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, sameXOutAct, covar1="covsets", parameter=2))
alg_alg <- set_algorithm_saom(seed=844)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets # # 116.0000  70.0000  80.0443
# check target statistics: sameXOutAct parameter=2
mat <- outer(1:50,1:50,function(i,j){sets[i]==sets[j]})
diag(mat) <- 0
sum((rowSums(s502 * mat))*sqrt(rowSums(s502 * mat))) # 80.0443  OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, diffXOutAct, covar1="covsets", parameter=1)
(mymodel <- set_effect(mymodel, outAct))
alg_alg <- set_algorithm_saom(seed=844)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets # 116  70 350 138
# check target statistics: diffXOutAct
dmat <- outer(1:50,1:50,function(i,j){sets[i]!=sets[j]})
sum((rowSums(s502 * dmat))^2) # 138 OK

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, diffXOutAct, covar1="covsets", parameter=2))
alg_alg <- set_algorithm_saom(seed=844)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets  # 116.00000  70.00000  87.56436
# check target statistics: diffXOutAct parameter=2
sum((rowSums(s502 * dmat))*sqrt(rowSums(s502 * dmat))) # 87.56436 OK

################################################################################
### check simEgoInDist2 and avInSimDist2
################################################################################


mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,1:2], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)


mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, simEgoInDist2, covar1="mybeh"))
alg_alg <- set_algorithm_saom(seed=842)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# [1] 115.00000 116.00000  70.00000  11.58412  27.00000   5.50000  71.10500

sum(s502) # OK
sum(s502*t(s502)) # OK
sum(mybeh[,,2]-mean(mybeh)) # 5.5 OK
sum((mybeh[,,2]-mean(mybeh))^2) # 71.105  OK

divi <- function(x,y){ifelse(y==0, 0, x/y)}

cova <- mybeh[,1,1] - mean(mybeh)
ind <- colSums(mynet[,,2])
vv <- matrix(NA, length(cova),length(cova))
for (i in seq_along(cova)) {
  for(j in seq_along(cova)){vv[j,i] <-
      divi((sum(mynet[,j,2]*cova) - mynet[i,j,2]*cova[i]),(ind[j] - mynet[i,j,2]))}}
(range.c <- max(mybeh) - min(mybeh))

simi0 <- matrix(NA, length(cova),length(cova))
for (i in seq_along(cova)) {
  for(j in seq_along(cova)){simi0[i,j] <- 1 - abs(cova[i] - vv[j,i])/range.c}}
simi <- simi0 - attr(mydata$depvars$mybeh, 'simMean')
sum(mynet[,,2]*simi) #  OK simEgoInDist2

# Note: if ind[j] - mynet[i,j,2] = 0, vv[j,i] will be 0,
# and since cova is centered, this is the mean, as stated in the definition of the effect.

(mymodel <- set_effect(mymodel, avInSimDist2, depvar="mybeh", covar1="mynet"))
alg_alg <- set_algorithm_saom(seed=842)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115.000000 116.000000  70.000000  11.584116  27.000000   5.500000  71.105000   3.675713

depva <- mybeh[,1,2] - mean(mybeh)
ind <- colSums(mynet[,,1])
outd <- rowSums(mynet[,,1])
vv <- matrix(NA, length(depva),length(depva))
for (i in seq_along(depva)) {
  for(j in seq_along(depva)){vv[j,i] <-
      divi((sum(mynet[,j,1]*depva) - mynet[i,j,1]*depva[i]),(ind[j] - mynet[i,j,1]))}}
(range.c <- max(mybeh) - min(mybeh))

(sme <- attr(mydata$depvars$mybeh, 'simMean'))
simi0 <- matrix(NA, length(depva),length(depva))
for (i in seq_along(depva)) {
  for(j in seq_along(depva)){simi0[i,j] <-
        ifelse((ind[j] - mynet[i,j,1])>0, 1 - (abs(depva[i] - vv[j,i])/range.c) - sme, 0)}}
sum(divi(rowSums(mynet[,,1]*simi0), outd)) # OK avInSimDist2

# The treatment of cases with ind[j] - mynet[i,j,2] = 0 is a bit different:
# for simEgoInDist2 vv[j,i] is the mean, i.e., in this case, 0;
# for avInSimDist2 simi0[i,j] is 0, i.e., the mean similarity.

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, totInSimDist2, depvar="mybeh", covar1="mynet"))
alg_alg <- set_algorithm_saom(seed=842)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# [1] 115.000000 116.000000  70.000000  27.000000   5.500000  71.105000   9.769558

depva <- mybeh[,1,2] - mean(mybeh)
ind <- colSums(mynet[,,1])
outd <- rowSums(mynet[,,1])
vv <- matrix(NA, length(depva),length(depva))
for (i in seq_along(depva)) {
  for(j in seq_along(depva)){vv[j,i] <-
      divi((sum(mynet[,j,1]*depva) - mynet[i,j,1]*depva[i]),(ind[j] - mynet[i,j,1]))}}
(range.c <- max(mybeh) - min(mybeh))

(sme <- attr(mydata$depvars$mybeh, 'simMean'))
simi0 <- matrix(NA, length(depva),length(depva))
for (i in seq_along(depva)) {
  for(j in seq_along(depva)){simi0[i,j] <-
        ifelse((ind[j] - mynet[i,j,1])>0, 1 - (abs(depva[i] - vv[j,i])/range.c) - sme, 0)}}
sum(mynet[,,1]*simi0) # OK totInSimDist2


################################################################################
### check divOutEgoIntn and interaction outActIntnX * divOutEgoIntn
### also divInEgoIntn, divOutAltIntn, divInAltIntn.
################################################################################

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
alc <- as_covariate_rsiena(s50a[,2])
mydata <- make_data_rsiena(mynet1, mynet2, alc)


divi <- function(x,y){ifelse(y==0, 0, x/y)}

# divOutEgoIntn:

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, divOutEgoIntn, depvar="mynet2", covar1="mynet1",
             parameter=1))
alg_alg <- set_algorithm_saom(seed=842)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115.00000 116.00000  70.00000 106.00000 122.00000  90.00000  54.53333
sum(divi(rowSums(s503), rowSums(s501))) # divOutEgoIntn OK

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, divOutEgoIntn, depvar="mynet2", covar1="mynet1",
             parameter=2))
alg_alg <- set_algorithm_saom(seed=842)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115.00000 116.00000  70.00000 106.00000 122.00000  90.00000  78.98977
sum(divi(rowSums(s503), sqrt(rowSums(s501)))) # divOutEgoIntn OK

# and now the interaction:

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, outActIntnX, depvar="mynet2", covar1="mynet1",
             covar2="alc", parameter=1, include=FALSE)
mymodel <- set_effect(mymodel, divOutEgoIntn, depvar="mynet2", covar1="mynet1",
             parameter=1, include=FALSE)
(mymodel <- set_interaction(mymodel, list(outActIntnX, divOutEgoIntn),
             depvar="mynet2", covar1=c("mynet1", "mynet1"), covar2=c("alc",
             "")))
alg_alg <- set_algorithm_saom(seed=842)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#  115.0 116.0  70.0 106.0 122.0  90.0  30.5

alc.c <- as.vector(alc) - mean(alc)
sumalc.c <- apply(s501, 1, function(x){sum(x*alc.c)})
sum(rowSums(s503) * divi(sumalc.c, rowSums(s501))) # outActIntnX * divOutEgoIntn parameter 1 OK

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
alc <- as_covariate_rsiena(s50a[,2]-1, centered=FALSE)
mydata <- make_data_rsiena(mynet1, mynet2, alc)
mymodel <- set_effect(mymodel, outActIntnX, depvar="mynet2", covar1="mynet1",
             covar2="alc", parameter=2, include=FALSE)
mymodel <- set_effect(mymodel, divOutEgoIntn, depvar="mynet2", covar1="mynet1",
             parameter=2, include=FALSE)
(mymodel <- set_interaction(mymodel, list(outActIntnX, divOutEgoIntn),
             depvar="mynet2", covar1=c("mynet1", "mynet1"), covar2=c("alc",
             "")))
alg_alg <- set_algorithm_saom(seed=842)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targetss
#  115.0000 116.0000  70.0000 106.0000 122.0000  90.0000 179.2528

alc.v <- as.vector(alc)
sumalc.v <- apply(s501, 1, function(x){sum(x*alc.v)})
sum(rowSums(s503) * sqrt(divi(sumalc.v, rowSums(s501)))) # outActIntnX * divOutEgoIntn parameter 2 OK

# divInEgoIntn:

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, divInEgoIntn, depvar="mynet2", covar1="mynet1",
             parameter=1))
alg_alg <- set_algorithm_saom(seed=842)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115.00000 116.00000  70.00000 106.00000 122.00000  90.00000  59.625
sum(divi(rowSums(s503), colSums(s501))) # divInEgoIntn OK

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, divInEgoIntn, depvar="mynet2", covar1="mynet1",
             parameter=2))
alg_alg <- set_algorithm_saom(seed=842)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115.00000 116.00000  70.00000 106.00000 122.00000  81.40552
sum(divi(rowSums(s503), sqrt(colSums(s501)))) # divInEgoIntn OK

# divOutAltIntn:

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, divOutAltIntn, depvar="mynet2", covar1="mynet1",
             parameter=1))
alg_alg <- set_algorithm_saom(seed=842)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115.00000 116.00000  70.00000 106.00000 122.00000  90.00000  52.76667
sum(divi(colSums(s503), rowSums(s501))) # divOutAltIntn OK

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, divOutAltIntn, depvar="mynet2", covar1="mynet1",
             parameter=2))
alg_alg <- set_algorithm_saom(seed=842)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115.00000 116.00000  70.00000 106.00000  76.49343
sum(divi(colSums(s503), sqrt(rowSums(s501)))) # divOutAltIntn OK

# divInAltIntn:

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, divInAltIntn, depvar="mynet2", covar1="mynet1",
             parameter=1))
alg_alg <- set_algorithm_saom(seed=842)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115.00000 116.00000  70.00000 106.00000 122.00000  90.00000  59.13333
sum(divi(colSums(s503), colSums(s501))) # divInAltIntn OK

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, divInAltIntn, depvar="mynet2", covar1="mynet1",
             parameter=2))
alg_alg <- set_algorithm_saom(seed=842)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115.00000 116.00000  70.00000 106.00000  80.37862
sum(divi(colSums(s503), sqrt(colSums(s501)))) # divInAltIntn OK


################################################################################
### check sameEgoDist2 and sameEgoInDist2
################################################################################


mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mycova <- as_covariate_rsiena(s50a[,1])
mydata <- make_data_rsiena(mynet, mycova)


mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, sameEgoInDist2, covar1="mycova"))
alg_alg <- set_algorithm_saom(seed=842)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 116.0  70.0  36.6

sum(s502) # OK
sum(s502*t(s502)) # OK
eqalc <- outer(mycova, mycova, "==")
sum(diag(s502)) # 0
divi <- function(x,y){ifelse(y==0, 0, x/y)}

a <- divi((eqalc %*% s502 - s502), (matrix(colSums(s502), 50, 50, byrow=TRUE) - s502))
sum(a * s502) # OK sameEgoInDist2


mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, sameEgoInDist2, covar1="mycova", parameter=0))
alg_alg <- set_algorithm_saom(seed=842)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#  116  70  64

eqalc <- outer(mycova, mycova, "==")
a <- (eqalc %*% s502) - s502
sum(s502*pmin(a,1)) # OK


################################################################################
### check threshold, threshold2, threshold3, threshold4
################################################################################

(mydata <- make_data_rsiena(
    mybeh = as_dependent_rsiena(s50a[,1:2], type="behavior")))

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, list(linear, quad), include=FALSE)
mymodel <- set_effect(mymodel, threshold, parameter=2)
mymodel <- set_effect(mymodel, threshold2, parameter=3)
mymodel <- set_effect(mymodel, threshold3, parameter=4)
(mymodel <- set_effect(mymodel, threshold4, parameter=5))

alg_alg <- set_algorithm_saom(seed=842)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 47 31 19 8

vapply(2:5, function(t){return(table(s50a[, 2] >= t))}, 1:2)[2, ]
# gives same values; OK

################################################################################
### check WWX, OutWWX
################################################################################

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
firstnet <- as_covariate_rsiena(s501, type='oneMode')
mydata <- make_data_rsiena(mynet, firstnet)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, WWX, covar1="firstnet")
myeff <- set_effect(myeff, OutWWX, covar1="firstnet")
myeff <- set_effect(myeff, X, covar1="firstnet")
myeff
alg_alg <- set_algorithm_saom(seed=842)
ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg)
ans
ans$targets

m1 <- sum(firstnet/(50*49))
sum(s503*(s501-m1)) # X OK

# Note: for WWX etc., no centering is applied internally.

tp <- s501 %*% s501
diag(tp) <- 0
sum(tp*s503) # WWX OK

tp <- s501 %*% t(s501)
diag(tp) <- 0
sum(tp*s503) # OutWWX OK

# Now with a dyadic covariate that has values outside {0,1}

firstnet <- as_covariate_rsiena(s501 + t(s501), type='oneMode')
mydata <- make_data_rsiena(mynet, firstnet)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, WWX, covar1="firstnet")
myeff <- set_effect(myeff, X, covar1="firstnet")
myeff
alg_alg <- set_algorithm_saom(seed=842)
ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg)
ans
ans$targets

m1 <- sum(firstnet/(50*49))
sum(s503*(firstnet-m1)) # X OK
sum(diag(firstnet))
tp <- firstnet %*% firstnet
diag(tp) <- 0
sum(tp*s503) # WWX OK

################################################################################
### check outXMore
################################################################################

mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mycova <- as_covariate_rsiena(s50a[,1])
mydata <- make_data_rsiena(mynet, mycova)
poscov <- (mydata$cCovars$mycova > 0)

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, outXMore, covar1="mycova", parameter=2))
alg_alg <- set_algorithm_saom(seed=138)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

poscovdeg <- apply(s502, 1, function(x){sum(x[poscov]) })
sum(pmax(poscovdeg-2,0)) # 15 OK


################################################################################
### check outMore
################################################################################

mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet)
poscov <- (mydata$cCovars$mycova > 0)

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, outMore, parameter=3))
alg_alg <- set_algorithm_saom(seed=138)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(pmax(rowSums(s502)-3,0)) # 11 OK

################################################################################
### check outOutDist2ActIntn and avAlt.2M.tot
################################################################################

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet1, mynet2)

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, outOutDist2ActIntn, depvar="mynet1",
             covar1="mynet2", parameter=1)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets #  115.00 116.00  70.00 639.01 106.00 122.00  90.00
sum(rowSums(s502)) # ok outdegree
sum(rowSums(s502 * t(s502))) # OK recip
(avdeg <- mean(rowSums(s502) + rowSums(s501))/2)
twop <- s502 %*% t(s502)
cross <- rowSums(s502) %*% t((rowSums(s502) - avdeg))
diag(cross) <- 0
sum(cross*twop) # 639.01 OK

mymodel2 <- make_specification(mydata)
mymodel2 <- set_effect(mymodel2, outOutDist2ActIntn, depvar="mynet1",
             covar1="mynet2", parameter=2)
alg_alg <- set_algorithm_saom(seed=1234)
(ans2  <- siena(data=mydata, effects=mymodel2, control_algo=alg_alg))
ans2$targets # 115.0000 116.0000  70.0000 555.4117 106.0000 122.0000  90.0000
sum(cross*sqrt(twop)) # 555.4117  OK

divi <- function(x,y){ifelse(y==0, 0, x/y)}
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avAlt.2M.tot, depvar="mynet1", covar1="mynet2",
             parameter=1)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets # 115.00000 116.00000  70.00000  88.83614 106.00000 122.00000  90.00000
(avdeg <- mean(rowSums(s502) + rowSums(s501))/2)
diag(twop) <- 0
ntwopaths <- rowSums(twop)
sum(divi(rowSums(s502), ntwopaths)* (twop %*% (rowSums(s502) - avdeg))) # 88.83614 avAlt.2M.tot
sum(rowSums(s502) * divi(rowSums(twop %*% diag(rowSums(s502) - avdeg)), rowSums(twop) )) # 88.83614


mymodel2 <- make_specification(mydata)
mymodel2 <- set_effect(mymodel2, avAlt.2M.tot, depvar="mynet1", covar1="mynet2",
             parameter=2)
alg_alg <- set_algorithm_saom(seed=1234)
(ans2  <- siena(data=mydata, effects=mymodel2, control_algo=alg_alg))
ans2$targets # 115.00000 116.00000  70.00000  86.89495 106.00000 122.00000  90.00000
sum(rowSums(s502) * divi(rowSums(sqrt(twop) %*% diag(rowSums(s502) - avdeg)),
                                    rowSums(sqrt(twop)) )) # 86.89495 OK avAlt.2M.tot p = 2


################################################################################
### check sameXV
################################################################################

# Create fake network data
set.seed(12321)
wave1 <- matrix(0,12,10)
for(i in 1:120){
  wave1[i] <- sample(c(0,1),1, prob=c(0.7,0.3))
}
wave2 <- wave1
for (i in 1:120){
  wave2[i] <- abs(wave1[i] - 0.5 + sample(c(-0.5,0.5),1, prob=c(0.3,0.7)))
}

# Identify nodesets
senders <- as_nodeset_rsiena(12, nodeSetName="senders")
recipients <- as_nodeset_rsiena(10, nodeSetName="recipients")

# Make dependent networks
network <- as_dependent_rsiena(array(c(wave1, wave2), dim=c(12,10,2)),
                          type="bipartite", nodeSet=c("senders","recipients"),
                          allowOnly=FALSE)

# Make covariates
covarego <- as_covariate_rsiena(c(rep(1,6), rep(2,6)), nodeSet="senders", centered=FALSE)
covaralt <- as_covariate_rsiena(c(rep(1,5), rep(2,5)), nodeSet="recipients", centered=FALSE)

# Put it all together
(nbdata <- make_data_rsiena(network, covaralt, covarego,
                nodeSets=list(senders,recipients)))

# Do the analysis
nbEffects <- make_specification(nbdata)
nbEffects <- set_effect(nbEffects, sameXV, covar1="covarego", covar2="covaralt")
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=nbdata, effects=nbEffects, control_algo=alg_alg))
ans$targets  # 56 23
sum(wave2 * outer(covarego, covaralt, "==")) # 23 OK

# Now check for if there are 0 values
# Make covariates
covarego <- as_covariate_rsiena(c(rep(1,6), 0, rep(2,5)), nodeSet="senders", centered=FALSE)
covaralt <- as_covariate_rsiena(c(rep(1,4), 0, 0, rep(2,4)), nodeSet="recipients", centered=FALSE)
# Put it all together
(nbdata <- make_data_rsiena(network, covaralt, covarego,
                nodeSets=list(senders,recipients)))
# Do the analysis
nbEffects <- make_specification(nbdata)
nbEffects <- set_effect(nbEffects, sameXV, covar1="covarego", covar2="covaralt")
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=nbdata, effects=nbEffects, control_algo=alg_alg))
ans$targets # 56 17
cove <- covarego
cova <- covaralt
cove[cove==0] <- NA
cova[cova==0] <- NA
otea <- outer(cove,cova, "==")
otea[is.na(otea)] <- FALSE
sum(wave2 * otea) # 17 OK

################################################################################
### check inPopOutW
################################################################################

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet1, mynet2)
mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, inPopOutW, depvar="mynet2", covar1="mynet1",
             parameter=1))
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115 116  70 106 122  90 756
sum(s503*t(s503)) # recip 90 OK
intwostarsX <- (s503) %*% t(s503)
diag(intwostarsX) <- 0
outdW <- rowSums(s501)
sum(intwostarsX %*% outdW) # 756  OK inPopOutW

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, inPopOutW, depvar="mynet2", covar1="mynet1",
             parameter=2))
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115 116  70 106 122  90 455.8157
sum(s503*t(s503)) # recip 90 OK
intwostarsX <- (s503) %*% t(s503)
diag(intwostarsX) <- 0
outdW <- rowSums(s501)
sum(intwostarsX %*% sqrt(outdW)) # 455.8157  OK inPopOutW

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, inPopOutW, depvar="mynet2", covar1="mynet1",
             parameter=3))
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115 116  70 106 122  90 91.9
sum(s503*t(s503)) # recip 90 OK
intwostarsX <- (s503) %*% t(s503)
diag(intwostarsX) <- 0
outdW <- rowSums(s501)
mW <- mean(rowSums(s501) + rowSums(s502))/2
sum(intwostarsX %*% (outdW - mW)) # 91.9  OK inPopOutW

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, inPopOutW, depvar="mynet2", covar1="mynet1",
             parameter=3))
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115 116  70 106 122  90 91.9
sum(s503*t(s503)) # recip 90 OK
intwostarsX <- (s503) %*% t(s503)
diag(intwostarsX) <- 0
outdW <- rowSums(s501)
mW <- mean(rowSums(s501) + rowSums(s502))/2
sum(intwostarsX %*% (outdW - mW)) # 91.9  OK inPopOutW

# Now check inPopOutW for bipartite
# Identify nodesets
senders <- as_nodeset_rsiena(50, nodeSetName="senders")
recipients <- as_nodeset_rsiena(30, nodeSetName="recipients")
mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)), nodeSet="senders")
mynet2 <- as_dependent_rsiena(array(c(s502[,1:30], s503[,1:30]), dim=c(50, 30, 2)),
                        nodeSet=c("senders","recipients"), allowOnly=FALSE)
mydata <- make_data_rsiena(mynet1, mynet2,
                         nodeSets=list(senders,recipients))
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, inPopOutW, depvar="mynet2", covar1="mynet1",
             parameter=1)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115 116  70  60  67 384
intwostarsX <- (s503[,1:30]) %*% t(s503[,1:30])
diag(intwostarsX) <- 0
outdW <- rowSums(s501)
sum(intwostarsX %*% outdW) # 384 OK inPopOutW

################################################################################
### check sameXVInPop and  sameXVInPop2
################################################################################

# Create fake network data
set.seed(12321)
wave1 <- matrix(0,12,10)
for(i in 1:120){
  wave1[i] <- sample(c(0,1),1, prob=c(0.7,0.3))
}
wave2 <- wave1
for (i in 1:120){
  wave2[i] <- abs(wave1[i] - 0.5 + sample(c(-0.5,0.5),1, prob=c(0.3,0.7)))
}

# Identify nodesets
senders <- as_nodeset_rsiena(12, nodeSetName="senders")
recipients <- as_nodeset_rsiena(10, nodeSetName="recipients")

# Make dependent networks
network <- as_dependent_rsiena(array(c(wave1, wave2), dim=c(12,10,2)),
                          type="bipartite", nodeSet=c("senders","recipients"),
                          allowOnly=FALSE)
# Make covariates
covarego <- as_covariate_rsiena(c(1,3,3,4,2,1,1,4,2,3,3,3), nodeSet="senders", centered=FALSE)
covaralt <- as_covariate_rsiena(c(1,3,3,4,1,1,4,3,3,3), nodeSet="recipients", centered=FALSE)

# Put it all together
(nbdata <- make_data_rsiena(network, covaralt, covarego,
                nodeSets=list(senders,recipients)))

# Do the analysis
nbEffects <- make_specification(nbdata)
nbEffects <- set_effect(nbEffects, sameXVInPop, covar1="covarego",
             covar2="covaralt", parameter=1)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=nbdata, effects=nbEffects, control_algo=alg_alg))
ans$targets # 56 320
sum((t(wave2) %*%  outer(covarego, covarego, "==") %*% wave2) * outer(covaralt, covaralt, "==")) # 320 OK
sum(wave2 * (outer(covarego, covarego, "==") %*% wave2 %*% outer(covaralt, covaralt, "=="))) # 320 OK

nbEffects <- set_effect(nbEffects, sameXVInPop, covar1="covarego",
             covar2="covaralt", parameter=2)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=nbdata, effects=nbEffects, control_algo=alg_alg))
ans$targets #  56.0000 131.0048
sum(wave2 * sqrt((outer(covarego, covarego, "==") %*%
                        wave2 %*% outer(covaralt, covaralt, "==")))) #  131.0048 OK

nbEffects <- make_specification(nbdata)
nbEffects <- set_effect(nbEffects, sameXVInPop, covar1="covarego",
             covar2="covaralt", parameter=3)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=nbdata, effects=nbEffects, control_algo=alg_alg))
ans$targets # 56.00000 27.53778
sum(wave2 * ((outer(covarego, covarego, "==") %*% wave2 %*% outer(covaralt, covaralt, "=="))/
            (rowSums(outer(covarego, covarego, "==")) %*% t(colSums(outer(covaralt, covaralt, "==")))))) # 27.53778 OK

nbEffects <- make_specification(nbdata)
nbEffects <- set_effect(nbEffects, sameXVInPop2, covar1="covarego",
             covar2="covaralt", parameter=4)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=nbdata, effects=nbEffects, control_algo=alg_alg))
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=nbdata, effects=nbEffects, prevAns=ans,
             control_algo=alg_alg))
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=nbdata, effects=nbEffects, prevAns=ans,
             control_algo=alg_alg))
ans$targets #  56.00000 39.04023
sum(wave2 * sqrt(((outer(covarego, covarego, "==") %*% wave2 %*% outer(covaralt, covaralt, "=="))/
            (rowSums(outer(covarego, covarego, "==")) %*% t(colSums(outer(covaralt, covaralt, "=="))))))) # 39.04023 OK


nbEffects <- make_specification(nbdata)
nbEffects <- set_effect(nbEffects, sameXVInPop2, covar1="covarego",
             covar2="covaralt", parameter=1)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=nbdata, effects=nbEffects, control_algo=alg_alg))
ans$targets # 56 320

sum((t(wave2) %*%  outer(covarego, covarego, "==") %*% wave2) * outer(covaralt, covaralt, "==")) # 320 OK
sum(wave2 * (outer(covarego, covarego, "==") %*% wave2 %*% outer(covaralt, covaralt, "=="))) # 320 OK

# Now check for the case that there are 0 values

# Make covariates
covarego <- as_covariate_rsiena(c(1,3,3,4,0,1,1,4,2,0,3,3), nodeSet="senders", centered=FALSE)
covaralt <- as_covariate_rsiena(c(1,3,3,4,1,1,0,3,3,0), nodeSet="recipients", centered=FALSE)

# Put it all together
(nbdata <- make_data_rsiena(network, covaralt, covarego,
                nodeSets=list(senders,recipients)))
# Do the analysis
nbEffects <- make_specification(nbdata)
nbEffects <- set_effect(nbEffects, sameXVInPop2, covar1="covarego",
             covar2="covaralt", parameter=1)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=nbdata, effects=nbEffects, control_algo=alg_alg))
ans$targets #  56 180

cove <- covarego
cova <- covaralt
cove[cove==0] <- NA
cova[cova==0] <- NA
otee <- outer(cove,cove, "==")
otee[is.na(otee)] <- FALSE
otaa <- outer(cova,cova, "==")
otaa[is.na(otaa)] <- FALSE
sum((t(wave2) %*%  otee %*% wave2) * otaa) # 180 OK
sum(wave2 * (otee %*% wave2 %*% otaa)) # 180 OK

nbEffects <- make_specification(nbdata)
nbEffects <- set_effect(nbEffects, sameXVInPop2, covar1="covarego",
             covar2="covaralt", parameter=2)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=nbdata, effects=nbEffects, control_algo=alg_alg))
ans$targets # 56.00000  78.00068
sum(wave2 * sqrt((otee %*% wave2 %*% otaa))) # 78.00068 OK

nbEffects <- make_specification(nbdata)
nbEffects <- set_effect(nbEffects, sameXVInPop2, covar1="covarego",
             covar2="covaralt", parameter=3)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=nbdata, effects=nbEffects, control_algo=alg_alg))
ans$targets # 56.00000 18.36111

divi <- function(a,b){ifelse(b==0, 0, a/b)}

sum(divi(wave2 * (otee %*% wave2 %*% otaa),
            (rowSums(otee, na.rm=TRUE) %*% t(colSums(otaa, na.rm=TRUE))))) # 18.36111 OK

nbEffects <- set_effect(nbEffects, sameXVInPop2, covar1="covarego",
             covar2="covaralt", parameter=4)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=nbdata, effects=nbEffects, control_algo=alg_alg))
ans$targets # 56.00000   25.47785
sum(divi(wave2 * sqrt(otee %*% wave2 %*% otaa),
            sqrt(rowSums(otee, na.rm=TRUE) %*% t(colSums(otaa, na.rm=TRUE))))) # 25.47785 OK


################################################################################
### check sameXVInPop for non-directed (symmetric) networks
################################################################################

# Create fake network data
set.seed(12321)
wave1 <- matrix(0,12,12)
for(i in 1:144){
  wave1[i] <- sample(c(0,1),1, prob=c(0.9,0.1))
}
wave2 <- wave1
for (i in 1:144){
  wave2[i] <- abs(wave1[i] - 0.5 + sample(c(-0.5,0.5),1, prob=c(0.3,0.7)))
}

wave1s <- pmax(wave1, t(wave1))
(wave2s <- pmax(wave2, t(wave2)))

diag(wave1s) <- 0
diag(wave2s) <- 0

# Make dependent networks
network <- as_dependent_rsiena(array(c(wave1s, wave2s), dim=c(12,12,2)),
                          allowOnly=FALSE)
# Make covariates
covarego <- as_covariate_rsiena(c(1,3,3,4,2,1,1,4,2,3,3,3),centered=FALSE)
covaralt <- as_covariate_rsiena(c(1,3,3,4,1,1,4,3,3,3,1,2), centered=FALSE)

# Put it all together
(nbdata <- make_data_rsiena(network, covaralt, covarego))
write_report(nbdata)

# Do the analysis
nbEffects <- make_specification(nbdata)
nbEffects <- set_effect(nbEffects, sameXVInPop, covar1="covarego",
             covar2="covaralt", parameter=1)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=nbdata, effects=nbEffects, control_algo=alg_alg))
ans$targets # 44 698
sum((t(wave2s) %*%  outer(covarego, covarego, "==") %*% wave2s) * outer(covaralt, covaralt, "==")) # 698 OK
sum(wave2s * (outer(covarego, covarego, "==") %*% wave2s %*% outer(covaralt, covaralt, "=="))) # 698 OK

################################################################################
### check crossXOutAct
################################################################################

mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
sets <- 1*((1:50) < 22)
binary <- as_covariate_rsiena(sets)
(mydata <- make_data_rsiena(mynet, binary))

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, crossXOutAct, covar1="binary", parameter=1)
(mymodel <- set_effect(mymodel, outAct))
alg_alg <- set_algorithm_saom(seed=844)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# check target statistics: outdegree activity
sum(rowSums(s502)) # 116 OK
sum((rowSums(s502))^2) # 350 OK
# check target statistics: crossXOutAct
mat <- outer(1:50,1:50,function(i,j){sets[i]==sets[j]})
diag(mat) <- 0
matt <- 1-mat
diag(matt) <- 0
sum((rowSums(s502 * mat))*(rowSums(s502 * matt))) # 46 OK

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, crossXOutAct, covar1="binary", parameter=2))
alg_alg <- set_algorithm_saom(seed=844)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets #  116.00000  70.00000  38.68143
# check target statistics: crossXOutAct parameter=2
mat <- outer(1:50,1:50,function(i,j){sets[i]==sets[j]})
diag(mat) <- 0
sum((rowSums(s502 * mat))*sqrt(rowSums(s502 * matt))) #  38.68143 OK

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, crossXOutAct, covar1="binary", parameter=3))
(mymodel <- set_effect(mymodel, outAct))
alg_alg <- set_algorithm_saom(seed=844)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets #  116.00000  70.00000 350.00000  33.65613
sum((rowSums(s502 * matt))*sqrt(rowSums(s502 * mat))) # 33.65613 OK

################################################################################
### check nDist2ActIntn
################################################################################

# First two-mode
# Identify nodesets
senders <- as_nodeset_rsiena(50, nodeSetName="senders")
recipients <- as_nodeset_rsiena(30, nodeSetName="recipients")
mynet1 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)), nodeSet="senders")
mynet2 <- as_dependent_rsiena(array(c(s501[,1:30], s502[,1:30]), dim=c(50, 30, 2)),
                        nodeSet=c("senders","recipients"), allowOnly=FALSE)
mydata <- make_data_rsiena(mynet1, mynet2,
                         nodeSets=list(senders,recipients))
mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, nDist2ActIntn, depvar="mynet1", covar1="mynet2",
             parameter=1))
(mymodel <- set_effect(mymodel, outActIntn, depvar="mynet1", covar1="mynet2",
             parameter=1))
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#  106.00 122.00  90.00  24.74 486.00  81.00  65.00
W <- s501[,1:30]
dist2 <- pmin(W %*% t(W), 1)
diag(dist2) <- 0
sum(rowSums(s503) * rowSums(dist2)) # 486 nDist2ActIntn OK

(mymodel <- set_effect(mymodel, nDist2ActIntn, depvar="mynet1", covar1="mynet2",
             parameter=2))
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#  106.0000 122.0000  90.0000  24.7400 191.6948  81.0000  65.0000
sum(rowSums(s503) * sqrt(rowSums(dist2))) # 191.6948  OK

# now for one-mode

mynet1 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet1, mynet2)
mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, nDist2ActIntn, depvar="mynet1", covar1="mynet2",
             parameter=1))
(mymodel <- set_effect(mymodel, outActIntn, depvar="mynet1", covar1="mynet2",
             parameter=1))
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#  106.00 122.00  90.00  32.62 660.00 115.00 116.00  70.00
W <- s501
dist2 <- pmin(W %*% t(W), 1)
diag(dist2) <- 0
sum(rowSums(s503) * rowSums(dist2)) # 660 nDist2ActIntn OK

(mymodel <- set_effect(mymodel, nDist2ActIntn, depvar="mynet1", covar1="mynet2",
             parameter=2))
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#  106.0000 122.0000  90.0000  32.6200 266.3299 115.0000 116.0000  70.0000
sum(rowSums(s503) * sqrt(rowSums(dist2))) # 266.3299  OK

################################################################################
### check sharedToU
################################################################################

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
# dyadic covariate
suppressWarnings(mat <- matrix(c(0,1,0,0,4,0,2,0,0), 50,50))
dcov <- as_covariate_rsiena(mat, type='oneMode', centered=FALSE)
mydata <- make_data_rsiena(mynet1, mynet2, dcov)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sharedToU, depvar="mynet2", covar1="mynet1",
             covar2="dcov", parameter=1)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115 116  70 106 122  90 125
intwostars1 <- (dcov*s501) %*% t(s501)
intwostars3 <- (s503) %*% t(s503)
diag(intwostars1) <- 0
diag(intwostars3) <- 0
sum(intwostars1 * intwostars3) # 125 OK

##
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sharedToU, depvar="mynet2", covar1="mynet1",
             covar2="dcov", parameter=2)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115 116  70 106 122  90 125
intwostars1 <- (s501) %*% t(dcov*s501)
intwostars3 <- (s503) %*% t(s503)
diag(intwostars1) <- 0
diag(intwostars3) <- 0
sum(intwostars1 * intwostars3) # 125 OK

##
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sharedToU, depvar="mynet2", covar1="mynet1",
             covar2="dcov", parameter=3)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115 116  70 106 122  90 64
intwostars1 <- (dcov*s501) %*% t(dcov*s501)
intwostars3 <- (s503) %*% t(s503)
diag(intwostars1) <- 0
diag(intwostars3) <- 0
sum(intwostars1 * intwostars3) # 64 OK

##
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sharedToU, depvar="mynet2", covar1="mynet1",
             covar2="dcov", parameter=6)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115 116  70 106 122  90 30.14214
intwostars1 <- (dcov*s501) %*% t(dcov*s501)
intwostars3 <- (s503) %*% t(s503)
diag(intwostars1) <- 0
diag(intwostars3) <- 0
sum(sqrt(intwostars1) * intwostars3) # 30.14214  OK

# Now for symmetric
s1 <- pmin(s501, t(s501))
s2 <- pmin(s502, t(s502))
s3 <- pmin(s503, t(s503))

mynet1 <- as_dependent_rsiena(array(c(s1, s2), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s2, s3), dim=c(50, 50, 2)))
# dyadic covariate
suppressWarnings(mat <- matrix(c(0,1,0,0,4,0,2,0,0), 50,50))
mat <- pmax(mat, t(mat))
dcov <- as_covariate_rsiena(mat, type='oneMode', centered=FALSE)
(mydata <- make_data_rsiena(mynet1, mynet2, dcov))
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sharedToU, depvar="mynet2", covar1="mynet1",
             covar2="dcov", parameter=1)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#  76 35 80 45 60
intwostars1 <- (dcov*s1) %*% t(s1)
intwostars3 <- (s3) %*% t(s3)
diag(intwostars1) <- 0
diag(intwostars3) <- 0
sum(intwostars1 * intwostars3) # 60 OK

# Now check sharedToU for bipartite
# Identify nodesets
senders <- as_nodeset_rsiena(50, nodeSetName="senders")
recipients <- as_nodeset_rsiena(30, nodeSetName="recipients")
mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)), nodeSet="senders")
mynet2 <- as_dependent_rsiena(array(c(s502[,1:30], s503[,1:30]), dim=c(50, 30, 2)),
                        nodeSet=c("senders","recipients"), allowOnly=FALSE)

suppressWarnings(mat <- matrix(c(0,1,0,1,0,0,0,1,0,0,1), 50,50))
dcov <- as_covariate_rsiena(mat, type='oneMode', centered=FALSE,
             nodeSet=c("senders", "senders"))
mydata <- make_data_rsiena(mynet1, mynet2, dcov, nodeSets=list(senders,recipients))
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sharedToU, depvar="mynet2", covar1="mynet1",
             covar2="dcov", parameter=1)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#  115 116  70  60  67  24
intwostars1 <- (dcov*s501) %*% t(s501)
intwostars3 <- (s503[,1:30]) %*% t(s503[,1:30])
diag(intwostars1) <- 0
diag(intwostars3) <- 0
sum(intwostars1 * intwostars3) # 24 OK
inBraces <- intwostars1 %*% s503[,1:30]
sum(s503[,1:30] * inBraces) # 24 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sharedToU, depvar="mynet2", covar1="mynet1",
             covar2="dcov", parameter=2)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#  115 116  70  60  67  24
intwostars1 <- (s501) %*% t(dcov*s501)
intwostars3 <- (s503[,1:30]) %*% t(s503[,1:30])
diag(intwostars1) <- 0
diag(intwostars3) <- 0
sum(intwostars1 * intwostars3) # 24 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sharedToU, depvar="mynet2", covar1="mynet1",
             covar2="dcov", parameter=3)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#  115 116  70  60  67  10
intwostars1 <- (dcov*s501) %*% t(dcov*s501)
intwostars3 <- (s503[,1:30]) %*% t(s503[,1:30])
diag(intwostars1) <- 0
diag(intwostars3) <- 0
sum(intwostars1 * intwostars3) # 10 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sharedToU, depvar="mynet2", covar1="mynet1",
             covar2="dcov", parameter=4)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#  115 116  70  60  67  22.82843
intwostars1 <- (dcov*s501) %*% t(s501)
diag(intwostars1) <- 0
intwostars3 <- (s503[,1:30]) %*% t(s503[,1:30])
diag(intwostars1) <- 0
diag(intwostars3) <- 0
sum(sqrt(intwostars1) * intwostars3) # 22.82843 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sharedToU, depvar="mynet2", covar1="mynet1",
             covar2="dcov", parameter=5)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#  115 116  70  60  67   22.82843
intwostars1 <- (s501) %*% t(dcov*s501)
diag(intwostars1) <- 0
intwostars3 <- (s503[,1:30]) %*% t(s503[,1:30])
diag(intwostars1) <- 0
diag(intwostars3) <- 0
sum(sqrt(intwostars1) * intwostars3) # 22.82843 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, sharedToU, depvar="mynet2", covar1="mynet1",
             covar2="dcov", parameter=6)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#  115 116  70  60  67  10
intwostars1 <- (dcov*s501) %*% t(dcov*s501)
intwostars3 <- (s503[,1:30]) %*% t(s503[,1:30])
diag(intwostars1) <- 0
diag(intwostars3) <- 0
sum(sqrt(intwostars1) * intwostars3) # 10 OK

################################################################################
### check dist2OutInActIntn
################################################################################

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet1, mynet2)

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, dist2OutInActIntn, depvar="mynet1",
             covar1="mynet2", parameter=1)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(rowSums(s502)) # OK outdegree
sum(rowSums(s502 * t(s502))) # OK recip
(avdeg <- mean(rowSums(s502) + rowSums(s503))/2)
(avdeg <- mean(colSums(s502) + colSums(s503))/2)
sum(rowSums(s502)* ( rowSums(s502 %*% t(s502)) - avdeg*rowSums(s502))) # 348 OK dist2OutInActIntn
sum(rowSums(s502) * ( rowSums( s502 %*% diag(colSums(s502))) - avdeg*rowSums(s502))) # 348 OK dist2OutInActIntn

mymodel2 <- make_specification(mydata)
mymodel2 <- set_effect(mymodel2, dist2OutInActIntn, depvar="mynet1",
             covar1="mynet2", parameter=2)
alg_alg <- set_algorithm_saom(seed=1234)
(ans2  <- siena(data=mydata, effects=mymodel2, control_algo=alg_alg))
ans2$targets #  115.00000 116.00000  70.00000  89.43136 106.00000 122.00000  90.00000
sum(rowSums(s502) * ( rowSums( s502 %*% diag(sqrt(colSums(s502))- sqrt(avdeg))))) #  89.43136 OK  dist2OutInActIntn


################################################################################
### check avAlt.2M.tie
################################################################################

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet1, mynet2)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avAlt.2M.tie, depvar="mynet2", covar1="mynet1",
             parameter=1)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115 116  70 106 122  90  24.32994
intwostars1 <- (s501) %*% t(s501)
intwostars3 <- (s503) %*% t(s503)
diag(intwostars1) <- 0
diag(intwostars3) <- 0
divi <- function(x,y){ifelse(y==0, 0, x/y)}
n <- 50
a <- rep(NA,n)
for (i in 1:n){
    a[i] <- divi(sum(intwostars1[i,] * intwostars3[i,]), rowSums(intwostars1)[i])
}
sum(a) # 24.32994 OK


mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avAlt.2M.tie, depvar="mynet2", covar1="mynet1",
             parameter=2)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
# 115 116  70 106 122  90   24.27536
intwostars1 <- (s501) %*% t(s501)
intwostars3 <- (s503) %*% t(s503)
diag(intwostars1) <- 0
diag(intwostars3) <- 0
divi <- function(x,y){ifelse(y==0, 0, x/y)}
n <- 50
a <- rep(NA,n)
for (i in 1:n){
    a[i] <- divi(sum(sqrt(intwostars1[i,]) * intwostars3[i,]), rowSums(sqrt(intwostars1))[i])
}
sum(a) # 24.27536  OK


################################################################################
### check avAltU.2M.tie
################################################################################

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
# dyadic covariate
suppressWarnings(mat <- matrix(c(0,1,0,0,4,0,2,0,0), 50,50))
dcov <- as_covariate_rsiena(mat, type='oneMode', centered=FALSE)
mydata <- make_data_rsiena(mynet1, mynet2, dcov)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avAltU.2M.tie, depvar="mynet2", covar1="mynet1",
             covar2="dcov", parameter=1)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#  115.00000 116.00000  70.00000 106.00000 122.00000  90.00000  17.94167
intwostars1 <- (dcov*s501) %*% t(s501)
intwostars3 <- (s503) %*% t(s503)
diag(intwostars1) <- 0
diag(intwostars3) <- 0
divi <- function(x,y){ifelse(y==0, 0, x/y)}
n <- 50
a <- rep(NA,n)
for (i in 1:n){
    a[i] <- divi(sum(intwostars1[i,] * intwostars3[i,]), rowSums(intwostars1)[i])
}
sum(a) #  OK 17.94167

##
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avAltU.2M.tie, depvar="mynet2", covar1="mynet1",
             covar2="dcov", parameter=2)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#115.00000 116.00000  70.00000 106.00000 122.00000  90.00000  20.83571
intwostars1 <- (s501) %*% t(dcov*s501)
intwostars3 <- (s503) %*% t(s503)
diag(intwostars1) <- 0
diag(intwostars3) <- 0
n <- 50
a <- rep(NA,n)
for (i in 1:n){
    a[i] <- divi(sum(intwostars1[i,] * intwostars3[i,]), rowSums(intwostars1)[i])
}
sum(a) #  OK 20.83571

##
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avAltU.2M.tie, depvar="mynet2", covar1="mynet1",
             covar2="dcov", parameter=3)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#115.00000 116.00000  70.00000 106.00000 122.00000  90.00000  8.6
intwostars1 <- (dcov*s501) %*% t(dcov*s501)
intwostars3 <- (s503) %*% t(s503)
diag(intwostars1) <- 0
diag(intwostars3) <- 0
n <- 50
a <- rep(NA,n)
for (i in 1:n){
    a[i] <- divi(sum(intwostars1[i,] * intwostars3[i,]), rowSums(intwostars1)[i])
}
sum(a) #  OK 8.6


mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avAltU.2M.tie, depvar="mynet2", covar1="mynet1",
             covar2="dcov", parameter=4)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#  115.00000 116.00000  70.00000 106.00000 122.00000  90.00000  17.68412

intwostars1 <- (dcov*s501) %*% t(s501)
intwostars3 <- (s503) %*% t(s503)
diag(intwostars1) <- 0
diag(intwostars3) <- 0
divi <- function(x,y){ifelse(y==0, 0, x/y)}
n <- 50
a <- rep(NA,n)
for (i in 1:n){
    a[i] <- divi(sum(sqrt(intwostars1[i,]) * intwostars3[i,]), rowSums(sqrt(intwostars1))[i])
}
sum(a) #  OK  17.68412

##
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avAltU.2M.tie, depvar="mynet2", covar1="mynet1",
             covar2="dcov", parameter=5)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#115.00000 116.00000  70.00000 106.00000 122.00000  90.00000   20.89239
intwostars1 <- (s501) %*% t(dcov*s501)
intwostars3 <- (s503) %*% t(s503)
diag(intwostars1) <- 0
diag(intwostars3) <- 0
n <- 50
a <- rep(NA,n)
for (i in 1:n){
    a[i] <- divi(sum(sqrt(intwostars1[i,]) * intwostars3[i,]), rowSums(sqrt(intwostars1))[i])
}
sum(a) #  OK  20.89239

##
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avAltU.2M.tie, depvar="mynet2", covar1="mynet1",
             covar2="dcov", parameter=6)
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
#115.00000 116.00000  70.00000 106.00000 122.00000  90.00000  8.303456
intwostars1 <- (dcov*s501) %*% t(dcov*s501)
intwostars3 <- (s503) %*% t(s503)
diag(intwostars1) <- 0
diag(intwostars3) <- 0
n <- 50
a <- rep(NA,n)
for (i in 1:n){
    a[i] <- divi(sum(sqrt(intwostars1[i,]) * intwostars3[i,]), rowSums(sqrt(intwostars1))[i])
}
sum(a) #  OK 8.303456


################################################################################
### check homXOutAct and homXOutAct2
################################################################################

mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
# construct actor covariate
sets1 <- 1*((1:50) < 22) + 1
table(sets1)
binary <- as_covariate_rsiena(sets1, centered=FALSE)
mydata <- make_data_rsiena(mynet, binary)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, homXOutAct, covar1="binary")
(myeff <- set_effect(myeff, outAct))
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets
# 116  70 350 258
# check target statistics: outdegree activity
sum(rowSums(s502)) # 116 OK
sum((rowSums(s502))^2) # 350 OK
# check target statistics: homXOutAct
mat <- outer(1:50,1:50,function(i,j){sets1[i]==sets1[j]})
# not diag(mat) <- 0
sum(diag(s502 %*% mat %*% t(s502)))  # OK

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, homXOutAct2, covar1="binary", parameter=1)
(myeff <- set_effect(myeff, outAct))
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets
#  116  70 350  258
# Estimates not identical, but very close; targets are identical.

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, homXOutAct2, covar1="binary", parameter=2)
(myeff <- set_effect(myeff, outAct))
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets
#  116  70 350 168.7262
sum(diag(s502 %*% sqrt(mat %*% t(s502)))) # 168.7262 OK

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, homXOutAct2, covar1="binary", parameter=3)
(myeff <- set_effect(myeff, outAct))
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets
#   116.000000  70.000000 350.000000   9.816092

cova <- binary
cova[cova==0] <- NA
otaa <- outer(cova,cova, "==")
sb <- rowSums(otaa)
matr <- mat %*% solve(diag(sb))
sum(diag(s502 %*% matr %*% t(s502)))  # 9.816092 OK

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, homXOutAct2, covar1="binary", parameter=4)
(myeff <- set_effect(myeff, outAct))
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets
# 116.0000  70.0000 350.0000  33.0085

sum(diag(s502 %*% sqrt(matr %*% t(s502))))  #  33.0085 OK


################################################################################
### check crprod_gmm
################################################################################


set.seed(1234)
(perm <- c(sample(1:25), 26:50))

s502r <- s502[perm,perm]
s503r <- s503[perm,perm]

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s502r, s503r), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet1, mynet2)

myeff <- make_specification(mydata)
# for crprod:
myeff <- set_effect(myeff, crprod, depvar="mynet2", covar1="mynet1")
myeff <- set_effect(myeff, crprod, depvar="mynet1", covar1="mynet2")
myeff
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))

ans$targets
sum(s502 * s502r)  # 49 OK
sum(s503r * s501)  # 31 OK
# contemp:
sum(s503r * s502) # 36, different which is good

myeff2 <- includeGMoMStatistics(myeff, crprod_gmm, depvar='mynet2', covar1='mynet1')
myeff2

alg_alg <- set_algorithm_saom(gmm=TRUE, seed=4321, nsub=2)
(ans2  <- siena(data=mydata, effects=myeff2, control_algo=alg_alg))
alg_alg <- set_algorithm_saom(gmm=TRUE, seed=597, n3=10000)
ans3  <- siena(data=mydata, effects=myeff2, prevAns=ans2, control_algo=alg_alg)
alg_alg <- set_algorithm_saom(gmm=TRUE, seed=597, n3=10000, nsub=5)
ans4  <- siena(data=mydata, effects=myeff2, prevAns=ans3, control_algo=alg_alg)
ans4
alg_alg <- set_algorithm_saom(gmm=TRUE, seed=597, n3=10000)
(ans5  <- siena(data=mydata, effects=myeff2, prevAns=ans4,
             control_algo=alg_alg))
ans5$targets # OK

myeff6 <- set_effect(myeff, from, depvar="mynet2", covar1="mynet1")
alg_alg <- set_algorithm_saom(seed=1234)
(ans6  <- siena(data=mydata, effects=myeff6, control_algo=alg_alg))
myeff7 <- includeGMoMStatistics(myeff6, from_gmm, depvar='mynet2', covar1='mynet1')
alg_alg <- set_algorithm_saom(gmm=TRUE, seed=4321, nsub=2)
(ans7  <- siena(data=mydata, effects=myeff7, control_algo=alg_alg))
alg_alg <- set_algorithm_saom(gmm=TRUE, seed=597, n3=10000, nsub=5)
(ans7  <- siena(data=mydata, effects=myeff7, prevAns=ans7,
             control_algo=alg_alg))
ans7$targets
sum(s503r * (s501 %*% t(s501)))  # 50 OK
# contemp:
sum(s503r * (s502 %*% t(s502)))  # 51 OK

myeff8 <- set_effect(myeff, to, depvar="mynet2", covar1="mynet1")
alg_alg <- set_algorithm_saom(seed=1234)
(ans8  <- siena(data=mydata, effects=myeff8, control_algo=alg_alg))
myeff9 <- includeGMoMStatistics(myeff8, to_gmm, depvar='mynet2', covar1='mynet1')
alg_alg <- set_algorithm_saom(gmm=TRUE, seed=4321, nsub=2)
(ans9  <- siena(data=mydata, effects=myeff9, control_algo=alg_alg))
alg_alg <- set_algorithm_saom(gmm=TRUE, seed=597, n3=10000, nsub=5)
(ans9  <- siena(data=mydata, effects=myeff9, prevAns=ans9,
             control_algo=alg_alg))
ans9$targets
sum(s503r * (s501 %*% s503r))  # 44 OK
# contemp:
sum(s503r * (s502 %*% s503r))  # 52 OK


################################################################################
### check modelType 11
################################################################################


set.seed(1234)
(perm <- c(sample(1:25), 26:50))
s502r <- s502[perm,perm]
s503r <- s503[perm,perm]
mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s502r, s503r), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet1, mynet2)

myeff <- make_specification(mydata)
# for crprod:
myeff <- set_effect(myeff, crprod, depvar="mynet2", covar1="mynet1")
myeff
alg_model <- set_model_saom(modelType=c(mynet1=11,mynet2=11))
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=myeff, control_model=alg_model,
             control_algo=alg_alg))
ans$targets
# contemp:
sum(s503r * s502) # 36, OK

myeff2 <- set_effect(myeff, crprod, depvar="mynet1", covar1="mynet2")
alg_model <- set_model_saom(modelType=c(mynet1=11,mynet2=11))
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=myeff2, control_model=alg_model,
             control_algo=alg_alg))
ans$targets
# Warning: Noninvertible estimated covariance matrix. This should indeed happen.

alg_model <- set_model_saom(modelType=c(mynet1=1,mynet2=11))
alg_alg <- set_algorithm_saom(seed=1234)
(ans2  <- siena(data=mydata, effects=myeff, control_model=alg_model,
             control_algo=alg_alg))
ans2$targets # OK
alg_model <- set_model_saom(modelType=c(mynet1=1,mynet2=11))
alg_alg <- set_algorithm_saom(seed=1234)
(ans32  <- siena(data=mydata, effects=myeff2, control_model=alg_model,
             control_algo=alg_alg))
ans32$targets # OK

################################################################################
### check outThreshold
################################################################################

mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet)
poscov <- (mydata$cCovars$mycova > 0)

mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, outThreshold, parameter=2))
alg_alg <- set_algorithm_saom(seed=138)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(rowSums(s502)> 2) # 23 OK
sum(rowSums(s502)>= 3) # 23 OK
(mymodel <- set_effect(mymodel, outThreshold2, parameter=4))
alg_alg <- set_algorithm_saom(seed=138)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(rowSums(s502)> 4) # 3 OK


################################################################################
### check varAlt
################################################################################

mynet <- as_dependent_rsiena(array(c(s501, s502, s503), dim = c(50,50,3)))
alcohol <- as_dependent_rsiena(s50a, type = "behavior")
mydata <- make_data_rsiena(mynet, alcohol)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, varAlt, depvar="alcohol", covar1="mynet")
alg_alg <- set_algorithm_saom(seed=138)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets2[9,]

# check target statistic
alco <- s50a
centeringVariance <- 99/100*var(c(alco[,1:2]))

n <- 50
varAlter2 <- matrix(0, n, 2)
for (i in 1:n) {
  if (sum(s501[i, ]) > 1) {
    npeers <- sum(s501[i, ])
    varAlter2[i, 1] <- var(alco[s501[i, ] == 1, 2]) * (npeers - 1) / npeers
  }
  if (sum(s502[i, ]) > 1) {
    npeers <- sum(s502[i, ])
    varAlter2[i, 2] <- var(alco[s502[i, ] == 1, 3]) * (npeers - 1) / npeers
  }
}
temp <- varAlter2[,1] - centeringVariance
temp[rowSums(s501) == 0] <- 0
sum(temp * (alco[,2] - mean(alco))) # 5.157153 OK
temp <- varAlter2[,2] - centeringVariance
temp[rowSums(s502) == 0] <- 0
sum(temp * (alco[,3] - mean(alco))) # -11.39942 OK

################################################################################
### check altHigherEgoX
################################################################################

mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
myvar <- as_covariate_rsiena(s50a[,2])
mydata <- make_data_rsiena(mynet, myvar)
mymodel <- make_specification(mydata)
(mymodel <- set_effect(mymodel, altHigherEgoX, covar1="myvar"))
alg_alg <- set_algorithm_saom(seed=138)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(s502*outer(myvar,myvar,function(x,y){sign(y-x)})) # OK

################################################################################
### check sameInXCycle4
################################################################################

# Create fake network data
set.seed(1012)

wave1 <- matrix(0,12,10)
for(i in 1:120){
  wave1[i] <- sample(c(0,1),1, prob=c(0.7,0.3))
}
wave2 <- wave1
for (i in 1:120){
  wave2[i] <- abs(wave1[i] - 0.5 + sample(c(-0.5,0.5),1, prob=c(0.3,0.7)))
}

# Create fake ego and alter covariate data
covego1 <- sample(c(0:8),12, replace=T)
covego2 <- sample(c(0:8),12, replace=T)
covalt <- sample(c(0:8),10, replace=T)
oneA <- rep(1,12)
oneB <- rep(1,10)

# Identify nodesets
senders <- as_nodeset_rsiena(12, nodeSetName="senders")
recipients <- as_nodeset_rsiena(10, nodeSetName="recipients")

# Make dependent network
network <- as_dependent_rsiena(array(c(wave1, wave2), dim=c(12,10,2)),
                          type="bipartite", nodeSet=c("senders","recipients"),
                          allowOnly=FALSE)

# Make covariates
covaralt <- as_covariate_rsiena(covalt, nodeSet="recipients")
covarego <- as_covariate_rsiena(covego1, nodeSet="senders")
covoneA  <- as_covariate_rsiena(oneA, nodeSet="senders", warn=FALSE)
covoneB  <- as_covariate_rsiena(oneB, nodeSet="recipients", warn=FALSE)

# Put it all together
bdata <- make_data_rsiena(network, covaralt, covarego, covoneA, covoneB,
                nodeSets=list(senders,recipients))


effs <- make_specification(bdata)
effs <- set_effect(effs, cycle4, parameter=1)
effs

alg_alg <- set_algorithm_saom(seed=1234, n3=200, nsub=3)
(ans0  <- siena(data=bdata, effects=effs, control_algo=alg_alg))
ans0$targets #  49 98
inTwoStars <- wave2 %*% t(wave2)
diag(inTwoStars) <- 0
sum(inTwoStars*inTwoStars - inTwoStars)/4 # cycle4 OK
# or:
outTwoStars <- t(wave2) %*% (wave2)
diag(outTwoStars) <- 0
sum(outTwoStars*outTwoStars - outTwoStars)/4 # cycle4 OK

effs <- make_specification(bdata)
effs <- set_effect(effs, sameXCycle4, covar1="covarego", parameter=1)
effs

alg_alg <- set_algorithm_saom(seed=1234, n3=200, nsub=3)
(ans  <- siena(data=bdata, effects=effs, control_algo=alg_alg))
ans$targets
inTwoStars <- wave2 %*% t(wave2)
diag(inTwoStars) <- 0
eq <- outer(covego1, covego1, FUN="==")  # matrix I{covego1[i] = covego1[j]})
sum(eq*(inTwoStars*inTwoStars - inTwoStars))/4 # sameXCycle4 OK

effs <- make_specification(bdata)
effs <- set_effect(effs, sameInXCycle4, covar1="covoneB", parameter=1)
effs

alg_alg <- set_algorithm_saom(seed=1234, n3=200, nsub=3)
(ans  <- siena(data=bdata, effects=effs, control_algo=alg_alg))
ans$targets #  49 98
outTwoStars <- t(wave2) %*% (wave2)
diag(outTwoStars) <- 0
eq <- outer(oneB, oneB, FUN="==")  # matrix I{oneB[i] = oneB[j]})
sum(eq*(outTwoStars*outTwoStars - outTwoStars))/4 # sameInXCycle4  OK
sum((outTwoStars*outTwoStars - outTwoStars))/4 # sameInXCycle4  OK

effs <- make_specification(bdata)
effs <- set_effect(effs, sameInXCycle4, covar1="covaralt", parameter=1)
effs

alg_alg <- set_algorithm_saom(seed=1234, n3=200, nsub=3)
(ans  <- siena(data=bdata, effects=effs, control_algo=alg_alg))
ans$targets
outTwoStars <- t(wave2) %*% (wave2)
diag(outTwoStars) <- 0
eq <- outer(covalt, covalt, FUN="==")  # matrix I{covalt[i] = covalt[j]})
sum(eq*(outTwoStars*outTwoStars - outTwoStars))/4 # sameInXCycle4 OK



################################################################################
### check sameXInPopIntn sameXInActIntn  sameXOutPopIntn sameXOutActIntn
################################################################################
#


mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(t(s503), t(s501)), dim=c(50, 50, 2)))
# construct actor covariate
in1 <- colSums(s501)
out1 <- rowSums(s501)
center <- in1 + out1
table(center)
center <- round(center/3)
table(center)

central <- as_covariate_rsiena(center, center=FALSE)
mydata <- make_data_rsiena(mynet1, mynet2, central)

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, sameXInPopIntn, depvar="mynet1", covar1="mynet2",
             covar2="central", parameter=1)
myeff <- set_effect(myeff, crprod, depvar="mynet1", covar1="mynet2")
myeff
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets #  115 116  70  62 158 133 113  78
# check target statistics: rec
sum(s502*t(s502)) # 70 OK
# crprod
sum(t(s503)*(s502)) # 62 OK
# check target statistics: sameXInPopIntn
mat <- 1*outer(1:50,1:50,function(i,j){center[i]==center[j]})
mat1 <- (s502) * (( mat %*% t(s503)  ))
sum(diag((mat1))) # 0 OK
sum((mat1)) # 158 OK

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, sameXInPopIntn, depvar="mynet1", covar1="mynet2",
             covar2="central", parameter=2)
myeff <- set_effect(myeff, crprod, depvar="mynet1", covar1="mynet2")
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets #  115.0000 116.0000  70.0000  62.0000 116.3354 133.0000 113.0000  78.0000
sum((s502) * sqrt(( mat %*% t(s503)  ))) # 116.3354 OK

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, sameXInPopIntn, depvar="mynet1", covar1="mynet2",
             covar2="central", parameter=3)
myeff <- set_effect(myeff, crprod, depvar="mynet1", covar1="mynet2")
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets #  115.00000 116.00000  70.00000  62.00000  11.17582 133.00000 113.00000  78.00000
matr <- solve(diag(rowSums(mat))) %*% mat
sum(s502 * (matr %*% t(s503))) #  11.17582 OK


myeff <- make_specification(mydata)
myeff <- set_effect(myeff, sameXInPopIntn, depvar="mynet1", covar1="mynet2",
             covar2="central", parameter=4)
myeff <- set_effect(myeff, crprod, depvar="mynet1", covar1="mynet2")
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets # 115.00000 116.00000  70.00000  62.00000  29.18176 133.00000 113.00000  78.00000
sum(s502 * sqrt(matr %*% t(s503))) #   29.18176  OK

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, sameXInActIntn, depvar="mynet1", covar1="mynet2",
             covar2="central", parameter=1)
myeff <- set_effect(myeff, crprod, depvar="mynet1", covar1="mynet2")
myeff
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets # 115 116  70  62 111 133 113  78
sum(rowSums(s502) * colSums(t(s503) * mat)) # 111 OK


myeff <- make_specification(mydata)
myeff <- set_effect(myeff, sameXInActIntn, depvar="mynet1", covar1="mynet2",
             covar2="central", parameter=2)
myeff <- set_effect(myeff, crprod, depvar="mynet1", covar1="mynet2")
myeff
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets #  115.00000 116.00000  70.00000  62.00000  87.28694 133.00000 113.00000  78.00000
sum(rowSums(s502) * sqrt(colSums(t(s503) * mat))) # 87.28694 OK


myeff <- make_specification(mydata)
myeff <- set_effect(myeff, sameXInActIntn, depvar="mynet1", covar1="mynet2",
             covar2="central", parameter=3)
myeff <- set_effect(myeff, crprod, depvar="mynet1", covar1="mynet2")
myeff
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets #  115.000000 116.000000  70.000000  62.000000   6.247253 133.000000 113.000000  78.000000
sum(rowSums(s502) * (colSums(t(s503) * mat)/colSums(mat))) #  6.247253 OK


myeff <- make_specification(mydata)
myeff <- set_effect(myeff, sameXInActIntn, depvar="mynet1", covar1="mynet2",
             covar2="central", parameter=4)
myeff <- set_effect(myeff, crprod, depvar="mynet1", covar1="mynet2")
myeff
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets #  115.00000 116.00000  70.00000  62.00000  20.20013 133.00000 113.00000  78.00000
sum(rowSums(s502) * sqrt(colSums(t(s503) * mat)/colSums(mat))) # 20.20013 OK


myeff <- make_specification(mydata)
myeff <- set_effect(myeff, sameXOutPopIntn, depvar="mynet1", covar1="mynet2",
             covar2="central", parameter=1)
myeff <- set_effect(myeff, crprod, depvar="mynet1", covar1="mynet2")
myeff
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets # 115 116  70  62 171 133 113  78
sum((s502) * ( mat %*% (s503) )) # 171 OK

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, sameXOutActIntn, depvar="mynet1", covar1="mynet2",
             covar2="central", parameter=1)
myeff <- set_effect(myeff, crprod, depvar="mynet1", covar1="mynet2")
myeff
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets #   115 116  70  62 111 133 113  78
sum(rowSums(s502) * rowSums(s503 * mat)) # 111 OK

################################################################################
### check from, fromAny
################################################################################

advice <- as_dependent_rsiena(array(c(s502, s501), dim=c(50, 50, 2)))
trust <- as_dependent_rsiena(array(c(s503, s501), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(advice,trust)

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, from, depvar="trust", covar1="advice")
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(myans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
myans$targets # 115 113  78 133 113  78  60
# for from effect:
# W=advice , X=trust
WW <- s502 %*% t(s502)
diag(WW) <- 0
sum(WW * s501) # 60 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, from, depvar="trust", covar1="advice",
             parameter=2)
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(myans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
myans$targets #115.00000 113.00000  78.00000 133.00000 113.00000  78.00000  52.97056
sum(sqrt(WW) * s501) # 52.97056 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, fromAny, depvar="trust", covar1="advice")
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(myans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
myans$targets # 115 113  78 133 113  78  48
sum((1.0*(WW > 0)) * s501) # 48 OK


################################################################################
### check  outActMore_ego, outActSqrtMore_ego, outMore_ego,
###    outPopMore, outPopSqrtMore, outPopThreshold
################################################################################


mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))

mydata <- make_data_rsiena(mynet)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, outAct)
mymodel <- set_effect(mymodel, outActMore_ego, parameter=3)
mymodel
alg_alg <- set_algorithm_saom(seed=51234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(rowSums(s502)^2) #  OK
sum((rowSums(s502))*(pmax(rowSums(s502) -3, 0))) # 50 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, outActSqrt)
mymodel <- set_effect(mymodel, outActSqrtMore_ego, parameter=3)
mymodel
alg_alg <- set_algorithm_saom(seed=51234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(rowSums(s502)* sqrt(rowSums(s502))) # 197.4244 OK
sum(rowSums(s502)*(pmax(sqrt(rowSums(s502)) - sqrt(3), 0))) # 12.91924 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, outAct)
mymodel <- set_effect(mymodel, outMore_ego, parameter=3)
mymodel
alg_alg <- set_algorithm_saom(seed=51234)
(ans  <- siena(data=mydata, effects=mymodel, thetaBound=1000,
             control_algo=alg_alg))
ans$targets
sum(rowSums(s502)* (rowSums(s502))) #  350 OK
sum(rowSums(s502)*(rowSums(s502)> 3)) # 35 OK


mydata <- make_data_rsiena(mynet)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, outPop)
mymodel <- set_effect(mymodel, outPopMore, parameter=3)
mymodel
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(rowSums(s502)*colSums(s502)) # 306 OK
sum((colSums(s502))*(pmax(rowSums(s502) -3, 0))) # 28 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, outPopSqrt)
mymodel <- set_effect(mymodel, outPopSqrtMore, parameter=3)
mymodel
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(colSums(s502)* sqrt(rowSums(s502))) #  182.625 OK
sum(colSums(s502)*(pmax(sqrt(rowSums(s502)) - sqrt(3), 0))) # 7.247528 OK

mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, outPop)
mymodel <- set_effect(mymodel, outPopThreshold, parameter=3)
mymodel
alg_alg <- set_algorithm_saom(seed=1234)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets
sum(colSums(s502)* (rowSums(s502))) #  360 OK
sum(colSums(s502)*(rowSums(s502)> 3)) # 20 OK

################################################################################
### check  avAlt_cc, quad_cc and their counterparts avAlt, quad
################################################################################

# make example analysis w/ s50 data:
thedata <- make_data_rsiena(
    net = as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2))),
    beh = as_dependent_rsiena(s50a[,1:2], type='behavior')
)

gm <- mean(s50a[,1:2])

avAlt <- function(n, b){
# calculates peers' average behavior;
# n = adjacency matrix senders (rows) by receivers (cols)
# b = behavior vector
    n %*% b / rowSums(n)
}

# specify w/ contemporaneously centered effects alongside grand-mean centered ones:
model <- make_specification(thedata)
model <- set_effect(model, quad_cc, depvar="beh")
model <- set_effect(model, list(avAlt, avAlt_cc), depvar="beh", covar1="net")
model
sum((s50a[,2]-gm) * (avAlt(s501, s50a[,2])-gm), na.rm=TRUE) # is okay
model <- set_effect(model, list(egoX, egoX_cc, altX, altX_cc), depvar="net",
             covar1="beh")
# fix grand-mean centered old veriants to avoid collinearity in estimation:
model <- set_effect(model, avAlt, type="eval", depvar="beh", covar1="net",
             fix=TRUE, test=TRUE)
model <- set_effect(model, quad, type="eval", depvar="beh", fix=TRUE, test=TRUE)

# estimate and get target statistics of all effects:
alg_alg <- set_algorithm_saom(seed=1234)
(results  <- siena(data=thedata, effects=model, control_algo=alg_alg))
(daf <- data.frame(
    shortNames = results$effects$shortName,
    targets = results$targets
))

################################################################################
### check altX and altX_nc
################################################################################

mynet <- sienaDependent(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- sienaDependent(s50a[,2:3], type="behavior")
mydata <- sienaDataCreate(mynet, mybeh)

adj <- mynet[, , 2]
(mbh <- mean(mybeh))
beh1 <- mybeh[, , 1]

altx_model <- getEffects(mydata)
altx_model <- setEffect(altx_model, altX, name = "mynet", interaction1 = "mybeh")
mycontrols <- sienaAlgorithmCreate(projname=NULL, seed=42)
(altx_ans <- siena07(mycontrols, data=mydata, effects=altx_model, batch=TRUE, silent=TRUE))
altx_ans$targets
sum(adj * rep(beh1 - mbh, each = nrow(adj))) # altX -0.06 ok

altx_nc_model <- getEffects(mydata)
altx_nc_model <- setEffect(altx_nc_model, altX_nc, name = "mynet", interaction1 = "mybeh")
(altx_nc_ans <- siena07(mycontrols, data=mydata, effects=altx_nc_model, batch=TRUE, silent=TRUE))
altx_nc_ans$targets # different from altX
sum(adj * rep(beh1, each = nrow(adj))) # altX_nc 394 ok

# control calculations for targets:
cc <- mean(s50a[,2]) # contemporaneous mean at end of period
gm <- mean(s50a[,1:2]) # grand mean over both observations


# calculate targets avAlt and avAlt_cc manually:
sum((s50a[,2]-gm) * (avAlt(s501, s50a[,2])-gm), na.rm=TRUE) # 33.5746 ok
sum((s50a[,2]-cc) * (avAlt(s501, s50a[,2])-cc), na.rm=TRUE) # 31.97667 ok

# calculate targets quad and quad_cc manually:
sum((s50a[,2]-gm)^2) # 71.105 ok
sum((s50a[,2]-cc)^2) # 70.5 ok

################################################################################
### check avGroup
################################################################################

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
p <- 1
mymodel <- set_effect(mymodel, avGroup, depvar="mybeh", parameter=1)
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

(mbh <- mean(mybeh))
sum(mybeh[,,2] - mbh)# OK linear shape
sum((mybeh[,,2] - mbh)^2) # OK quadratic shape

# for avGroup effect:
## The target statistic equals the sum of over s_i^beh =
#, substracting c_p from  the mean for p > 0.5

p <- 1
c_p <- ifelse(1 <= 0.5, 0, 1 - mbh)
sum((mybeh[,,2]-mbh)*(mean((mybeh[,,2]-mbh))-c_p)) # 15.34 OK

################################################################################
### check totGroup
################################################################################

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
p <- 1
mymodel <- set_effect(mymodel, totGroup, depvar="mybeh", parameter=1)
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

(mbh <- mean(mybeh))
sum(mybeh[,,2] - mbh)# OK linear shape
sum((mybeh[,,2] - mbh)^2) # OK quadratic shape

# for totGroup effect:
## The target statistic equals the sum of over s_i^beh =
#, substracting c_p from  the mean for p > 0.5

c_p <- ifelse(1 <= 0.5, 0, 1 - mbh)
sum((mybeh[,,2]-mbh)*(sum((mybeh[,,2]-mbh))-c_p)) # 56.745 OK

################################################################################
### check avGroupEgoX and totGroupEgoX
################################################################################

# Model test for totGroupEgoX
mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, totGroupEgoX, depvar="mynet", covar1="mybeh")
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets # does not converge well

(mbh <- mean(mybeh))

adj <- mynet[, , 2] # adjacency matrix for the period
beh <- mybeh[, , 1] - mbh # covariate vector for the period

group_total <- sum(beh)
total_ties <- sum(adj)
total_ties * group_total

# Model test for avGroupEgoX
mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avGroupEgoX, depvar="mynet", covar1="mybeh")
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

adj <- mynet[, , 2] # adjacency matrix for the period
beh <- mybeh[, , 1]-mbh # covariate vector for the period

group_mean <- mean(beh, na.rm = TRUE)
outdeg <- rowSums(adj)

sum(outdeg * group_mean) # avGroupEgoX ok

################################################################################
### check indegAvGroup
################################################################################


mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
p <- 1
mymodel <- set_effect(mymodel, indegAvGroup, depvar="mybeh", covar1="mynet",
             parameter=1)
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, batch=TRUE, verbose=TRUE,
             control_algo=alg_alg))
ans$targets
(mbh <- mean(mybeh))
mybeh_centered <- mybeh - mbh
sum(mybeh_centered[,,2]) # OK linear shape
sum((mybeh_centered[,,2])^2) # OK quadratic shape

# for indegAvGroup effect:
## The target statistic equals the sum over s_i^beh, weighted by indegree
## substracting c_p from the mean for p > 0.5

c_p <- ifelse(p <= 0.5, 0, p - mbh)
sum( 
  (mybeh_centered[,,2]) * 
    (( sum((mybeh_centered[,,2]) * colSums(mynet[,,1])) / 
    sum(colSums(mynet[,,1])) ) - c_p )
) # 15.74569 OK

## Test for three networks without shape effects

mynet <- as_dependent_rsiena(array(c(s501, s502, s503), dim=c(50, 50, 3)))
mybeh <- as_dependent_rsiena(s50a[,1:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
p <- 1
mymodel <- set_effect(mymodel, list(linear, quad), depvar="mybeh",
             include=FALSE)

mymodel <- set_effect(mymodel, indegAvGroup, depvar="mybeh", covar1="mynet",
             parameter=1)
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, batch=TRUE, verbose=TRUE,
             control_algo=alg_alg))
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, returnDeps=TRUE, batch=TRUE,
             verbose=TRUE, prevAns=ans, control_algo=alg_alg))
ans$targets
(mbh <- mean(mybeh))
c_p <- ifelse(p <= 0.5, 0, p - mbh)
mybeh_centered <- mybeh - mbh
sum(
    (mybeh_centered[,,2]) * 
      (
        (sum((mybeh_centered[,,2]) * colSums(mynet[,,1])) / sum(colSums(mynet[,,1]))) 
          - c_p 
      )
) +
sum(
  (mybeh_centered[,,3]) * 
    (
      (sum((mybeh_centered[,,3]) * colSums(mynet[,,2])) / sum(colSums(mynet[,,2])) )
       - c_p )
) # 28.37791 ok


################################################################################
### check indegTotGroup
################################################################################

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
p <- 1
mymodel <- set_effect(mymodel, indegTotGroup, depvar="mybeh", covar1="mynet",
             parameter=1)
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, batch=TRUE, verbose=TRUE,
             control_algo=alg_alg))
ans$targets
(mbh <- mean(mybeh))
sum(mybeh[,,2] - mbh) # OK linear shape
sum((mybeh[,,2] - mbh)^2) # OK quadratic shape

# for indegtotGroup effect:
## The target statistic equals the sum over s_i^beh, weighted by
##substracting c_p from the mean for p > 0.5

c_p <- ifelse(1 <= 0.5, 0, 1 - mbh)
sum( (mybeh[,,2]-mbh) * (sum((mybeh[,,2]-mbh) * colSums(mynet[,,1])) - c_p )) # 159.575 ok


## Test for three networks without shape effects

mynet <- as_dependent_rsiena(array(c(s501, s502, s503), dim=c(50, 50, 3)))
mybeh <- as_dependent_rsiena(s50a[,1:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
p <- 1
mymodel <- set_effect(mymodel, list(linear, quad), depvar="mybeh",
             include=FALSE)

mymodel <- set_effect(mymodel, indegTotGroup, depvar="mybeh", covar1="mynet",
             parameter=1)
mymodel
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, batch=TRUE, verbose=TRUE,
             control_algo=alg_alg))
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, returnDeps=TRUE, batch=TRUE,
             verbose=TRUE, prevAns=ans, control_algo=alg_alg))
ans$targets

(mbh <- mean(mybeh))
c_p <- ifelse(1 <= 0.5, 0, 1 - mbh)
sum( (mybeh[,,2]-mbh) * ( sum((mybeh[,,2]-mbh) * colSums(mynet[,,1])) - c_p )) +
sum( (mybeh[,,3]-mbh) * ( sum((mybeh[,,3]-mbh) * colSums(mynet[,,2])) - c_p )) # 456.7178 ok

################################################################################
### check indegAvGroup_nc, indegAvGroup_noEgo, indegAvGroup_nc_noEgo
################################################################################

mynet <- sienaDependent(array(c(s501, s502, s503), dim=c(50, 50, 3)))
mybeh <- sienaDependent(s50a[,1:3], type="behavior")
mydata <- sienaDataCreate(mynet, mybeh)
p <- 1
(mbh <- mean(mybeh))
c_p <- ifelse(p <= 0.5, 0, p - mbh)
mybeh_centered <- mybeh - mbh
mycontrols <- sienaAlgorithmCreate(projname=NULL, seed=123)

mymodel <- getEffects(mydata)
mymodel <- includeEffects(mymodel, linear, quad, name='mybeh', include=FALSE)
mymodel <- setEffect(mymodel, indegAvGroup_nc, name='mybeh', interaction1='mynet', parameter=p)
mymodel
(ans <- siena07(mycontrols, data=mydata, effects=mymodel, batch=TRUE, silent=TRUE))
ans$targets
sum(mybeh[,,2] * (sum(mybeh[,,2] * colSums(mynet[,,1])) / sum(colSums(mynet[,,1])))) +
sum(mybeh[,,3] * (sum(mybeh[,,3] * colSums(mynet[,,2])) / sum(colSums(mynet[,,2])))) # indegAvGroup_nc 1078.373 ok

mymodel <- getEffects(mydata)
mymodel <- includeEffects(mymodel, linear, quad, name='mybeh', include=FALSE)
mymodel <- setEffect(mymodel, indegAvGroup_noEgo, name='mybeh', interaction1='mynet', parameter=p)
mymodel
(ans <- siena07(mycontrols, data=mydata, effects=mymodel, batch=TRUE, silent=TRUE))
ans$targets
sum(
  (mybeh_centered[,,2]) *
    (((sum((mybeh_centered[,,2]) * colSums(mynet[,,1])) - (mybeh_centered[,,2]) * colSums(mynet[,,1])) / (sum(colSums(mynet[,,1])) - colSums(mynet[,,1]))) - c_p)
) +
sum(
  (mybeh_centered[,,3]) *
    (((sum((mybeh_centered[,,3]) * colSums(mynet[,,2])) - (mybeh_centered[,,3]) * colSums(mynet[,,2])) / (sum(colSums(mynet[,,2])) - colSums(mynet[,,2]))) - c_p)
) # indegAvGroup_noEgo 25.64693 ok

mymodel <- getEffects(mydata)
mymodel <- includeEffects(mymodel, linear, quad, name='mybeh', include=FALSE)
mymodel <- setEffect(mymodel, indegAvGroup_nc_noEgo, name='mybeh', interaction1='mynet', parameter=p)
mymodel
(ans <- siena07(mycontrols, data=mydata, effects=mymodel, batch=TRUE, silent=TRUE))
ans$targets
sum(
  (mybeh[,,2]) *
    ((sum((mybeh[,,2]) * colSums(mynet[,,1])) - (mybeh[,,2]) * colSums(mynet[,,1])) / (sum(colSums(mynet[,,1])) - colSums(mynet[,,1])))
) +
sum(
  (mybeh[,,3]) *
    ((sum((mybeh[,,3]) * colSums(mynet[,,2])) - (mybeh[,,3]) * colSums(mynet[,,2])) / (sum(colSums(mynet[,,2])) - colSums(mynet[,,2])))
) # indegAvGroup_nc_noEgo 1075.618 ok

################################################################################
### check indegTotGroup_nc, indegTotGroup_noEgo, indegTotGroup_nc_noEgo
################################################################################

mymodel <- getEffects(mydata)
mymodel <- includeEffects(mymodel, linear, quad, name='mybeh', include=FALSE)
mymodel <- setEffect(mymodel, indegTotGroup_nc, name='mybeh', interaction1='mynet', parameter=p)
mymodel
(ans <- siena07(mycontrols, data=mydata, effects=mymodel, batch=TRUE, silent=TRUE))
ans$targets
sum(mybeh[,,2] * (sum(mybeh[,,2] * colSums(mynet[,,1])))) +
sum(mybeh[,,3] * (sum(mybeh[,,3] * colSums(mynet[,,2])))) # indegTotGroup_nc 123581 ok

mymodel <- getEffects(mydata)
mymodel <- includeEffects(mymodel, linear, quad, name='mybeh', include=FALSE)
mymodel <- setEffect(mymodel, indegTotGroup_noEgo, name='mybeh', interaction1='mynet', parameter=p)
mymodel
(ans <- siena07(mycontrols, data=mydata, effects=mymodel, batch=TRUE, silent=TRUE))
ans$targets
z_w2 <- mybeh[,,2] - mbh
z_w3 <- mybeh[,,3] - mbh
deg_w1 <- colSums(mynet[,,1])
deg_w2 <- colSums(mynet[,,2])
gs_w2 <- sum(z_w2 * deg_w1)
gs_w3 <- sum(z_w3 * deg_w2)
sum(z_w2 * ((gs_w2 - z_w2 * deg_w1) - (sum(deg_w1) - deg_w1) * c_p)) +
sum(z_w3 * ((gs_w3 - z_w3 * deg_w2) - (sum(deg_w2) - deg_w2) * c_p)) # indegTotGroup_noEgo 2873.967 ok

mymodel <- getEffects(mydata)
mymodel <- includeEffects(mymodel, linear, quad, name='mybeh', include=FALSE)
mymodel <- setEffect(mymodel, indegTotGroup_nc_noEgo, name='mybeh', interaction1='mynet', parameter=p)
mymodel
(ans <- siena07(mycontrols, data=mydata, effects=mymodel, batch=TRUE, silent=TRUE))
ans$targets
z_w2 <- mybeh[,,2]
z_w3 <- mybeh[,,3]
gs_w2 <- sum(z_w2 * deg_w1)
gs_w3 <- sum(z_w3 * deg_w2)
sum(z_w2 * (gs_w2 - z_w2 * deg_w1)) +
sum(z_w3 * (gs_w3 - z_w3 * deg_w2)) # indegTotGroup_nc_noEgo 120729 ok

################################################################################
### check totInAltDist2 and totInAltDist2_nc
################################################################################

## These helpers are used for multiple checks below
instars <- function(mat){
  matrix_vals <- mat
  matrix_vals[] <- 0
  for (i in 1:nrow(mat)){
    for (j in 1:nrow(mat)){
      a_row <- mat[i, c(-i, -j)]
      b_row <- mat[j, c(-i, -j)]
      matrix_vals[i, j] <- sum(a_row * b_row)
    }
  }
  diag(matrix_vals) <- 0
  return(matrix_vals)
}

divi <- function(x, y) {
  ifelse(y == 0, 0, x / y)
}

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, totInAltDist2, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=42)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

(mbh <- mean(mybeh))
sum(mybeh[,,2] - mbh)# OK linear shape
sum((mybeh[,,2] - mbh)^2) # OK quadratic shape

# for totInAltDist2 effect:
## The target statistic equals the sum of over s_i^beh =
## v_i * sum(v_h) over all two-in-star alters h of i,
## weighted by the number of common two-out-stars

instarmat <- instars(mynet[,,1])
weighted <- (mybeh[,,2]-mbh) %*% instarmat
sum((mybeh[,,2] - mbh)*weighted) # totInAltDist2 114.183 ok

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, totInAltDist2_nc, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=42)
(ans2  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans2$targets # different from totInAltDist2

(mbh <- mean(mybeh))
sum(mybeh[,,2] - mbh)# OK linear shape
sum((mybeh[,,2] - mbh)^2) # OK quadratic shape

# for totInAltDist2_nc effect:
## The sum as above, but without centering of behavior

# weighted <- divi((mybeh[,,2]) %*% instarmat, (mybeh[,,2])  %*%  (instarmat > 0))
weighted <- mybeh[,,2] %*% instarmat
sum((mybeh[,,2])*weighted) # totInAltDist2_nc 3402 ok

################################################################################
### check totAInAltDist2 and totAInAltDist2_nc
################################################################################

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, totAInAltDist2, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=42)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

(mbh <- mean(mybeh))
sum(mybeh[,,2] - mbh)# OK linear shape
sum((mybeh[,,2] - mbh)^2) # OK quadratic shape

# for totAInAltDist2 effect:
## The target statistic equals the sum of over s_i^beh =
## v_i * sum(v_h) over all two-in-star alters h of i,
## weighted by the number of common two-out-stars
## divided by the indegree of i's alter j

beh <- mybeh[, , 2]-mbh
adj <- mynet[, , 1]
n <- nrow(adj)
indeg <- colSums(adj)
stat <- numeric(n)
for (i in 1:n) {
  xi <- adj[i, ]
  denom <- indeg - xi
  denom[denom == 0] <- NA
  for (h in setdiff(1:n, i)) {
    xhj <- adj[h, ]
    contrib <- xi * xhj / denom
    contrib[is.na(contrib)] <- 0
    stat[i] <- stat[i] + (beh[h]) * sum(contrib)
  }
}
sum(beh * stat) # totAInAltDist2 42.3332 ok

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, totAInAltDist2_nc, depvar="mybeh",
             covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=42)
(ans2  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans2$targets # different from totAInAltDist2

(mbh <- mean(mybeh))
sum(mybeh[,,2] - mbh)# OK linear shape
sum((mybeh[,,2] - mbh)^2) # OK quadratic shape

# for totAInAltDist2_nc effect:
## The sum as above, but without centering of behavior

beh <- mybeh[, , 2]
adj <- mynet[, , 1]
n <- nrow(adj)
indeg <- colSums(adj)
stat <- numeric(n)
for (i in 1:n) {
  xi <- adj[i, ]
  denom <- indeg - xi
  denom[denom == 0] <- NA
  for (h in setdiff(1:n, i)) {
    xhj <- adj[h, ]
    contrib <- xi * xhj / denom
    contrib[is.na(contrib)] <- 0
    stat[i] <- stat[i] + (beh[h]) * sum(contrib)
  }
}
sum(beh * stat) # totAInAltDist2_nc 1318.7 ok

################################################################################
### check avTInAltDist2 and avTInAltDist2_nc
################################################################################

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avTInAltDist2, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=42)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

(mbh <- mean(mybeh))
sum(mybeh[,,2] - mbh)# OK linear shape
sum((mybeh[,,2] - mbh)^2) # OK quadratic shape

# for avInAltDist2 effect:
## The target statistic equals the sum of over s_i^beh =
## v_i * sum(v_h) over all two-in-star alters h of i,
## weighted by the number of common two-out-stars
## divided by the outdegree of i

instarmat <- instars(mynet[, , 1])
weighted_beh <- (mybeh[, , 2]-mbh) %*% instarmat
outdegree <- rowSums(mynet[, , 1])
weighted_beh <- divi(weighted_beh, outdegree)

sum((mybeh[, , 2]-mbh) * weighted_beh) # 34.24184 ok

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avTInAltDist2_nc, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=42)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

(mbh <- mean(mybeh))
sum(mybeh[,,2] - mbh)# OK linear shape
sum((mybeh[,,2] - mbh)^2) # OK quadratic shape

# for avInAltDist2_nc effect:
## as above, but without centering of behavior

instarmat <- instars(mynet[, , 1])
weighted_beh <- (mybeh[, , 2]) %*% instarmat
outdegree <- rowSums(mynet[, , 1])
weighted_beh <- divi(weighted_beh, outdegree)

sum((mybeh[, , 2]) * weighted_beh) # 1275.383 ok

################################################################################
### check avInAltdist2 and avInAltdist2_nc
################################################################################

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avInAltDist2, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=42)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

(mbh <- mean(mybeh))
sum(mybeh[,,2] - mbh)# OK linear shape
sum((mybeh[,,2] - mbh)^2) # OK quadratic shape

# for avInAltDist2 effect:
## The target statistic equals the sum of over s_i^beh =
## v_i * sum(v_h) over all two-in-star alters h of i,
## weighted by the number of common two-out-stars
## divided by the outdegree of i

adj <- mynet[, , 1]
beh <- mybeh[, , 2] - mbh
n <- nrow(adj)
indeg <- colSums(adj)
stat <- numeric(n)
for (i in 1:n) {
  xi <- adj[i, ]
  denom <- indeg - xi
  denom[denom == 0] <- NA
  for (h in setdiff(1:n, i)) {
    xhj <- adj[h, ]
    contrib <- xi * xhj / denom
    contrib[is.na(contrib)] <- 0
    stat[i] <- stat[i] + beh[h] * sum(contrib)
  }
}
outdegree <- rowSums(mynet[, , 1])
stat <- divi(stat, outdegree)
sum(beh * stat) # 15.34422 ok

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, avInAltDist2_nc, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=42)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

(mbh <- mean(mybeh))
sum(mybeh[,,2] - mbh)# OK linear shape
sum((mybeh[,,2] - mbh)^2) # OK quadratic shape

# for avInAltDist2_nc effect:
## as above, but without centering of behavior

adj <- mynet[, , 1]
beh <- mybeh[, , 2]
n <- nrow(adj)
indeg <- colSums(adj)
stat <- numeric(n)
for (i in 1:n) {
  xi <- adj[i, ]
  denom <- indeg - xi
  denom[denom == 0] <- NA
  for (h in setdiff(1:n, i)) {
    xhj <- adj[h, ]
    contrib <- xi * xhj / denom
    contrib[is.na(contrib)] <- 0
    stat[i] <- stat[i] + beh[h] * sum(contrib)
  }
}
outdegree <- rowSums(mynet[, , 1])
stat <- divi(stat, outdegree)
sum(beh * stat) # 514.7194 ok

################################################################################
### check totGwdspFBAlt and totGwdspFBAlt_nc
################################################################################

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, totGwdspFBAlt, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=42)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

(mbh <- mean(mybeh))

## The target statistic equals sum of over s_i^beh =
## z_i * sum(z_h) over all two-in-star alters h of i,
## weighted by the the geometrically weighted number of common two-out-stars

instarmat <- instars(mynet[, , 1])
alpha <- 0.69
weight_mat <- exp(alpha) * (1 - (1 - exp(-alpha))^instarmat)
weighted_beh <- (mybeh[, , 2] - mbh) %*% weight_mat
sum((mybeh[, , 2] - mbh) * weighted_beh) # 89.68582 ok

## Check Contributions
## calculateChangeContribution: difference * sum_{j!=ego} centeredValue(j) *
## lcumulativeWeight[inTwoStarCount(ego,j)], evaluated at wave 1

staticChangeContributions <- RSiena:::getChangeContributions(data=mydata, effects=mymodel)
conts <- staticChangeContributions[[1]][[1]][[5]] # period 1, effect 5 (totGwdspFBAlt)
conts <- do.call(rbind, conts)

adj <- mynet[, , 1]
n <- nrow(adj)
manual_contribs <- matrix(NA, n, 3)
for (ego in 1:n) {
  current_value <- mybeh[, , 1][ego]
  for (delta in c(-1, 0, 1)) {
    newval <- current_value + delta
    col <- delta + 2
    if (newval < 1 || newval > 5) {
      manual_contribs[ego, col] <- NA
    } else {
      change_stat <- sum((mybeh[, , 1][-ego] - mbh) * weight_mat[ego, -ego])
      manual_contribs[ego, col] <- delta * change_stat
    }
  }
}
all.equal(manual_contribs, conts) # TRUE



mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, totGwdspFBAlt_nc, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=42)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets # different from totGwdspFBAlt

(mbh <- mean(mybeh))

## same as above but without centering of behavior

instarmat <- instars(mynet[, , 1])
alpha <- 0.69
weight_mat <- exp(alpha) * (1 - (1 - exp(-alpha))^instarmat)
weighted_beh <- (mybeh[, , 2]) %*% weight_mat
sum((mybeh[, , 2]) * weighted_beh) # 3118.14 ok

## Check Contributions (non-centered: raw value(j), not centeredValue(j))

staticChangeContributions <- RSiena:::getChangeContributions(data=mydata, effects=mymodel)
conts <- staticChangeContributions[[1]][[1]][[5]] # period 1, effect 5 (totGwdspFBAlt_nc)
conts <- do.call(rbind, conts)

adj <- mynet[, , 1]
n <- nrow(adj)
manual_contribs <- matrix(NA, n, 3)
for (ego in 1:n) {
  current_value <- mybeh[, , 1][ego]
  for (delta in c(-1, 0, 1)) {
    newval <- current_value + delta
    col <- delta + 2
    if (newval < 1 || newval > 5) {
      manual_contribs[ego, col] <- NA
    } else {
      change_stat <- sum(mybeh[, , 1][-ego] * weight_mat[ego, -ego])
      manual_contribs[ego, col] <- delta * change_stat
    }
  }
}
all.equal(manual_contribs, conts) # TRUE

################################################################################
### check totGwdspFFAlt and totGwdspFFAlt_nc
################################################################################

# Helper function for forward two-paths
forward_twopaths <- function(adj) {
  # For each i, j: number of k such that i->k and k->j
  mat <- adj %*% adj
  diag(mat) <- 0
  return(mat)
}

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, totGwdspFFAlt, depvar="mybeh", covar1="mynet")
mymodel
alg_alg <- set_algorithm_saom(seed=42, n3=100, nsub=2)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

# geometrically weighted number of two-paths weighted
# behavior over alters in distance 2

(mbh <- mean(mybeh))
adj <- mynet[, , 1]
alpha <- 0.69
twopath_mat <- forward_twopaths(adj)
weight_mat <- exp(alpha) * (1 - (1 - exp(-alpha))^twopath_mat)
weighted_beh <- (mybeh[, , 2] - mbh) %*% weight_mat
sum((mybeh[, , 2] - mbh) * weighted_beh) # 87.40375 ok

## Check Contributions
## calculateChangeContribution: difference * sum_{j!=ego} centeredValue(j) *
## lcumulativeWeight[twoPathCount(ego,j)], evaluated at wave 1

staticChangeContributions <- RSiena:::getChangeContributions(data=mydata, effects=mymodel)
conts <- staticChangeContributions[[1]][[1]][[5]] # period 1, effect 5 (totGwdspFFAlt)
conts <- do.call(rbind, conts)

n <- nrow(adj)
manual_contribs <- matrix(NA, n, 3)
for (ego in 1:n) {
  current_value <- mybeh[, , 1][ego]
  for (delta in c(-1, 0, 1)) {
    newval <- current_value + delta
    col <- delta + 2
    if (newval < 1 || newval > 5) {
      manual_contribs[ego, col] <- NA
    } else {
      change_stat <- sum((mybeh[, , 1][-ego] - mbh) * weight_mat[ego, -ego])
      manual_contribs[ego, col] <- delta * change_stat
    }
  }
}
all.equal(manual_contribs, conts) # TRUE


mynet <- as_dependent_rsiena(array(c(s501,s502, s503), dim=c(50, 50, 3)))
mybeh <- as_dependent_rsiena(s50a[,1:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, totGwdspFFAlt_nc, depvar="mybeh", covar1="mynet")
mymodel <- set_effect(mymodel, quad_nc, depvar="mybeh")
mymodel <- set_effect(mymodel, quad, depvar="mybeh", include=FALSE)
mymodel
alg_alg <- set_algorithm_saom(seed=42, n3=100, nsub=2)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets # different from totGwdspFFAlt


## same as above but without centering of behavior
alpha <- 0.69
twopath_mat1 <- forward_twopaths(mynet[, , 1])
weight_mat1 <- exp(alpha) * (1 - (1 - exp(-alpha))^twopath_mat1)
stat1 <- sum(mybeh[, , 2] * (mybeh[, , 2] %*% weight_mat1))

twopath_mat2 <- forward_twopaths(mynet[, , 2])
weight_mat2 <- exp(alpha) * (1 - (1 - exp(-alpha))^twopath_mat2)
stat2 <- sum(mybeh[, , 3] * (mybeh[, , 3] %*% weight_mat2))

stat2   #  2691.373
stat1 + stat2 # 5025.376 OK


## Check Contributions

staticChangeContributions <- RSiena:::getChangeContributions(data=mydata, effects=mymodel)

## Check if it works for density

conts <- staticChangeContributions[[1]][[1]][[1]] # period 2, effect 1 (density)
conts <- do.call(rbind, conts)
adj <- mynet[, , 1]
manual_contribs <- 1-2*adj
diag(manual_contribs) <- 0
all.equal(manual_contribs, conts) # TRUE

## Trying to manually compute contributions for totGwdspFFAlt_nc
## and compare with extracted ones
# period 2, effect 5 (totGwdspFFAlt_nc)
conts <- staticChangeContributions[[1]][[1]][[5]]
conts <- do.call(rbind, conts)

n <- nrow(adj)
alpha <- 0.69
twopath_mat <- forward_twopaths(adj)
weight_mat <- exp(alpha) * (1 - (1 - exp(-alpha))^twopath_mat)
manual_contribs <- matrix(NA, n, 3)
for (ego in 1:n) {
  current_value <- mybeh[, , 1][ego]
  for (delta in c(-1, 0, 1)) {
    newval <- current_value + delta
    col <- delta + 2
    if (newval < 1 || newval > 5) {
      manual_contribs[ego, col] <- NA
    } else {
      change_stat <- sum(mybeh[, , 1][-ego] * weight_mat[ego, -ego])
      manual_contribs[ego, col] <- delta * change_stat
    }
  }
}

all.equal(manual_contribs, conts) # TRUE

## Also check period 2

conts <- staticChangeContributions[[1]][[2]][[1]]
# period 2, effect 1 (density)
conts <- do.call(rbind, conts)
adj <- mynet[, , 2]
manual_contribs <- 1-2*adj
diag(manual_contribs) <- 0
all.equal(manual_contribs, conts) # TRUE

conts <- staticChangeContributions[[1]][[2]][[5]]
# period 2, effect 5 (totGwdspFFAlt_nc)
conts <- do.call(rbind, conts)

adj <- mynet[, , 2]
n <- nrow(adj)
alpha <- 0.69
twopath_mat <- forward_twopaths(adj)
weight_mat <- exp(alpha) * (1 - (1 - exp(-alpha))^twopath_mat)
manual_contribs <- matrix(NA, n, 3)
for (ego in 1:n) {
  current_value <- mybeh[, , 2][ego]
  for (delta in c(-1, 0, 1)) {
    newval <- current_value + delta
    col <- delta + 2
    if (newval < 1 || newval > 5) {
      manual_contribs[ego, col] <- NA
    } else {
      change_stat <- sum(mybeh[, , 2][-ego] * weight_mat[ego, -ego])
      manual_contribs[ego, col] <- delta * change_stat
    }
  }
}

all.equal(manual_contribs, conts) # TRUE


################################################################################
### check popAlt and totPopAlt
################################################################################

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
mymodel <- make_specification(mydata)

# popAlt
mymodel <- set_effect(mymodel, popAlt, depvar="mybeh", covar1="mynet")
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

(mbh <- mean(mybeh))

indeg <- colSums(mynet[, , 1])
outdeg <- rowSums(mynet[, , 1])
avg_popularity <- vapply(1:nrow(mynet[, , 1]), function(i) {
  alters <- which(mynet[, , 1][i, ] != 0)
  if (length(alters) > 0) {
    mean(indeg[alters])
  } else {
    0
  }
}, FUN.VALUE=1)

sum((mybeh[,,2] - mbh)*avg_popularity) # popAlt 26.611 ok

# totPopAlt
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, totPopAlt, depvar="mybeh", covar1="mynet")
alg_alg <- set_algorithm_saom(seed=123)
(ans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg))
ans$targets

popalt_stat <- vapply(1:nrow(s502), function(i) {
  alters <- which(s502[i, ] != 0)
  sum(indeg[alters])
}, FUN.VALUE=1)

sum((mybeh[,,2] - mbh)*popalt_stat) # totPopAlt 99.22 ok


################################################################################
### check avXAlt, totXAlt, avXInAlt, totXInalt, avXRecAlt, totXRecAlt,
###       avSameXAlt, totSameXAlt,avSameXInAlt, totSameXInalt,
###       avSameXRecAlt, totSameXRecAlt
################################################################################


mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,1:2])
mycov <- as_covariate_rsiena(s50s[,1])
mydata <- make_data_rsiena(mynet, mybeh, mycov)

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, avXAlt, depvar="mybeh", covar1="mycov",
             covar2="mynet")
alg_alg <- set_algorithm_saom(seed=123, n3=300, nsub=2)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets
# [1] 106.0000 122.0000  90.0000  27.0000   5.5000  71.1050  12.2949
mybeh[,,]
meanbeh <- mean(mybeh)
sum(mybeh[,1,2]-meanbeh) # 5.5 OK linear
sum((mybeh[,1,2]-meanbeh)^2) # 71.1050  OK quad

cova <- mydata$cCovars[[1]]
degs <- rowSums(s502)
inv  <- function(x){ifelse(x==0, 0, 1/x)}
ddegs <- diag(inv(degs))
rowSums( ddegs %*% s502)
sum((mybeh[,,2] - meanbeh) * ( (ddegs %*%mynet[,,1]) %*% cova)) #  12.2949 OK

myeff2 <- make_specification(mydata)
myeff2 <- set_effect(myeff2, totXAlt, depvar="mybeh", covar1="mycov",
             covar2="mynet")
myeff2 <- set_effect(myeff2, outdeg, depvar="mybeh", covar1="mynet")
alg_alg <- set_algorithm_saom(seed=123, n3=300, nsub=2)
(ans2  <- siena(data=mydata, effects=myeff2, control_algo=alg_alg))
ans2$targets
# [1] 106.0000 122.0000  90.0000  27.0000   5.5000  71.1050   25.1600  12.2949  40.8392
sum((mybeh[,,2] - meanbeh) * ( mynet[,,1] %*% cova)) #  40.8392 OK

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, avXInAlt, depvar="mybeh", covar1="mycov",
             covar2="mynet")
alg_alg <- set_algorithm_saom(seed=123, n3=300, nsub=2)
(ans  <- siena(data=mydata, effects=myeff, thetaBound=200,
             control_algo=alg_alg))
ans$targets
# [1] 106.0000 122.0000  90.0000  27.0000   5.5000  71.1050  16.80043

cova <- mydata$cCovars[[1]]
degs <- colSums(s502)
ddegs <- diag(inv(degs))
colSums( s502 %*% ddegs )
sum((mybeh[,,2] - meanbeh) * ( (ddegs %*%t(mynet[,,1])) %*% cova)) #  16.80043 OK

myeff2 <- make_specification(mydata)
myeff2 <- set_effect(myeff2, totXInAlt, depvar="mybeh", covar1="mycov",
             covar2="mynet")
alg_alg <- set_algorithm_saom(seed=123, n3=300, nsub=2)
(ans2  <- siena(data=mydata, effects=myeff2, control_algo=alg_alg))
ans2$targets
# [1] 106.0000 122.0000  90.0000  27.0000   5.5000  71.1050  48.5592
sum((mybeh[,,2] - meanbeh) * (t(mynet[,,1]) %*% cova)) #  48.5592 OK

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, avXRecAlt, depvar="mybeh", covar1="mycov",
             covar2="mynet")
alg_alg <- set_algorithm_saom(seed=123, n3=300, nsub=2)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets
# [1] 106.0000 122.0000  90.0000  27.0000   5.5000  71.1050   14.32523

snet <- mynet[,,1] * t(mynet[,,1])
cova <- mydata$cCovars[[1]]
degs <- colSums(snet)
ddegs <- diag(inv(degs))
colSums( snet %*% ddegs )
sum((mybeh[,,2] - meanbeh) * ( (ddegs %*%snet ) %*% cova)) #  14.32523 OK

myeff2 <- make_specification(mydata)
myeff2 <- set_effect(myeff2, totXRecAlt, depvar="mybeh", covar1="mycov",
             covar2="mynet")
alg_alg <- set_algorithm_saom(seed=123, n3=300, nsub=2)
(ans2  <- siena(data=mydata, effects=myeff2, control_algo=alg_alg))
ans2$targets
# [1] 106.0000 122.0000  90.0000  27.0000   5.5000  71.1050 23.904
sum((mybeh[,,2] - meanbeh) * (snet %*% cova)) #  23.904 OK

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, avSameXAlt, depvar="mybeh", covar1="mycov",
             covar2="mynet")
alg_alg <- set_algorithm_saom(seed=123, n3=300, nsub=2)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets
# [1] 106.0000 122.0000  90.0000  27.0000   5.5000  71.1050 -6.106333

cova <- mydata$cCovars[[1]]
coveq <- 1*outer(cova,cova,"==")
degs <- rowSums(s502)
inv  <- function(x){ifelse(x==0, 0, 1/x)}
divi <- function(x,y){ifelse(y==0, 0, x/y)}
ddegs <- diag(inv(degs))
rowSums( ddegs %*% s502)
sum((mybeh[,,2] - meanbeh) * divi(rowSums( mynet[,,1] * coveq), rowSums(mynet[,,1]))) #   -6.106333 OK

myeff2 <- make_specification(mydata)
myeff2 <- set_effect(myeff2, totSameXAlt, depvar="mybeh", covar1="mycov",
             covar2="mynet")
alg_alg <- set_algorithm_saom(seed=123, n3=300, nsub=2)
(ans2  <- siena(data=mydata, effects=myeff2, control_algo=alg_alg))
ans2$targets
# [1] 106.0000 122.0000  90.0000  27.0000   5.5000  71.1050   25.1600   -5.170
sum((mybeh[,,2] - meanbeh) * rowSums( mynet[,,1] * coveq)) #  -5.170 OK

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, avSameXInAlt, depvar="mybeh", covar1="mycov",
             covar2="mynet")
alg_alg <- set_algorithm_saom(seed=123, n3=300, nsub=2)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets
# [1] 106.0000 122.0000  90.0000  27.0000   5.5000  71.1050  -7.843833
cova <- mydata$cCovars[[1]]
coveq <- 1*outer(cova,cova,"==")
degs <- colSums(s502)
ddegs <- diag(inv(degs))
rowSums( ddegs %*% t(s502))
sum((mybeh[,,2] - meanbeh) * divi(rowSums( t(mynet[,,1]) * coveq), colSums(mynet[,,1]))) # -7.843833 OK

myeff2 <- make_specification(mydata)
myeff2 <- set_effect(myeff2, totSameXInAlt, depvar="mybeh", covar1="mycov",
             covar2="mynet")
alg_alg <- set_algorithm_saom(seed=123, n3=300, nsub=2)
(ans2  <- siena(data=mydata, effects=myeff2, control_algo=alg_alg))
ans2$targets
# [1] 106.0000 122.0000  90.0000  27.0000   5.5000  71.1050   25.1600  -12.170
sum((mybeh[,,2] - meanbeh) * (rowSums( t(mynet[,,1]) * coveq))) # -12.170 OK

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, avSameXRecAlt, depvar="mybeh", covar1="mycov",
             covar2="mynet")
alg_alg <- set_algorithm_saom(seed=123, n3=300, nsub=2)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets
# [1] 106.0000 122.0000  90.0000  27.0000   5.5000  71.1050    -6.733333
cova <- mydata$cCovars[[1]]
coveq <- 1*outer(cova,cova,"==")
snet <- mynet[,,1] * t(mynet[,,1])
degs <- colSums(s502)
ddegs <- diag(inv(degs))
rowSums( ddegs %*% t(s502))
sum((mybeh[,,2] - meanbeh) * divi(rowSums( snet * coveq), rowSums(snet))) #  -6.733333 OK

myeff2 <- make_specification(mydata)
myeff2 <- set_effect(myeff2, totSameXRecAlt, depvar="mybeh", covar1="mycov",
             covar2="mynet")
alg_alg <- set_algorithm_saom(seed=123, n3=300, nsub=2)
(ans2  <- siena(data=mydata, effects=myeff2, control_algo=alg_alg))
ans2$targets
# [1] 106.0000 122.0000  90.0000  27.0000   5.5000  71.1050   25.1600  -13.480
sum((mybeh[,,2] - meanbeh) * (rowSums( snet * coveq))) # -13.48 OK

################################################################################
### check avAltSameX, totAltSameX, avRecAltSameX, totRecAltSameX
################################################################################

mynet <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,1:2])
mycov <- as_covariate_rsiena(s50s[,1])
mydata <- make_data_rsiena(mynet, mybeh, mycov)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, avAltSameX, depvar="mybeh", covar1="mycov",
             covar2="mynet")
alg_alg <- set_algorithm_saom(seed=1447, n3=300, nsub=2)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets
#  106.00000 122.00000  90.00000  27.00000   5.50000  71.10500 -13.48000  26.10557

divi <- function(x,y){ifelse(y==0, 0, x/y)}
cova <- mydata$cCovars[[1]]
coveq <- 1*outer(cova,cova,"==")
meanbeh <- mean(mybeh)
sum( (mybeh[,,2] - meanbeh) *
    divi((s502*coveq) %*% (mybeh[,,2] - meanbeh) , rowSums(s502*coveq))) # 26.10557 OK

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, totAltSameX, depvar="mybeh", covar1="mycov",
             covar2="mynet")
alg_alg <- set_algorithm_saom(seed=1447, n3=300, nsub=2)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets
# 1] 106.0000 122.0000  90.0000  27.0000   5.5000  71.1050  45.8183
sum( (mybeh[,,2] - meanbeh) * (s502*coveq) %*% (mybeh[,,2] - meanbeh))
# 45.8183 OK

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, avRecAltSameX, depvar="mybeh", covar1="mycov",
             covar2="mynet")
alg_alg <- set_algorithm_saom(seed=1447, n3=300, nsub=2)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets
#  106.00000 122.00000  90.00000  27.00000   5.50000  71.10500  17.52373

snet <- mynet[,,1] * t(mynet[,,1])
sum( (mybeh[,,2] - meanbeh) *
    divi((snet*coveq) %*% (mybeh[,,2] - meanbeh) , rowSums(snet*coveq))) #  17.52373 OK

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, totRecAltSameX, depvar="mybeh", covar1="mycov",
             covar2="mynet")
alg_alg <- set_algorithm_saom(seed=1447, n3=300, nsub=2)
(ans  <- siena(data=mydata, effects=myeff, control_algo=alg_alg))
ans$targets
#  [1] 106.0000 122.0000  90.0000  27.0000   5.5000  71.1050  33.7252

snet <- mynet[,,1] * t(mynet[,,1])
sum( (mybeh[,,2] - meanbeh) * (snet*coveq) %*% (mybeh[,,2] - meanbeh))
# 33.7252 OK


################################################################################
### check parameters 0 and -1 for outPop and inAct
################################################################################

mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, inAct)
ans <- siena(mydata, effects=myeff)
ans$targets
# 116  70 306
myeff <- set_effect(myeff, inAct, parameter=0)
(ans <- siena(mydata, effects=myeff))
ans$targets
# 116  70 288
myeff <- set_effect(myeff, inAct, parameter=-1)
(ans <- siena(mydata, effects=myeff))
ans$targets
# 116  70 594
sum(rowSums(s502)*colSums(s502)) # 306 OK
sum(rowSums(s502)*colSums(s501)) # 288 OK
sum(rowSums(s502)*colSums(s501+s502)) # 594 OK

algo <- set_algorithm_saom(seed=1234)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, outPop)
(ans <- siena(mydata, effects=myeff, control_algo=algo))
ans$targets
# 116  70 306
myeff <- set_effect(myeff, outPop, parameter=0)
(ans <- siena(mydata, effects=myeff, control_algo=algo))
ans$targets
# 116  70 307
myeff <- set_effect(myeff, outPop, parameter=-1)
(ans <- siena(mydata, effects=myeff, control_algo=algo))
ans$targets
# 116  70 613


sum(rowSums(s502)*colSums(s502)) # 306 OK
sum(rowSums(s501)*colSums(s502)) # 307 OK
sum(rowSums(s501+s502)*colSums(s502)) # 613 OK

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, list(inAct, outPop))
(ans <- siena(mydata, effects=myeff, control_algo=algo)) #diverges
ans$targets
# 116  70 306 306
myeff <- set_effect(myeff, inAct, parameter=0)
myeff <- set_effect(myeff, outPop, parameter=0)
myeff
(ans <- siena(mydata, effects=myeff, control_algo=algo))
ans$targets #  116  70 307 288
myeff <- set_effect(myeff, inAct, parameter=-1)
myeff <- set_effect(myeff, outPop, parameter=-1)
myeff
(ans <- siena(mydata, effects=myeff, control_algo=algo))
ans$targets # 116  70 613 594 OK


myeff <- make_specification(mydata)
myeff <- set_effect(myeff, outPopSqrt)
(ans <- siena(mydata, effects=myeff, control_algo=algo))
ans$targets
#  116.000  70.000 182.625

sum(sqrt(rowSums(s502))*colSums(s502)) # 182.625
myeff <- set_effect(myeff, outPopSqrt, parameter=0)
(ans <- siena(mydata, effects=myeff, control_algo=algo))
# error message:)
# effect outPopSqrt needs an internal effect parameter at least 1


myeff <- make_specification(mydata)
myeff <- set_effect(myeff, inActSqrt)
(ans <- siena(mydata, effects=myeff, control_algo=algo))
ans$targets
#  116.000  70.000  174.5797
sum((rowSums(s502))*sqrt(colSums(s502))) # 174.5797 OK

myeff <- set_effect(myeff, inActSqrt, parameter=0)
(ans <- siena(mydata, effects=myeff, control_algo=algo))
ans$targets # 16.0000  70.0000 171.6464
sum((rowSums(s502))*sqrt(colSums(s501))) #171.6464 OK


myeff <- set_effect(myeff, inActSqrt, parameter=-1)
(ans <- siena(mydata, effects=myeff, control_algo=algo))
ans$targets # 16.0000  70.0000 250.0313

sum((rowSums(s502))*sqrt(colSums(s501+s502))) # 250.0313 OK

################################################################################
### check outdegMixedPop
################################################################################

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,1:2], type="behavior")
(mydata <- make_data_rsiena(mynet1, mynet2, mybeh))
myalg <- set_algorithm_saom(seed=123)

effs <- make_specification(mydata)
(effs <- set_effect(effs, outdegMixedPop, depvar='mybeh', covar1='mynet1', covar2='mynet2'))
(ans <- siena(data=mydata, effects=effs, control_algo=myalg))
ans$targets
pop <- colSums(s502)
sum((mybeh[,1,2]- mean(mybeh))* (s501 %*% pop)) #  62.070 OK

effs <- make_specification(mydata)
(effs <- set_effect(effs, indegMixedPop, depvar='mybeh', covar1='mynet1', covar2='mynet2'))
(ans <- siena(data=mydata, effects=effs, control_algo=myalg))
ans$targets
sum((mybeh[,1,2]- mean(mybeh))* (t(s501) %*% pop)) #  74.07 OK

################################################################################
### check XWX  WXX
################################################################################

advice <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
trust <- as_covariate_rsiena(s503, type="oneMode")
mydata <- make_data_rsiena(advice,trust)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, XWX, depvar="advice", covar1="trust")
alg_alg <- set_algorithm_saom(seed=123)
myans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg)
myans
myans$targets  # 116  70  92


# for XWX effect:
sum(diag(s502 %*% t(s503) %*% t(s502))) # 92 OK

# Now WXX
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, WXX, depvar="advice", covar1="trust")
alg_alg <- set_algorithm_saom(seed=123)
myans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg)
myans
myans$targets  #   116  70  83

# for WXX effect:
sum(diag(s502 %*% t(s502) %*% t(s503))) # 83 OK

# now for two-mode

senders <- as_nodeset_rsiena(50, nodeSetName="senders")
recipients <- as_nodeset_rsiena(30, nodeSetName="recipients")
mynet <- as_dependent_rsiena(array(c(s501[,1:30], s502[,1:30]), dim=c(50, 30, 2)),
                         type="bipartite", nodeSet=c("senders","recipients"),
                         allowOnly=FALSE)
mycov <- as_covariate_rsiena(s503, type="oneMode", nodeSet="senders")

mydata2 <- make_data_rsiena(mynet, mycov, nodeSets=list(senders,recipients))
mymodel2 <- make_specification(mydata2)
mymodel2 <- set_effect(mymodel2, WXX, depvar="mynet", covar1="mycov")
alg_alg <- set_algorithm_saom(seed=123)
myans2  <- siena(data=mydata2, effects=mymodel2, control_algo=alg_alg)
myans2
myans2$targets # 65 40

sum(diag(s502[,1:30] %*% t(s502[,1:30]) %*% t(s503))) # 40 OK

# and interchanging the modes
senders <- as_nodeset_rsiena(30, nodeSetName="senders")
recipients <- as_nodeset_rsiena(50, nodeSetName="recipients")
mynet <- as_dependent_rsiena(array(c(s501[1:30,], s502[1:30,]), dim=c(30, 50, 2)),
                         type="bipartite", nodeSet=c("senders","recipients"),
                         allowOnly=FALSE)
mycov <- as_covariate_rsiena(s503[1:30,1:30], type="oneMode", nodeSet="senders")

mydata2 <- make_data_rsiena(mynet, mycov, nodeSets=list(senders,recipients))
mymodel2 <- make_specification(mydata2)
mymodel2 <- set_effect(mymodel2, WXX, depvar="mynet", covar1="mycov")
alg_alg <- set_algorithm_saom(seed=123)
myans2  <- siena(data=mydata2, effects=mymodel2, control_algo=alg_alg)
myans2
myans2$targets #  66 29

sum(diag(s502[1:30,] %*% t(s502[1:30,]) %*% t(s503[1:30,1:30]))) # 29 OK

################################################################################
### check WXZX
################################################################################

# For one-mode
advice <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
trust <- as_covariate_rsiena(s503, type="oneMode")
s504 <- 2*t(s503) - s503*t(s503)
friend <- as_covariate_rsiena(s504, type="oneMode")
mydata <- make_data_rsiena(advice,trust,friend)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, WXZX, depvar="advice", covar1="trust", covar2="friend")
alg_alg <- set_algorithm_saom(seed=123)
myans  <- siena(data=mydata, effects=mymodel, control_algo=alg_alg)
myans
myans$targets  # 116  70  369

matXZ <- s502 %*% s504
matWXZ <- s503 %*% matXZ
matXWXZ <- s502 * matWXZ
sum(matXWXZ) # 369 OK

# now for two-mode

senders <- as_nodeset_rsiena(50, nodeSetName="senders")
recipients <- as_nodeset_rsiena(30, nodeSetName="recipients")
mynet <- as_dependent_rsiena(array(c(s501[,1:30], s502[,1:30]), dim=c(50, 30, 2)),
                         type="bipartite", nodeSet=c("senders","recipients"),
                         allowOnly=FALSE)
trust <- as_covariate_rsiena(s503, type="oneMode", nodeSet="senders")
s504 <- 2*t(s503) - s503*t(s503)
friend <- as_covariate_rsiena(s504[1:30,1:30], type="oneMode", nodeSet="recipients")
trust
friend

mydata2 <- make_data_rsiena(mynet, trust, friend, nodeSets=list(senders,recipients))
mymodel2 <- make_specification(mydata2)
mymodel2 <- set_effect(mymodel2, WXZX, depvar="mynet", covar1="trust", covar2="friend")
alg_alg <- set_algorithm_saom(seed=123)
myans2  <- siena(data=mydata2, effects=mymodel2, control_algo=alg_alg)
myans2
myans2$targets # 65 145

matXZ <- s502[,1:30] %*% s504[1:30,1:30]
matWXZ <- s503 %*% matXZ
matXWXZ <- s502[,1:30] * matWXZ
sum(matXWXZ) # 145 OK

# and interchanging the modes
senders <- as_nodeset_rsiena(30, nodeSetName="senders")
recipients <- as_nodeset_rsiena(50, nodeSetName="recipients")
mynet <- as_dependent_rsiena(array(c(s501[1:30,], s502[1:30,]), dim=c(30, 50, 2)),
                         type="bipartite", nodeSet=c("senders","recipients"),
                         allowOnly=FALSE)
trust <- as_covariate_rsiena(s503[1:30,1:30], type="oneMode", nodeSet="senders")
s504 <- 2*t(s503) - s503*t(s503)
friend <- as_covariate_rsiena(s504, type="oneMode", nodeSet="recipients")

mydata2 <- make_data_rsiena(mynet, trust, friend, nodeSets=list(senders,recipients))
mymodel2 <- make_specification(mydata2)
mymodel2 <- set_effect(mymodel2, WXZX, depvar="mynet", covar1="trust", covar2="friend")
alg_alg <- set_algorithm_saom(seed=123)
myans2  <- siena(data=mydata2, effects=mymodel2, control_algo=alg_alg)
myans2
myans2$targets #  66 148

matXZ <- s502[1:30,] %*% s504
matWXZ <- s503[1:30,1:30] %*% matXZ
matXWXZ <- s502[1:30,] * matWXZ
sum(matXWXZ) # 148 OK

################################################################################
### check actAlt
################################################################################

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,1:2], type="behavior")
(mydata <- make_data_rsiena(mynet1, mybeh))
myalg <- set_algorithm_saom(seed=123)

effs <- make_specification(mydata)
(effs <- set_effect(effs, list(actAlt, totActAlt), depvar='mybeh', covar1='mynet1'))
(ans <- siena(data=mydata, effects=effs, control_algo=myalg))
ans$targets
outdeg <- rowSums(s501)
mybeh_centered <- mybeh - mean(mybeh)
divi <- function(a,b){ifelse(b==0, 0, a/b)}
sum((mybeh_centered[,1,2]) * divi(s501 %*% outdeg, outdeg))  # actAlt 21.32617 ok
sum((mybeh_centered[,1,2])* (s501 %*% outdeg))  # totActAlt 80 ok

effs <- make_specification(mydata)
(effs <- set_effect(effs, list(actAlt_nc, totActAlt_nc), depvar='mybeh', covar1='mynet1'))
(ans <- siena(data=mydata, effects=effs, control_algo=myalg))
ans$targets
sum((mybeh[,1,2]) * divi(s501 %*% outdeg, outdeg))  # actAlt_nc 382.9667 ok
sum((mybeh[,1,2])* (s501 %*% outdeg))  # totActAlt_nc 977 ok

# no need to also check contributions as they are using the same function

################################################################################
### check non centered popAlt and totPopAlt versions
################################################################################

mynet <- sienaDependent(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- sienaDependent(s50a[,2:3], type="behavior")
mydata <- sienaDataCreate(mynet, mybeh)
mymodel <- getEffects(mydata)
mycontrols <- sienaAlgorithmCreate(projname=NULL, seed=123)

# popAlt
mymodel <- includeEffects(mymodel, popAlt_nc, name='mybeh', interaction1='mynet')
(ans <- siena07(mycontrols, data=mydata, effects=mymodel))
ans$targets

indeg <- colSums(mynet[, , 1])
outdeg <- rowSums(mynet[, , 1])
avg_popularity <- vapply(1:nrow(mynet[, , 1]), function(i) {
  alters <- which(mynet[, , 1][i, ] != 0)
  if (length(alters) > 0) {
    mean(indeg[alters])
  } else {
    0
  }
}, FUN.VALUE=1)

sum((mybeh[,,2])*avg_popularity) # popAlt 514.2333 ok

# totPopAlt
mymodel <- getEffects(mydata)
mymodel <- includeEffects(mymodel, totPopAlt_nc, name='mybeh', interaction1='mynet')
(ans <- siena07(mycontrols, data=mydata, effects=mymodel))
ans$targets

popalt_stat <- vapply(1:nrow(s502), function(i) {
  alters <- which(s502[i, ] != 0)
  sum(indeg[alters])
}, FUN.VALUE=1)

sum((mybeh[,,2])*popalt_stat) # totPopAlt 1346‚ ok

################################################################################
### check non centered totGwInAltDist2 (FB) totGwAltDist2 (FF) version
################################################################################

mynet <- sienaDependent(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- sienaDependent(s50a[,2:3], type="behavior")
mydata <- sienaDataCreate(mynet, mybeh)
mymodel <- getEffects(mydata)
mycontrols <- sienaAlgorithmCreate(projname=NULL, seed=123)

alpha <- 0.69
mymodel <- includeEffects(mymodel, totGwdist2FBAlt_nc, totGwdist2FFAlt_nc, name='mybeh',
	interaction1='mynet', parameter=alpha)
(ans <- siena07(mycontrols, data=mydata, effects=mymodel))
ans$targets

adj <- s502
beh <- mybeh[, , 2]
n <- nrow(adj)

# totGwdist2FFAlt_nc

weighted_alter_sum <- vapply(1:n, function(i) {
	total_contrib <- 0
	for (j in which(adj[i, ] != 0)) {		# i's out-ties: i -> j (FF first hop)
		total <- sum(adj[j, ] * beh * (seq_len(n) != i))	# j's out-ties: j -> h,
			# excluding h == i (FF second hop, ego-exclusion guard)
		total_contrib <- total_contrib +
			exp(alpha) * (1 - (1 - exp(-alpha))^total)
	}
	total_contrib
}, FUN.VALUE=1)

sum(beh * weighted_alter_sum) # 707.6383 ok

## Check Contributions for totGwdist2FFAlt_nc

staticChangeContributions <- RSiena:::getChangeContributions(data=mydata, effects=mymodel)
conts <- staticChangeContributions[[1]][[1]][[5]] # period 1, effect 5 (totGwdist2FFAlt_nc)
conts <- do.call(rbind, conts)

adj1 <- mynet[, , 1]
beh1 <- mybeh[, , 1]
gwWeight <- function(total) ifelse(total <= 0, 0, exp(alpha) * (1 - (1 - exp(-alpha))^total))
manual_contribs <- matrix(NA, n, 3)
for (ego in 1:n) {
  current_value <- beh1[ego]
  for (delta in c(-1, 0, 1)) {
    newval <- current_value + delta
    col <- delta + 2
    if (newval < 1 || newval > 5) {
      manual_contribs[ego, col] <- NA
    } else {
      wsum <- 0
      for (j in which(adj1[ego, ] != 0)) {
        total <- sum(adj1[j, ] * beh1 * (seq_len(n) != ego))
        wsum <- wsum + gwWeight(total)
      }
      manual_contribs[ego, col] <- delta * wsum
    }
  }
}
all.equal(manual_contribs, conts) # TRUE

# totGwdist2FBAlt_nc

weighted_alter_sum <- vapply(1:n, function(i) {
	total_contrib <- 0
	for (j in which(adj[i, ] != 0)) {		# i's out-ties: i -> j (FF first hop)
		total <- sum(adj[, j] * beh * (seq_len(n) != i))	# j's in-ties: j <- h,
			# excluding h == i (FF second hop, ego-exclusion guard)
		total_contrib <- total_contrib +
			exp(alpha) * (1 - (1 - exp(-alpha))^total)
	}
	total_contrib
}, FUN.VALUE=1)

sum(beh * weighted_alter_sum) #715.7743 ok

## Check Contributions for totGwdist2FBAlt_nc
## Same as the FF check above, but j's IN-ties (h -> j) instead of out-ties.

conts <- staticChangeContributions[[1]][[1]][[6]] # period 1, effect 6 (totGwdist2FBAlt_nc)
conts <- do.call(rbind, conts)

manual_contribs <- matrix(NA, n, 3)
for (ego in 1:n) {
  current_value <- beh1[ego]
  for (delta in c(-1, 0, 1)) {
    newval <- current_value + delta
    col <- delta + 2
    if (newval < 1 || newval > 5) {
      manual_contribs[ego, col] <- NA
    } else {
      wsum <- 0
      for (j in which(adj1[ego, ] != 0)) {
        total <- sum(adj1[, j] * beh1 * (seq_len(n) != ego))
        wsum <- wsum + gwWeight(total)
      }
      manual_contribs[ego, col] <- delta * wsum
    }
  }
}
all.equal(manual_contribs, conts) # TRUE

################################################################################
### check totInExposureDist2, avTinExposureDist2, totAInExposureDist2,
### anyInExposureDist2 (Distance2ExposureEffect diffusion rate effects)
################################################################################

mynet <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
sm1 <- 1 * (s50s[, 2] >= 2)
sm2 <- 1 * (s50s[, 3] >= 2)
sm2 <- pmax(sm1, sm2)
sm2[c(33, 28, 29, 44)] <- 1
mybeh <- sienaDependent(cbind(sm1, sm2), type = "behavior")
mydata <- sienaDataCreate(mynet, mybeh)

mycontrols <- sienaAlgorithmCreate(projname = NULL, seed = 1234, firstg = 0.1)
mycontrols2 <- sienaAlgorithmCreate(projname = NULL, seed = 1234, firstg = 0.001)

instars <- function(mat){
	# for each pair (i,j), number of common out-neighbors h (h != i,j)
	matrix_vals <- mat
	matrix_vals[] <- 0
	for (i in 1:nrow(mat)){
		for (j in 1:nrow(mat)){
			a_row <- mat[i, c(-i, -j)]
			b_row <- mat[j, c(-i, -j)]
			matrix_vals[i, j] <- sum(a_row * b_row)
		}
	}
	diag(matrix_vals) <- 0
	matrix_vals
}

divi <- function(x, y) {ifelse(y == 0, 0, x / y)}

# totInExposureDist2
mymodel <- getEffects(mydata)
ans <- siena07(mycontrols, data = mydata, effects = mymodel,
               batch = TRUE, silent = TRUE)
mymodel0 <- updateTheta(mymodel, ans)
mymodel <- includeEffects(mymodel0, totInExposureDist2,
                          type = "rate", name = "mybeh", interaction1 = "mynet")
(ans1 <- siena07(mycontrols2, data = mydata, effects = mymodel,
                batch = TRUE, silent = TRUE)) # terrible convergence, as in the testthat version
ans1$targets

instarmat <- instars(mynet[, , 1])
weighted <- (mybeh[, , 1]) %*% instarmat
sum((mybeh[, , 2] - mybeh[, , 1]) * weighted) # 24 ok

# avTinExposureDist2
mymodel <- getEffects(mydata)
ans <- siena07(mycontrols, data = mydata, effects = mymodel,
               batch = TRUE, silent = TRUE)
mymodel0 <- updateTheta(mymodel, ans)
mymodel <- includeEffects(mymodel0, avTinExposureDist2,
                          type = "rate", name = "mybeh", interaction1 = "mynet")
(ans1 <- siena07(mycontrols2, data = mydata, effects = mymodel,
                batch = TRUE, silent = TRUE))
ans1$targets

instarmat <- instars(mynet[, , 1])
outdegree <- rowSums(mynet[, , 1])
weighted <- divi((mybeh[, , 1]) %*% instarmat, outdegree)
sum((mybeh[, , 2] - mybeh[, , 1]) * weighted) # 8.833333 ok

# totAInExposureDist2
mymodel <- getEffects(mydata)
ans <- siena07(mycontrols, data = mydata, effects = mymodel,
               batch = TRUE, silent = TRUE)
mymodel0 <- updateTheta(mymodel, ans)
mymodel <- includeEffects(mymodel0, totAInExposureDist2,
                          type = "rate", name = "mybeh", interaction1 = "mynet")
(ans1 <- siena07(mycontrols2, data = mydata, effects = mymodel,
                batch = TRUE, silent = TRUE))
ans1$targets

adj <- mynet[, , 1]
beh <- mybeh[, , 1]
n <- nrow(adj)
indeg <- colSums(adj)
# stat[i] = sum_{h != i} z_h * sum_j (adj[i, j] * adj[h, j] / (indeg[j] - adj[i, j]))
stat <- numeric(n)
for (i in 1:n) {
	xi <- adj[i, ]
	denom <- indeg - xi
	denom[denom == 0] <- NA  # avoid division by zero
	for (h in setdiff(1:n, i)) {
		xhj <- adj[h, ]
		contrib <- xi * xhj / denom
		contrib[is.na(contrib)] <- 0
		stat[i] <- stat[i] + beh[h] * sum(contrib)
	}
}
sum((mybeh[, , 2] - mybeh[, , 1]) * stat) # 8.190476 ok

# anyInExposureDist2
mymodel <- getEffects(mydata)
mymodel <- setEffect(mymodel, anyInExposureDist2, type = "rate",
                     name = "mybeh", interaction1 = "mynet")
# Does not actually finish with normal control setting!                     
(ans <- siena07(mycontrols2, data = mydata, effects = mymodel,
               batch = TRUE, silent = FALSE, returnChains = FALSE))
ans$targets

adj <- mynet[, , 1]
beh1 <- mybeh[, , 1]
n <- nrow(adj)
dist2behaviorsum <- t(adj) %*% beh1
mat <- matrix(0, n, n)
for (i in 1:n) {
	for (j in 1:n) {
		if (adj[i, j] == 1) {
			h_count <- dist2behaviorsum[j]
			if (beh1[i] == 1) {
				h_count <- h_count - 1  # exclude self if i also has behavior and i->j
			}
			mat[i, j] <- as.integer(h_count > 0)
		}
	}
}
mindist2beh <- rowSums(mat)
sum((mybeh[, , 2] - mybeh[, , 1]) * mindist2beh) # 

                           # gwdist2FFExposure target (run to confirm)


################################################################################
### check gwdspFBX, gwdspFBX_nc, gwdspFFX_nc,
### gwdspFFX - distance 2 covariate weighted by gw (two-path count)
################################################################################

alpha <- 0.69
par <- 100 * alpha

instars <- function(mat){
	# for each pair (i,j), number of common out-neighbors h (h != i,j)
	matrix_vals <- mat
	matrix_vals[] <- 0
	for (i in 1:nrow(mat)){
		for (j in 1:nrow(mat)){
			a_row <- mat[i, c(-i, -j)]
			b_row <- mat[j, c(-i, -j)]
			matrix_vals[i, j] <- sum(a_row * b_row)
		}
	}
	diag(matrix_vals) <- 0
	matrix_vals
}

forward_twopaths <- function(adj) {
  mat <- adj %*% adj
  diag(mat) <- 0
  mat
}


mynet <- sienaDependent(array(c(s502, s503), dim=c(50, 50, 2)))
mycovar <- as_covariate_rsiena(s50a[,2])
mydata <- sienaDataCreate(mynet, mycovar)
mycontrols <- sienaAlgorithmCreate(projname=NULL, seed=123)
mymodel <- getEffects(mydata)
mymodel <- set_effect(mymodel, egoX, depvar = "mynet", covar1 = "mycovar")
mymodel <- set_effect(mymodel, gwdspFBX, parameter = par,
                      depvar = "mynet", covar1 = "mycovar")
mymodel <- set_effect (mymodel, gwdspFFX, parameter = par,
                     name = "mynet", covar1 = "mycovar")
mymodel <- set_interaction(mymodel, c(egoX, gwdspFBX),
  covar1 = c("mycovar", "mycovar"))
mymodel <- set_interaction(mymodel, c(egoX, gwdspFFX),
  covar1 = c("mycovar", "mycovar"))

(ans <- siena07(mycontrols, data = mydata, effects = mymodel,
               batch = TRUE, silent = TRUE, returnChains = FALSE))
ans$targets

mynet2 <- mynet[, , 2]
gwWeight <- function(total, alpha = log(2)) ifelse(total <= 0, 0, exp(alpha) * (1 - (1 - exp(-alpha))^total))

# check gwdspFBX


mycovar_centered <- mycovar - mean(mycovar)
instarmat <- instars(mynet2)
gwinstarmat <- gwWeight(instarmat, alpha = alpha)
egostat <- sweep(gwinstarmat, 2, mycovar_centered, "*")
sum(egostat) # 48.29488 ok

# check egoX x gwdspFBX

egostat <- mycovar_centered * sweep(gwinstarmat, 2, mycovar_centered, "*")
sum(egostat) # 165.76387

# check gwdspFFX

mycovar_centered <- mycovar - mean(mycovar)
fftwopaths <- forward_twopaths(mynet2)
gwfftwopaths <- gwWeight(fftwopaths, alpha = alpha)
egostat <- sweep(gwfftwopaths, 2, mycovar_centered, "*")
sum(egostat) #  57.39124  ok

# check egoX x gwdspFFX

egostat <- mycovar_centered * sweep(gwfftwopaths, 2, mycovar_centered, "*")
sum(egostat) #  146.36016  ok

mynet <- sienaDependent(array(c(s502, s503), dim=c(50, 50, 2)))
mycovar <- as_covariate_rsiena(s50a[,2], centered = FALSE)
mydata <- sienaDataCreate(mynet, mycovar)
mycontrols <- sienaAlgorithmCreate(projname=NULL, seed=123)
mymodel <- getEffects(mydata)
mymodel <- getEffects(mydata)
mymodel <- set_effect(mymodel, egoX_nc, depvar = "mynet", covar1 = "mycovar")
mymodel <- set_effect(mymodel, gwdspFBX_nc, parameter = par,
                      depvar = "mynet", covar1 = "mycovar")
mymodel <- set_effect (mymodel, gwdspFFX_nc, parameter = par,
                     name = "mynet", covar1 = "mycovar")
mymodel <- set_interaction(mymodel, c(egoX_nc, gwdspFBX_nc),
  covar1 = c("mycovar", "mycovar"))
mymodel <- set_interaction(mymodel, c(egoX_nc, gwdspFFX_nc),
  covar1 = c("mycovar", "mycovar"))

(ans <- siena07(mycontrols, data = mydata, effects = mymodel,
               batch = TRUE, silent = TRUE, returnChains = FALSE))
ans$targets

# check gwdspFBX_nc

egostat <- sweep(gwinstarmat, 2, mycovar, "*")
sum(egostat) # 812.0541 ok

# check egoX_nc x gwdspFBX_nc
egostat <- mycovar * sweep(gwinstarmat, 2, mycovar, "*")
sum(egostat) # 2832.846 ok

# check gwdspFFX_nc
egostat <- sweep(gwfftwopaths, 2, mycovar, "*")
sum(egostat) #  779.2663  ok

# check egoX_nc x gwdspFFX_nc

egostat <- mycovar * sweep(gwfftwopaths, 2, mycovar, "*")
sum(egostat) #  2746.218  ok

## Check Contributions
## calculateContribution for a potential tie i -> j is
##   sum_{h in inTies(j), h != i} z_h * ( w(S_ih +/- 1) - w(S_ih) ),
## evaluated at wave 1, and signed by the direction of the ministep: negative
## when the tie is present and would be withdrawn (as the delta * in the
## totGwdspFBAlt check above).
## ans$targets above only exercises egoStatistic, so a change statistic that fails
## to accumulate over h would still pass every check made so far.

## User-defined interactions enter as unspInt, which getChangeContributions does
## not yet handle, so check on a model holding the effect alone. The change
## contribution of gwdspFBX_nc does not depend on the rest of the specification.
checkmodel <- getEffects(mydata)
checkmodel <- set_effect(checkmodel, gwdspFBX_nc, parameter = par,
                         depvar = "mynet", covar1 = "mycovar")

staticChangeContributions <- RSiena:::getChangeContributions(data = mydata,
                                                             effects = checkmodel)
incl <- checkmodel[checkmodel$include & checkmodel$type != "rate", ]
k <- which(incl$shortName == "gwdspFBX_nc")
conts <- do.call(rbind, staticChangeContributions[[1]][[1]][[k]])

adj <- mynet[, , 1]
S <- instars(adj)
n <- nrow(adj)
manual_contribs <- matrix(0, n, n)
for (ego in 1:n) {
  for (alter in 1:n) {
    if (ego == alter) next
    h <- setdiff(which(adj[, alter] == 1), ego)
    if (length(h) == 0) next
    s <- S[ego, h]
    if (adj[ego, alter] == 1) {
      inc_h <- gwWeight(s, alpha) - gwWeight(s - 1, alpha)
    } else {
      inc_h <- gwWeight(s + 1, alpha) - gwWeight(s, alpha)
    }
    manual_contribs[ego, alter] <- (1 - 2 * adj[ego, alter]) * sum(mycovar[h] * inc_h)
  }
}
all.equal(manual_contribs, conts) # TRUE


################################################################################
### check totGwdspFB and totGwdspFB_nc (structural GWDSP behavior effect)
###
###########################################################################

instars_count <- function(mat){
  # for each pair (i,j): number of common out-neighbors h (shared receivers)
  S <- mat %*% t(mat)
  diag(S) <- 0
  S
}

mynet <- sienaDependent(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- sienaDependent(s50a[,2:3], type="behavior")
mydata <- sienaDataCreate(mynet, mybeh)

alpha <- 0.69
gw <- function(s) exp(alpha) * (1 - (1 - exp(-alpha))^s)
W <- gw(instars_count(mynet[, , 1]))   # 50 x 50, diag 0
structsum <- rowSums(W)                 # sum_{j != i} w(S_ij), per ego
(mbh <- mean(mybeh))
z2 <- mybeh[, , 2]
z2_cent <- z2 - mbh

## --- centered version: totGwdspFB ---
mymodel <- getEffects(mydata)
mymodel <- setEffect(mymodel, totGwdspFB, name='mybeh', interaction1 = "mynet")
mycontrols <- sienaAlgorithmCreate(projname=NULL, seed = 42)
(ans <- siena07(mycontrols, data=mydata, effects=mymodel))
ans$targets
sum(z2_cent * structsum)  # 67.58029 ok

## --- non-centered version: totGwdspFB_nc ---
mymodel <- getEffects(mydata)
mymodel <- setEffect(mymodel, totGwdspFB_nc, name='mybeh', interaction1 = "mynet")
(ans <- siena07(mycontrols, data=mydata, effects=mymodel))
ans$targets  # different from totGwdspFB
sum(z2 * structsum) # 870.0215 ok

## Check Contributions: contribution = difference * structsum(ego), i.e. the
## derivative of z_i * structsum(i) w.r.t. z_i -- identical for centered/nc
## (the mean is a constant), evaluated at wave 1.
staticChangeContributions <- RSiena:::getChangeContributions(data=mydata, effects=mymodel)
conts <- staticChangeContributions[[1]][[1]][[5]]
conts <- do.call(rbind, conts)
n <- nrow(mynet[, , 1])
manual_contribs <- matrix(NA, n, 3)
for (ego in 1:n) {
  current_value <- mybeh[, , 1][ego]
  for (delta in c(-1, 0, 1)) {
    newval <- current_value + delta
    col <- delta + 2
    if (newval < 1 || newval > 5) {
      manual_contribs[ego, col] <- NA
    } else {
      manual_contribs[ego, col] <- delta * structsum[ego]
    }
  }
}
all.equal(manual_contribs, conts) # TRUE


################################################################################
### check totGwdspFF and totGwdspFF_nc (structural GWDSP behavior effect, FF)
###
### As above but with forward two-paths: z_i * sum_{j != i} w(twoPathCount(i,j)).
###   totGwdspFF     -> CENTERED ego value
###   totGwdspFF_nc  -> RAW      ego value
################################################################################

forward_twopaths <- function(adj) {
  mat <- adj %*% adj
  diag(mat) <- 0
  mat
}

mynet <- sienaDependent(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- sienaDependent(s50a[,2:3], type="behavior")
mydata <- sienaDataCreate(mynet, mybeh)

alpha <- 0.69
gw <- function(s) exp(alpha) * (1 - (1 - exp(-alpha))^s)
W <- gw(forward_twopaths(mynet[, , 1]))
structsum <- rowSums(W)
(mbh <- mean(mybeh))
z2 <- mybeh[, , 2]

## --- centered version: totGwdspFF ---
mymodel <- getEffects(mydata)
mymodel <- setEffect(mymodel, totGwdspFF, name='mybeh', interaction1 = "mynet")
mycontrols <- sienaAlgorithmCreate(projname=NULL, seed = 42)
(ans <- siena07(mycontrols, data=mydata, effects=mymodel))
ans$targets
sum((z2 - mbh) * structsum)  # 58.86044 ok

## --- non-centered version: totGwdspFF_nc ---
mymodel <- getEffects(mydata)
mymodel <- setEffect(mymodel, totGwdspFF_nc, name='mybeh', interaction1 = "mynet")
(ans <- siena07(mycontrols, data=mydata, effects=mymodel))
ans$targets  # different from totGwdspFF
sum(z2 * structsum) # 762.8172 ok

## Check Contributions: difference * structsum(ego), evaluated at wave 1.
staticChangeContributions <- RSiena:::getChangeContributions(data=mydata, effects=mymodel)
conts <- staticChangeContributions[[1]][[1]][[5]]
conts <- do.call(rbind, conts)
n <- nrow(mynet[, , 1])
manual_contribs <- matrix(NA, n, 3)
for (ego in 1:n) {
  current_value <- mybeh[, , 1][ego]
  for (delta in c(-1, 0, 1)) {
    newval <- current_value + delta
    col <- delta + 2
    if (newval < 1 || newval > 5) {
      manual_contribs[ego, col] <- NA
    } else {
      manual_contribs[ego, col] <- delta * structsum[ego]
    }
  }
}
all.equal(manual_contribs, conts) # TRUE

################################################################################
### check gwdist2XFB_nc and gwdist2XFF_nc (targets and change contributions)
################################################################################

alpha <- 0.69                       # internal parameter 69 -> weight 0.69
gwWeight <- function(total) ifelse(total <= 0, 0,
                exp(alpha) * (1 - (1 - exp(-alpha))^total))
mynet <- sienaDependent(array(c(s502, s503), dim=c(50, 50, 2)))
mycontrols <- sienaAlgorithmCreate(projname=NULL, seed=1234)

endmat <- s503; diag(endmat) <- 0     # end network (target)
startmat <- s502; diag(startmat) <- 0 # start network (contributions)
n <- nrow(endmat)
edges <- which(endmat == 1, arr.ind=TRUE)
egoE <- edges[,1]                     # i
altE <- edges[,2]                     # j
toggle <- 1 - 2 * startmat            # +1 if tie absent, -1 if present

# gwdist2XFB_nc, behaviour covariate; ego is always an in-neighbour of j (i->j)
# network waves are s502, s503, so the aligned behaviour waves are s50a[,2:3];
# the value at the start of the period is therefore s50a[,2].
mybeh <- sienaDependent(s50a[,2:3], type="behavior")
mydata <- sienaDataCreate(mynet, mybeh)
z <- as.double(s50a[,2])              # behaviour at start of the period

mymodel <- getEffects(mydata)
mymodel <- setEffect(mymodel, gwdist2XFB_nc, name="mynet",
                interaction1="mybeh", parameter=69)
(ans <- siena07(mycontrols, data=mydata, effects=mymodel))
ans$targets
# target: over end-network ties, gw of j's other in-neighbours' behaviour
totIn <- as.vector(t(endmat) %*% z)ƒ
sum(gwWeight(totIn[altE] - z[egoE])) # gwdist2XFB_nc 212.9638 ok
# contribution: tie-flip on the start network (same fitted model)
scc <- RSiena:::getChangeContributions(data=mydata, effects=mymodel)
cIn <- do.call(rbind, scc[[1]][[1]][[3]]); diag(cIn) <- 0
totInS <- matrix(as.vector(t(startmat) %*% z), n, n, byrow=TRUE)
handIn <- toggle * gwWeight(totInS - startmat * z) # startmat*z: exclude ego iff i->j
diag(handIn) <- 0
all.equal(cIn, handIn, check.attributes=FALSE) # TRUE

# gwdist2XFF_nc, constant covariate; ego is an out-neighbour of j only if j -> i
mycov <- coCovar(s50a[,2])
mydata <- sienaDataCreate(mynet, mycov)
z <- s50a[,2]              # raw (non-centered) covariate

mymodel <- getEffects(mydata)
mymodel <- setEffect(mymodel, gwdist2XFF_nc, name="mynet",
                interaction1="mycov", parameter=69)
(ans <- siena07(mycontrols, data=mydata, effects=mymodel))
ans$targets # different from gwdist2XFB_nc
# target: over end-network ties, gw of j's other out-neighbours' covariate
totOut <- as.vector(endmat %*% z)
sum(gwWeight(totOut[altE] - z[egoE] * endmat[cbind(altE, egoE)])) # gwdist2XFF_nc 209.8626 ok
# contribution: tie-flip on the start network (same fitted model)
scc <- RSiena:::getChangeContributions(data=mydata, effects=mymodel)
cOut <- do.call(rbind, scc[[1]][[1]][[3]]); diag(cOut) <- 0
totOutS <- matrix(as.vector(startmat %*% z), n, n, byrow=TRUE)
handOut <- toggle * gwWeight(totOutS - t(startmat) * z) # t(startmat)*z: exclude ego iff j->i
diag(handOut) <- 0
all.equal(cOut, handOut, check.attributes=FALSE) # TRUE

# ---------------------------------------------------------------------------
# GW-weighted distance-2 exposure (rate) effects:
#   gwdspFB/FFExposure  -- gw of the shared-partner count (S-core),
#   gwdist2FB/FFExposure -- gw of the behaviour-sum behind a gateway (T-core).

alpha <- 0.69
gwWeight <- function(total) ifelse(total <= 0, 0,
                exp(alpha) * (1 - (1 - exp(-alpha))^total))
X  <- mynet[, , 1]
z1 <- as.double(mybeh[, , 1])
dz <- as.double(mybeh[, , 2] - mybeh[, , 1])
n  <- nrow(X)

instars <- function(mat){
  m <- mat; m[] <- 0
  for (i in 1:nrow(mat)) for (j in 1:nrow(mat))
    m[i, j] <- sum(mat[i, c(-i, -j)] * mat[j, c(-i, -j)])
  diag(m) <- 0
  m
}


mynet <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
sm1 <- 1 * (s50s[, 2] >= 2)
sm2 <- 1 * (s50s[, 3] >= 2)
sm2 <- pmax(sm1, sm2)
sm2[c(33, 28, 29, 44)] <- 1
mybeh <- sienaDependent(cbind(sm1, sm2), type = "behavior")
mydata <- sienaDataCreate(mynet, mybeh)

base <- getEffects(mydata)
baseFit <- siena07(sienaAlgorithmCreate(projname = NULL, seed = 1234),
                   data = mydata, effects = base, batch = TRUE, silent = TRUE)

# Normal settings do not really work, but we also lack data to well estimate
# diffusion with the s50 data
algGW <- sienaAlgorithmCreate(projname = NULL, seed = 1234,
                              firstg = 0.005, diagonalize = 0.2,
                              dolby = TRUE, nsub = 4, n3 = 500)

base <- updateTheta(base, baseFit)


eff1 <- setEffect(base, gwdspFBExposure, type = "rate",
                  name = "mybeh", interaction1 = "mynet", parameter = 69)
(ans1 <- siena07(algGW, data = mydata, effects = eff1, batch = TRUE, silent = FALSE))
ans1$targets

# gwdspFBExposure: a_i = sum_{h!=i} gw(S_ih) z_h, S_ih = # shared out-partners (FB)
Sfb <- instars(X)
sum(dz * as.vector(gwWeight(Sfb) %*% z1))   # ok 21.99370

eff2 <- setEffect(base, gwdspFFExposure, type = "rate",
                  name = "mybeh", interaction1 = "mynet", parameter = 69)
(ans2 <- siena07(algGW, data = mydata, effects = eff2, batch = TRUE, silent = FALSE))
ans2$targets

# gwdspFFExposure: a_i = sum_{h!=i} gw(P_ih) z_h, P_ih = # two-paths i->k->h (FF)
Pff <- X %*% X; diag(Pff) <- 0
sum(dz * as.vector(gwWeight(Pff) %*% z1))   # ok 16.49842

eff3 <- setEffect(base, gwdist2FBExposure, type = "rate",
                  name = "mybeh", interaction1 = "mynet", parameter = 69)
(ans3 <- siena07(algGW, data = mydata, effects = eff3, batch = TRUE, silent = FALSE))
ans3$targets

# gwdist2FBExposure: a_i = sum_{j: i->j} gw( sum_{h!=i} x_hj z_h )  (in-nbrs of gateway j)
Tin <- as.vector(t(X) %*% z1)
sum(dz * sapply(1:n, function(i) sum(X[i, ] * gwWeight(Tin - z1[i]))))   # ok -> 15.32594

# gwdist2FFExposure
eff4 <- setEffect(base, gwdist2FFExposure, type = "rate",
                  name = "mybeh", interaction1 = "mynet", parameter = 69)
(ans4 <- siena07(algGW, data = mydata, effects = eff4, batch = TRUE, silent = FALSE))
ans4$targets

# gwdist2FFExposure: a_i = sum_{j: i->j} gw( sum_{h!=i} x_jh z_h )  (out-nbrs of gateway j)
Tout <- as.vector(X %*% z1)
sum(dz * sapply(1:n, function(i) sum(X[i, ] * gwWeight(Tout - X[, i] * z1[i]))))   # ok -> 13.74055


