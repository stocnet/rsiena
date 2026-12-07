library(multiSiena)
##test1
mData <- list()
for (i in 1:10){
	net <- as_dependent_rsiena(array(c(smallNetworks[[1]],smallNetworks[[4*i+1]]),
							dim=c(5,5,2)), allowOnly=FALSE)
	mData[[i]] <- make_data_rsiena(net)
}
(multiData <- make_group_rsiena(mData))
# specify model
eff.p <- make_specification(multiData)
eff.p <- set_effect(eff.p, density, random=TRUE)
eff.p <- set_effect(eff.p, recip, random=TRUE)
eff.p <- set_effect(eff.p, transTrip, random=TRUE)
print(eff.p, includeRandoms=TRUE, dropRates=TRUE)

Mu <- c(1,-1,0.5,0.2)
Sig <- matrix(0,4,4)
diag(Sig) <- 0.09
alg_mcmc <- set_algorithm_mcmc(nprewarm = 2, nwarm = 5, nmain = 10,
             nrunMHBatches = 5, nImproveMH = 2, initgainGroupwise = 0)
alg_alg <- set_algorithm_saom(seed=123, prML=2)
(bayes.model  <- multi_siena(data=multiData, effects=eff.p,
             control_algo=alg_alg, control_mcmc=alg_mcmc, priorMu=Mu,
             priorSigma=Sig, priorKappa=0.09, reductionFactor=0.1, saveFreq=0,
             silentstart=TRUE))
shortBayesResults(bayes.model)
##test2
(plotPostMeansMDS(bayes.model, method=1, excludeRates=FALSE)$points)
##test3
mbt <- test_parameter(bayes.model, c(2,3))
print(mbt, descriptives=TRUE)
##test4
(simdat <- simulate(bayes.model, data=multiData, nsim=10, seed=123))
simdat[[4]]$sims[[10]]
## delete output file
if (file.exists('Siena.txt')){unlink('Siena.txt')}
