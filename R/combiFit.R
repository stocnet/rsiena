## /*****************************************************************************
##  * SIENA: Simulation Investigation for Empirical Network Analysis
##  *
##  * Web: https://www.stats.ox.ac.uk/~snijders/siena
##  *
##  * File: combiFit.r
##  *
##  * Function combi_sienaFit requires input of a list of sienaFit objects.
##  * It produces a data.frame containing for the sienaFit objects in the list
##  * the estimates and standard errors,
##  * and if sig=TRUE, also the significance symbols.
##  * It can combine results with different model specifications,
##  * and then gives the value -9 for the estimates and standard errors
##  * of effects that are not included in the sienaFit object;
##  * this to distinguish them from NA, which is given for effects 
##  * that are included but with fix=TRUE, test=TRUE.
##  * Results of combi_sienaFit are of class combi_sienaFit.
##  * The function print.combi_sienaFit can be used 
##  * to print the result of combi_sienaFit,
##  * and will give blank spaces for the -9 values.
##  * The number of decimal figures printed is d.
##  * shortenNames=TRUE will give ugly but shorter effect names.
##  * Written by Tom Snijders.
##  *
##  ****************************************************************************/



combi_sienaFit <- function(anslist, sig=TRUE, shortenNames=FALSE){
    signif <- function(a){
# internal function to produce daggers and asterisks symbolizing the p-value.
        s <- format("",width=3)
        if (!is.na(a))
        {
            a <- abs(a)
            signif1 <- qnorm(1-0.5*c(0.001,0.01,0.05,0.1))
#           signif2 <- c("&#134","*","**","***")
            signif2 <- c(intToUtf8(8224),"*","**","***")
#           "&#134" is the HTML Escape Character of the dagger
#           intToUtf8(8224) is the UTF-32 encoding of the dagger
            s2 <- signif2[sum(a>signif1)]
            if (length(signif2[sum(a>signif1)])>0)
            {
                s <- s2
            }
        }
        s
    }
    Vsignif <- Vectorize(signif)
    if (shortenNames){
        efn1 <- lapply(anslist, 
                function(x){fromObjectToText(x$requestedEffects$effectName)})
    }
    else
    {
        efn1 <- lapply(anslist, function(x){x$requestedEffects$effectName})
    }
    efn_all <- Reduce(union, efn1)
    ef_where <- lapply(efn1, function(x){match(x, efn_all)})
    ef_numbers <- lapply(seq_along(anslist), 
        function(k){anslist[[k]]$requestedEffects$effectNumber[ef_where[[k]]]})
    ef_num <- matrix(NA, length(efn_all), length(anslist))
    theta <-  matrix(-9, length(efn_all), length(anslist))
    se <- matrix(-9, length(efn_all), length(anslist))
    sigs <- matrix(" ", length(efn_all), length(anslist))
    estim <- list()
    for (k in seq_along(anslist)){
        ef_num[ef_where[[k]], k] <- anslist[[k]]$requestedEffects$effectNumber
        theta[ef_where[[k]], k] <- anslist[[k]]$theta       
        sigs[ef_where[[k]], k] <- Vsignif(anslist[[k]]$theta/ anslist[[k]]$se)
        se[ef_where[[k]], k] <- anslist[[k]]$se
        if (sig)
        {
            estim[[k]] <- data.frame(theta[,k], sigs[,k], se[,k], stringsAsFactors = FALSE)
        }
        else
        {
            estim[[k]] <- data.frame(theta[,k], se[,k])
        }
    }
    estims <- Reduce(cbind, estim)
    mean_efnum <- rowMeans(ef_num, na.rm = TRUE) # hopefully this gives a good ordering for the union
    if (sig)
    {
        colnames(estims) <- paste(rep(c("th", "signif", "se"), length(anslist)), 
                        rep(seq_along(anslist), each=3), sep="")
    }
    else
    {
        colnames(estims) <- paste(rep(c("th", "se"), length(anslist)), 
                        rep(seq_along(anslist), each=2), sep="")
    }
    rownames(estims) <- efn_all
    combi <- estims[order(mean_efnum), ]
    class(combi) <- c("combi_sienaFit", class(combi))
    attr(combi, "nans") <- length(anslist)
    attr(combi, "sig") <- sig
    combi
}

##@print.combi_sienaFit Print method for combi_sienaFit
print.combi_sienaFit <- function(x, d=3, tf=TRUE, ...){
    nround <- function(a){ifelse(is.numeric(a), round(a,digits=d), a)}
    numround <- Vectorize(nround)
    rx <- lapply(x, numround) 
    rx <- lapply(rx, format, nsmall=d)
    nines <- which(x==-9, arr.ind=TRUE)
    nine <- ifelse((length(nines) > 0), rx[[nines[1,2]]][nines[1,1]], NA)
    if (is.na(nine)){
        crx <- rx
    }
    else
    {
        crx <- lapply(rx, function(y){y[y==nine] <- " "; return(y)})
    }
    crx <- data.frame(crx, row.names=rownames(x))
    nans <- attr(x, "nans")
    if (tf)
    {
        if (attr(x, "sig"))
        {
            neworder <- c(((1:nans)*3) - 2,((1:nans)*3) , ((1:nans)*3)-1)
        }
        else
        {
            neworder <- c(((1:nans)*2) - 1,((1:nans)*2))
        }
        print(crx[, neworder], quote=FALSE)
    }
    else
    {
        print(crx, quote=FALSE, ...)
    }
    if ("signif1" %in% names(x))
    {
        lastline <- paste(intToUtf8(8224), "p < 0.1; * p < 0.05; ** p < 0.01; *** p < 0.001")
        print(lastline, quote=FALSE, ...)
    }
    invisible(crx)
}
