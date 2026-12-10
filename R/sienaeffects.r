#/******************************************************************************
# * SIENA: Simulation Investigation for Empirical Network Analysis
# *
# * Web: https://www.stats.ox.ac.uk/~snijders/siena
# *
# * File: sienaeffects.r
# *
# * Description: This module contains utilities for updating an effects object
# *****************************************************************************/
##@includeEffect DataCreate
includeEffects <- function(myeff, ..., include=TRUE, name=myeff$name[1],
						   type="eval", interaction1="", interaction2="",
						   fix=FALSE, test=FALSE,
						   character=FALSE, verbose=TRUE)
{
	if (!inherits(myeff, 'sienaEffects'))
	{
		stop("The first argument is not of class <sienaEffects>.")
	}
	if (type == "gmm")
	{
		stop("To include a GMoM statistic use the function includeGMoMStatistics.")
	}
	if (character)
	{
		dots <- sapply(list(...), function(x)x)
	}
	else
	{
		dots <- substitute(list(...))[-1] ##first entry is the word 'list'
	}
	## arguments of setEffect given here are not short names (their values
	## were reported as short names not found)
	ignored <- intersect(names(dots), c("initialValue", "parameter", "random"))
	if (length(ignored) > 0)
	{
		warning("Argument", if (length(ignored) > 1) "s", " ",
			paste0("'", ignored, "'", collapse = ", "),
			" ha", if (length(ignored) > 1) "ve" else "s",
			" no effect in includeEffects; use setEffect.", call. = FALSE)
		dots <- dots[!(names(dots) %in% ignored)]
	}
	if (length(dots) == 0)
	{
		stop("This function needs some effect short names.")
	}
	if (!character)
	{
		effectNames <- sapply(dots, function(x)deparse(x))
	}
	else
	{
		effectNames <- unlist(dots, use.names = FALSE)
	}
	if ("AltsAvAlt" %in% effectNames)
	{
		stop("Effect AltsAvAlt now is called avXAlt. Use the new name please.")
	}
	if ("cycle4ND" %in% effectNames)
	{
		stop("Effect cycle4ND now is called cycle4. Use the new name please.")
	}
	use <- myeff$shortName %in% effectNames &
	myeff$type==type &
	myeff$name==name &
	myeff$interaction1 == interaction1 &
	myeff$interaction2 == interaction2
	myeff[use, "include"] <- include
	myeff[use, "test"] <- test
	myeff[use, "fix"] <- fix
	tableLines <- character(0)
	if (verbose && any(use))
	{
		tableLines <- utils::capture.output(print.sienaEffects(myeff[use, ],
			includeOnly = FALSE, includeShortNames = TRUE,
			includeRandoms = any(myeff$randomEffects &
				(myeff$shortName != "density"))))
	}
	notFound <- setdiff(effectNames, myeff$shortName[use])
	reportEffectChanges(myeff, tableLines, any(use), notFound, name, type,
		interaction1, interaction2, verbose)
	myeff
}

##@effectSelectionText DataCreate the dependent variable, type and
## interactions asked for, as text for messages
effectSelectionText <- function(name, type, interaction1 = "",
	interaction2 = "")
{
	selection_text <- paste0("dependent variable ", name, ", type ", type)
	if (nzchar(interaction1))
	{
		selection_text <- paste0(selection_text, ", interaction1 = <", interaction1, ">")
	}
	if (nzchar(interaction2))
	{
		selection_text <- paste0(selection_text, ", interaction2 = <", interaction2, ">")
	}
	selection_text
}

##@effectNotFoundHint DataCreate why a short name matched no effect, and what
## may have been meant: the same short name with another type, interaction1
## or interaction2, or for another dependent variable; else similar names.
effectNotFoundHint <- function(effects, shortName, name, type,
	interaction1 = "", interaction2 = "")
{
	if (!(name %in% effects$name))
	{
		return(paste0("there is no dependent variable ", name))
	}
	same <- effects$shortName == shortName
	here <- same & effects$name == name
	if (any(here))
	{
		rows <- effects[here, , drop = FALSE]
		if (any(rows$type == type))
		{
			rows <- rows[rows$type == type, , drop = FALSE]
		}
		## the types are joined for the same interaction variables
		interactions <- paste0(
			ifelse(rows$interaction1 != interaction1,
				paste0(", interaction1 = <", rows$interaction1, ">"), ""),
			ifelse(rows$interaction2 != interaction2,
				paste0(", interaction2 = <", rows$interaction2, ">"), ""))
		settings <- vapply(unique(interactions), function(inter)
			{
				types <- unique(rows$type[interactions == inter &
						rows$type != type])
				paste0(if (length(types) > 0)
					paste0(", type ", paste(types, collapse = "/")), inter)
			}, "", USE.NAMES = FALSE)
		settings <- sub("^, ", "", settings[nzchar(settings)])
		if (length(settings) == 0)
		{
			return("it exists, but not with these settings")
		}
		more <- if (length(settings) > 4) " or ..." else ""
		return(paste0("it exists with ",
				paste(settings[seq_len(min(4, length(settings)))],
					collapse = " or "), more))
	}
	if (any(same))
	{
		return(paste0("it exists for dependent variable ",
				paste(unique(effects$name[same]), collapse = " and ")))
	}
	candidates <- unique(effects$shortName[effects$name == name])
	distance <- utils::adist(shortName, candidates, ignore.case = TRUE)[1, ]
	closest <- candidates[distance == min(distance) &
		distance <= max(2, nchar(shortName) %/% 4)]
	if (length(closest) > 0)
	{
		return(paste0("did you mean ",
				paste(closest[seq_len(min(3, length(closest)))],
					collapse = " or "), "?"))
	}
	"no similar short name; see effectsDocumentation()"
}

##@reportEffectChanges DataCreate print the changed effects and the short
## names that matched no effect, and warn about the latter.
## tableLines: the printed table of the changed effects (empty when not
## verbose). When some names were not found, the table is printed in blue
## and these names, each with a hint, in bold orange (see colorLines); each
## part has a heading, so that the meaning does not depend on the color.
reportEffectChanges <- function(effects, tableLines, anyChanged, notFound,
	name, type, interaction1, interaction2, verbose)
{
	# The tables are messages, so that suppressMessages() silences them
	# (they were written to stdout)
	if (length(notFound) == 0)
	{
		if (verbose && length(tableLines) > 0)
		{
			message(paste(tableLines, collapse = "\n"))
		}
		return(invisible(NULL))
	}
	hints <- vapply(notFound, function(shortName)
		effectNotFoundHint(effects, shortName, name, type, interaction1,
			interaction2), "")
	where <- effectSelectionText(name, type, interaction1, interaction2)
	if (verbose)
	{
		color <- consoleColor(stderr())
		if (length(tableLines) > 0)
		{
			message(paste(colorLines(c("Effects changed:", tableLines), "blue",
					color), collapse = "\n"))
		}
		message(paste(colorLines(c(paste0("Not found, nothing changed (", where,
						"):"), paste0("  ", notFound, ": ", hints)), "orange",
				color), collapse = "\n"))
	}
	warning(ngettext(length(notFound), "Short name", "Short names"),
		" not found for ", where, ": ",
		paste0(notFound, " (", hints, ")", collapse = "; "),
		if (anyChanged) "; the other effects were changed." else
			"; nothing was changed.", call. = FALSE)
}

##@messageEffectsTable DataCreate the changed rows of an effects object, as
## print.sienaEffects shows them, as a message (suppressMessages() silences
## it; includeInteraction and setEffect printed it)
messageEffectsTable <- function(x, random=FALSE)
{
	lines <- utils::capture.output(print.sienaEffects(x, includeOnly=FALSE,
			includeRandoms=random, includeShortNames=TRUE))
	message(paste(lines, collapse = "\n"))
}

##@includeInteraction DataCreate
includeInteraction <- function(x, ...,
				include=TRUE, name=x$name[1],
				type="eval", interaction1=rep("", 3), interaction2=rep("", 3),
				fix=FALSE, test=FALSE, random=FALSE,
				initialValue=0,
				character=FALSE, verbose=TRUE)
{
	if (hasArg("parameter"))
	{
		stop("includeInteraction should not mention a parameter; see the help page")
	}
	if (character)
	{
		dots <- sapply(list(...), function(x)x)
	}
	else
	{
		## check we have 2 or 3 short names
		dots <- substitute(list(...))[-1] ##first entry is the word 'list'
	}
	if (length(dots) == 0)
	{
		stop("need some effect short names")
	}
	if (length(dots) < 2 || length(dots) > 3)
	{
		 stop("need exactly two or three effect short names")
	}
	if (!character)
	{
		shortNames <- sapply(dots, function(x)deparse(x))
	}
	else
	{
		shortNames <- dots
	}
	## the effect number of the k-th underlying effect; the error says which
	## one was not found, for what, and what may have been meant
	findComponent <- function(k)
	{
		ordinal <- c("First", "Second", "Third")[k]
		shortName <- shortNames[k]
		interact1 <- if (length(interaction1) >= k) interaction1[k] else ""
		interact2 <- if (length(interaction2) >= k) interaction2[k] else ""
		use <- x$shortName == shortName &
			x$type == type &
			x$name == name &
			x$interaction1 == interact1 &
			x$interaction2 == interact2
		where <- effectSelectionText(name, type, interact1, interact2)
		if (sum(use) == 0)
		{
			stop(ordinal, " effect not found: no effect with short name ",
				shortName, " for ", where, "; ",
				effectNotFoundHint(x, shortName, name, type, interact1,
					interact2), call. = FALSE)
		}
		if (sum(use) > 1)
		{
			stop(ordinal, " effect not unique: ", sum(use), " effects with ",
				"short name ", shortName, " for ", where, " (effect numbers ",
				paste(x$effectNumber[use], collapse = ", "), ")",
				call. = FALSE)
		}
		x[use, "effectNumber"]
	}
	effect1 <- findComponent(1)
	effect2 <- findComponent(2)
	effect3 <- if (length(shortNames) > 2) findComponent(3) else 0
    ## interaction effects not yet implemented for continuous behavior
 #   if (any(x$netType[c(effect1, effect2, effect3)] == "continuous"))
 #   {
 #       stop("Interaction effects not yet implemented for continuous behavior")
 #   }
	## does the effect already exist?
	intn <- (x$effect1 == effect1) & (x$effect2 == effect2)
	if (effect3 > 0)
	{
		intn <- intn & (x$effect3 == effect3)
	}
	# intn indicates the rows of the effects object with this interaction
	if (sum(intn) >= 2)
	{
		stop("Corrupted effects object: it contains more than one copy of ",
			"this interaction. Make a new effects object with getEffects().",
			call. = FALSE)
	}

	## if want to include, check that we have a spare row
	if ((include) && (sum(intn) == 0))
	{
		# The interaction must be created
		ints <- x[x$name == name & x$shortName %in%
			c("unspInt", "behUnspInt", "contUnspInt") &
			(is.na(x$effect1) | x$effect1 == 0)&
			x$type == type, ]
		if (nrow(ints) == 0)
		{
			baseEffect<- x[x$name == name, ][1, ]
			if (baseEffect$netType == "behavior")
			{
				stop("Use getEffects() with a larger value for behNintn.")
			}
			else
			{
				stop("Use getEffects() with a larger value for nintn.")
			}
		}
		ints <- ints[1, ]
		intn <- x$effectNumber == ints$effectNumber
	}
	if (include)
	{
		x[intn, "include"] <- include
		x[intn, c("effect1", "effect2", "effect3")] <-
			c(effect1, effect2, effect3)
		x[intn, "fix"] <- fix
		x[intn, "test"] <- test
		x[intn, "randomEffects"] <- random
		x[intn, "initialValue"] <- initialValue
	}
	else
	{
		if (sum(intn) == 0)
		{
		warning('Note: there was no such interaction in this effects object.')
		}
		else
		{
			x[intn, "include"] <- FALSE
		}
	}
#
	x <- fixUpEffectNames(x)
	if (verbose)
	{
		intn[effect1] <- TRUE
		intn[effect2] <- TRUE
		if (effect3 > 0)
		{
			intn[effect3] <- TRUE
		}
		messageEffectsTable(x[intn,], random)
	}
	x
}

##@setEffect DataCreate
setEffect <- function(x, shortName, parameter=NULL,
					fix=FALSE, test=FALSE, random=FALSE,
					initialValue=0,
					timeDummy=",",
					include=TRUE, name=x$name[1],
					type="eval", interaction1="", interaction2="",
					effect1=0, effect2=0, effect3=0,
					period=1, group=1, character=FALSE, verbose=TRUE)
{
	replace.myeff <- function(meff, use, oldPar, newPar){
		meff[use, "effectName"] <- 
              gsub(oldPar, newPar, meff[use, "effectName"], fixed=TRUE)
		meff[use, "functionName"] <- 
              gsub(oldPar, newPar, meff[use, "functionName"], fixed=TRUE)	
		meff[use,]
	}
	if (!character)
	{
		shortName <- deparse(substitute(shortName))
	}
	if (shortName=="AltsAvAlt")
	{
		stop("Effect AltsAvAlt renamed to avXAlt.")
	}
	if (type=="gmm")
	{
	    stop("To include a GMoM statistic use the function includeGMoMStatistics.")
	}
	use <- x$shortName == shortName &
			x$name == name &
			x$type == type &
			x$interaction1 == interaction1 &
			x$interaction2 == interaction2 &
			(is.na(x$period) | x$period == period) &
			x$group == group
	if (shortName %in% c("unspInt", "behUnspInt", "contUnspInt"))
	{
		use <- use & (x$include) & (x$effect1 == effect1) &
			(x$effect2 == effect2) & (x$effect3 == effect3)
	}
	if (sum(use) == 0)
	{
		where <- paste0(effectSelectionText(name, type, interaction1,
				interaction2), ", period ", period, ", group ", group)
		if (shortName %in% c("unspInt", "behUnspInt", "contUnspInt"))
		{
			where <- paste0(where, ", effect1-2-3 = ", effect1, ", ", effect2,
				", ", effect3)
		}
		stop("Effect not found: no effect with short name ", shortName,
			" for ", where, "; ", effectNotFoundHint(x, shortName, name, type,
				interaction1, interaction2), call. = FALSE)
	}
	if (sum(use) > 1)
	{
		stop("Effect not unique: ", sum(use), " effects with short name ",
			shortName, " (effect numbers ",
			paste(x$effectNumber[use], collapse = ", "), "); give period ",
			"or group, or effect1-2-3 for an interaction", call. = FALSE)
	}
	if (!is.null(parameter))
	{
		olderParameter <- x[use, "parm"]
		x[use, "parm"] <- parameter
	}
	x[use, "include"] <- include
	x[use, "fix"] <- fix
	x[use, "test"] <- test
	x[use, "initialValue"] <- initialValue
	x[use, "timeDummy"] <- timeDummy
	x[use, "randomEffects"] <- random
	if (grepl("#", x[use, "effectName"], fixed=TRUE))
	{
# This means the original names in row[use,] in allEffects.csv were not yet changed
		x[use, "effectName"] <- 
              gsub("#", x[use, "parm"], x[use, "effectName"], fixed=TRUE)
		x[use, "functionName"] <- 
              gsub("#", x[use, "parm"], x[use, "functionName"], fixed=TRUE)
	}
	else if (!is.null(parameter))
    {
# replace what originally were strings "1/#" or "(#)" or "= #" or  "+ #" or "- #" or "#-" 
# Other original uses of # will not be replaced!
		oldParameter <- paste("1/", olderParameter, sep="")
		newParameter <- paste("1/", x[use, "parm"], sep="")
		x[use,] <- replace.myeff(x, use, oldParameter, newParameter)
		oldParameter <- paste("(", olderParameter, ")", sep="")
		newParameter <- paste("(", x[use, "parm"], ")", sep="")
		x[use,] <- replace.myeff(x, use, oldParameter, newParameter)
		oldParameter <- paste("= ", olderParameter, sep="")
		newParameter <- paste("= ", x[use, "parm"], sep="")
		x[use,] <- replace.myeff(x, use, oldParameter, newParameter)
		oldParameter <- paste("+ ", olderParameter, sep="")
		newParameter <- paste("+ ", x[use, "parm"], sep="")
		x[use,] <- replace.myeff(x, use, oldParameter, newParameter)
		oldParameter <- paste("- ", olderParameter, sep="")
		newParameter <- paste("- ", x[use, "parm"], sep="")
		x[use,] <- replace.myeff(x, use, oldParameter, newParameter)
		oldParameter <- paste(olderParameter, "-", sep="")
		newParameter <- paste(x[use, "parm"], "-", sep="")
		x[use,] <- replace.myeff(x, use, oldParameter, newParameter)
	}
	if (verbose)
	{		
		messageEffectsTable(x[use,], random)
	}
	x
}

##@includeGMoMStatistics DataCreate
includeGMoMStatistics <- function(myeff, ..., include=TRUE, depvar=myeff$name[1],
                                  covar1="", covar2="",
                                  character=FALSE, verbose=TRUE)
{
  if (character)
  {
    dots <- sapply(list(...), function(x)x)
  }
  else
  {
    dots <- substitute(list(...))[-1] ##first entry is the word 'list'
  }
  if (length(dots) == 0)
  {
    stop("This function needs some effect short names.")
  }
  if (!character)
  {
    effectNames <- sapply(dots, function(x)deparse(x))
  }
  else
  {
    effectNames <- dots
  }
  if (hasArg("name"))
  {
		stop("The name of the dependent variable now should be given as ",
			"'depvar', not 'name'; see the help file for includeGMoMStatistics.")
  }
  if (hasArg("interaction1") | hasArg("interaction2"))
  {
		stop("The names of the explanatory variables now should be given ",
			"as 'covar1' and 'covar2', not 'interaction1' and 'interaction2'; ",
			"see the help file for includeGMoMStatistics.")
  }
  use <- myeff$shortName %in% effectNames &
    myeff$type=="gmm" &
    myeff$name==depvar &
    myeff$interaction1 == covar1 &
    myeff$interaction2 == covar2
  myeff[use, "include"] <- include
  myeff[use, "test"] <- FALSE
  myeff[use, "fix"] <- TRUE
  myeff[use, "initialValue"] <- 0
  tableLines <- character(0)
  if (verbose && any(use))
  {
    myeff2 <- as.data.frame(myeff[use,])
    rownames(myeff2) <- seq_len(nrow(myeff2))
    tableLines <- utils::capture.output(
      print.data.frame(myeff2[, c("name", "shortName", "type","include")]))
  }
  notFound <- setdiff(effectNames, myeff$shortName[use])
  reportEffectChanges(myeff, tableLines, any(use), notFound, depvar, "gmm",
    covar1, covar2, verbose)
  myeff
}


fixUpEffectNames <- function(effects)
##@fixUpEffectNames siena07 Replace # and construct interaction names
{
    ## replace # by the parm value in function and effect names; on the
    ## columns, not row by row (a data frame row per effect made this the
    ## largest part of the start of multi_siena())
    replaceParm <- function(names)
    {
        names <- as.character(names)
        has <- which(grepl("#", names, fixed = TRUE))
        names[has] <- vapply(has, function(i) gsub("#", effects$parm[i],
            names[i]), character(1))
        names
    }
    effects$effectName <- replaceParm(effects$effectName)
    effects$functionName <- replaceParm(effects$functionName)
    ## The included rows of an interaction type; their names are made below
    ## and written back to the same rows. An included row without effects
    ## that interact (effect1 = 0) was not made by includeInteraction().
    selectInteractions <- function(shortName)
    {
        selected <- effects$shortName == shortName & effects$include
        undefined <- selected & (is.na(effects$effect1) | effects$effect1 <= 0)
        if (any(undefined))
        {
            stop("The effect ", shortName, " is included for dependent ",
                "variable ", paste(unique(effects$name[undefined]),
                    collapse = ", "),
                " without the effects that interact; ",
                "use includeInteraction() to define an interaction.",
                call. = FALSE)
        }
        selected
    }
    ## The rows of the effects that interact in the interaction row y: one
    ## row for each effect number, all for the same variable and of the
    ## same type. what: "network", "behavior" or "continuous".
    interactingRows <- function(y, what)
    {
        numbers <- c(y$effect1, y$effect2, if (y$effect3 != 0) y$effect3)
        for (k in seq_along(numbers))
        {
            if (sum(effects$effectNumber == numbers[k]) != 1)
            {
                stop("invalid ", what, " interaction specification: ",
                    "effect number ", k)
            }
        }
        inters <- effects[match(numbers, effects$effectNumber), ]
        if (length(unique(inters$name)) > 1)
        {
            stop("invalid ", what, " interaction specification: ",
                "must all be same ",
                if (what == "network") "network" else paste(what, "variable"))
        }
        if (length(unique(inters$type)) > 1)
        {
            stop("invalid ", what, " interaction specification: ",
                "must all be same type: ",
                if (what == "continuous") "evaluation" else
                    "evaluation, endowment or creation")
        }
        inters
    }
    ## the name of the interaction of the rows inters: the names of the
    ## effects joined by " x ", without the variable name after the first
    interactionName <- function(inters, prefix, twoway, mark)
    {
        tmpnames <- inters$effectName
        tmpnames[-1] <- sub(prefix, "", tmpnames[-1])
        tmpname <- paste(tmpnames, collapse = " x ")
        if (mark)
        {
            if (twoway && nchar(tmpname) < 38)
            {
                tmpname <- paste("int. ", tmpname)
            }
            if (!twoway)
            {
                tmpname <- paste("i3.", tmpname)
            }
        }
        tmpname
    }
    ##validate user-specified network interactions
    selected <- selectInteractions("unspInt")
    interactions <- effects[selected, ]
    if (nrow(interactions) > 0)
    {
        unspIntNames <- sapply(seq_len(nrow(interactions)), function(x)
            {
                y <- interactions[x, ]
                twoway <- y$effect3 == 0
                inters <- interactingRows(y, "network")
                ## check types
                egos <- which(inters$interactionType == "ego")
                egoCount <- length(egos)
                dyadCount <- sum(inters$interactionType == "dyadic")
                if (twoway)
                {
                    if (egoCount < 1 && dyadCount != 2)
                    {
                        stop("invalid network interaction specification: ",
                            "must be at least one ego or both dyadic ",
                            "effects")
                    }
                }
                else if (egoCount < 2 && (egoCount + dyadCount < 3))
                {
                    stop("invalid network 3-way interaction specification: ",
                        "must be at least two ego effects ",
                        "or all ego or dyadic effects")
                }
                ## the egos at the front of the name
                if (egoCount > 0)
                {
                    inters <- rbind(inters[egos, ], inters[-egos, ])
                }
                interactionName(inters, paste0(inters$name[1], ": "), twoway,
                    FALSE)
            })
        effects[selected, c("effectName", "functionName")] <- unspIntNames
    }
    ##validate user-specified behavior and continuous interactions
    for (what in c("behavior", "continuous"))
    {
        selected <- selectInteractions(if (what == "behavior") "behUnspInt"
            else "contUnspInt")
        interactions <- effects[selected, ]
        if (nrow(interactions) > 0)
        {
            unspIntNames <- sapply(seq_len(nrow(interactions)), function(x)
                {
                    y <- interactions[x, ]
                    inters <- interactingRows(y, what)
                    notOK <- sum(inters$interactionType != "OK")
                    ## behavior: at most one not OK; continuous: all OK
                    if (what == "behavior" && notOK > 1)
                    {
                        stop("invalid behavior interaction specification: ",
                            "at most one effect with interactionType ",
                            "not OK is allowed")
                    }
                    if (what == "continuous" && notOK > 0)
                    {
                        stop("invalid continuous interaction specification: ",
                            "only effects with interactionType OK are allowed")
                    }
                    interactionName(inters, paste0("behavior ", inters$name[1],
                        " "), y$effect3 == 0, TRUE)
                })
            effects[selected, c("effectName", "functionName")] <- unspIntNames
        }
    }
    effects
}
