/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: IncidentTieIterator.cpp
 *
 * Description: This module defines the class IncidentTieIterator for
 * convenient iteration over incoming or outgoing ties of an actor.
 *****************************************************************************/

#include "IncidentTieIterator.h"

namespace siena {

/**
 * Creates a dummy iterator with no underlying collection of ties.
 */
IncidentTieIterator::IncidentTieIterator() :
		ITieIterator(), //
		lstart(0), //
		lcurrent(0), //
		lend(0) {
}


//
// Creates an iterator over a collection of ties represented by the
// given list of pairs (neighbor, value), sorted by neighbor.
//
IncidentTieIterator::IncidentTieIterator(const TieList & ties) :
		ITieIterator(), //
		lstart(ties.data()), //
		lcurrent(lstart), //
		lend(ties.data() + ties.size()) {
}

IncidentTieIterator::IncidentTieIterator(const IncidentTieIterator& rhs) :
		ITieIterator(rhs), //
		lstart(rhs.lstart), //
		lcurrent(rhs.lcurrent), //
		lend(rhs.lend) {
}

IncidentTieIterator* IncidentTieIterator::clone() const {
	return new IncidentTieIterator(*this);
}

//
// Creates an iterator over a collection of ties represented by the
// given list of pairs (neighbor, value). Only neighbors that are greater
// or equal with the given bound are returned.
//
IncidentTieIterator::IncidentTieIterator(const TieList & ties,
		int lowerBound) :
		ITieIterator(), //
		lstart(ties.data() + (ties.lower_bound(lowerBound) - ties.begin())), //
		lcurrent(lstart), //
		lend(ties.data() + ties.size()) {
}

}
