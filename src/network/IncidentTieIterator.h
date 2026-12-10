/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: IncidentTieIterator.h
 *
 * Description: This module defines the class IncidentTieIterator for
 * convenient iteration over incoming or outgoing ties of an actor.
 *****************************************************************************/

#ifndef INCIDENTTIEITERATOR_H_
#define INCIDENTTIEITERATOR_H_

#include "TieList.h"

#include "iterators/ITieIterator.h"

namespace siena {

/**
 * This class defines an iterator over incoming or outgoing ties of a specific
 * actor <i>i</i>. The ties are sorted in an increasing order of the neighbors
 * of <i>i</i>.
 */
class IncidentTieIterator: public ITieIterator {
	// The class Network needs access to the private constructor.
	friend class Network;
	friend class DistanceTwoLayer;

public:
	IncidentTieIterator();
	IncidentTieIterator(const IncidentTieIterator& rhs);
	// The same member-wise copy as the copy constructor (declaring only the
	// constructor made the implicit assignment deprecated).
	IncidentTieIterator& operator=(const IncidentTieIterator& rhs) = default;


	int size() const {
		return -1;
	}
	/**
	 * Returns the neighbor incident to the current tie.
	 */
	inline int actor() const {
		if (valid()) {
			return lcurrent->first;
		}
		throw InvalidIteratorException();
	}

	/**
	 * Returns the value of the current tie.
	 */
	inline int value() const {
		if (valid()) {
			return lcurrent->second;
		}
		throw InvalidIteratorException();
	}

	/**
	 * Indicates if the iterator still points to a valid tie.
	 */
	inline bool valid() const {
		return lcurrent != lend;
	}

	/**
	 * Moves the iterator to the next tie.
	 */
	inline void next() {
		++lcurrent;
	}

	inline void reset() {
		lcurrent = lstart;
	}

	IncidentTieIterator* clone() const;

private:
	IncidentTieIterator(const TieList & ties);
	IncidentTieIterator(const TieList & ties, int lowerBound);


	/////////////////////////////////////////////////////////
	//NEVER CHANGE THIS ORDERING!!! CHECK INITIALIZATION LIST
	/////////////////////////////////////////////////////////

	// Pointers into the pairs of the underlying TieList (null for the
	// dummy iterator): the start, current and end element.
	const TieList::value_type * lstart;
	const TieList::value_type * lcurrent;
	const TieList::value_type * lend;
};

}

#endif /*INCIDENTTIEITERATOR_H_*/
