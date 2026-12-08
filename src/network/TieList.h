/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: TieList.h
 *
 * Description: This module defines the class TieList, the incident ties of
 * one actor, sorted by neighbor.
 *****************************************************************************/

#ifndef TIELIST_H_
#define TIELIST_H_

#include <algorithm>
#include <utility>
#include <vector>

namespace siena {

/**
 * The ties of one actor to its neighbors, as pairs (neighbor, value) sorted
 * by neighbor, in one contiguous vector. This replaces std::map<int, int>
 * (one heap node per tie) in Network and DistanceTwoLayer: iterating over the
 * ties reads consecutive memory, and finding a neighbor is a binary search in
 * it. Inserting or erasing moves the later pairs, which costs little because
 * the degrees are small. The order of the pairs, and so the order in which
 * every loop over the ties visits them, is the same as with std::map.
 *
 * Unlike std::map, inserting or erasing invalidates all iterators of this
 * list, so the list must not be changed while one of its ties is iterated
 * over (no code in RSiena does this; ties of other actors may change).
 */
class TieList {
public:
	typedef std::pair<int, int> value_type;
	typedef std::vector<value_type>::iterator iterator;
	typedef std::vector<value_type>::const_iterator const_iterator;

	iterator begin() { return this->lties.begin(); }
	iterator end() { return this->lties.end(); }
	const_iterator begin() const { return this->lties.begin(); }
	const_iterator end() const { return this->lties.end(); }

	// The pairs as a pointer range [data(), data() + size()) (for
	// IncidentTieIterator).
	const value_type * data() const { return this->lties.data(); }

	int size() const { return (int) this->lties.size(); }
	bool empty() const { return this->lties.empty(); }
	void clear() { this->lties.clear(); }

	/**
	 * The first pair with neighbor >= key (end() if none).
	 */
	iterator lower_bound(int key) {
		return std::lower_bound(this->lties.begin(), this->lties.end(), key,
			lessKey);
	}

	const_iterator lower_bound(int key) const {
		return std::lower_bound(this->lties.begin(), this->lties.end(), key,
			lessKey);
	}

	/**
	 * The pair with neighbor key (end() if none).
	 */
	iterator find(int key) {
		iterator iter = this->lower_bound(key);
		return (iter != this->lties.end() && iter->first == key) ? iter :
			this->lties.end();
	}

	const_iterator find(int key) const {
		const_iterator iter = this->lower_bound(key);
		return (iter != this->lties.end() && iter->first == key) ? iter :
			this->lties.end();
	}

	/**
	 * Inserts the pair before position, which must be lower_bound of its
	 * neighbor (the neighbor must not be in the list yet).
	 */
	iterator insert(iterator position, const value_type & value) {
		return this->lties.insert(position, value);
	}

	/**
	 * Sets the value of neighbor key, inserting the pair if needed.
	 */
	void set(int key, int value) {
		iterator iter = this->lower_bound(key);
		if (iter != this->lties.end() && iter->first == key) {
			iter->second = value;
		} else {
			this->lties.insert(iter, value_type(key, value));
		}
	}

	void erase(iterator position) { this->lties.erase(position); }

	/**
	 * Removes the pair of neighbor key, if there is one.
	 */
	void erase(int key) {
		iterator iter = this->find(key);
		if (iter != this->lties.end()) {
			this->lties.erase(iter);
		}
	}

private:
	static bool lessKey(const value_type & pair, int key) {
		return pair.first < key;
	}

	std::vector<value_type> lties;
};

}

#endif /* TIELIST_H_ */
