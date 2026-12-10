/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: Network.cpp
 *
 * Description: This module implements the class Network for storing directed
 * valued networks.
 *****************************************************************************/

#include "Network.h"

#include <map>
#include <stdexcept>
#include <limits>
#include <algorithm>

#include "TieIterator.h"
#include "IncidentTieIterator.h"
#include "NetworkUtils.h"
#include "INetworkChangeListener.h"
#include "../utils/Utils.h"

namespace siena {

// ----------------------------------------------------------------------------
// Section: Construction and destruction
// ----------------------------------------------------------------------------

/**
 * Creates an empty network with <i>n</i> senders and <i>m</i> receivers.
 */
Network::Network(int n, int m) {
	if (n < 0) {
		throw std::invalid_argument("Negative number of senders specified");
	}

	if (m < 0) {
		throw std::invalid_argument("Negative number of receivers specified");
	}

	// Store the parameters

	this->ln = n;
	this->lm = m;

	// Allocate data structures
	this->allocateArrays();

	// No ties for now
	this->ltieCount = 0;
	this->lmodificationCount = 0;
}

/**
 * Creates a copy of the given network.
 */
Network::Network(const Network & rNetwork) {
	this->ln = rNetwork.ln;
	this->lm = rNetwork.lm;

	// Allocate data structures
	this->allocateArrays();

	// Copy everything from rNetwork

	for (int i = 0; i < this->ln; i++) {
		this->lpOutTies[i] = rNetwork.lpOutTies[i];
	}

	for (int i = 0; i < this->lm; i++) {
		this->lpInTies[i] = rNetwork.lpInTies[i];
	}
	this->setDenseFromLists(false);

	this->ltieCount = rNetwork.ltieCount;
	this->lmodificationCount = 0;
}

/**
 * Assigns the contents of the given network to this network.
 */
Network & Network::operator=(const Network & rNetwork) {
	if (this != &rNetwork) {
		fireNetworkDisposeEvent();

		if (this->ln == rNetwork.ln && this->lm == rNetwork.lm) {
			// Same dimensions (the usual case: ML resets the network to the
			// observation for every Metropolis-Hastings step). Assign the
			// lists in place; vector assignment reuses the existing
			// capacity, so this avoids reallocating the arrays and most of
			// the allocations. The result is the same as below.
			this->setDenseFromLists(true);
			for (int i = 0; i < this->ln; i++) {
				this->lpOutTies[i] = rNetwork.lpOutTies[i];
			}
			for (int i = 0; i < this->lm; i++) {
				this->lpInTies[i] = rNetwork.lpInTies[i];
			}
			this->setDenseFromLists(false);
		} else {
			// Empty the current network structure.

			for (int i = 0; i < this->ln; i++) {
				this->lpOutTies[i].clear();
			}

			for (int i = 0; i < this->lm; i++) {
				this->lpInTies[i].clear();
			}

			// Store the new size of actor sets

			this->ln = rNetwork.ln;
			this->lm = rNetwork.lm;

			// Reallocate the data structures

			this->deleteArrays();
			this->allocateArrays();

			// Copy everything from rNetwork

			for (int i = 0; i < this->ln; i++) {
				this->lpOutTies[i] = rNetwork.lpOutTies[i];
			}

			for (int i = 0; i < this->lm; i++) {
				this->lpInTies[i] = rNetwork.lpInTies[i];
			}
			this->setDenseFromLists(false);
		}

		this->ltieCount = rNetwork.ltieCount;
		this->lmodificationCount++;
		this->llastChangeSender = -1;
		this->llastChangeReceiver = -1;
	}

	if (!isOneMode()) {
		for (std::list<INetworkChangeListener*>::const_iterator iter =
				lNetworkChangeListener.begin();
				iter != lNetworkChangeListener.end(); ++iter) {
			(*iter)->onInitializationEvent(*this);
		}
	}
	return *this;
}

/**
 * This method creates a copy of this network.
 */
Network * Network::clone() const {
	return new Network(*this);
}

/**
 * This method allocates the memory for maps of incident ties and
 * various arrays of counters.
 */
void Network::allocateArrays() {
	// Allocate data structures

	this->lpOutTies = new TieList[arrayCount(this->ln)];
	this->lpInTies = new TieList[arrayCount(this->lm)];
	size_t cells = (size_t) this->ln * this->lm;
	this->lpDense = (cells > 0 && cells <= DENSE_MAX_SIZE) ?
		new int[cells]() : 0;
}

/**
 * Writes the ties of lpOutTies into the dense matrix (if there is one), or,
 * with zero, sets their cells back to 0. Both take time proportional to the
 * number of ties, not to n * m.
 */
void Network::setDenseFromLists(bool zero) {
	if (!this->lpDense) {
		return;
	}
	for (int i = 0; i < this->ln; i++) {
		int * row = this->lpDense + (size_t) i * this->lm;
		for (const TieList::value_type & tie : this->lpOutTies[i]) {
			row[tie.first] = zero ? 0 : tie.second;
		}
	}
}

/**
 * Deallocates various arrays used by this network.
 */
void Network::deleteArrays() {
	delete[] this->lpOutTies;
	delete[] this->lpInTies;
	delete[] this->lpDense;

	this->lpOutTies = 0;
	this->lpInTies = 0;
	this->lpDense = 0;
}

/**
 * Destructs this network.
 */
Network::~Network() {
	fireNetworkDisposeEvent();
	this->deleteArrays();
}

// ----------------------------------------------------------------------------
// Section: Accessors
// ----------------------------------------------------------------------------

/**
 * Returns the number of actors acting as tie senders in this network.
 */
// Network::n() is now inline in Network.h

/**
 * Returns the number of actors acting as tie receivers in this network.
 */
// Network::m() is now inline in Network.h

/**
 * Returns the total number of ties of this network
 */
// Network::tieCount() is now inline in Network.h

// ----------------------------------------------------------------------------
// Section: Basic structural operations
// ----------------------------------------------------------------------------

/**
 * This method sets the value of the tie from <i>i</i> to <i>j</i>.
 */
void Network::setTieValue(int i, int j, int v) {
	this->changeTieValue(i, j, v, REPLACE);
}

/**
 * This method increases the value of the tie from <i>i</i> to <i>j</i> by
 * <i>v</i> and returns the new value.
 */
int Network::increaseTieValue(int i, int j, int v) {
	return this->changeTieValue(i, j, v, INCREASE);
}

/**
 * This method changes the values of the tie from <i>i</i> to <i>j</i>
 * according to the specified type of change. The new value is returned as
 * the result.
 */
int Network::changeTieValue(int i, int j, int v, ChangeType type) {
	this->checkSenderRange(i);
	this->checkReceiverRange(j, "changeTieValue");

	// Retrieve the old value
	int oldValue = 0;
	TieList& egoMap = lpOutTies[i];
	TieList::iterator iter = egoMap.lower_bound(j);
	// we found the element
	if (iter != egoMap.end() && iter->first == j) {
		oldValue = iter->second;
	}

	// Should we increase the value or replace?
	if (type == INCREASE) {
		v += oldValue;
	}

	// Update the maps of incoming and outgoing ties

	// if oldValue != 0 the (i,j) exists and we have to update the value
	// or remove the tie. Otherwise, we have to insert the tie (i,j) if
	// v!=0
	if (oldValue) {
		if (v == 0) {
			// A non-zero tie becomes 0. Just remove the corresponding
			// entries from the lists. Erasing an element pointed to by
			// an iterator is faster than removing by key,
			// since we don't have to find the element.
			egoMap.erase(iter);
			this->lpInTies[j].erase(i);
		} else {
			// the value of the edge has been changed
			iter->second = v;
			this->lpInTies[j].set(i, v);
		}
	} else if (v) {
		// iter points to the element right after j, where (j, v) belongs.
		egoMap.insert(iter, TieList::value_type(j, v));
		lpInTies[j].set(i, v);
	}
	if (this->lpDense) {
		this->lpDense[(size_t) i * this->lm + j] = v;
	}
	// Remember that the network has changed
	this->lmodificationCount++;
	this->llastChangeSender = i;
	this->llastChangeReceiver = j;

	// Act on tie withdrawal or introduction.
	if (oldValue && !v) {
		// The (i,j) has been withdrawn.
		this->onTieWithdrawal(i, j);
	} else if (!oldValue && v) {
		// A new tie has been introduced.
		this->onTieIntroduction(i, j);
	}
	return v;
}

/**
 * Updates the state of this network to reflect the withdrawal of a tie
 * from actor <i>i</i> to actor <i>j</i>.
 */
void Network::onTieWithdrawal(int i, int j) {
	this->ltieCount--;
	// fire the withdrawal event
	fireWithdrawalEvent(i, j);
}

/**
 * Updates the state of this network to reflect the introduction of a tie
 * from actor <i>i</i> to actor <i>j</i>.
 */
void Network::onTieIntroduction(int i, int j) {
	this->ltieCount++;
	// fire the introduction even
	fireIntroductionEvent(i, j);
}

/**
 * Returns the value of the tie from <i>i</i> to <i>j</i>. The default is 0.
 */
int Network::searchTieValue(int i, int j) const {
	// (tieValue, inline in Network.h, has checked the range.)
	// Look for the tie
	TieList::const_iterator iter = this->lpOutTies[i].find(j);

	// The default value.
	int v = 0;

	if (iter != this->lpOutTies[i].end()) {
		// We have found an existing tie.
		v = iter->second;
	}

	return v;
}

/**
 * This method removes all ties from this network.
 */
void Network::clear() {
	// Clear the maps and reset the various degree counters.

	this->setDenseFromLists(true);
	for (int i = 0; i < this->ln; i++) {
		this->lpOutTies[i].clear();
	}

	for (int i = 0; i < this->lm; i++) {
		this->lpInTies[i].clear();
	}

	// The ties are gone.
	this->ltieCount = 0;

	// The network has changed
	this->lmodificationCount++;
	this->llastChangeSender = -1;
	this->llastChangeReceiver = -1;

	// fire network clear event
	fireNetworkClearEvent();
}

/**
 * Removes all incoming ties of the given actor.
 */
void Network::clearInTies(int actor) {
	// We delegate to setTieValue such that various counters are updated
	// correctly.
	while (!this->lpInTies[actor].empty()) {
		int sender = this->lpInTies[actor].begin()->first;
		this->setTieValue(sender, actor, 0);
	}
}

/**
 * Removes all outgoing ties of the given actor.
 */
void Network::clearOutTies(int actor) {
	// We delegate to setTieValue such that various counters are updated
	// correctly.
	while (!this->lpOutTies[actor].empty()) {
		int receiver = this->lpOutTies[actor].begin()->first;
		this->setTieValue(actor, receiver, 0);
	}
}

// ----------------------------------------------------------------------------
// Section: Iterators
// ----------------------------------------------------------------------------

/**
 * Returns an iterator over all ties of this network.
 */
TieIterator Network::ties() const {
	return TieIterator(this);
}

/**
 * Returns an iterator over incoming ties of the actor <i>i</i>.
 */
IncidentTieIterator Network::inTies(int i) const {
	this->checkReceiverRange(i, "inTies");
	return IncidentTieIterator(this->lpInTies[i]);
}


/**
 * Returns an iterator over incoming ties of the actor <i>i</i>, with message
 */
IncidentTieIterator Network::inTies(int i, const char * mess) const {
	this->checkReceiverRange(i, mess, " inTies");
	return IncidentTieIterator(this->lpInTies[i]);
}

/**
 * Returns an iterator over outgoing ties of the actor <i>i</i> with
 * the receiver not less than the given bound.
 */
IncidentTieIterator Network::outTies(int i, int lowerBound) const {
	this->checkSenderRange(i);
	return IncidentTieIterator(this->lpOutTies[i], lowerBound);
}

/**
 * Returns an iterator over incoming ties of the actor <i>i</i> with
 * the sender not less than the given bound.
 */
IncidentTieIterator Network::inTies(int i, int lowerBound) const {
	this->checkReceiverRange(i, "inTies with lowerBound");
	return IncidentTieIterator(this->lpInTies[i], lowerBound);
}

/**
 * Returns an iterator over outgoing ties of the actor <i>i</i>
 */
IncidentTieIterator Network::outTies(int i) const {
	this->checkSenderRange(i);
	return IncidentTieIterator(this->lpOutTies[i]);
}

// ----------------------------------------------------------------------------
// Section: Degrees
// ----------------------------------------------------------------------------

/**
 * Returns the number of incoming ties of the actor <i>i</i>.
 */
int Network::inDegree(int i) const {
	this->checkReceiverRange(i, "inDegree");
	return this->lpInTies[i].size();
}

/**
 * Returns the number of outgoing ties of the actor <i>i</i>.
 */
int Network::outDegree(int i) const {
	this->checkSenderRange(i);
	return this->lpOutTies[i].size();
}

// ----------------------------------------------------------------------------
// Section: Some useful statistics
// ----------------------------------------------------------------------------

/**
 * Returns the minimal tie value in this network. The implicit values
 * of 0 are also considered.
 */
int Network::minTieValue() const {
	// This method is linear in the total number of ties. Try maintaining
	// a sorted multi-set of tie values, if this method turns out to be
	// a bottleneck. It would add a log(ltieCount) overhead to the method
	// setTieValue(...), but make this method constant.

	int minValue = std::numeric_limits<int>::max();

	for (TieIterator iter = this->ties(); iter.valid(); iter.next()) {
		minValue = std::min(minValue, iter.value());
	}

	if (!this->complete()) {
		// The network is not complete, hence some tie variables are 0.
		minValue = std::min(minValue, 0);
	}

	return minValue;
}

/**
 * Returns the maximal tie value in this network. The implicit values
 * of 0 are also considered.
 */
int Network::maxTieValue() const {
	// This method is linear in the total number of ties. Try maintaining
	// a sorted multi-set of tie values, if this method turns out to be
	// a bottleneck. It would add a log(ltieCount) overhead to the method
	// setTieValue(...), but make this method constant.

	int maxValue = std::numeric_limits<int>::min();

	for (TieIterator iter = this->ties(); iter.valid(); iter.next()) {
		maxValue = std::max(maxValue, iter.value());
	}

	if (!this->complete()) {
		// The network is not complete, hence some tie variables are 0.
		maxValue = std::max(maxValue, 0);
	}

	return maxValue;
}

/**
 * This method returns the number of actors with ties to both <i>i</i> and
 * <i>j</i>.
 */
int Network::outTwoStarCount(int i, int j) const {
	this->checkReceiverRange(i, "outTwoStarCount i");
	this->checkReceiverRange(j, "outTwoStarCount j");
	return commonActorCount(this->inTies(i), this->inTies(j));
}

/**
 * This method returns the number of actors with ties from both <i>i</i> and
 * <i>j</i>.
 */
int Network::inTwoStarCount(int i, int j) const {
	this->checkSenderRange(i);
	this->checkSenderRange(j);
	return commonActorCount(this->outTies(i), this->outTies(j));
}

/**
 * This method returns the number of actors with ties from <i>i</i> and
 * to <i>j</i>.
 */
int Network::twoPathCount(int i, int j) const {
	this->checkSenderRange(i);
	this->checkSenderRange(j);
	return commonActorCount(this->outTies(i), this->inTies(j));
}

/**
 * Indicates that all ties are non-zero.
 */
bool Network::complete() const {
	// Return if all possible ties are non-zero.
	return this->ltieCount == this->maxTieCount();
}

/**
 * Tells whether there is an edge from <i>ego</i> to <i>alter</i>.
 */
bool Network::hasEdge(int ego, int alter) const {
	checkSenderRange(ego);
	checkReceiverRange(alter, "hasEdge");
	return lpOutTies[ego].find(alter) != lpOutTies[ego].end();
}

/**
 * Returns the maximal possible number of ties in this network.
 */
int Network::maxTieCount() const {
	return this->ln * this->lm;
}

// ----------------------------------------------------------------------------
// Section: Helper checks
// ----------------------------------------------------------------------------

/**
 * Throws the std::out_of_range exception for an invalid sender (the check
 * itself is inline in Network.h).
 */
void Network::throwSenderRange(int i) const {
	throw std::out_of_range(
			"The number " + toString(i) + " is not in the range [0,"
					+ toString(this->ln)
					+ ") of actors acting as senders of ties");
}

/**
 * Throws the std::out_of_range exception for an invalid receiver, with the
 * optional message (and suffix) in front, as before.
 */
void Network::throwReceiverRange(int i, const char * message,
	const char * suffix) const {
	std::string prefix;
	if (message) {
		prefix = std::string(message) + (suffix ? suffix : "") + ": ";
	}
	throw std::out_of_range(
			prefix + "The number " + toString(i) +
			" is not in the range [0," + toString(this->lm)
					+ ") of nodes acting as receivers of ties");
}

/**
 * Adds the given <i>listener</i> from the network, if it is not yet attached.
 */
void Network::addNetworkChangeListener(
		INetworkChangeListener* const listener) {
	// ensure that the list is a set (no duplicates)
	std::list<INetworkChangeListener*>::iterator tmp = std::find(
			lNetworkChangeListener.begin(), lNetworkChangeListener.end(),
			listener);
	if (tmp == lNetworkChangeListener.end()) {
		lNetworkChangeListener.push_back(listener);
		listener->onInitializationEvent(*this);
	}
}

/**
 * Removes the given <i>listener</i> from the network.
 */
void Network::removeNetworkChangeListener(
		INetworkChangeListener* const listener) {
	std::list<INetworkChangeListener*>::iterator tmp = std::find(
			lNetworkChangeListener.begin(), lNetworkChangeListener.end(),
			listener);
	if (tmp != lNetworkChangeListener.end()) {
		// no need for erase remove since add ensures that the element is unique
		lNetworkChangeListener.erase(tmp);
	}
}

void Network::fireNetworkDisposeEvent() {
	for (std::list<INetworkChangeListener*>::const_iterator iter =
			lNetworkChangeListener.begin();
			iter != lNetworkChangeListener.end(); ++iter) {
		(*iter)->onNetworkDisposeEvent(*this);
	}
}

void Network::fireNetworkClearEvent() const {
	for (std::list<INetworkChangeListener*>::const_iterator iter =
			lNetworkChangeListener.begin();
			iter != lNetworkChangeListener.end(); ++iter) {
		(*iter)->onNetworkClearEvent(*this);
	}
}

/**
 * Inform all listeners that edge (ego,alter) has been inserted to the network.
 */
void Network::fireIntroductionEvent(int ego, int alter) const {
	for (std::list<INetworkChangeListener*>::const_iterator iter =
			lNetworkChangeListener.begin();
			iter != lNetworkChangeListener.end(); ++iter) {
		(*iter)->onTieIntroductionEvent(*this, ego, alter);
	}
}

/**
 * Tells whether the network is a one mode network or not.
 * @return <code>True</code> if the network is a one mode network,
 * <code>False</code> otherwise.
 */
bool Network::isOneMode() const {
	return false;
}

/**
 * Inform all listeners that edge (ego,alter) has been removed to the network.
 */
void Network::fireWithdrawalEvent(int ego, int alter) const {
	for (std::list<INetworkChangeListener*>::const_iterator iter =
			lNetworkChangeListener.begin();
			iter != lNetworkChangeListener.end(); ++iter) {
		(*iter)->onTieWithdrawalEvent(*this, ego, alter);
	}
}

}
