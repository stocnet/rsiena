/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: Network.h
 *
 * Description: This module defines the class Network for storing directed
 * valued networks.
 *****************************************************************************/

#ifndef NETWORK_H_
#define NETWORK_H_

#include <map> // no longer used here; kept for the files that rely on it
#include <list>
#include <string>

#include "TieList.h"

namespace siena {

// ----------------------------------------------------------------------------
// Section: Forward declarations
// ----------------------------------------------------------------------------

class TieIterator;
class IncidentTieIterator;
class INetworkChangeListener;

// ----------------------------------------------------------------------------
// Section: Enums
// ----------------------------------------------------------------------------

enum ChangeType {
	REPLACE, INCREASE
};

// ----------------------------------------------------------------------------
// Section: Network class
// ----------------------------------------------------------------------------

/**
 * This class defines a directed network on two sets of actors, namely, those
 * acting as senders and receivers of ties, respectively. A single set of
 * actors may act as both senders and receivers, in which case the use of
 * OneModeNetwork is recommended. The ties are valued and multiple ties between
 * the same pair of actors are forbidden.
 */
class Network {
public:
	Network(int n, int m);
	Network(const Network & rNetwork);
	Network & operator=(const Network & rNetwork);
	virtual Network * clone() const;
	virtual ~Network();

	// inline: called in many inner loops
	int n() const { return this->ln; }
	int m() const { return this->lm; }
	int tieCount() const { return this->ltieCount; }

	void setTieValue(int i, int j, int v);
	// Inline: with the dense matrix (small networks) one memory access.
	int tieValue(int i, int j) const
	{
		this->checkSenderRange(i);
		this->checkReceiverRange(j, "tieValue");
		if (this->lpDense)
		{
			return this->lpDense[(size_t) i * this->lm + j];
		}
		return this->searchTieValue(i, j);
	}
	int increaseTieValue(int i, int j, int v);
	virtual void clear();
	void clearInTies(int actor);
	void clearOutTies(int actor);

	TieIterator ties() const;
	IncidentTieIterator inTies(int i) const;
	IncidentTieIterator outTies(int i) const;
	IncidentTieIterator inTies(int i, const char * mess) const;
	IncidentTieIterator inTies(int i, int lowerBound) const;
	IncidentTieIterator outTies(int i, int lowerBound) const;

	int inDegree(int i) const;
	int outDegree(int i) const;

	int minTieValue() const;
	int maxTieValue() const;

	bool complete() const;
	bool hasEdge(int ego, int alter) const;
	virtual bool isOneMode() const;

	int outTwoStarCount(int i, int j) const;
	int inTwoStarCount(int i, int j) const;
	int twoPathCount(int i, int j) const;

	void addNetworkChangeListener(INetworkChangeListener* const listener);

	void removeNetworkChangeListener(INetworkChangeListener* const listener);

	inline int modificationCount() const;
	// The tie (sender, receiver) changed by the last modification, if that
	// modification was a single changeTieValue; -1 after bulk changes
	// (assignment, clear) and initially.
	int lastChangeSender() const { return this->llastChangeSender; }
	int lastChangeReceiver() const { return this->llastChangeReceiver; }

protected:
	virtual int changeTieValue(int i, int j, int v, ChangeType type);
	virtual void onTieWithdrawal(int i, int j);
	virtual void onTieIntroduction(int i, int j);
	// Range checks: inline fast path; the error message is only built (out
	// of line) when the check fails. Before, a std::string message was
	// constructed on every call of tieValue, inTies, inDegree, ...
	void checkSenderRange(int i) const
	{
		if (i < 0 || i >= this->ln)
		{
			this->throwSenderRange(i);
		}
	}
	void checkReceiverRange(int i, const char * message = 0,
		const char * suffix = 0) const
	{
		if (i < 0 || i >= this->lm)
		{
			this->throwReceiverRange(i, message, suffix);
		}
	}
	[[noreturn]] void throwSenderRange(int i) const;
	[[noreturn]] void throwReceiverRange(int i, const char * message,
		const char * suffix) const;
	virtual int maxTieCount() const;

	// set of network change listener
	std::list<INetworkChangeListener*> lNetworkChangeListener;
private:
	int searchTieValue(int i, int j) const;
	void allocateArrays();
	void deleteArrays();
	void setDenseFromLists(bool zero);
	void fireNetworkDisposeEvent();
	void fireNetworkClearEvent() const;
	void fireIntroductionEvent(int ego, int alter) const;
	void fireWithdrawalEvent(int ego, int alter) const;

	// The number of senders
	int ln {};

	// The number of receivers
	int lm {};

	// An array of sorted lists storing outgoing ties of each sender. A tie
	// (i,j) with a non-zero value v is stored as a pair (j,v) in
	// lpOutTies[i].

	TieList * lpOutTies;

	// An array of sorted lists storing incoming ties of each receiver. A tie
	// (i,j) with a non-zero value v is stored as a pair (i,v) in lpInTies[j].

	TieList * lpInTies;

	// The tie values as an n x m matrix (row i, column j at i * m + j), kept
	// in step with lpOutTies, for networks of at most DENSE_MAX_SIZE cells
	// (1 MB); 0 for larger networks, which use the search in lpOutTies.
	static const size_t DENSE_MAX_SIZE = 262144;
	int * lpDense {nullptr};

	// The number of ties of this network
	int ltieCount {};

	// This variable is initially 0 and incremented each time the network
	// is changed.

	int lmodificationCount {};
	int llastChangeSender {-1};
	int llastChangeReceiver {-1};

};

// ----------------------------------------------------------------------------
// Section: Inline methods
// ----------------------------------------------------------------------------

/**
 * Returns the number of times this network has been changed.
 */
int Network::modificationCount() const {
	return this->lmodificationCount;
}

}

#endif /*NETWORK_H_*/
