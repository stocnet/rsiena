/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: BurtConstraint.h
 *
 * Description: Burt's constraint of an actor in a one-mode network, in
 * three versions for directed networks.
 *****************************************************************************/

#ifndef BURTCONSTRAINT_H_
#define BURTCONSTRAINT_H_

#include <vector>

namespace siena
{

class Network;

/**
 * Burt's constraint of actor i,
 * c_i = sum_{j in N_i} (p_ij + sum_{q in N_i, q != j} p_iq p_qj)^2,
 * where N_i are the contacts of i, p_ij = 1 / |N_i| for j in N_i (binary
 * ties), and p_qj the proportion of the contacts of q that is j
 * (as igraph::constraint for binary non-directed networks).
 * Versions (the effect parameter):
 *   1: all ties symmetrized (x_ij or x_ji), for i and for the contacts q;
 *   2: the contacts of i are its out-ties; the ties of the contacts q are
 *      symmetrized;
 *   3: fully directed: out-ties for i and for the contacts q.
 * Other versions are taken as 1. For non-directed networks the versions
 * are the same. Actors without contacts have no constraint: calculate
 * then returns false.
 * One tie (a, b) can be given a forced value (present or absent), so that
 * change statistics can be computed without changing the network.
 * Parts (Everett and Borgatti 2020; Burt's C-size, C-density and
 * C-hierarchy): with n contacts and a_j = sum_{q in N_i} p_qj,
 * c_i = 1/n + (2/n^2) sum_j a_j + (1/n^2) sum_j a_j^2; part() chooses
 * whether calculate gives the whole constraint, the second (DENSITY) or
 * the third (HIERARCHY) term.
 */
class BurtConstraint
{
public:
	enum Part { TOTAL, DENSITY, HIERARCHY };

	void part(Part part) { this->lpart = part; }
	bool calculate(const Network * pNetwork, int i, int version,
		double & rValue);
	bool calculate(const Network * pNetwork, int i, int version,
		int forcedSender, int forcedReceiver, bool forcedPresent,
		double & rValue);

	static int checkedVersion(double parameter);

private:
	void contacts(const Network * pNetwork, int a, bool symmetric,
		std::vector<int> & rContacts);
	void prepare(int n);

	Part lpart {TOTAL};
	// the forced tie; lforcedSender < 0: none
	int lforcedSender {-1};
	int lforcedReceiver {-1};
	bool lforcedPresent {false};

	// lstamp[j] == lepoch: j is a contact of the ego
	std::vector<unsigned> lstamp;
	unsigned lepoch {0};
	// for the contacts of one actor (no duplicates)
	std::vector<unsigned> lstamp2;
	unsigned lepoch2 {0};
	std::vector<int> legoContacts;
	std::vector<int> lalterContacts;
	std::vector<double> lacc;
};

}

#endif /*BURTCONSTRAINT_H_*/