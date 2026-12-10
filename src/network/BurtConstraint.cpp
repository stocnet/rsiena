/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: BurtConstraint.cpp
 *
 * Description: Burt's constraint of an actor in a one-mode network.
 *****************************************************************************/

#include "BurtConstraint.h"
#include "network/Network.h"
#include "network/IncidentTieIterator.h"

namespace siena
{

/**
 * The version for an effect parameter: 1, 2 or 3; other values give 1.
 */
int BurtConstraint::checkedVersion(double parameter)
{
	int version = (int) parameter;
	if (version < 1 || version > 3)
	{
		version = 1;
	}
	return version;
}

/**
 * Makes the work arrays large enough for n actors.
 */
void BurtConstraint::prepare(int n)
{
	if ((int) this->lstamp.size() < n)
	{
		this->lstamp.assign(n, 0);
		this->lstamp2.assign(n, 0);
		this->lacc.assign(n, 0);
		this->lepoch = 0;
		this->lepoch2 = 0;
	}
}

/**
 * The contacts of actor a, each once, in rContacts: the actors r != a with
 * a tie a -> r, and if symmetric also those with a tie r -> a; the forced
 * tie has its forced value.
 */
void BurtConstraint::contacts(const Network * pNetwork, int a, bool symmetric,
	std::vector<int> & rContacts)
{
	rContacts.clear();
	this->lepoch2++;
	if (this->lepoch2 == 0)
	{
		this->lstamp2.assign(this->lstamp2.size(), 0);
		this->lepoch2 = 1;
	}
	unsigned epoch = this->lepoch2;
	for (IncidentTieIterator iter = pNetwork->outTies(a); iter.valid();
		iter.next())
	{
		int r = iter.actor();
		if (a == this->lforcedSender && r == this->lforcedReceiver)
		{
			continue;
		}
		if (r != a && iter.value() >= 1 && this->lstamp2[r] != epoch)
		{
			this->lstamp2[r] = epoch;
			rContacts.push_back(r);
		}
	}
	if (symmetric)
	{
		for (IncidentTieIterator iter = pNetwork->inTies(a); iter.valid();
			iter.next())
		{
			int r = iter.actor();
			if (r == this->lforcedSender && a == this->lforcedReceiver)
			{
				continue;
			}
			if (r != a && iter.value() >= 1 && this->lstamp2[r] != epoch)
			{
				this->lstamp2[r] = epoch;
				rContacts.push_back(r);
			}
		}
	}
	if (this->lforcedSender >= 0 && this->lforcedPresent)
	{
		int r = -1;
		if (a == this->lforcedSender)
		{
			r = this->lforcedReceiver;
		}
		else if (symmetric && a == this->lforcedReceiver)
		{
			r = this->lforcedSender;
		}
		if (r >= 0 && r != a && this->lstamp2[r] != epoch)
		{
			this->lstamp2[r] = epoch;
			rContacts.push_back(r);
		}
	}
}

/**
 * Burt's constraint of actor i (see the header) in rValue; false (and
 * rValue unchanged) if i has no contacts.
 */
bool BurtConstraint::calculate(const Network * pNetwork, int i, int version,
	double & rValue)
{
	return this->calculate(pNetwork, i, version, -1, -1, false, rValue);
}

/**
 * As calculate, with the tie forcedSender -> forcedReceiver present or
 * absent (forcedPresent), whatever its value in the network.
 * With n contacts, p_iq = 1/n, and
 * c_i = (1/n^2) sum_{j in N_i} (1 + a_j)^2, a_j = sum_{q in N_i} p_qj
 * (q != j is automatic: q is not its own contact).
 */
bool BurtConstraint::calculate(const Network * pNetwork, int i, int version,
	int forcedSender, int forcedReceiver, bool forcedPresent, double & rValue)
{
	this->prepare(pNetwork->n());
	this->lforcedSender = forcedSender;
	this->lforcedReceiver = forcedReceiver;
	this->lforcedPresent = forcedPresent;
	bool symmetricEgo = (version == 1);
	bool symmetricAlters = (version != 3);

	this->contacts(pNetwork, i, symmetricEgo, this->legoContacts);
	int n = (int) this->legoContacts.size();
	if (n == 0)
	{
		return false;
	}
	this->lepoch++;
	if (this->lepoch == 0)
	{
		this->lstamp.assign(this->lstamp.size(), 0);
		this->lepoch = 1;
	}
	for (int j : this->legoContacts)
	{
		this->lstamp[j] = this->lepoch;
		this->lacc[j] = 0;
	}
	for (int q : this->legoContacts)
	{
		this->contacts(pNetwork, q, symmetricAlters, this->lalterContacts);
		int degree = (int) this->lalterContacts.size();
		if (degree == 0)
		{
			continue;
		}
		double w = 1.0 / degree;
		for (int r : this->lalterContacts)
		{
			if (this->lstamp[r] == this->lepoch)
			{
				this->lacc[r] += w;
			}
		}
	}
	double sum = 0;
	for (int j : this->legoContacts)
	{
		double a = this->lacc[j];
		if (this->lpart == DENSITY)
		{
			sum += 2 * a;
		}
		else if (this->lpart == HIERARCHY)
		{
			sum += a * a;
		}
		else
		{
			sum += (1 + a) * (1 + a);
		}
	}
	rValue = sum / ((double) n * n);
	return true;
}

}