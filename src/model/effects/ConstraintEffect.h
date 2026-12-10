/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: ConstraintEffect.h
 *
 * Description: This file contains the declaration of the class
 * ConstraintEffect.
 *****************************************************************************/

#ifndef CONSTRAINTEFFECT_H_
#define CONSTRAINTEFFECT_H_

#include "NetworkEffect.h"
#include "network/BurtConstraint.h"

namespace siena
{

/**
 * Network effects of Burt's constraint (version = effect parameter, see
 * BurtConstraint). Actors without contacts have constraint 0 (undefined
 * in Burt's definition).
 *   EGO (constraint): s_i = c_i;
 *   ALTER (constraint_alter): s_i = sum_j x_ij c_j; the change statistic
 *     includes the changes of the constraint of j and of the other
 *     alters of i by the tie i -> j;
 *   ALTER_WITHOUT (constraint_alter0): s_i = sum_j x_ij c_j^(-ij), with
 *     c_j^(-ij) the constraint of j in the network without the tie i -> j;
 *     the change statistic for i -> j is c_j^(-ij), as for a covariate of
 *     the alter (the change of the constraint of the other alters of i is
 *     not taken into account);
 *   DENSITY (constraintDens), HIERARCHY (constraintHier): s_i is the
 *     second or third term of c_i (BurtConstraint::Part; Everett and
 *     Borgatti 2020), 0 for actors without contacts.
 * Endowment and creation statistics: the sum of the change statistics over
 * the ties lost or gained (as for the diversity effects).
 */
class ConstraintEffect : public NetworkEffect
{
public:
	enum Kind { EGO, ALTER, ALTER_WITHOUT, DENSITY, HIERARCHY };

	ConstraintEffect(const EffectInfo * pEffectInfo, Kind kind);

	virtual void initialize(const Data * pData, State * pState, int period,
		Cache * pCache);

	virtual double calculateContribution(int alter) const;

protected:
	virtual double egoStatistic(int ego,
		const Network * pSummationTieNetwork);

private:
	double constraint(int i, int forcedSender, int forcedReceiver,
		bool forcedPresent) const;
	double changeStatistic(int ego, int alter) const;

	Kind lkind;
	int lversion {1};

	mutable BurtConstraint lconstraint;
};

}

#endif /*CONSTRAINTEFFECT_H_*/