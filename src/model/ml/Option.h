#ifndef OPTION_H_
#define OPTION_H_

#include <cstddef>
#include <cstdint>

namespace siena
{

// ----------------------------------------------------------------------------
// Section: Class definition
// ----------------------------------------------------------------------------

/**
 * This class represents the option of a ministep.
 */
class Option
{
public:
	Option(int variableIndex, int ego, int alter = 0);

	inline int variableIndex() const;
	inline int ego() const;
	inline int alter() const;

private:
	// The index of the respective variable
	int lvariableIndex{};

	// The ego
	int lego{};

	// The alter (0 for behavior variable)
	int lalter{};
};


// ----------------------------------------------------------------------------
// Section: Inline methods
// ----------------------------------------------------------------------------

/**
 * Returns the index of the variable corresponding to this option.
 */
int Option::variableIndex() const
{
	return this->lvariableIndex;
}


/**
 * Returns the ego of this option.
 */
int Option::ego() const
{
	return this->lego;
}


/**
 * Returns the alter of this option (0, if the respective variable
 * is a behavior variable).
 */
int Option::alter() const
{
	return this->lalter;
}


// ----------------------------------------------------------------------------
// Section: Operators
// ----------------------------------------------------------------------------

bool operator<(const Option & rOption1, const Option & rOption2);

bool operator==(const Option & rOption1, const Option & rOption2);

/**
 * Hash and equality of options, inline, for unordered maps
 * (Chain::lfirstMiniStepPerOption).
 */
struct OptionHash
{
	std::size_t operator()(const Option & rOption) const
	{
		std::uint64_t h = ((std::uint64_t) (std::uint32_t) rOption.ego() << 32) |
			(std::uint32_t) rOption.alter();
		h ^= (std::uint64_t) (std::uint32_t) rOption.variableIndex() *
			0x9e3779b97f4a7c15ULL;
		h ^= h >> 31;
		h *= 0xbf58476d1ce4e5b9ULL;
		h ^= h >> 29;
		return (std::size_t) h;
	}
};

struct OptionEqual
{
	bool operator()(const Option & rOption1, const Option & rOption2) const
	{
		return rOption1.ego() == rOption2.ego() &&
			rOption1.alter() == rOption2.alter() &&
			rOption1.variableIndex() == rOption2.variableIndex();
	}
};
}

#endif /* OPTION_H_ */
