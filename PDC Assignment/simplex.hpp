#ifndef SIMPLEX_HPP
#define SIMPLEX_HPP

#include "tableau.hpp"
#include <vector>

struct simplex {
	struct result {
		double min;
		std::vector<double> variables;
	};

	enum class return_code {
		optimal, unbounded, cycling,
	};

	tableau _tableau;
	size_t* _basis = nullptr;

	bool detect_cycling = true;

	size_t objective_row = -1, ignore_row = -1;

	simplex();
	simplex(size_t w, size_t h, size_t objective_row, size_t ignore_row, bool detect_cycling);

	~simplex();

	simplex(const simplex&);
	simplex& operator=(const simplex&);

	simplex(simplex&&);
	simplex& operator=(simplex&&);

	void set_basis(size_t column, size_t row);

	return_code solve();

	result read_variables() const;
};

#endif
