#include "simplex.hpp"
#include "compare.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <set>
#include <vector>
#include <omp.h>

simplex::simplex() {}

simplex::simplex(size_t w, size_t h, size_t objective_row, size_t ignore_row, bool detect_cycling):
	_tableau(w, h), _basis(new size_t[h]),
	objective_row(objective_row), ignore_row(ignore_row),
	detect_cycling(detect_cycling)
{
	memset(_basis, 255, sizeof(size_t) * h);
}

simplex::~simplex() {
	delete[] _basis;
}

simplex::simplex(const simplex& other):
	_tableau(other._tableau), _basis(other._basis),
	objective_row(other.objective_row), ignore_row(other.ignore_row),
	detect_cycling(other.detect_cycling)
{
	memcpy(_basis, other._basis, sizeof(size_t) * _tableau._h);
}
simplex& simplex::operator=(const simplex& other) {
	_tableau = other._tableau;
	_basis = new size_t[_tableau._h];
	objective_row = other.objective_row;
	ignore_row = other.ignore_row;
	detect_cycling = other.detect_cycling;
	memcpy(_basis, other._basis, sizeof(size_t) * _tableau._h);
	return *this;
}

simplex::simplex(simplex&& other):
	_tableau(std::move(other._tableau)), _basis(other._basis),
	objective_row(other.objective_row), ignore_row(other.ignore_row),
	detect_cycling(other.detect_cycling)
{
	other._basis = nullptr;
}
simplex& simplex::operator=(simplex&& other) {
	if(this == &other) return *this;

	_tableau = std::move(other._tableau);
	_basis = other._basis;
	objective_row = other.objective_row;
	ignore_row = other.ignore_row;
	detect_cycling = other.detect_cycling;

	other._basis = nullptr;

	return *this;
}

struct pivot_t {
	size_t column, row;
	bool is_valid() const { return column != -1 && row != -1; }
};

size_t choose_column(const simplex& _simplex) {
	for(size_t x = 0; x < _simplex._tableau._w - 1; x++) {
		double objective_coefficient = _simplex._tableau.at(x, _simplex.objective_row);

		if(gt(objective_coefficient, 0)) return x;
	}

	return SIZE_MAX;
}

size_t choose_row(const simplex& _simplex, size_t column) {
	size_t lowest_row = SIZE_MAX;
	size_t lowest_leaving = SIZE_MAX;
	double lowest_ratio = INFINITY;
	for(size_t y = 0; y < _simplex._tableau._h; y++) {
		if(y == _simplex.objective_row || y == _simplex.ignore_row) continue;

		double value = _simplex._tableau.at(column, y);

		if(le(value, 0)) continue;

		double rhs = _simplex._tableau.at(_simplex._tableau._w - 1, y);

		double ratio = rhs / value;
		size_t leaving = _simplex._basis[y];

		if(lowest_row == SIZE_MAX || lt(ratio, lowest_ratio)) {
			lowest_leaving = leaving;
			lowest_ratio = ratio;
			lowest_row = y;
		}
		else if(eq(ratio, lowest_ratio)) {
			if(leaving < lowest_leaving) {
				lowest_leaving = leaving;
				lowest_ratio = ratio;
				lowest_row = y;
			}
		}
	}

	return lowest_row;
}

bool pivot(simplex& _simplex, size_t column) {
	size_t row = choose_row(_simplex, column);

	if(row == SIZE_MAX) {
		return false;
	}

	size_t leaving_column = _simplex._basis[row];
	_simplex._basis[row] = column;

	_simplex._tableau.normalize_row(column, row);
	#pragma omp parallel for
	for(int y = 0; y < _simplex._tableau._h; y++) {
		if(y == row) continue;
		double scale = _simplex._tableau.at(column, y);
		_simplex._tableau.add_row(y, row, -scale);
	}

	return true;
}

void simplex::set_basis(size_t column, size_t row) {
	_basis[row] = column;
}

simplex::return_code solve_detect_cycling(simplex& _simplex) {
	std::set<std::vector<size_t>> seen;
	size_t column = SIZE_MAX;
	while((column = choose_column(_simplex)) != SIZE_MAX) {
		std::vector<size_t> current_basis;
		for(size_t y = 0; y < _simplex._tableau._h; y++) {
			if(_simplex._basis[y] != -1) current_basis.push_back(_simplex._basis[y]);
		}
		std::sort(current_basis.begin(), current_basis.end());
		if(seen.count(current_basis)) return simplex::return_code::cycling;
		seen.insert(current_basis);

		if(!pivot(_simplex, column)) return simplex::return_code::unbounded;
	}
	return simplex::return_code::optimal;
}

simplex::return_code solve_no_detect_cycling(simplex& _simplex) {
	size_t column = SIZE_MAX;
	while((column = choose_column(_simplex)) != SIZE_MAX) {
		if(!pivot(_simplex, column)) return simplex::return_code::unbounded;
	}
	return simplex::return_code::optimal;
}

simplex::return_code simplex::solve() {
	return detect_cycling ? solve_detect_cycling(*this) : solve_no_detect_cycling(*this);
}

simplex::result simplex::read_variables() const {
	double min = _tableau.at(_tableau._w - 1, objective_row);

	std::vector<double> values;
	values.resize(_tableau._w - 1, 0);

	for(size_t y = 0; y < _tableau._h; y++) {
		size_t column = _basis[y];
		if(column >= _tableau._w - 1) continue;
		values[column] = _tableau.at(_tableau._w - 1, y);
	}

	return {min, std::move(values)};
}
