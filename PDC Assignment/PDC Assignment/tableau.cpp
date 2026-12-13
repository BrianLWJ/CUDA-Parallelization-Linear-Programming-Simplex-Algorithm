#include "tableau.hpp"
#include <cassert>
#include <cstring>

void tableau::copy(tableau& dst, const tableau& src, size_t dst_x, size_t dst_y, size_t src_x, size_t src_y, size_t w, size_t h) {
	for(size_t y = 0; y < h; y++) {
		for(size_t x = 0; x < w; x++) {
			dst.at(dst_x + x, dst_y + y) = src.at(src_x + x, src_y + y);
		}
	}
}

tableau::tableau() {}

tableau::tableau(size_t w, size_t h): _w(w), _h(h), _values(new double[w*h]) {
	memset(_values, 0, sizeof(double) * w*h);
};

tableau::~tableau() {
	delete[] _values;
}

tableau::tableau(const tableau& other): _w(other._w), _h(other._h), _values(new double[_w*_h]) {
	memcpy(_values, other._values, sizeof(double) * _w*_h);
}
tableau& tableau::operator=(const tableau& other) {
	_w = other._w;
	_h = other._h;
	_values = new double[_w*_h];
	memcpy(_values, other._values, sizeof(double) * _w *_h);
	return *this;
}

tableau::tableau(tableau&& other): _w(other._w), _h(other._h), _values(other._values) {
	other._values = nullptr;
}
tableau& tableau::operator=(tableau&& other) {
	if(&other == this) return *this;
	delete[] _values;
	_w = other._w;
	_h = other._h;
	_values = other._values;
	other._values = nullptr;
	return *this;
}

double& tableau::at(size_t x, size_t y) {
	assert(x < _w && y < _h);
	return _values[y * _w + x];
}
double tableau::at(size_t x, size_t y) const {
	assert(x < _w && y < _h);
	return _values[y * _w + x];
}

double* tableau::row_at(size_t y) {
	assert(y < _h);
	return _values + y * _w;
}
const double* tableau::row_at(size_t y) const {
	assert(y < _h);
	return _values + y * _w;
}

void tableau::add_row(size_t dst, size_t src, double scale) {
	assert(dst < _h && src < _h);
	auto p_dst = _values + dst * _w, p_src = _values + src * _w;
	for(size_t x = 0; x < _w; x++) {
		p_dst[x] += p_src[x] * scale;
	}
}

void tableau::mul_row(size_t dst, double scale) {
	assert(dst < _h);
	auto p_dst = _values + dst * _w;
	for(size_t x = 0; x < _w; x++) {
		p_dst[x] *= scale;
	}
}

void tableau::normalize_row(size_t column, size_t row) {
	assert(column < _w && row < _h);
	double scale = 1 / at(column, row);
	auto p_dst = _values + row * _w;
	for(size_t x = 0; x < _w; x++) {
		p_dst[x] *= scale;
	}
}
//		double previous_objective = at(_w-1, objective_row);
//		double pivot_value = at(column, row);
//		double rhs = at(_w - 1, row);
//		double ratio = rhs / pivot_value;
//		double current_objective = at(_w-1, objective_row);
//		double delta_objective = current_objective - previous_objective;
/*
		std::println(out, "{:<16}{:< 24}", "iteration", i);
		std::println(out, "{:<16}{:< 24}", "entering", x);
		std::println(out, "{:<16}{:< 24}", "leaving", leaving);
		std::println(out, "{:<16}{:< 24}{:<12}", "pivot value", pivot_value, lt(pivot_value, 0) ? "[negative]" : "");
		std::println(out, "{:<16}{:< 24}{:<12}", "RHS value", rhs, lt(rhs, 0) ? "[negative]" : "");
		std::println(out, "{:<16}{:< 24}", "ratio", ratio);
		std::println(out, "{:<16}{:< 24}", "objective value", current_objective);
		std::println(out, "{:<16}{:< 24}{:<12}", "objective delta", delta_objective, eq(delta_objective, 0) ? "[degenerate]" : "");
		std::println(out, "");
*/
