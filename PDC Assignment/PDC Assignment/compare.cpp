#include "compare.hpp"
#include <cstdlib>

static double epsilon = 0;

void set_tolerance(double tolerance) {
	epsilon = tolerance;
}

double get_tolerance() {
	return epsilon;
}

bool eq(double l, double r) {
	return std::abs(r - l) <= epsilon;
}

bool lt(double l, double r) {
	return l - r < -epsilon;
}

bool le(double l, double r) {
	return l - r <= epsilon;
}

bool gt(double l, double r) {
	return l - r > epsilon;
}

bool ge(double l, double r) {
	return l - r >= -epsilon;
}

double round_epsilon(double d) {
	return eq(d, 0) ? 0 : d;
}
