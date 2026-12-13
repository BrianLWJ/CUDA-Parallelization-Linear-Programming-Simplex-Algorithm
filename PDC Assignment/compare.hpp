#ifndef COMPARE_HPP
#define COMPARE_HPP

void set_tolerance(double tolerance);
double get_tolerance();

bool eq(double l, double r);

bool lt(double l, double r);

bool le(double l, double r);

bool gt(double l, double r);

bool ge(double l, double r);

double round_epsilon(double d);

#endif
