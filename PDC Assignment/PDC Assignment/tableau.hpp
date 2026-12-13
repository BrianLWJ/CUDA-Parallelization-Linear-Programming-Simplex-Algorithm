#ifndef TABLEAU_HPP
#define TABLEAU_HPP

#include <cstddef>

struct tableau {
	size_t _w = 0, _h = 0;
	double *_values = nullptr;

	static void copy(tableau& dst, const tableau& src, size_t dst_x, size_t dst_y, size_t src_x, size_t src_y, size_t w, size_t h);

	tableau();
	tableau(size_t w, size_t h);
	~tableau();

	tableau(const tableau& other);
	tableau& operator=(const tableau& other);
	tableau(tableau&& other);
	tableau& operator=(tableau&& other);

	double& at(size_t x, size_t y);
	double at(size_t x, size_t y) const;

	double* row_at(size_t y);
	const double* row_at(size_t y) const;

	void add_row(size_t dst, size_t src, double scale);
	void mul_row(size_t dst, double scale);
	void normalize_row(size_t column, size_t row);
};

#endif
