#include <cmath>
#include <iostream>
#include <istream>
#include <omp.h>
#include <cassert>
#include <cstddef>
#include <cstring>
#include <fstream>
#include <print>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
#include <chrono>

#include "compare.hpp"
#include "simplex.hpp"

struct mapping {
	std::unordered_map<std::string, size_t> name_index_mapping;
	std::vector<std::string> index_name_mapping;

	size_t size() const { return index_name_mapping.size(); }

	auto at(const std::string& name) {
		auto it = name_index_mapping.find(name);
		if(it == name_index_mapping.end()) {
			it = name_index_mapping.insert({name, index_name_mapping.size()}).first;
			index_name_mapping.push_back(name);
		}
		return it->second;
	}

	const auto& at(size_t index) const {
		return index_name_mapping[index];
	}
};

struct linear_program {
	enum class constraint_type {
		invalid, obj, lt, gt, eq,
	};

	struct row {
		constraint_type type;
		double scale;
	};

	struct variable {
		size_t variable_id, row_index;
		double scale;
	};

	struct surplus {
		size_t row_index;
		double scale;
	};

	struct artificial {
		size_t row_index;
	};

	struct rhs {
		size_t rhs_id, row_index;
		double value;
	};

	std::istream& input_handle;
	std::ostream& output_handle;

	mapping row_mapping, variable_mapping, rhs_mapping;
	std::vector<row> rows;
	std::vector<variable> variables;
	size_t index_of_objective_row = -1;
	size_t longest_identifier_length = 0;
	std::vector<rhs> rhss;
	std::vector<surplus> surplusses;
	std::vector<artificial> artificials;
	size_t num_variables = 0, num_rhs_set = 0;

	size_t detect_cycling;
	simplex _simplex;

	void parse_row(const std::string& line) {
		std::stringstream stream(line);
		std::string type_name, row_name;
		if(stream >> type_name >> row_name) {
			constraint_type type = 
				type_name == "N" ? constraint_type::obj :
				type_name == "L" ? constraint_type::lt :
				type_name == "G" ? constraint_type::gt :
				type_name == "E" ? constraint_type::eq :
				constraint_type::invalid;

			assert(type != constraint_type::invalid);

			double scale = type == constraint_type::obj ? -1 : 1;

			size_t row_index = row_mapping.at(row_name);
			rows.push_back({.type = type, .scale = scale});
				
			if(type == constraint_type::obj) index_of_objective_row = row_index;
		}
	}

	void parse_column(const std::string& line) {
		std::stringstream stream(line);
		std::string variable_name;
		if(stream >> variable_name) {
			size_t variable_id = variable_mapping.at(variable_name);
			if(variable_name.length() > longest_identifier_length) longest_identifier_length = variable_name.length();

			std::string row_name;
			double scale;
			while(stream >> row_name >> scale) {
				size_t row_index = row_mapping.at(row_name);
				variables.push_back({.variable_id = variable_id, .row_index = row_index, .scale = scale});
			}
		}
	}

	void parse_rhs(const std::string& line) {
		std::stringstream stream(line);
		std::string rhs_name;
		if(stream >> rhs_name) {
			size_t rhs_id = rhs_mapping.at(rhs_name);

			std::string row_name;
			double value;
			while(stream >> row_name >> value) {
				size_t row_index = row_mapping.at(row_name);
				rhss.push_back({.rhs_id = rhs_id, .row_index = row_index, .value = value});
			}
		}
	}

	void parse_phase() {
		enum mode {
			INITIAL, ROWS, COLUMNS, RHS
		};
		mode m = INITIAL;
		std::string line;
		while(std::getline(input_handle, line)) {
			if(line == "ENDATA") break;
			else if(line == "NAME"); // name is irrelavent
			else if(line == "ROWS") m = ROWS;
			else if(line == "COLUMNS") m = COLUMNS; 
			else if(line == "RHS") m = RHS; 
			else {
				switch(m) {
				case ROWS: parse_row(line); break;
				case COLUMNS: parse_column(line); break;
				case RHS: parse_rhs(line); break;
				default:
					break;
				}
			}
		}
	}

	void fix_rhs_phase() {
		for(auto& rhs : rhss) {
			if(rhs.value >= 0) continue;

			rhs.value *= -1;

			auto& row = rows.at(rhs.row_index);

			if(row.type == constraint_type::lt) row.type = constraint_type::gt;
			else if(row.type == constraint_type::gt) row.type = constraint_type::lt;

			row.scale = -1;
		}

		for(auto& variable : variables) {
			variable.scale *= rows.at(variable.row_index).scale;
		}
	}

	void count_surplus_artificial_phase() {
		size_t index = 0;
		for(auto& row : rows) {
			if(row.type == constraint_type::obj) goto skip;

			if(row.type == constraint_type::lt) surplusses.push_back({.row_index = index, .scale = 1});
			else if(row.type == constraint_type::gt) {
				surplusses.push_back({.row_index = index, .scale = -1});
				artificials.push_back({.row_index = index,});
			}
			else if(row.type == constraint_type::eq) {
				artificials.push_back({.row_index = index,});
			}
		skip:
			index++;
		}
	}

	void construct_tableau_phase() {
		size_t num_variables = variable_mapping.size();
		size_t num_surplusses = surplusses.size();
		size_t num_artificials = artificials.size();
		size_t num_rows = rows.size();
		size_t w = num_variables + num_surplusses + num_artificials + 1; // extra one for RHS
		size_t h = num_rows + 1; // extra one for minimization objective for artificial variables

		size_t index_of_artificial_objective_row = h - 1;

		_simplex = simplex(w, h, index_of_artificial_objective_row, index_of_objective_row, detect_cycling);

		for(auto& variable : variables) {
			_simplex._tableau.at(variable.variable_id, variable.row_index) = variable.scale;
		}

		for(auto& rhs : rhss) {
			_simplex._tableau.at(_simplex._tableau._w - 1, rhs.row_index) = rhs.value;
		}

		size_t i = 0;

		for(auto& surplus : surplusses) {
			size_t id = num_variables + i;
			_simplex._tableau.at(id, surplus.row_index) = surplus.scale;
			if(surplus.scale == 1) _simplex._basis[surplus.row_index] = id;
			i++;
		}

		i = 0;

		for(auto& artificial : artificials) {
			size_t id = num_variables + num_surplusses + i;
			_simplex._tableau.at(id, artificial.row_index) = 1;
			_simplex._tableau.at(id, index_of_artificial_objective_row) = -1;
			_simplex.set_basis(id, artificial.row_index);
			i++;
		}

		i = 0;

		for(auto& artificial : artificials) {
			_simplex._tableau.add_row(index_of_artificial_objective_row, artificial.row_index, 1);
		}
	}

	linear_program(std::istream& input_handle, std::ostream& output_handle, bool detect_cycling): output_handle(output_handle), input_handle(input_handle), detect_cycling(detect_cycling) {
		parse_phase();
		fix_rhs_phase();
		count_surplus_artificial_phase();
		construct_tableau_phase();
	}

	bool validate(const std::vector<double>& values) {
		std::vector<double> correct_rhs, calculated_rhs;
		correct_rhs.resize(rows.size(), 0);
		calculated_rhs.resize(rows.size(), 0);

		for(auto& rhs : rhss) {
			if(rhs.rhs_id != 0) continue;
			correct_rhs[rhs.row_index] = rhs.value;
		}

		for(auto& variable : variables) {
			calculated_rhs[variable.row_index] += variable.scale * values[variable.variable_id];
		}

		bool valid = true;

		for(size_t i = 0; i < calculated_rhs.size(); i++) {
			if(rows[i].type == constraint_type::obj) continue;
			
			double l = calculated_rhs[i], r = correct_rhs[i];

			if(rows[i].type == constraint_type::eq) {
				if(!eq(l, r)) {
					valid = false;
					std::println("VIOLATION ROW [{}] {} =/= {}.", row_mapping.at(i), l, r);
				}
			}
			else if(rows[i].type == constraint_type::lt) {
				if(!le(l, r)) {
					valid = false;
					std::println("VIOLATION ROW [{}] {} </= {}.", row_mapping.at(i), l, r);
				}
			}
			else if(rows[i].type == constraint_type::gt) {
				if(!ge(l, r)) {
					valid = false;
					std::println("VIOLATION ROW [{}] {} >/= {}.", row_mapping.at(i), l, r);
				}
			}
		}

		return valid;
	}

	bool solve() {
		auto prev = std::chrono::high_resolution_clock::now();

		auto ret = _simplex.solve();

		if(ret == simplex::return_code::unbounded) {
			std::println(output_handle, "STATUS unbounded Phase-I");
			return false;
		}
		else if(ret == simplex::return_code::cycling) {
			std::println(output_handle, "STATUS cyclic Phase-I");
			return false;
		}

		size_t num_variables = variable_mapping.size();
		size_t num_surplusses = surplusses.size();
		size_t num_rows = rows.size();
		size_t w = num_variables + num_surplusses + 1; // extra one for RHS
		size_t h = num_rows;
		size_t i = 0;

		bool artificial_is_zero = true;
		for(size_t y = 0 ; y < _simplex._tableau._h - 1; y++) {
			if(y == index_of_objective_row) continue;
			if(_simplex._basis[y] == -1) continue;
			if(_simplex._basis[y] >= num_variables + num_surplusses && !eq(_simplex._tableau.at(_simplex._tableau._w - 1, y), 0)) {
				std::println("VIOLATION artificial [{}] == {}", _simplex._basis[y] - num_variables - num_surplusses, _simplex._tableau.at(_simplex._tableau._w - 1, y));
				artificial_is_zero = false;
			}
		}
		if(!artificial_is_zero) {
			return false;
		}


		simplex next(w, h, index_of_objective_row, -1, detect_cycling);

		tableau::copy(next._tableau, _simplex._tableau, 0, 0, 0, 0, w, h);
		tableau::copy(next._tableau, _simplex._tableau, w - 1, 0, _simplex._tableau._w - 1, 0, 1, h);
		memcpy(next._basis, _simplex._basis, h * sizeof(size_t));

		_simplex = std::move(next);

		ret = _simplex.solve();

		if(ret == simplex::return_code::unbounded) {
			std::println(output_handle, "STATUS unbounded Phase-II");
			return false;
		}
		else if(ret == simplex::return_code::cycling) {
			std::println(output_handle, "STATUS cyclic Phase-II");
			return false;
		}

		auto result = _simplex.read_variables();

		if(!validate(result.variables)) return false;

		auto microseconds_elapsed = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::high_resolution_clock::now() - prev).count();

		std::println(output_handle, "{:<9} optimal", "STATUS");
		std::println(output_handle, "{:<9} {:<} seconds", "DURATION", microseconds_elapsed * 1e-6);
		std::println(output_handle, "{:<9} {:<}", "OBJECTIVE", result.min);
		std::println(output_handle, "");

		size_t percision = (size_t)(std::log10(1 / get_tolerance()));
		for(size_t i = 0; i < num_variables; i++) {
			double value = eq(result.variables[i], 0) ? 0 : result.variables[i];
			
			size_t digits = value == 0 ? 1 : (size_t)std::log10(std::abs(value)) + 1;

			std::println(output_handle, "{:>{}} {:< .{}g}", variable_mapping.at(i), longest_identifier_length, value, digits + percision);
		}

		return true;
	}
};

int main(int argv, char** args) {
	std::istringstream tolerance_stream(args[1]);
	std::istringstream option_stream(args[2]);

	double tolerance;
	tolerance_stream >> tolerance;

	std::string option;
	option_stream >> option;

	bool detect_cycling = option == "detect-cycling" ? true : false;

	set_tolerance(tolerance);

	std::ifstream input_file(args[3]);
	std::ofstream output_file(args[4]);

	linear_program lp(input_file, output_file, detect_cycling);

	lp.solve();

	return 0;
}
