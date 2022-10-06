// Copyright (C) 2022, Coudert--Osmont Yoann
// SPDX-License-Identifier: AGPL-3.0-or-later
// See <https://www.gnu.org/licenses/>

#pragma once

#include <vector>
#include <iostream>

class CGLS {

std::vector<std::pair<int, double>> row;
double rhs;
int nnz = 0;

std::vector<std::vector<std::pair<int, double>>> A;
std::vector<double> P, b;

bool verbose;
double eps;
std::ostream* out_stream = &std::cout;

public:
	CGLS(int n, double eps=1e-8, bool verbose=false): A(n), P(n, 0.), b(n, 0.), verbose(verbose), eps(eps) {}

	inline void addCoeff(int i, double val) { row.emplace_back(i, val); }
	inline void setRHS(double val) { rhs = val; }
	void addRow();

	void solve(std::vector<double> &x);

	void setOutputStream(std::ostream &out) { out_stream = &out; }
};