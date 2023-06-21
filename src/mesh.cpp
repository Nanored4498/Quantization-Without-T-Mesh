// Copyright (C) 2022, Coudert--Osmont Yoann
// SPDX-License-Identifier: AGPL-3.0-or-later
// See <https://www.gnu.org/licenses/>

#include "mesh.h"

#include <iomanip>
#include <limits>

using namespace std;

void writeObj(const std::string filename, const TriMesh &m, const vector<vec2> &uv, const vector<bool> &feature) {
	ofstream out(filename);
	if(out.fail()) throw runtime_error("Failed to open " + filename);
	out << setprecision(numeric_limits<double>::max_digits10);
	out << "mtllib texture.mtl\n";
	for(const auto& p : m.points) out << "v " << p[0] << ' ' << p[1] << ' ' << p[2] << '\n';
	for(const auto& p : uv) out << "vt " << p[0] << ' ' << p[1] << '\n';
	for(const int f : m.facets()) {
		out << "f ";
		for(int i : Range(3)) out << m.v(f, i) + 1 << "/" << m.h(f, i) + 1 << " ";
		out << '\n';
	}
	if(!feature.empty()) for(const int h : m.corners()) if(feature[h] && m.opp(h) < h) out << "l " << m.from(h)+1 << ' ' << m.to(h)+1 << '\n';
	out.close();
}

void writeObj(const std::string filename, const QuadMesh &m) {
	ofstream out(filename);
	if(out.fail()) throw runtime_error("Failed to open " + filename);
	out << setprecision(numeric_limits<double>::max_digits10);
	for(const auto& p : m.points) out << "v " << p[0] << ' ' << p[1] << ' ' << p[2] << '\n';
	for(const int f : m.facets()) {
		out << "f ";
		for(int i : Range(4)) out << m.v(f, i) + 1 << ' ';
		out << '\n';
	}
	out.close();
}
