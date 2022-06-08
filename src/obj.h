#pragma once

#include "vec.h"

#include <vector>
#include <string>

struct Range {
	int a, b;
	Range(int a, int b): a(a), b(b) {}
	Range(int b): a(0), b(b) {}
	struct iterator {
		int i;
		void operator++() { ++i; }
		bool operator!=(const iterator& rhs) const { return i != rhs.i; }
		const int &operator*() const { return i; }
	};
	iterator begin() const { return {a}; }
	iterator end  () const { return {b}; }
};

struct Mesh {
	std::vector<vec3> points;
	std::vector<int> h2v;

	inline int ncorners() const { return h2v.size(); }
	inline int nfacets() const { return h2v.size()/3; }
	inline Range facets() const { return Range(0, nfacets()); }

	// Half-edge navigation
	inline int next(int h) const { return h - (h%3) + ((h+1)%3); }
	inline int prev(int h) const { return h - (h%3) + ((h+2)%3); }
	// inline int opp(int h) const { return ; }

	// Half-edge geometry
	inline vec3 geom(int h) const { return points[h2v[next(h)]] - points[h2v[h]]; } 

	inline int h(int f, int i) const { return 3*f+i; } 
	inline int v(int f, int i) const { return h2v[h(f, i)]; } 

};

std::pair<Mesh, std::vector<vec2>> readObj(const std::string filename);

void writeObj(const std::string filename, const Mesh &m, const std::vector<vec2>& uv);