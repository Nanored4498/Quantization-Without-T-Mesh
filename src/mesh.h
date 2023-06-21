// Copyright (C) 2022, Coudert--Osmont Yoann
// SPDX-License-Identifier: AGPL-3.0-or-later
// See <https://www.gnu.org/licenses/>

#pragma once

#include "vec.h"

#include <algorithm>
#include <array>
#include <fstream>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>

template<int CellSize> struct Mesh;

struct Range {
	const int a, b;
	inline constexpr Range(int a, int b): a(a), b(b) {}
	inline constexpr Range(int b): a(0), b(b) {}
	struct iterator {
		using value_type = int;
		using difference_type = int;
		value_type i;
		inline constexpr iterator(int i=0): i(i) {}
		inline iterator& operator++() { ++i; return *this; }
		inline iterator operator++(int) { iterator it = *this; ++(*this); return it; }
		inline constexpr bool operator==(const iterator& rhs) const { return i == rhs.i; }
		inline constexpr const value_type &operator*() const { return i; }
	};
	inline constexpr iterator begin() const { return {a}; }
	inline constexpr iterator end  () const { return {b}; }
};

template<> inline constexpr bool std::ranges::enable_borrowed_range<Range> = true;

template<int CellSize>
struct __MeshOneRing {
	const Mesh<CellSize> *m;
	const int h0;
	__MeshOneRing(const Mesh<CellSize> *m, int v): m(m), h0(m->v2h(v)) {}
	struct sentinel {};
	struct iterator {
		using value_type = int;
		using difference_type = int;
		const Mesh<CellSize> *m;
		value_type h;
		inline iterator(const Mesh<CellSize> *m, int h): m(m), h(h) {}
		inline iterator& operator++() { h = m->next_around_vertex(h); if(h != -1 && h == m->v2h(m->h2v[h])) h = -1; return *this; }
		inline iterator operator++(int) { iterator it = *this; ++(*this); return it; }
		inline bool operator==(sentinel) const { return h == -1; }
		inline const value_type &operator*() const { return h; }
	};
	inline iterator begin() const { return {m, h0}; }
	inline constexpr static sentinel end() { return {}; }
};

template<int CellSize> inline constexpr bool std::ranges::enable_borrowed_range<__MeshOneRing<CellSize>> = true;

template<int CellSize>
struct Mesh {
	std::vector<vec3> points;
	std::vector<int> h2v;

	inline int nverts() const { return points.size(); }
	inline int ncorners() const { return h2v.size(); }
	inline int nfacets() const { return h2v.size()/CellSize; }
	inline Range verts() const { return Range(nverts()); }
	inline Range corners() const { return Range(ncorners()); }
	inline Range facets() const { return Range(nfacets()); }

	// Half-edge navigation
	inline int v2h(int v) const { return _v2h[v]; }
	inline int next(int h) const { return h%CellSize==CellSize-1 ? h-CellSize+1 : h+1; }
	inline int prev(int h) const { return h%CellSize==0 ? h+CellSize-1 : h-1; }
	inline int opp(int h) const { return _opp[h]; }
	inline int next_around_vertex(int h) const { return opp(prev(h)); }
	inline int prev_around_vertex(int h) const { return opp(h) == -1 ? -1 : next(opp(h)); }

	// Half-edge geometry
	inline int from(int h) const { return h2v[h]; }
	inline int to(int h) const { return h2v[next(h)]; }
	inline vec3 geom(int h) const { return points[to(h)] - points[from(h)]; } 

	// One ring iterator
	using OneRing = __MeshOneRing<CellSize>;
	inline OneRing one_ring(int v) const { return OneRing(this, v); }
	inline bool is_boundary_vert(int v) const { return opp(v2h(v)) == -1; }

	// Conversion
	inline int f(int h) const { return h/CellSize; }
	inline int h(int f, int i) const { return CellSize*f+i; }
	inline int v(int f, int i) const { return h2v[h(f, i)]; }
	inline Range hs(int f) const { return Range(h(f, 0), h(f, CellSize)); }

	void compute_opp();

	// DANGER!!! BE CAREFULL!!!
	inline std::vector<int>& getOpp() { return _opp; }
	inline std::vector<int>& getV2H() { return _v2h; }

private:
	std::vector<int> _opp, _v2h;
};

using TriMesh = Mesh<3>;
using QuadMesh = Mesh<4>;

template<int CellSize>
std::tuple<Mesh<CellSize>, std::vector<vec2>, std::vector<bool>> readObj(const std::string &filename);

void writeObj(const std::string filename, const TriMesh &m, const std::vector<vec2> &uv, const std::vector<bool> &feature={});
void writeObj(const std::string filename, const QuadMesh &m);

inline double uvArea(const TriMesh &m, const std::vector<vec2> &uv, int f) {
	const vec2 u = uv[m.h(f, 1)] - uv[m.h(f, 0)];
	const vec2 v = uv[m.h(f, 2)] - uv[m.h(f, 0)];
	return 0.5 * (u.x*v.y - u.y*v.x);
}


//===========================================
//== IMPLEMENTATION OF TEMPLATED FUNCTIONS ==
//===========================================

template<int CellSize>
void Mesh<CellSize>::compute_opp() {
	_opp.assign(ncorners(), -1);
	_v2h.resize(nverts());
	std::vector<std::array<int, 3>> edges;
	edges.reserve(ncorners());
	for(const int h : corners()) {
		int a = from(h), b = to(h);
		_v2h[a] = h;
		if(a > b) std::swap(a, b);
		edges.push_back({a, b, h});
	}
	std::sort(edges.begin(), edges.end());
	for(int i = 0; i+1 < (int) edges.size(); ++i) {
		if(edges[i][0] != edges[i+1][0] || edges[i][1] != edges[i+1][1]) continue;
		_opp[edges[i][2]] = edges[i+1][2];
		_opp[edges[i+1][2]] = edges[i][2];
		++ i;
	}
	for(const int v : verts()) {
		const int h0 = _v2h[v];
		while(true) {
			const int h = prev_around_vertex(_v2h[v]);
			if(h == -1 || h == h0) break;
			_v2h[v] = h;
		}
	}
}

template<> struct std::hash<std::pair<int, int>> {
	std::size_t operator()(const std::pair<int, int> &p) const {
		return (std::size_t(p.first) << (8*(sizeof(std::size_t) - sizeof(int)))) ^ p.second;
	}
};

template<int CellSize>
std::tuple<Mesh<CellSize>, std::vector<vec2>, std::vector<bool>> readObj(const std::string &filename) {
	std::vector<vec2> VT, uv;
	std::unordered_set<std::pair<int,int>> edges;
	Mesh<CellSize> m;
	std::ifstream in(filename);
	if(in.fail()) {
		std::cerr << "Failed to open " << filename << std::endl;
		exit(1);
	}
	std::string line;
	while(!in.eof()) {
		std::getline(in, line);
		std::istringstream iss(line);
		std::string type_token;
		iss >> type_token;
		if(type_token == "v") {
			m.points.emplace_back();
			for(int i=0; i < 3; ++i) iss >> m.points.back()[i];
		} else if(type_token == "vt") {
			VT.emplace_back();
			for(int i=0; i < 2; ++i) iss >> VT.back()[i];
		} else if(type_token == "f") {
			while(true) { // in wavefront obj all indices start at 1, not zero
				while(!iss.eof() && !std::isdigit(iss.peek())) iss.get(); // skip (esp. trailing) white space
				if(iss.eof()) break;
				int tmp;
				iss >> tmp;
				m.h2v.push_back(tmp - 1);
				uv.emplace_back();
				if(iss.peek() == '/') {
					iss.get();
					if(iss.peek() == '/') {
						iss.get();
						iss >> tmp;
					} else {
						iss >> tmp;
						uv.back() = VT[tmp-1];
						if(iss.peek() == '/') {
							iss.get();
							iss >> tmp;
						}
					}
				}
			}
		} else if(type_token == "l") {
			int i, j;
			iss >> i;
			for(; iss >> j; i = j) edges.emplace(std::min(i, j)-1, std::max(i, j)-1);
		}
	}
	in.close();
	std::vector<bool> feature(m.ncorners(), false);
	for(const int h : m.corners()) feature[h] = edges.count(std::make_pair(std::min(m.from(h), m.to(h)), std::max(m.from(h), m.to(h))));
	m.compute_opp();
	for(const int h : m.corners()) if(m.opp(h) == -1) feature[h] = true;
	return std::make_tuple(std::move(m), std::move(uv), std::move(feature));
}