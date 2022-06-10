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
		iterator& operator++() { ++i; return *this; }
		bool operator!=(const iterator& rhs) const { return i != rhs.i; }
		const int &operator*() const { return i; }
	};
	iterator begin() const { return {a}; }
	iterator end  () const { return {b}; }
};

struct Mesh {
	std::vector<vec3> points;
	std::vector<int> h2v;

	inline int nverts() const { return points.size(); }
	inline int ncorners() const { return h2v.size(); }
	inline int nfacets() const { return h2v.size()/3; }
	inline Range verts() const { return Range(nverts()); }
	inline Range corners() const { return Range(ncorners()); }
	inline Range facets() const { return Range(nfacets()); }

	// Half-edge navigation
	inline int v2h(int v) const { return _v2h[v]; }
	inline int next(int h) const { return h - (h%3) + ((h+1)%3); }
	inline int prev(int h) const { return h - (h%3) + ((h+2)%3); }
	inline int opp(int h) const { return _opp[h]; }
	inline int next_around_vertex(int h) const { return opp(prev(h)); }
	inline int prev_around_vertex(int h) const { return opp(h) == -1 ? -1 : next(opp(h)); }

	// Half-edge geometry
	inline vec3 geom(int h) const { return points[h2v[next(h)]] - points[h2v[h]]; } 

	// One ring iterator
	struct OneRing {
		const Mesh *m;
		const int h0;
		OneRing(const Mesh *m, int v): m(m), h0(m->_v2h[v]) {}
		struct iterator {
			const Mesh *m;
			int h;
			iterator& operator++() { h = m->next_around_vertex(h); if(h == m->v2h(m->h2v[h])) h = -1; return *this; }
			bool operator!=(const iterator& rhs) const { return h != rhs.h; }
			const int &operator*() const { return h; }
		};
		iterator begin() const { return {m, h0}; }
		iterator end  () const { return {nullptr, -1}; }
	};
	OneRing one_ring(int v) const { return OneRing(this, v); }
	bool is_boundary_vert(int v) const { return opp(v2h(v)) == -1; }

	// Convertion
	inline int f(int h) const { return h/3; }
	inline int h(int f, int i) const { return 3*f+i; }
	inline int v(int f, int i) const { return h2v[h(f, i)]; }

	void compute_opp();

private:
	std::vector<int> _opp, _v2h;
};

std::pair<Mesh, std::vector<vec2>> readObj(const std::string filename);

void writeObj(const std::string filename, const Mesh &m, const std::vector<vec2>& uv);