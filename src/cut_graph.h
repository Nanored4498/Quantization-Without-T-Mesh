// Copyright (C) 2022, Coudert--Osmont Yoann
// SPDX-License-Identifier: AGPL-3.0-or-later
// See <https://www.gnu.org/licenses/>

#pragma once

#include "mesh.h"

struct CutGraph {
	std::vector<bool> isCut;
	std::vector<int> jump;
	std::vector<int> valence;
	CutGraph(const Mesh &m): isCut(m.ncorners(), true), jump(m.ncorners()), valence(m.nverts()), m(m) {}
	inline bool isSingularity(int v) { return valence[v] != (m.is_boundary_vert(v) ? 2 : 4); }
	bool has2BeInt(const std::vector<vec2> &uv, const std::vector<bool> &feature, int v) {
		if(isSingularity(v)) return true;
		vec2b c(false, false);
		int dim =  0;
		for(const int h : m.one_ring(v)) {
			for(const int h : {h, m.prev(h)}) if(feature[h]) {
				const vec2 a = uv[m.next(h)] - uv[h];
				c[dim ^ int(std::abs(a.y) < std::abs(a.x))] = true;
			}
			dim ^= jump[m.prev(h)]&1;
		}
		return c.x && c.y;
	}
private:
	const Mesh &m;
};

CutGraph compute_cut_graph(const Mesh &m, std::vector<vec2> &uv);