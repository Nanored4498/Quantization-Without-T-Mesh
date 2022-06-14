#pragma once

#include "mesh.h"

struct CutGraph {
	std::vector<bool> isCut;
	std::vector<int> jump;
	std::vector<int> valence;
	CutGraph(const Mesh &m): isCut(m.ncorners(), true), jump(m.ncorners()), valence(m.nverts()) {}
};

CutGraph compute_cut_graph(const Mesh &m, std::vector<vec2> &uv);