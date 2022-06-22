#pragma once

#include "mesh.h"
#include "cut_graph.h"

void makeDelaunay(Mesh &m, CutGraph &cg, std::vector<vec2> &uv);

bool collapse(Mesh &m, CutGraph &cg, std::vector<vec2> &uv);