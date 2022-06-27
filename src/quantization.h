#pragma once

#include "mesh.h"
#include "cut_graph.h"

std::vector<vec2i> quantize(Mesh &m, const CutGraph &cg, const std::vector<vec2> &uv, bool coarsest=false);