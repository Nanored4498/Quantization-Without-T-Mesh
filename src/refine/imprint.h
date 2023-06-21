// Copyright (C) 2022, Coudert--Osmont Yoann
// SPDX-License-Identifier: AGPL-3.0-or-later
// See <https://www.gnu.org/licenses/>

#include "mesh.h"

std::pair<TriMesh, std::vector<vec2>> transfert_coarse_to_fine(
	const TriMesh &fine,
	const std::vector<vec2> &f_uv,
	const TriMesh &coarse, 
	const std::vector<vec2> &c_uv,
	const std::vector<vec2> &c_uv2,
	const std::vector<int> &c2f
);
