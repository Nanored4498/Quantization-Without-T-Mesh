// Copyright (C) 2022, Coudert--Osmont Yoann
// SPDX-License-Identifier: AGPL-3.0-or-later
// See <https://www.gnu.org/licenses/>

#pragma once

#include "mesh.h"
#include "cut_graph.h"

struct SparseMatrix {
	struct Row : std::vector<std::pair<int, int>> {
		inline Row(std::size_t size=0): std::vector<std::pair<int, int>>(size) {}

		Row& operator+=(const Row &r);
		Row& operator-=(const Row &r);
		Row operator-() const;
		
		inline friend std::ostream& operator<<(std::ostream &stream, const Row &r) {
			if(!r.empty()) for(const auto &[i, v] : r) {
				if(i != r.begin()->first) stream << " + ";
				stream << v << " X" << i;
			}
			return stream;
		}

	private:
		static inline value_type neg(const value_type &a) { return {a.first, -a.second}; };
	};

	inline void setIdentity(int n) {
		_rows.resize(n);
		for(int i : Range(n)) {
			_rows[i].clear();
			_rows[i].emplace_back(i, 1);
		}
	}

	inline bool empty() const { return _rows.empty(); }
	inline std::size_t size() const { return _rows.size(); }
	inline void resize(int n) { _rows.resize(n); }

	inline const std::vector<Row>& rows() const { return _rows; }
	inline const Row& getRow(int i) const { return _rows[i]; }
	inline Row& getRow(int i) { return _rows[i]; }

private:
	std::vector<Row> _rows;
};


void makeDelaunay(Mesh &m, CutGraph &cg, std::vector<vec2> &uv, std::vector<bool> &feature, SparseMatrix &D);

bool collapse(Mesh &m, CutGraph &cg, std::vector<vec2> &uv, std::vector<bool> &feature, SparseMatrix &D);