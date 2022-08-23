#pragma once

#include <unordered_map>

#include "mesh.h"
#include "cut_graph.h"

struct SparseMatrix {
	struct Row : std::unordered_map<int, int> {
		inline Row& operator+=(const Row &r) { for(const auto [i, v] : r) if(((*this)[i] += v) == 0) erase(i); return *this; }
		inline Row& operator-=(const Row &r) { for(const auto [i, v] : r) if(((*this)[i] -= v) == 0) erase(i); return *this; }
		inline Row operator-() const { Row r = *this; for(auto &[i, v] : r) v = -v; return r; }
		inline friend std::ostream& operator<<(std::ostream &stream, const Row &r) {
			for(const auto [i, v] : r) {
				if(i != r.begin()->first) stream << " + ";
				stream << v << " X" << i;
			}
			return stream;
		}
	};

	inline void setIdentity(int n) {
		rows.resize(n);
		for(int i : Range(n)) {
			rows[i].clear();
			rows[i][i] = 1;
		}
	}

	inline void resize(int n) { rows.resize(n); }

	inline const Row& getRow(int i) const { return rows[i]; }
	inline Row& getRow(int i) { return rows[i]; }

private:
	std::vector<Row> rows;
};


void makeDelaunay(Mesh &m, CutGraph &cg, std::vector<vec2> &uv, std::vector<bool> &feature, SparseMatrix &D);

bool collapse(Mesh &m, CutGraph &cg, std::vector<vec2> &uv, std::vector<bool> &feature, SparseMatrix &D);