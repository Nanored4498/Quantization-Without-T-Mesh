// Copyright (C) 2022, Coudert--Osmont Yoann
// SPDX-License-Identifier: AGPL-3.0-or-later
// See <https://www.gnu.org/licenses/>

#include "decimation.h"
#include "quantization.h"
#include "refine/imprint.h"
#include "refine/reembed.h"
#include <chrono>
#include <fstream>
#include <numeric>

using namespace std;

void help(const char* prog) {
	cerr << "Usage: " << prog << " [OPTION] seamless_map.obj" << endl;
	cerr << "OPTION:" << endl;
	cerr << "\t-c: for coarse quantization" << endl;
	cerr << "\t-d `matrix file path`: output the matrix in the file given in parameter if `scale` is a numeric value. Otherwhise if `scale` is \"a\", an automatic scale value is computed." << endl;
	cerr << "\t-h: show this help." << endl;
	cerr << "\t-i: imprint the quantized map in the original mesh." << endl;
	cerr << "\t-r: re-embed the quantized map in the original mesh." << endl;
	cerr << "\t-o: `ouput path`: change the file in which the output will be written. Default is \"out.obj\"." << endl;
	cerr << "\t-s: `scale`: scale the input seamless map by `scale` if `scale` is a numeric value. Otherwhise if `scale` is \"a\", an automatic scale value is computed." << endl;
}

enum OUTPUT {
	DECIMATED,
	IMPRINT,
	REEMBED
};

#include "tmesh.h"
#include "quad_extract.h"
#include <iomanip>

int main(int argc, const char* argv[]) {
	// Read arguments
	if(argc < 2) {
		cerr << "This executable requires at least one argument: the input seamless map file in obj format." << endl;
		help(argv[0]);
		return 1;
	}
	double scale = 1.;
	OUTPUT output = DECIMATED;
	bool coarse_energy = false;
	string out_name = "out.obj";
	string matrix_name = "";
	for(int i = 1; i+1 < argc; ++i) {
		if(string(argv[i]) == "-s") {
			if(string(argv[i+1]) == "a") scale = -1, ++i;
			else scale = atof(argv[++i]);
		} else if(string(argv[i]) == "-h") {
			help(argv[0]);
			return 0;
		} else if(string(argv[i]) == "-i") output = IMPRINT;
		else if(string(argv[i]) == "-r") output = REEMBED;
		else if(string(argv[i]) == "-o") out_name = argv[++i];
		else if(string(argv[i]) == "-c") coarse_energy = true;
		else if(string(argv[i]) == "-d") matrix_name = argv[++i];
	}

	// Read input
	auto [m, seamless, feature] = readObj<3>(argv[argc-1]);

	cout << "INPUT: \t" << m.nverts() << " verts \t" << m.nfacets() << " facets" << endl;
	if(scale == -1) {
		double surface_area = 0.;
		for(const int f : m.facets()) surface_area += uvArea(m, seamless, f);
		scale = .3 * sqrt(m.nfacets() / surface_area);
		cout << "AUTOMATIC RESCALE: " << scale << endl;
	}
	for(vec2 &v : seamless) v *= scale;
	cerr << "NUM VERTICES: " << m.nverts() << endl;
	cerr << "NUM TRIANGLES: " << m.nfacets() << endl;

	// Check validity of input
	for(const int f : m.facets())
		if((seamless[m.h(f, 1)].x - seamless[m.h(f, 0)].x)*(seamless[m.h(f, 2)].y - seamless[m.h(f, 0)].y)
				- (seamless[m.h(f, 1)].y - seamless[m.h(f, 0)].y)*(seamless[m.h(f, 2)].x - seamless[m.h(f, 0)].x) <= 0.) {
			cerr << "[ERROR] The input is not valid! Facet " << f << " has negative det." << endl;
			return 1;
		}

	// tmesh(m, seamless);
	// // for(int i = 12; i < 67; ++i) tmesh(m, seamless, i);
	// exit(0);

	// Get cut graph
	CutGraph cg = compute_cut_graph(m, seamless);

	// Save initial mesh
	const Mesh fine = m;
	const vector<vec2> f_uv = seamless;
	const vector<bool> f_feature = feature;
	const CutGraph f_cg = cg;

	int num_singularities = 0; for(const int v : m.verts()) num_singularities += cg.isSingularity(v);
	cerr << "NUM SINGULARITIES: " << num_singularities << endl;

	// Decimation
	SparseMatrix D;
	vector<int> c2f(m.nverts()); iota(c2f.begin(), c2f.end(), 0);
	if(!matrix_name.empty() || output == REEMBED) D.setIdentity(2*m.ncorners());
	const auto decimation_start = chrono::high_resolution_clock::now();
	do { makeDelaunay(m, cg, seamless, feature, D); } while(collapse(m, cg, seamless, feature, D, c2f));
	const auto decimation_end = chrono::high_resolution_clock::now();
	cout << "DECIMATION: \t" << m.nverts() << " verts \t" << m.nfacets() << " facets" << endl;
	if(!matrix_name.empty()) {
		ofstream dfile(matrix_name);
		dfile << D.size() << '\n';
		for(const SparseMatrix::Row &r : D.rows()) dfile << r << '\n';
		dfile.close();
	}

	int r1 = 0, r2 = 0;
	for(const int v : m.verts()) if(!cg.has2BeInt(seamless, feature, v)) {
		bool f = false;
		for(const int h : m.one_ring(v)) f |= feature[h];
		if(f) ++ r1; else ++ r2;
	}
	cerr << "DECIMATION TIME: " << (decimation_end - decimation_start).count() << endl;
	cerr << "NUM DEC VERTICES: " << m.nverts() << endl;
	cerr << "NUM DEC TRIANGLES: " << m.nfacets() << endl;
	cerr << "R1: " << r1 << endl;
	cerr << "R2: " << r2 << endl;
	writeObj("out_decim.obj", m, seamless, feature);
	// return 0;

	// Quantization
	cout << "QUANTIZATION" << endl;
	const auto quantization_start = chrono::high_resolution_clock::now();
	const vector<vec2i> quv0 = quantize(m, cg, seamless, feature, coarse_energy);
	const auto quantization_end = chrono::high_resolution_clock::now();
	cerr << "QUANTIZATION TIME: " << (quantization_end - quantization_start).count() << endl;
	const vector<vec2> quv(quv0.begin(), quv0.end());

	// Output
	switch(output) {
	case DECIMATED:
		writeObj(out_name, m, quv, feature);
		break;
	case IMPRINT: {
		cout << "IMPRINTING..." << endl;
		const auto [fineQ, uvQ] = transfert_coarse_to_fine(fine, f_uv, m, seamless, quv, c2f);
		writeObj(out_name, fineQ, uvQ);
		// cout << "QUAD EXTRACTION..." << endl;
		// QuadMesh qm = extract_quads(fineQ, uvQ);
		// smooth_quads(qm, fine);
		// writeObj("quads.obj", qm);
		break;
	} case REEMBED: {
		cout << "RE-EMBEDING..." << endl;
		const vector<vec2> U = reembed(fine, f_uv, f_cg, f_feature, m, quv, cg, feature, D);
		writeObj(out_name, fine, U, f_feature);
		// cout << "QUAD EXTRACTION..." << endl;
		// QuadMesh qm = extract_quads(fine, U);
		// smooth_quads(qm, fine);
		// writeObj("quads.obj", qm);
		break;
	}
	}

	return 0;
}
