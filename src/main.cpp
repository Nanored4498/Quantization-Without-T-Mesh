#include "decimation.h"
#include "quantization.h"
#include "inprint.h"
#include <fstream>
#include <chrono>

using namespace std;

void help(const char* prog) {
	cerr << "Usage: " << prog << " [OPTION] seamless_map.obj" << endl;
	cerr << "OPTION:" << endl;
	cerr << "\t-c: for coarse quantization" << endl;
	cerr << "\t-d `matrix file path`: output the matrix in the file given in parameter if `scale` is a numeric value. Otherwhise if `scale` is \"a\", an automatic scale value is computed." << endl;
	cerr << "\t-h: show this help." << endl;
	cerr << "\t-i: inprint the quantized map in the original mesh." << endl;
	cerr << "\t-o: `ouput path`: change the file in which the output will be written. Default is \"out.obj\"." << endl;
	cerr << "\t-s: `scale`: scale the input seamless map by `scale` if `scale` is a numeric value. Otherwhise if `scale` is \"a\", an automatic scale value is computed." << endl;
}

inline int UF_find(vector<int> &uf, int i) {
	return uf[i] < 0 ? i : uf[i] = UF_find(uf, uf[i]);
}

inline void UF_merge(vector<int> &uf, int i, int j) {
	i = UF_find(uf, i); j = UF_find(uf, j);
	if(i == j) return;
	if(uf[i] > uf[j]) swap(i, j);
	uf[i] += uf[j];
	uf[j] = i;
}

int main(int argc, const char* argv[]) {
	// Read arguments
	if(argc < 2) {
		cerr << "This executable requires at least one argument: the input seamless map file in obj format." << endl;
		help(argv[0]);
		return 1;
	}
	double scale = 1.;
	bool inprint = false;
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
		} else if(string(argv[i]) == "-i") inprint = true;
		else if(string(argv[i]) == "-o") out_name = argv[++i];
		else if(string(argv[i]) == "-c") coarse_energy = true;
		else if(string(argv[i]) == "-d") matrix_name = argv[++i];
	}

	// Read input
	auto [m, seamless, feature] = readObj(argv[argc-1]);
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

	// Get cut graph
	CutGraph cg = compute_cut_graph(m, seamless);
	const Mesh fine = m;
	const vector<vec2> f_uv = seamless;
	int num_singularities = 0; for(const int v : m.verts()) num_singularities += cg.isSingularity(v);
	// int num_feat = 0;
	// vector<int> uf(m.ncorners(), -1);
	// for(const int h : m.corners()) {
	// 	const int oh = m.opp(h);
	// 	if(oh != -1) UF_merge(uf, h, oh);
	// }
	// for(const int v : m.verts()) if(!cg.has2BeInt(seamless, feature, v)) {

	// }
	cerr << "NUM SINGULARITIES: " << num_singularities << endl;

	// Decimation
	SparseMatrix D;
	if(!matrix_name.empty()) D.setIdentity(2*m.ncorners());
	const auto decimation_start = chrono::high_resolution_clock::now();
	do { makeDelaunay(m, cg, seamless, feature, D); } while(collapse(m, cg, seamless, feature, D));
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

	// Quantization
	cout << "QUANTIZATION" << endl;
	const auto quantization_start = chrono::high_resolution_clock::now();
	const vector<vec2i> quv0 = quantize(m, cg, seamless, feature, coarse_energy);
	const auto quantization_end = chrono::high_resolution_clock::now();
	cerr << "QUANTIZATION TIME: " << (quantization_end - quantization_start).count() << endl;
	const vector<vec2> quv(quv0.begin(), quv0.end());

	// Inprinting
	if(inprint) {
		cout << "INPRINTING..." << endl;
		auto [fineQ, uvQ] = transfert_coarse_to_fine(fine, f_uv, m, seamless, quv);
		writeObj(out_name, fineQ, uvQ);
	} else writeObj(out_name, m, quv, feature);

	return 0;
}
