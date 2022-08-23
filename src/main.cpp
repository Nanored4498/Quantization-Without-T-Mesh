#include "decimation.h"
#include "quantization.h"
#include "inprint.h"

using namespace std;

void writeEdges(const Mesh &m, const vector<bool> &show, const string &fileName) {
	Mesh out;
	for(const int h : m.corners()) if(show[h]) {
		out.h2v.push_back(out.points.size()); out.points.push_back(m.points[m.from(h)]);
		out.h2v.push_back(out.points.size()); out.points.push_back(m.points[m.to(h)]);
		out.h2v.push_back(out.points.size()); out.points.push_back(0.25 * (m.points[m.from(h)] + 3. * m.points[m.to(h)]));
	}
	vector<vec2> uv(out.ncorners());
	writeObj(fileName, out, uv);
}

void help(const char* prog) {
	cerr << "Usage: " << prog << " [OPTION] seamless_map.obj" << endl;
	cerr << "OPTION:" << endl;
	cerr << "\t-h: show this help." << endl;
	cerr << "\t-i: inprint the quantized map in the original mesh." << endl;
	cerr << "\t-o: `output.obj`: change the file in which the output will be written. Default is \"out.obj\"." << endl;
	cerr << "\t-s: `scale`: scale the input seamless map by `scale` if `scale` is a numeric value. Otherwhise if `scale` is \"a\", an automatic scale value is computed." << endl;
	cerr << "\t-c: for coarse quantization" << endl;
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
	}

	// Read input
	auto [m, seamless, feature] = readObj(argv[argc-1]);
	if(scale == -1) {
		double surface_area = 0.;
		for(const int f : m.facets()) surface_area += uvArea(m, seamless, f);
		scale = .5 * sqrt(m.nfacets() / surface_area);
		cerr << "AUTOMATIC SCALE: " << scale << endl;
	}
	for(vec2 &v : seamless) v *= scale;

	// Get cut graph
	CutGraph cg = compute_cut_graph(m, seamless);
	const Mesh fine = m;
	const vector<vec2> f_uv = seamless;

	// Decimation
	do { makeDelaunay(m, cg, seamless, feature); } while(collapse(m, cg, seamless, feature));

	// Quantization
	const vector<vec2i> quv0 = quantize(m, cg, seamless, feature, coarse_energy);
	const vector<vec2> quv(quv0.begin(), quv0.end());
	writeEdges(m, feature, "test.obj");
	writeObj("test0.obj", m, seamless);
	writeObj("test1.obj", m, quv);

	// Inprinting
	if(inprint) {
		cerr << "Inprinting..." << endl;
		auto [fineQ, uvQ] = transfert_coarse_to_fine(fine, f_uv, m, seamless, quv);
		writeObj(out_name, fineQ, uvQ);
	} else writeObj(out_name, m, quv);

	return 0;
}