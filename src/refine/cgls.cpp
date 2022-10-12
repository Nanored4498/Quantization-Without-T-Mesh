// Copyright (C) 2022, Coudert--Osmont Yoann
// SPDX-License-Identifier: AGPL-3.0-or-later
// See <https://www.gnu.org/licenses/>

#include "cgls.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <thread>
#include <mutex>
#include <condition_variable>

#include "vectorize.h"

using namespace std;

void CGLS::addRow(double rhs) {
	for(const auto &[i, ai] : row) {
		for(const auto &[j, aj] : row) if(i <= j) {
			if(j > (int)A.size()) {
				A.resize(j);
				P.resize(j, 0.);
				b.resize(j, 0.);
			}
			const double a = ai*aj;
			if(i == j) {
				P[i] += a;
				continue;
			}
			const auto it = find_if(A[i].begin(), A[i].end(), [&](const auto &c){ return c.first == j; });
			if(it == A[i].end()) {
				A[i].emplace_back(j, a);
				++ nnz;
			} else it->second += a;
		}
		b[i] += rhs * ai;
	}
	row.clear();
}

void CGLS::solve(vector<double> &x0) {
	const int n = A.size();
	const int n2 = n&3 ? n+4-(n&3) : n;
	nnz *= 2;
	chrono::high_resolution_clock::time_point t0;
	ios::ios_base::fmtflags out_flags;
	bool stdio_sync = true;
	if(verbose) {
		stdio_sync = ios::sync_with_stdio(false);
		out_flags = out_stream->flags();
		*out_stream << scientific;
		*out_stream << "Solving system with " << n << " variables and " << nnz+n << " non zero coeffs\n";
		t0 = chrono::high_resolution_clock::now();
	}

	double eps2 = 0.;
	if((int) x0.size() < n) { x0.reserve(n2); x0.resize(n, 0.); }
	for(int i = 0; i < n; ++i) {
		if(P[i]<=0.) { P[i] = 1.; b[i] = x0[i]; continue; }
		P[i] = sqrt(P[i]); x0[i] *= P[i]; P[i] = 1. / P[i]; b[i] *= P[i];
		eps2 += b[i]*b[i];
	}
	eps2 *= eps*eps;
	for(int i = 0; i < n; ++i) {
		sort(A[i].begin(), A[i].end());
		for(int k = A[i].size(); k--;) {
			const auto &[j, a] = A[i][k];
			if(j < i) break;
			A[j].emplace_back(i, a);
		}
		nnz += (4 - (A[i].size()&3))&3;
	}

	double *Mcoeff = new(v4d::ALI) double[nnz];
	int *Min = new(v4i::ALI) int[nnz];
	int *off = new int[n+1];
	double *x = ((uintptr_t)x0.data()%(size_t)v4d::ALI) || ((int) x0.capacity() < n2) ? new(v4d::ALI) double[n2] : x0.data();
	double *r = new(v4d::ALI) double[n2];
	double *d = new(v4d::ALI) double[n2];
	double *h = new(v4d::ALI) double[n2];
	if(x != x0.data()) memcpy(x, x0.data(), n*sizeof(double));
	for(int i = n; i < n2; ++i) r[i] = h[i] = 0.;

	off[0] = 0;
	nnz = 0;
	for(int i = 0; i < n; ++i) {
		const double Pi = P[i];
		for(const auto &[j, a] : A[i]) {
			Mcoeff[nnz] = a*Pi*P[j];
			Min[nnz] = j;
			++nnz;
		}
		for(; nnz&3; ++nnz) {
			Mcoeff[nnz] = 0.;
			Min[nnz] = Min[nnz-1];
		}
		off[i+1] = nnz;
	}

    double curr_err = 0., alpha, beta;
	int k = 0;

	const int NT = thread::hardware_concurrency(); 
	int num_working = NT;
	int step = 0;
	mutex redution_mutex, working_mutex;
	condition_variable start_cv;

	const auto synchrof = [&](int &local_step, const auto f) {
		bool last = false;
		working_mutex.lock();
		if(--num_working == 0) last = true;
		working_mutex.unlock();
		if(last) {
			f();
			working_mutex.lock();
			num_working = NT;
			++ step;
			working_mutex.unlock();
			start_cv.notify_all();
		} 
		++ local_step;
		unique_lock lock(working_mutex);
		start_cv.wait(lock, [&](){ return step == local_step; });
	};
	const auto synchro = [&](int &local_step) { synchrof(local_step, [](){}); };

	const auto work = [&](const int t) {
		const int R0 = t == 0 ? 0 : lower_bound(off, off+n+1, (t*(nnz+3*n))/NT, [&](const int &a, const int b) { return a + 3*(&a-off) < b; }) - off;
		const int R1 = t == NT-1 ? n : lower_bound(off, off+n+1, ((t+1)*(nnz+3*n))/NT, [&](const int &a, const int b) { return a + 3*(&a-off) < b; }) - off;
		const int B0 = ((t*n2)/NT) & (~(0b11));
		const int B1 = (((t+1)*n2)/NT) & (~(0b11));
		double local_sum = 0.;
		int local_step = 0;
		const auto initReduct = [&]() { local_sum = 0.; };
		const auto reduct = [&](double &x) { redution_mutex.lock(); x += local_sum; redution_mutex.unlock(); };

		initReduct();
		for(int i = R0, j = off[i]; i < R1; ++i) {
			v4d tmp(x[i] - b[i], 0., 0., 0.);
			for(; j < off[i+1]; j += 4)
				tmp = fma(v4d(&Mcoeff[j], true), v4d(x, v4i(&Min[j], true)), tmp);
			const double stmp = tmp.sum();
			r[i] = d[i] = stmp;
			local_sum += stmp*stmp;
		}
		reduct(curr_err);
		synchro(local_step);
		if(curr_err < eps2) goto xTimesP;

		while(k < n) {
			synchrof(local_step, [&]() {
				if(verbose && (k%100) == 0) *out_stream << setw(4) << k << " : " << curr_err << " -- " << eps2 << '\n';
				alpha = 0.;
				++ k;
			});

			initReduct();
			for(int i = R0, j = off[i]; i < R1; ++i) {
				const double di = d[i];
				v4d tmp(di, 0., 0., 0.);
				for(; j < off[i+1]; j += 4)
					tmp = fma(v4d(&Mcoeff[j], true), v4d(d, v4i(&Min[j], true)), tmp);
				const double stmp = tmp.sum();
				h[i] = stmp;
				local_sum += di*stmp;
			}
			reduct(alpha);
			synchrof(local_step, [&]() {
				alpha = curr_err / alpha;
				beta = 1. / curr_err;
				curr_err = 0.;
			});

			const v4d A4(alpha);
			v4d E4(0.);
			for(int i = B0; i < B1; i += 4) {
				const v4d tmp = fnma(A4, v4d(&h[i], true), v4d(&r[i], true));
				fnma(A4, v4d(&d[i], true), v4d(&x[i], true)).store(&x[i], true);
				tmp.store(&r[i], true);
				E4 = fma(tmp, tmp, E4);
			}
			redution_mutex.lock(); curr_err += E4.sum(); redution_mutex.unlock();			
			synchro(local_step);
			if(curr_err < eps2) break;
			const v4d B4(beta * curr_err);
			for(int i = B0; i < B1; i += 4)
				fma(B4, v4d(&d[i], true), v4d(&r[i], true)).store(&d[i], true);
		}

		xTimesP:
		for(int i = B0; i < min(B1, n); ++i) x0[i] = x[i] * P[i];
	};

	vector<thread> threads; threads.reserve(NT-1);
	for(int i = 1; i < NT; ++i) threads.emplace_back(work, i);
	work(0);
	for(int i = 1; i < NT; ++i) threads[i-1].join();

	delete[] Mcoeff;
	delete[] Min;
	delete[] off;
	if(x != x0.data()) delete[] x;
	delete[] r;
	delete[] d;
	delete[] h;

	if(verbose) {
		*out_stream << "Converged in " << k << " iterations and "
			<< chrono::duration_cast<chrono::milliseconds>(chrono::high_resolution_clock::now()-t0).count()
			<< "ms\n||AtA x - Atb|| = " << sqrt(curr_err) << '\n';
		out_stream->setf(out_flags);
		ios::sync_with_stdio(stdio_sync);
	}
}