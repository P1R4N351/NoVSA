/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoVSA v1.0.0: Core DSP, Kaiser 40->30.72 MS/s resampler, Gold PRNG,
 * tail-biting K=7 r=1/3 Viterbi, OFDM grid extraction & 2D CRS channel estimator. */
#include "novsa.h"

#include <math.h>
#include <string.h>

#define NV_PI      3.14159265358979323846
#define NV_TWO_PI  6.28318530717958647692
#define NV_SQRT1_2 0.70710678118654752440f

static double bessel_i0(double x)
{
	double sum = 1.0, term = 1.0;
	const double h = 0.5 * x;
	for (int k = 1; k <= 20; k++) {
		term *= (h / (double)k) * (h / (double)k);
		sum += term;
	}
	return sum;
}

bool novsa_valid_nprb(int nprb)
{
	return (nprb == 6 || nprb == 15 || nprb == 25 ||
		nprb == 50 || nprb == 75 || nprb == 100);
}

static void init_sinc_lut(novsa_ws_t *ws)
{
	const double beta = 4.5;
	const double i0_b = bessel_i0(beta);
	const double fc = 0.850; /* < 0.13% EVM across +-9.0 MHz 100-PRB passband */
	for (int p = 0; p < NOVSA_SINC_PHASES; p++) {
		const double frac = (double)p / (double)NOVSA_SINC_PHASES;
		double sum = 0.0;
		for (int t = 0; t < NOVSA_SINC_TAPS; t++) {
			const double d = (double)(t - 3) - frac;
			const double u = d / 4.0;
			double w = 0.0;
			if (fabs(u) < 1.0) {
				w = bessel_i0(beta * sqrt(1.0 - u * u)) / i0_b;
			}
			const double x = NV_PI * fc * d;
			const double s = (fabs(x) < 1e-9) ? 1.0 : (sin(x) / x);
			ws->sinc_lut[p][t] = (float)(s * w);
			sum += s * w;
		}
		const float inv = (fabs(sum) > 1e-9) ? (float)(1.0 / sum) : 1.0f;
		for (int t = 0; t < NOVSA_SINC_TAPS; t++) ws->sinc_lut[p][t] *= inv;
	}
}

static void init_pss_refs(novsa_ws_t *ws)
{
	static const int roots[3] = { 25, 29, 34 };
	for (int r = 0; r < 3; r++) {
		memset(ws->pss_ref_192[r], 0, sizeof(ws->pss_ref_192[r]));
		for (int k = 0; k < 62; k++) {
			const int e = (k < 31) ? (k * (k + 1)) : ((k + 1) * (k + 2));
			const float a = -(float)NV_PI * (float)((roots[r] * e) % 126) / 63.0f;
			const int bin = (k < 31) ? (128 - 31 + k) : (1 + k - 31);
			ws->pss_ref_192[r][2 * bin] = cosf(a);
			ws->pss_ref_192[r][2 * bin + 1] = sinf(a);
		}
		novsa_fft_radix2(ws->pss_ref_192[r], 128, 1);
		float e_tot = 0.0f;
		for (int m = 0; m < 128; m++) {
			const float re = ws->pss_ref_192[r][2 * m];
			const float im = ws->pss_ref_192[r][2 * m + 1];
			e_tot += re * re + im * im;
		}
		const float inv = (e_tot > 1e-9f) ? (1.0f / sqrtf(e_tot)) : 1.0f;
		for (int m = 0; m < 256; m++) ws->pss_ref_192[r][m] *= inv;
	}
}

void novsa_ws_init(novsa_ws_t *ws)
{
	if (!ws) return;
	memset(ws, 0, sizeof(*ws));
	init_sinc_lut(ws);
	init_pss_refs(ws);
	ws->ready = true;
}

void novsa_fft_radix2(float *buf, int n, int dir)
{
	if (!buf || n < 2 || n > NOVSA_NFFT || (n & (n - 1)) != 0) return;
	int j = 0;
	for (int i = 1; i < n; i++) {
		int bit = n >> 1;
		for (int g = 0; g < 12 && (j & bit) != 0; g++, bit >>= 1) j ^= bit;
		j ^= bit;
		if (i < j) {
			const float tr = buf[2 * i], ti = buf[2 * i + 1];
			buf[2 * i] = buf[2 * j];
			buf[2 * i + 1] = buf[2 * j + 1];
			buf[2 * j] = tr;
			buf[2 * j + 1] = ti;
		}
	}
	static const float tc[12] = {
		1.0f, -1.0f, 0.0f, 0.70710678f, 0.92387953f, 0.98078528f,
		0.99518473f, 0.99879546f, 0.99969882f, 0.99992470f, 0.99998118f, 0.99999529f,
	};
	static const float ts[12] = {
		0.0f, 0.0f, 1.0f, 0.70710678f, 0.38268343f, 0.19509032f,
		0.09801714f, 0.04906767f, 0.02454123f, 0.01227154f, 0.00613588f, 0.00306796f,
	};
	for (int st = 1; (1 << st) <= n && st < 12; st++) {
		const int len = 1 << st;
		const int half = len >> 1;
		const float wr_s = tc[st], wi_s = (dir < 0) ? -ts[st] : ts[st];
		for (int i = 0; i < n; i += len) {
			float wr = 1.0f, wi = 0.0f;
			for (int k = 0; k < half; k++) {
				const int u = 2 * (i + k), v = 2 * (i + k + half);
				const float tr = buf[v] * wr - buf[v + 1] * wi;
				const float ti = buf[v] * wi + buf[v + 1] * wr;
				buf[v] = buf[u] - tr;
				buf[v + 1] = buf[u + 1] - ti;
				buf[u] += tr;
				buf[u + 1] += ti;
				const float nwr = wr * wr_s - wi * wi_s;
				wi = wr * wi_s + wi * wr_s;
				wr = nwr;
			}
		}
	}
}

void novsa_gold_init(uint32_t c_init, uint32_t *x1, uint32_t *x2)
{
	if (!x1 || !x2) return;
	uint32_t a = 1U;
	uint32_t b = c_init & 0x7FFFFFFFU;
	for (int i = 0; i < 1600; i++) {
		const uint32_t b1 = (a ^ (a >> 3)) & 1U;
		const uint32_t b2 = (b ^ (b >> 1) ^ (b >> 2) ^ (b >> 3)) & 1U;
		a = (a >> 1) | (b1 << 30);
		b = (b >> 1) | (b2 << 30);
	}
	*x1 = a;
	*x2 = b;
}

uint8_t novsa_gold_bit(uint32_t *x1, uint32_t *x2)
{
	const uint8_t c = (uint8_t)((*x1 ^ *x2) & 1U);
	const uint32_t b1 = (*x1 ^ (*x1 >> 3)) & 1U;
	const uint32_t b2 = (*x2 ^ (*x2 >> 1) ^ (*x2 >> 2) ^ (*x2 >> 3)) & 1U;
	*x1 = (*x1 >> 1) | (b1 << 30);
	*x2 = (*x2 >> 1) | (b2 << 30);
	return c;
}

uint16_t novsa_crc16_ccitt(const uint8_t *bits, int len)
{
	if (!bits || len < 0) return 0U;
	uint32_t crc = 0U;
	for (int i = 0; i < len; i++) {
		const uint32_t fb = ((crc >> 15) & 1U) ^ (uint32_t)(bits[i] & 1U);
		crc = ((crc << 1) & 0xFFFFU) ^ (fb ? 0x1021U : 0U);
	}
	return (uint16_t)crc;
}

static uint8_t parity7(unsigned v)
{
	v &= 0x7FU;
	v ^= v >> 4;
	v ^= v >> 2;
	v ^= v >> 1;
	return (uint8_t)(v & 1U);
}

static void vit_acs_step(const int16_t in[3], const uint8_t branch[32],
			 const int32_t prev[64], int32_t next[64], uint64_t *tb_out)
{
	int32_t metric[8];
	for (unsigned b = 0U; b < 8U; b++) {
		metric[b] = ((b & 1U) ? -in[0] : in[0]) +
			    ((b & 2U) ? -in[1] : in[1]) +
			    ((b & 4U) ? -in[2] : in[2]);
	}
	uint32_t lo = 0U, hi = 0U;
	for (int st = 31; st >= 0; st--) {
		const int32_t ev = prev[2 * st], od = prev[2 * st + 1];
		const int32_t bm = metric[branch[st]];
		const bool clo = (od - bm) > (ev + bm);
		const bool chi = (od + bm) > (ev - bm);
		next[st] = clo ? (od - bm) : (ev + bm);
		next[st + 32] = chi ? (od + bm) : (ev - bm);
		lo = (lo << 1) | (uint32_t)clo;
		hi = (hi << 1) | (uint32_t)chi;
	}
	*tb_out = ((uint64_t)hi << 32) | (uint64_t)lo;
}

void novsa_tb_viterbi(novsa_ws_t *ws, const float *llr, int len, uint8_t *out)
{
	if (!ws || !llr || !out || len < 1 || len > 64) return;
	float peak = 1e-12f;
	for (int i = 0; i < 3 * len; i++) {
		const float m = fabsf(llr[i]);
		if (m > peak) peak = m;
	}
	const float sc = 4096.0f / peak;
	for (int i = 0; i < 3 * len; i++) ws->vit_soft[i] = (int16_t)(llr[i] * sc);
	uint8_t branch[32];
	for (unsigned i = 0U; i < 32U; i++) {
		const unsigned reg = 2U * i;
		branch[i] = (uint8_t)(parity7(reg & 0133U) |
				      (parity7(reg & 0171U) << 1) |
				      (parity7(reg & 0165U) << 2));
	}
	memset(ws->vit_pm, 0, sizeof(ws->vit_pm));
	int32_t *prev = ws->vit_pm[0], *next = ws->vit_pm[1];
	for (int copy = 0; copy < 3; copy++) {
		for (int i = 0; i < len; i++) {
			vit_acs_step(&ws->vit_soft[3 * i], branch, prev, next,
				     &ws->vit_tb[copy * len + i]);
			int32_t *tmp = prev;
			prev = next;
			next = tmp;
		}
	}
	unsigned state = 0U;
	for (unsigned i = 1U; i < 64U; i++) {
		if (prev[i] > prev[state]) state = i;
	}
	for (int t = 3 * len - 1; t >= 2 * len; t--) {
		state = ((state << 1) & 63U) | (unsigned)((ws->vit_tb[t] >> state) & 1U);
	}
	for (int t = 2 * len - 1; t >= len; t--) {
		out[t - len] = (uint8_t)(state >> 5);
		state = ((state << 1) & 63U) | (unsigned)((ws->vit_tb[t] >> state) & 1U);
	}
}

void novsa_unpack_words(const uint32_t *words, int n, int16_t *iq_out)
{
	if (!words || !iq_out || n <= 0) return;
	double si = 0.0, sq = 0.0;
	for (int k = 0; k < n; k++) {
		si += (double)((int32_t)(words[k] << 12) >> 22);
		sq += (double)((int32_t)(words[k] << 22) >> 22);
	}
	const int32_t mi = (int32_t)llround(si / (double)n);
	const int32_t mq = (int32_t)llround(sq / (double)n);
	for (int k = 0; k < n; k++) {
		const int32_t ii = ((int32_t)(words[k] << 12) >> 22) - mi;
		const int32_t qq = ((int32_t)(words[k] << 22) >> 22) - mq;
		iq_out[2 * k] = (int16_t)ii;
		iq_out[2 * k + 1] = (int16_t)qq;
	}
}

void novsa_resample_sym_40m(const int16_t *iq40, int n_samp, double start_40m,
			    float cfo_hz, const novsa_ws_t *ws, float *out_2048)
{
	if (!iq40 || !ws || !out_2048 || n_samp < 16) return;
	const double step = NOVSA_FS_40M / NOVSA_FS_30M;
	const double w = -NV_TWO_PI * (double)cfo_hz / NOVSA_FS_30M;
	const float cr = (float)cos(w), sr = (float)sin(w);
	const double p0 = -NV_TWO_PI * (double)cfo_hz * start_40m / NOVSA_FS_40M;
	float pr = (float)cos(p0), pi = (float)sin(p0);
	for (int m = 0; m < NOVSA_NFFT; m++) {
		const double pos = start_40m + (double)m * step;
		const int idx = (int)floor(pos);
		const double pf = (pos - (double)idx) * (double)NOVSA_SINC_PHASES;
		int p0i = (int)floor(pf);
		if (p0i < 0) p0i = 0;
		if (p0i >= NOVSA_SINC_PHASES) p0i = NOVSA_SINC_PHASES - 1;
		const float alpha = (float)(pf - (double)p0i);
		const float *h0 = ws->sinc_lut[p0i];
		const float *h1 = (p0i + 1 < NOVSA_SINC_PHASES) ? ws->sinc_lut[p0i + 1] : NULL;
		float ar = 0.0f, ai = 0.0f;
		for (int t = 0; t < NOVSA_SINC_TAPS; t++) {
			const int s = idx + t - 3;
			if (s >= 0 && s < n_samp) {
				const float wt = h1 ? (h0[t] + alpha * (h1[t] - h0[t])) : h0[t];
				ar += wt * (float)iq40[2 * s];
				ai += wt * (float)iq40[2 * s + 1];
			}
		}
		out_2048[2 * m] = ar * pr - ai * pi;
		out_2048[2 * m + 1] = ar * pi + ai * pr;
		if ((m & 63) == 63) {
			const double a = p0 + w * (double)(m + 1);
			pr = (float)cos(a); pi = (float)sin(a);
		} else {
			const float npr = pr * cr - pi * sr;
			pi = pr * sr + pi * cr; pr = npr;
		}
	}
}

void novsa_grid_get(const novsa_ws_t *ws, int l, int k, float *re, float *im)
{
	if (!ws || l < 0 || l >= NOVSA_SYMS || k < 0 || k >= NOVSA_MAX_SC) {
		if (re) *re = 0.0f;
		if (im) *im = 0.0f;
		return;
	}
	const float sc = ws->grid_scale[l];
	if (re) *re = (float)ws->grid_iq[l][2 * k] * sc;
	if (im) *im = (float)ws->grid_iq[l][2 * k + 1] * sc;
}

static double sym_start_30m(int l)
{
	static const int starts[NOVSA_SYMS] = {
		160, 2352, 4544, 6736, 8928, 11120, 13312,
		15520, 17712, 19904, 22096, 24288, 26480, 28672,
	};
	return (l >= 0 && l < NOVSA_SYMS) ? (double)starts[l] : 0.0;
}

static float cp_corr_40m(const int16_t *iq40, int n_samp, int base)
{
	static const int soff[4] = { 208, 3063, 5917, 8771 };
	static const int cp_l[4] = { 208, 188, 188, 188 };
	const int lag = 2667;
	float sr = 0.0f, si = 0.0f, ex = 0.0f, ey = 0.0f;
	for (int s = 0; s < 4; s++) {
		const int p = base + soff[s];
		for (int i = 1; i <= cp_l[s]; i++) {
			const int a = p - i, b = a + lag;
			if (a < 0 || b >= n_samp) return 0.0f;
			const float ar = (float)iq40[2 * a], ai = (float)iq40[2 * a + 1];
			const float br = (float)iq40[2 * b], bi = (float)iq40[2 * b + 1];
			sr += ar * br + ai * bi;
			si += ai * br - ar * bi;
			ex += ar * ar + ai * ai;
			ey += br * br + bi * bi;
		}
	}
	const float den = sqrtf(ex * ey) + 1e-6f;
	return sqrtf(sr * sr + si * si) / den;
}

static double coarse_sym0_40m(const int16_t *iq40, int n_samp, double lead_40m)
{
	const int lo = (int)floor(lead_40m) - 1600;
	const int hi = (int)ceil(lead_40m) + 1600;
	double best_pos = lead_40m;
	float best_m = -1.0f;
	for (int p = lo; p <= hi; p += 40) {
		if (p < 4 || p + 12000 >= n_samp) continue;
		const float m = cp_corr_40m(iq40, n_samp, p);
		if (m > best_m) { best_m = m; best_pos = (double)p; }
	}
	return best_pos;
}

static int crs_fft_bin(int k_log, int nprb)
{
	const int half = 6 * nprb;
	return (k_log < half) ? (NOVSA_NFFT - half + k_log) : (1 + k_log - half);
}

static void crs_gen_ref(int sf, int l, int port, int pci, int nprb,
			float rr[2 * NOVSA_MAX_PRB], float ri[2 * NOVSA_MAX_PRB], int *v_out)
{
	const int ns = 2 * sf + (l / 7);
	const int ls = l % 7;
	const uint32_t c_init = 1024U * (uint32_t)(7 * (ns + 1) + ls + 1) *
				(uint32_t)(2 * pci + 1) + (uint32_t)(2 * pci + 1);
	uint32_t x1 = 0U, x2 = 0U;
	novsa_gold_init(c_init, &x1, &x2);
	const int skip = 2 * (110 - nprb);
	for (int i = 0; i < skip; i++) (void)novsa_gold_bit(&x1, &x2);
	for (int m = 0; m < 2 * nprb; m++) {
		rr[m] = novsa_gold_bit(&x1, &x2) ? -NV_SQRT1_2 : NV_SQRT1_2;
		ri[m] = novsa_gold_bit(&x1, &x2) ? -NV_SQRT1_2 : NV_SQRT1_2;
	}
	int v = 0;
	if (port == 0) v = (ls == 0) ? 0 : 3;
	else if (port == 1) v = (ls == 0) ? 3 : 0;
	else if (port == 2) v = (ns & 1) ? 3 : 0;
	else v = (ns & 1) ? 0 : 3;
	*v_out = (v + (pci % 6)) % 6;
}

static void extract_crs_sym(novsa_ws_t *ws, const novsa_cell_t *cell, int sf, int l,
			    int port, float *hr, float *hi)
{
	float rr[2 * NOVSA_MAX_PRB], ri[2 * NOVSA_MAX_PRB];
	int shift = 0;
	crs_gen_ref(sf, l, port, cell->pci, cell->nprb, rr, ri, &shift);
	const int n_crs = 2 * cell->nprb;
	for (int m = 0; m < n_crs; m++) {
		float yr = 0.0f, yi = 0.0f;
		novsa_grid_get(ws, l, 6 * m + shift, &yr, &yi);
		hr[m] = yr * rr[m] + yi * ri[m];
		hi[m] = yi * rr[m] - yr * ri[m];
	}
}

static double fine_timing_cir_40m(novsa_ws_t *ws, const int16_t *iq40, int n_samp,
				  const novsa_cell_t *cell, int sf, double sym0_40m)
{
	const double step = NOVSA_FS_40M / NOVSA_FS_30M;
	novsa_resample_sym_40m(iq40, n_samp, sym0_40m + 160.0 * step,
			       cell->cfo_hz, ws, ws->fft_buf);
	novsa_fft_radix2(ws->fft_buf, NOVSA_NFFT, -1);
	float rr[2 * NOVSA_MAX_PRB], ri[2 * NOVSA_MAX_PRB];
	int shift = 0;
	crs_gen_ref(sf, 0, 0, cell->pci, cell->nprb, rr, ri, &shift);
	memset(ws->scratch, 0, 512U * sizeof(float));
	const int n_crs = 2 * cell->nprb;
	for (int m = 0; m < n_crs; m++) {
		const int b = crs_fft_bin(6 * m + shift, cell->nprb);
		const float yr = ws->fft_buf[2 * b], yi = ws->fft_buf[2 * b + 1];
		const float w = 0.5f * (1.0f - cosf((float)(NV_TWO_PI * (double)m / (double)(n_crs - 1))));
		const int db = (m < cell->nprb) ? (256 - cell->nprb + m) : (m - cell->nprb);
		ws->scratch[2 * db] = w * (yr * rr[m] + yi * ri[m]);
		ws->scratch[2 * db + 1] = w * (yi * rr[m] - yr * ri[m]);
	}
	novsa_fft_radix2(ws->scratch, 256, 1);
	int pk = 0;
	float pk_e = -1.0f;
	for (int i = 0; i < 256; i++) {
		const float e = ws->scratch[2 * i] * ws->scratch[2 * i] +
				ws->scratch[2 * i + 1] * ws->scratch[2 * i + 1];
		if (e > pk_e) { pk_e = e; pk = i; }
	}
	const float e0 = ws->scratch[2 * ((pk + 255) & 255)] * ws->scratch[2 * ((pk + 255) & 255)] +
			 ws->scratch[2 * ((pk + 255) & 255) + 1] * ws->scratch[2 * ((pk + 255) & 255) + 1];
	const float e2 = ws->scratch[2 * ((pk + 1) & 255)] * ws->scratch[2 * ((pk + 1) & 255)] +
			 ws->scratch[2 * ((pk + 1) & 255) + 1] * ws->scratch[2 * ((pk + 1) & 255) + 1];
	const float den = e0 - 2.0f * pk_e + e2;
	const float sub = (fabsf(den) > 1e-9f) ? (0.5f * (e0 - e2) / den) : 0.0f;
	const float signed_pk = ((pk > 128) ? (float)(pk - 256) : (float)pk) +
				((sub > -0.6f && sub < 0.6f) ? sub : 0.0f);
	const double dt_s = (double)signed_pk / (256.0 * 90000.0);
	return sym0_40m + dt_s * NOVSA_FS_40M;
}

static void fill_grid_sym(novsa_ws_t *ws, const int16_t *iq40, int n_samp,
			  double sym0_40m, int l, int nprb, float cfo_hz)
{
	const double step = NOVSA_FS_40M / NOVSA_FS_30M;
	novsa_resample_sym_40m(iq40, n_samp, sym0_40m + sym_start_30m(l) * step,
			       cfo_hz, ws, ws->fft_buf);
	novsa_fft_radix2(ws->fft_buf, NOVSA_NFFT, -1);
	const int n_sc = 12 * nprb;
	const float inv_n = 1.0f / sqrtf((float)NOVSA_NFFT);
	float peak = 1e-9f;
	for (int k = 0; k < n_sc; k++) {
		const int b = crs_fft_bin(k, nprb);
		const float re = fabsf(ws->fft_buf[2 * b]) * inv_n;
		const float im = fabsf(ws->fft_buf[2 * b + 1]) * inv_n;
		if (re > peak) peak = re;
		if (im > peak) peak = im;
	}
	const float sc = peak / 32700.0f;
	const float inv_sc = 1.0f / sc;
	ws->grid_scale[l] = sc;
	for (int k = 0; k < n_sc; k++) {
		const int b = crs_fft_bin(k, nprb);
		ws->grid_iq[l][2 * k] = (int16_t)lrintf(ws->fft_buf[2 * b] * inv_n * inv_sc);
		ws->grid_iq[l][2 * k + 1] = (int16_t)lrintf(ws->fft_buf[2 * b + 1] * inv_n * inv_sc);
	}
}

static float estimate_residual_cfo(novsa_ws_t *ws, const novsa_cell_t *cell, int sf)
{
	float h0r[2 * NOVSA_MAX_PRB], h0i[2 * NOVSA_MAX_PRB];
	float h7r[2 * NOVSA_MAX_PRB], h7i[2 * NOVSA_MAX_PRB];
	extract_crs_sym(ws, cell, sf, 0, 0, h0r, h0i);
	extract_crs_sym(ws, cell, sf, 7, 0, h7r, h7i);
	const int n_crs = 2 * cell->nprb;
	float cr = 0.0f, ci = 0.0f;
	for (int m = 0; m < n_crs; m++) {
		cr += h7r[m] * h0r[m] + h7i[m] * h0i[m];
		ci += h7i[m] * h0r[m] - h7r[m] * h0i[m];
	}
	extract_crs_sym(ws, cell, sf, 4, 0, h0r, h0i);
	extract_crs_sym(ws, cell, sf, 11, 0, h7r, h7i);
	for (int m = 0; m < n_crs; m++) {
		cr += h7r[m] * h0r[m] + h7i[m] * h0i[m];
		ci += h7i[m] * h0r[m] - h7r[m] * h0i[m];
	}
	return (float)(atan2((double)ci, (double)cr) / (NV_TWO_PI * 0.0005));
}

static void store_all_crs_and_cir(novsa_ws_t *ws, const novsa_cell_t *cell,
				  int sf, novsa_sf_res_t *res)
{
	static const int l01[4] = { 0, 4, 7, 11 };
	static const int l23[2] = { 1, 8 };
	const int n_crs = 2 * cell->nprb;
	for (int p = 0; p < 2; p++) {
		for (int s = 0; s < 4; s++) {
			extract_crs_sym(ws, cell, sf, l01[s], p,
					ws->crs_p01_re[p][s], ws->crs_p01_im[p][s]);
		}
	}
	if (cell->ports >= 4) {
		for (int p = 0; p < 2; p++) {
			for (int s = 0; s < 2; s++) {
				extract_crs_sym(ws, cell, sf, l23[s], p + 2,
						ws->crs_p23_re[p][s], ws->crs_p23_im[p][s]);
			}
		}
	}
	float sig_sum = 0.0f, d2_sum = 0.0f;
	for (int s = 0; s < 4; s++) {
		const float *hr = ws->crs_p01_re[0][s];
		const float *hi = ws->crs_p01_im[0][s];
		for (int m = 0; m < n_crs; m++) sig_sum += hr[m] * hr[m] + hi[m] * hi[m];
		for (int m = 1; m + 1 < n_crs; m++) {
			const float dr = hr[m + 1] - 2.0f * hr[m] + hr[m - 1];
			const float di = hi[m + 1] - 2.0f * hi[m] + hi[m - 1];
			d2_sum += dr * dr + di * di;
		}
	}
	const float pwr = sig_sum / (float)(4 * n_crs);
	const float sigma2 = fmaxf(d2_sum / (float)(6 * 4 * (n_crs - 2)), 1e-9f);
	res->crs_pwr = pwr;
	res->crs_sigma2 = sigma2;
	res->rs_sinr_db = 10.0f * log10f(fmaxf(pwr, 1e-9f) / sigma2);
}

static void compute_cir_and_tau(novsa_ws_t *ws, const novsa_cell_t *cell,
				novsa_sf_res_t *res)
{
	const int n_crs = 2 * cell->nprb;
	memset(ws->scratch, 0, 512U * sizeof(float));
	for (int m = 0; m < n_crs; m++) {
		const float w = 0.5f * (1.0f - cosf((float)(NV_TWO_PI * (double)m / (double)(n_crs - 1))));
		const int db = (m < cell->nprb) ? (256 - cell->nprb + m) : (m - cell->nprb);
		ws->scratch[2 * db] = w * ws->crs_p01_re[0][0][m];
		ws->scratch[2 * db + 1] = w * ws->crs_p01_im[0][0][m];
	}
	novsa_fft_radix2(ws->scratch, 256, 1);
	int pk = 0;
	float pk_e = 1e-12f;
	for (int i = 0; i < 256; i++) {
		const float e = ws->scratch[2 * i] * ws->scratch[2 * i] +
				ws->scratch[2 * i + 1] * ws->scratch[2 * i + 1];
		if (e > pk_e) { pk_e = e; pk = i; }
	}
	const float tap_ns = (float)(1.0e9 / (256.0 * 90000.0));
	float wsum = 0.0f, t1 = 0.0f, t2 = 0.0f;
	const float thr = pk_e * 0.01f; /* -20 dB */
	for (int i = 0; i < NOVSA_CIR_TAPS; i++) {
		const int idx = (pk - 4 + i + 256) & 255;
		const float e = ws->scratch[2 * idx] * ws->scratch[2 * idx] +
				ws->scratch[2 * idx + 1] * ws->scratch[2 * idx + 1];
		const float db = 10.0f * log10f(fmaxf(e / pk_e, 1e-5f));
		res->cir_db[i] = (db < -50.0f) ? -50.0f : db;
		if (e >= thr) {
			const float t = (float)i * tap_ns;
			wsum += e;
			t1 += e * t;
			t2 += e * t * t;
		}
	}
	const float mean_t = (wsum > 0.0f) ? (t1 / wsum) : 0.0f;
	const float var_t = (wsum > 0.0f) ? fmaxf(t2 / wsum - mean_t * mean_t, 0.0f) : 0.0f;
	res->tau_rms_ns = sqrtf(var_t);
}

static void interp_port_1d(const float *hr, const float *hi, const int *kp, int np,
			   int n_sc, float *out_r, float *out_i)
{
	int cur = 0;
	for (int k = 0; k < n_sc; k++) {
		if (k <= kp[0]) { out_r[k] = hr[0]; out_i[k] = hi[0]; continue; }
		if (k >= kp[np - 1]) { out_r[k] = hr[np - 1]; out_i[k] = hi[np - 1]; continue; }
		for (int g = 0; g < np && cur + 1 < np - 1 && kp[cur + 1] < k; g++) cur++;
		const float t = (float)(k - kp[cur]) / (float)(kp[cur + 1] - kp[cur]);
		out_r[k] = hr[cur] + t * (hr[cur + 1] - hr[cur]);
		out_i[k] = hi[cur] + t * (hi[cur + 1] - hi[cur]);
	}
}

static void interp_p01_sym(novsa_ws_t *ws, const novsa_cell_t *cell, int l, int port)
{
	static const int l01[4] = { 0, 4, 7, 11 };
	const int n_crs = 2 * cell->nprb, n_sc = 12 * cell->nprb;
	const int vshift = cell->pci % 6;
	const int sh0 = (((port == 0) ? 0 : 3) + vshift) % 6;
	const int sh1 = (((port == 0) ? 3 : 0) + vshift) % 6;
	int s_lo = 0;
	for (int s = 0; s < 4; s++) { if (l01[s] <= l) s_lo = s; }
	const int s_hi = (s_lo < 3 && l01[s_lo] != l) ? (s_lo + 1) : s_lo;
	const float w_hi = (s_hi == s_lo) ? 0.0f : ((float)(l - l01[s_lo]) / (float)(l01[s_hi] - l01[s_lo]));
	int kp_lo[2 * NOVSA_MAX_PRB], kp_hi[2 * NOVSA_MAX_PRB];
	const int lo_odd = (l01[s_lo] == 0 || l01[s_lo] == 7) ? 0 : 1;
	const int hi_odd = (l01[s_hi] == 0 || l01[s_hi] == 7) ? 0 : 1;
	for (int m = 0; m < n_crs; m++) {
		kp_lo[m] = 6 * m + (lo_odd ? sh1 : sh0);
		kp_hi[m] = 6 * m + (hi_odd ? sh1 : sh0);
	}
	interp_port_1d(ws->crs_p01_re[port][s_lo], ws->crs_p01_im[port][s_lo],
		       kp_lo, n_crs, n_sc, ws->sym_h_re[port], ws->sym_h_im[port]);
	if (s_hi != s_lo) {
		float *tr0 = ws->tmp_sc[0];
		float *ti0 = ws->tmp_sc[1];
		interp_port_1d(ws->crs_p01_re[port][s_hi], ws->crs_p01_im[port][s_hi],
			       kp_hi, n_crs, n_sc, tr0, ti0);
		for (int k = 0; k < n_sc; k++) {
			ws->sym_h_re[port][k] = (1.0f - w_hi) * ws->sym_h_re[port][k] + w_hi * tr0[k];
			ws->sym_h_im[port][k] = (1.0f - w_hi) * ws->sym_h_im[port][k] + w_hi * ti0[k];
		}
	}
}

void novsa_interp_h_sym(novsa_ws_t *ws, const novsa_cell_t *cell, int l)
{
	if (!ws || !cell || l < 0 || l >= NOVSA_SYMS) return;
	interp_p01_sym(ws, cell, l, 0);
	interp_p01_sym(ws, cell, l, 1);
	if (cell->ports < 4) return;
	const int n_crs = 2 * cell->nprb, n_sc = 12 * cell->nprb;
	const int vshift = cell->pci % 6;
	const float w8 = (l <= 1) ? 0.0f : ((l >= 8) ? 1.0f : ((float)(l - 1) / 7.0f));
	for (int p = 0; p < 2; p++) {
		int kp1[2 * NOVSA_MAX_PRB], kp8[2 * NOVSA_MAX_PRB];
		const int sh1 = (((p == 0) ? 0 : 3) + vshift) % 6;
		const int sh8 = (((p == 0) ? 3 : 0) + vshift) % 6;
		for (int m = 0; m < n_crs; m++) { kp1[m] = 6 * m + sh1; kp8[m] = 6 * m + sh8; }
		float *r1 = ws->tmp_sc[0], *i1 = ws->tmp_sc[1];
		float *r8 = ws->tmp_sc[2], *i8 = ws->tmp_sc[3];
		interp_port_1d(ws->crs_p23_re[p][0], ws->crs_p23_im[p][0], kp1, n_crs, n_sc, r1, i1);
		interp_port_1d(ws->crs_p23_re[p][1], ws->crs_p23_im[p][1], kp8, n_crs, n_sc, r8, i8);
		for (int k = 0; k < n_sc; k++) {
			ws->sym_h_re[p + 2][k] = (1.0f - w8) * r1[k] + w8 * r8[k];
			ws->sym_h_im[p + 2][k] = (1.0f - w8) * i1[k] + w8 * i8[k];
		}
	}
}

int novsa_extract_grid_and_crs(novsa_ws_t *ws, const int16_t *iq40, int n_samp,
			       const novsa_cell_t *cell, int sf, double lead_40m,
			       novsa_sf_res_t *res)
{
	if (!ws || !iq40 || !cell || !res || !novsa_valid_nprb(cell->nprb)) return -1;
	if (cell->pci < 0 || cell->pci > 503 || sf < 0 || sf > 9 || n_samp < 42000) return -1;
	if (!ws->ready) novsa_ws_init(ws);
	memset(res, 0, sizeof(*res));
	res->sf = sf;
	res->nprb = cell->nprb;
	res->ports = cell->ports;
	const double coarse = coarse_sym0_40m(iq40, n_samp, lead_40m);
	const double fine = fine_timing_cir_40m(ws, iq40, n_samp, cell, sf, coarse);
	res->sym0_pos_40m = fine;
	float cfo = cell->cfo_hz;
	static const int probe[4] = { 0, 4, 7, 11 };
	for (int i = 0; i < 4; i++) fill_grid_sym(ws, iq40, n_samp, fine, probe[i], cell->nprb, cfo);
	const float df = estimate_residual_cfo(ws, cell, sf);
	if (fabsf(df) > 10.0f && fabsf(df) < 950.0f) cfo += df;
	res->cfo_total_hz = cfo;
	for (int l = 0; l < NOVSA_SYMS; l++) fill_grid_sym(ws, iq40, n_samp, fine, l, cell->nprb, cfo);
	store_all_crs_and_cir(ws, cell, sf, res);
	compute_cir_and_tau(ws, cell, res);
	res->ok = true;
	return 0;
}
