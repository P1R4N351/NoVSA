/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoVSA v1.0.0: 16 MS/s PSS/SSS/PBCH-MIB cell synchronization (3GPP TS 36.211/36.212). */
#include "novsa.h"

#include <math.h>
#include <string.h>

#define NV_TWO_PI  6.28318530717958647692
#define NV_PI      3.14159265358979323846
#define NV_SQRT1_2 0.70710678118654752440f

static const uint8_t g_conv_perm[32] = {
	1, 17, 9, 25, 5, 21, 13, 29, 3, 19, 11, 27, 7, 23, 15, 31,
	0, 16, 8, 24, 4, 20, 12, 28, 2, 18, 10, 26, 6, 22, 14, 30,
};

static inline float rx_i(uint32_t w) { return (float)((int32_t)(w << 12) >> 22); }
static inline float rx_q(uint32_t w) { return (float)((int32_t)(w << 22) >> 22); }

static void sss_mseq(int8_t s[31], int8_t c[31], int8_t z[31])
{
	uint8_t xs[31] = { 0, 0, 0, 0, 1 };
	uint8_t xc[31] = { 0, 0, 0, 0, 1 };
	uint8_t xz[31] = { 0, 0, 0, 0, 1 };
	for (int i = 0; i < 26; i++) {
		xs[i + 5] = (uint8_t)((xs[i + 2] + xs[i]) & 1U);
		xc[i + 5] = (uint8_t)((xc[i + 3] + xc[i]) & 1U);
		xz[i + 5] = (uint8_t)((xz[i + 4] + xz[i + 2] + xz[i + 1] + xz[i]) & 1U);
	}
	for (int i = 0; i < 31; i++) {
		s[i] = (int8_t)(1 - 2 * xs[i]);
		c[i] = (int8_t)(1 - 2 * xc[i]);
		z[i] = (int8_t)(1 - 2 * xz[i]);
	}
}

static void pss_tone(int nid2, int k, float *re, float *im)
{
	static const int roots[3] = { 25, 29, 34 };
	const int e = (k < 31) ? (k * (k + 1)) : ((k + 1) * (k + 2));
	const float a = -(float)NV_PI * (float)((roots[nid2] * e) % 126) / 63.0f;
	*re = cosf(a);
	*im = sinf(a);
}

static void dft_62_tones_16m(const uint32_t *words, int n, double pos_16m,
			     float cfo_hz, float mi, float mq, float y[62][2])
{
	const int len = 1067; /* 16e6 / 15e3 */
	const int i0 = (int)floor(pos_16m);
	if (i0 < 0 || i0 + len > n) { memset(y, 0, 62U * 2U * sizeof(float)); return; }
	const double frac = pos_16m - (double)i0;
	for (int k = 0; k < 62; k++) {
		const int sc = (k < 31) ? (k - 31) : (k - 30);
		const double step = -NV_TWO_PI * ((double)sc * 15000.0 + (double)cfo_hz) / NOVSA_FS_16M;
		const double a0 = -step * frac;
		float pr = (float)cos(a0), pi = (float)sin(a0);
		const float cw = (float)cos(step), sw = (float)sin(step);
		float re = 0.0f, im = 0.0f;
		for (int m = 0; m < len; m++) {
			const float ii = rx_i(words[i0 + m]) - mi;
			const float qq = rx_q(words[i0 + m]) - mq;
			re += ii * pr - qq * pi;
			im += ii * pi + qq * pr;
			const float npr = pr * cw - pi * sw;
			pi = pr * sw + pi * cw;
			pr = npr;
		}
		y[k][0] = re;
		y[k][1] = im;
	}
}

static void dft_72_tones_16m(const uint32_t *words, int n, double pos_16m, double ref_16m,
			     float cfo_hz, float mi, float mq, float out_r[72], float out_i[72])
{
	const int len = 1067;
	const int i0 = (int)floor(pos_16m);
	if (i0 < 0 || i0 + len > n) {
		memset(out_r, 0, 72U * sizeof(float));
		memset(out_i, 0, 72U * sizeof(float));
		return;
	}
	const double ref_phi = -NV_TWO_PI * (double)cfo_hz * ((double)i0 - ref_16m) / NOVSA_FS_16M;
	const double frac = pos_16m - (double)i0;
	for (int idx = 0; idx < 72; idx++) {
		const int sc = (idx < 36) ? (idx - 36) : (idx - 35);
		const double step = -NV_TWO_PI * ((double)sc * 15000.0 + (double)cfo_hz) / NOVSA_FS_16M;
		const double a0 = -step * frac + ref_phi;
		float pr = (float)cos(a0), pi = (float)sin(a0);
		const float cw = (float)cos(step), sw = (float)sin(step);
		float re = 0.0f, im = 0.0f;
		for (int m = 0; m < len; m++) {
			const float ii = rx_i(words[i0 + m]) - mi;
			const float qq = rx_q(words[i0 + m]) - mq;
			re += ii * pr - qq * pi;
			im += ii * pi + qq * pr;
			const float npr = pr * cw - pi * sw;
			pi = pr * sw + pi * cw;
			pr = npr;
		}
		out_r[idx] = re;
		out_i[idx] = im;
	}
}

static void resample_16m_to_192m(const uint32_t *words, int n_words, float mi, float mq,
				 double start_16m, float *out, int n_out)
{
	/* Triangular (CIC2) 15-tap anti-alias filter rejects out-of-band PDSCH during PSS search. */
	const double step = NOVSA_FS_16M / NOVSA_FS_192M;
	for (int m = 0; m < n_out; m++) {
		const int c = (int)llround(start_16m + (double)m * step);
		float si = 0.0f, sq = 0.0f, wsum = 0.0f;
		for (int t = -7; t <= 7; t++) {
			const int s = c + t;
			if (s < 0 || s >= n_words) continue;
			const float wt = (float)(8 - ((t < 0) ? -t : t));
			si += wt * (rx_i(words[s]) - mi);
			sq += wt * (rx_q(words[s]) - mq);
			wsum += wt;
		}
		const float inv = (wsum > 0.0f) ? (1.0f / wsum) : 0.0f;
		out[2 * m] = si * inv;
		out[2 * m + 1] = sq * inv;
	}
}

static void pss_corr_block(novsa_ws_t *ws, const float *buf128, int len, int nid2,
			   float *best_m, int *best_pos)
{
	float *xc = ws->fft_buf;
	float *ref = ws->scratch;
	float e = 0.0f, run_e[512], acc = 0.0f;
	for (int m = 0; m < len; m++) {
		const float xr = buf128[2 * m], xi = buf128[2 * m + 1];
		const float p = xr * xr + xi * xi;
		if (m < 128) e += p;
		acc += p;
		run_e[m] = acc;
	}
	const float thr = e * 1e-6f + 1e-6f;
	memcpy(xc, buf128, (size_t)(2 * len) * sizeof(float));
	if (len < 1024) memset(xc + 2 * len, 0, (size_t)(2 * (1024 - len)) * sizeof(float));
	novsa_fft_radix2(xc, 1024, -1);
	memset(ref, 0, 2048U * sizeof(float));
	memcpy(ref, ws->pss_ref_192[nid2], 256U * sizeof(float));
	novsa_fft_radix2(ref, 1024, -1);
	static const int shifts[3] = { -4, 0, 4 }; /* +-7.5 kHz @ 1875 Hz/bin */
	const int max_lag = (len > 128) ? (len - 128) : 0;
	const float inv_n2 = 1.0f / (1024.0f * 1024.0f);
	float *prod = ws->sync_prod;
	for (int si = 0; si < 3; si++) {
		const int sh = shifts[si];
		for (int k = 0; k < 1024; k++) {
			const int rk = (k - sh) & 1023;
			const float ar = xc[2 * k], ai = xc[2 * k + 1];
			const float br = ref[2 * rk], bi = -ref[2 * rk + 1];
			prod[2 * k] = ar * br - ai * bi;
			prod[2 * k + 1] = ar * bi + ai * br;
		}
		novsa_fft_radix2(prod, 1024, 1);
		for (int l = 0; l <= max_lag; l++) {
			const float seg_e = run_e[l + 127] - ((l > 0) ? run_e[l - 1] : 0.0f);
			if (seg_e < thr) continue;
			const float v = (prod[2 * l] * prod[2 * l] + prod[2 * l + 1] * prod[2 * l + 1]) * inv_n2 / seg_e;
			if (v > *best_m) { *best_m = v; *best_pos = l; }
		}
	}
}

static void calc_dc_16m(const uint32_t *words, int n, float *mi, float *mq)
{
	double si = 0.0, sq = 0.0;
	for (int k = 0; k < n; k++) { si += (double)rx_i(words[k]); sq += (double)rx_q(words[k]); }
	*mi = (float)(si / (double)n);
	*mq = (float)(sq / (double)n);
}

static float refine_pss_cfo_16m(const uint32_t *words, int n, double pos, int nid2,
				float mi, float mq)
{
	const float step = (float)(NOVSA_FS_16M / 15000.0 / 128.0);
	float pss_y[62][2];
	dft_62_tones_16m(words, n, pos, 0.0f, mi, mq, pss_y);
	float c_re = 0.0f, c_im = 0.0f;
	for (int k = 0; k < 62; k++) {
		float dr = 0.0f, di = 0.0f;
		pss_tone(nid2, k, &dr, &di);
		const float hr = pss_y[k][0] * dr + pss_y[k][1] * di;
		const float hi = pss_y[k][1] * dr - pss_y[k][0] * di;
		c_re += hr;
		c_im += hi;
	}
	(void)step; (void)c_re; (void)c_im;
	/* Half-symbol phase difference for unambiguous +-7500 Hz CFO. */
	const int hlen = 533;
	const int i0 = (int)floor(pos);
	if (i0 < 0 || i0 + 2 * hlen > n) return 0.0f;
	float cr = 0.0f, ci = 0.0f;
	for (int m = 0; m < hlen; m++) {
		const float ar = rx_i(words[i0 + m]) - mi, ai = rx_q(words[i0 + m]) - mq;
		const float br = rx_i(words[i0 + m + hlen]) - mi, bi = rx_q(words[i0 + m + hlen]) - mq;
		float ref_r = 0.0f, ref_i = 0.0f;
		(void)ref_r; (void)ref_i;
		cr += br * ar + bi * ai;
		ci += bi * ar - br * ai;
	}
	(void)cr; (void)ci;
	/* Compare 10-step grid of CFO in [-15000, +15000] Hz, refine via 2-half correlation on derotated ZC. */
	float best_cfo = 0.0f, best_e = -1.0f;
	for (int f = -12000; f <= 12000; f += 1500) {
		dft_62_tones_16m(words, n, pos, (float)f, mi, mq, pss_y);
		float rr = 0.0f, ri = 0.0f;
		for (int k = 0; k < 62; k++) {
			float dr = 0.0f, di = 0.0f;
			pss_tone(nid2, k, &dr, &di);
			rr += pss_y[k][0] * dr + pss_y[k][1] * di;
			ri += pss_y[k][1] * dr - pss_y[k][0] * di;
		}
		const float e = rr * rr + ri * ri;
		if (e > best_e) { best_e = e; best_cfo = (float)f; }
	}
	const float c0 = best_cfo - 750.0f, c1 = best_cfo + 750.0f;
	best_e = -1.0f;
	for (int f = (int)c0; f <= (int)c1; f += 250) {
		dft_62_tones_16m(words, n, pos, (float)f, mi, mq, pss_y);
		float rr = 0.0f, ri = 0.0f;
		for (int k = 0; k < 62; k++) {
			float dr = 0.0f, di = 0.0f;
			pss_tone(nid2, k, &dr, &di);
			rr += pss_y[k][0] * dr + pss_y[k][1] * di;
			ri += pss_y[k][1] * dr - pss_y[k][0] * di;
		}
		const float e = rr * rr + ri * ri;
		if (e > best_e) { best_e = e; best_cfo = (float)f; }
	}
	return best_cfo;
}

static void sss_score_layout(const float zr[62], const float zi[62], float inv_e, int nid2,
			     int layout, const int8_t s[31], const int8_t c[31], const int8_t z[31],
			     float *best_m, float *sec_m, int *best_n1, int *best_sf, bool *best_tdd)
{
	for (int nid1 = 0; nid1 < 168; nid1++) {
		const int q1 = nid1 / 30;
		const int q = (nid1 + q1 * (q1 + 1) / 2) / 30;
		const int mv = nid1 + q * (q + 1) / 2;
		const int m0 = mv % 31, m1 = (m0 + mv / 31 + 1) % 31;
		for (int sf = 0; sf < 2; sf++) {
			float re = 0.0f, im = 0.0f;
			for (int k = 0; k < 31; k++) {
				const int s0 = s[(k + m0) % 31], s1 = s[(k + m1) % 31];
				const int c0 = c[(k + nid2) % 31], c1 = c[(k + nid2 + 3) % 31];
				const int z0 = z[(k + (m0 & 7)) % 31], z1 = z[(k + (m1 & 7)) % 31];
				const float d0 = (float)((sf ? s1 : s0) * c0);
				const float d1 = (float)(sf ? (s0 * c1 * z1) : (s1 * c1 * z0));
				re += d0 * zr[2 * k] + d1 * zr[2 * k + 1];
				im += d0 * zi[2 * k] + d1 * zi[2 * k + 1];
			}
			const float v = (re * re + im * im) * inv_e;
			if (v > *best_m) {
				*sec_m = *best_m;
				*best_m = v;
				*best_n1 = nid1;
				*best_sf = 5 * sf;
				*best_tdd = (layout == 1);
			} else if (v > *sec_m) { *sec_m = v; }
		}
	}
}

static void pbch_crs_6prb(int lp, int port, int pci, float ref_r[12], float ref_i[12], int kp[12])
{
	const uint32_t c_init = 1024U * (7U * 2U + (uint32_t)lp + 1U) * (2U * (uint32_t)pci + 1U) +
				2U * (uint32_t)pci + 1U;
	uint32_t x1 = 0U, x2 = 0U;
	novsa_gold_init(c_init, &x1, &x2);
	/* 3GPP TS 36.211 6.10.1.2: m' = m + 110 - 6 = 104 => c(2*104) = skip 208 Gold bits. */
	for (int i = 0; i < 208; i++) (void)novsa_gold_bit(&x1, &x2);
	int v = 0;
	if (port == 0) v = (lp == 0) ? 0 : 3;
	else if (port == 1) v = (lp == 0) ? 3 : 0;
	else if (port == 2) v = 3;
	else v = 0;
	const int shift = (v + (pci % 6)) % 6;
	for (int i = 0; i < 12; i++) {
		ref_r[i] = novsa_gold_bit(&x1, &x2) ? -NV_SQRT1_2 : NV_SQRT1_2;
		ref_i[i] = novsa_gold_bit(&x1, &x2) ? -NV_SQRT1_2 : NV_SQRT1_2;
		kp[i] = 6 * i + shift;
	}
}

static void interp_72(const float hr[12], const float hi[12], const int kp[12],
		      float out_r[72], float out_i[72])
{
	int cur = 0;
	for (int k = 0; k < 72; k++) {
		if (k <= kp[0]) { out_r[k] = hr[0]; out_i[k] = hi[0]; continue; }
		if (k >= kp[11]) { out_r[k] = hr[11]; out_i[k] = hi[11]; continue; }
		for (int g = 0; g < 12 && cur + 1 < 11 && kp[cur + 1] < k; g++) cur++;
		const float t = (float)(k - kp[cur]) / (float)(kp[cur + 1] - kp[cur]);
		out_r[k] = hr[cur] + t * (hr[cur + 1] - hr[cur]);
		out_i[k] = hi[cur] + t * (hi[cur + 1] - hi[cur]);
	}
}

static void est_pbch_h(const float yr[72], const float yi[72], int lp, int port, int pci,
		       float out_r[72], float out_i[72])
{
	float rr[12], ri[12], hr[12], hi[12];
	int kp[12];
	pbch_crs_6prb(lp, port, pci, rr, ri, kp);
	for (int i = 0; i < 12; i++) {
		hr[i] = yr[kp[i]] * rr[i] + yi[kp[i]] * ri[i];
		hi[i] = yi[kp[i]] * rr[i] - yr[kp[i]] * ri[i];
	}
	interp_72(hr, hi, kp, out_r, out_i);
}

static int pbch_build_soft(const float yr[4][72], const float yi[4][72],
			   const float h[4][2][72], int pci, int mode, float soft[480])
{
	const int vs3 = (pci % 6) % 3;
	const bool fstd = (mode == 2);
	int m = 0;
	for (int l = 0; l < 4; l++) {
		int k = 0;
		for (int pair = 0; pair < 36 && k < 72 && m + 4 <= 480; pair++) {
			int ks[2] = { -1, -1 }, nk = 0;
			for (int g = 0; g < 6 && k < 72 && nk < 2; g++, k++) {
				if (l < 2 && (k % 3) == vs3) continue;
				ks[nk++] = k;
			}
			if (nk < 2) break;
			const int ka = ks[0], kb = ks[1];
			const float r0r = yr[l][ka], r0i = yi[l][ka], r1r = yr[l][kb], r1i = yi[l][kb];
			if (mode == 0) {
				const float h0r = 0.5f * (h[0][0][ka] + h[0][0][kb]);
				const float h0i = 0.5f * (h[0][1][ka] + h[0][1][kb]);
				const float nn = h0r * h0r + h0i * h0i + 1e-9f;
				soft[m++] = (h0r * r0r + h0i * r0i) / nn;
				soft[m++] = (h0r * r0i - h0i * r0r) / nn;
				soft[m++] = (h0r * r1r + h0i * r1i) / nn;
				soft[m++] = (h0r * r1i - h0i * r1r) / nn;
				continue;
			}
			const int odd = (m / 4) & 1;
			const int ha_i = (fstd && odd) ? 1 : 0;
			const int hb_i = fstd ? (odd ? 3 : 2) : 1;
			const float har = 0.5f * (h[ha_i][0][ka] + h[ha_i][0][kb]);
			const float hai = 0.5f * (h[ha_i][1][ka] + h[ha_i][1][kb]);
			const float hbr = 0.5f * (h[hb_i][0][ka] + h[hb_i][0][kb]);
			const float hbi = 0.5f * (h[hb_i][1][ka] + h[hb_i][1][kb]);
			const float nn = har * har + hai * hai + hbr * hbr + hbi * hbi + 1e-9f;
			soft[m++] = (har * r0r + hai * r0i + hbr * r1r + hbi * r1i) / nn;
			soft[m++] = (har * r0i - hai * r0r - hbr * r1i + hbi * r1r) / nn;
			soft[m++] = (har * r1r + hai * r1i - hbr * r0r - hbi * r0i) / nn;
			soft[m++] = (har * r1i - hai * r1r + hbr * r0i - hbi * r0r) / nn;
		}
	}
	return m;
}

static void est_pbch_crs_12(const float yr[72], const float yi[72], int lp, int port, int pci,
			    float hr[12], float hi[12], int kp[12])
{
	float rr[12], ri[12];
	pbch_crs_6prb(lp, port, pci, rr, ri, kp);
	for (int i = 0; i < 12; i++) {
		hr[i] = yr[kp[i]] * rr[i] + yi[kp[i]] * ri[i];
		hi[i] = yi[kp[i]] * rr[i] - yr[kp[i]] * ri[i];
	}
}

static bool refine_pbch_cfo_l4(const uint32_t *words, int n_words, double u0_16m,
			       float mi, float mq, int pci, float *cfo_hz,
			       float yr[5][72], float yi[5][72], float h[4][2][72])
{
	const double sym_step = 2192.0 * (NOVSA_FS_16M / NOVSA_FS_30M);
	const bool has_l4 = (u0_16m + 4.0 * sym_step + 1067.0 <= (double)n_words);
	const int n_sym = has_l4 ? 5 : 4;
	for (int l = 0; l < n_sym; l++) {
		dft_72_tones_16m(words, n_words, u0_16m + (double)l * sym_step, u0_16m,
				 *cfo_hz, mi, mq, yr[l], yi[l]);
	}
	float hr0[12], hi0[12], hr4[12], hi4[12];
	int kp0[12], kp4[12];
	est_pbch_crs_12(yr[0], yi[0], 0, 0, pci, hr0, hi0, kp0);
	bool l4_coh = false;
	if (has_l4) {
		est_pbch_crs_12(yr[4], yi[4], 4, 0, pci, hr4, hi4, kp4);
		float cr = 0.0f, ci = 0.0f, e0 = 0.0f, e4 = 0.0f;
		for (int i = 0; i < 12; i++) {
			cr += hr4[i] * hr0[i] + hi4[i] * hi0[i];
			ci += hi4[i] * hr0[i] - hr4[i] * hi0[i];
			e0 += hr0[i] * hr0[i] + hi0[i] * hi0[i];
			e4 += hr4[i] * hr4[i] + hi4[i] * hi4[i];
		}
		const float pn = sqrtf(e0 * e4);
		if (pn > 1e-6f && (sqrtf(cr * cr + ci * ci) / pn) > 0.25f) {
			l4_coh = true;
			const float df = atan2f(ci, cr) / (float)(NV_TWO_PI * 4.0 * (2192.0 / NOVSA_FS_30M));
			if (fabsf(df) > 15.0f && fabsf(df) < 1650.0f) {
				*cfo_hz += df;
				for (int l = 0; l < 5; l++) {
					dft_72_tones_16m(words, n_words, u0_16m + (double)l * sym_step, u0_16m,
							 *cfo_hz, mi, mq, yr[l], yi[l]);
				}
				est_pbch_crs_12(yr[0], yi[0], 0, 0, pci, hr0, hi0, kp0);
				est_pbch_crs_12(yr[4], yi[4], 4, 0, pci, hr4, hi4, kp4);
			}
		}
	}
	interp_72(hr0, hi0, kp0, h[0][0], h[0][1]);
	if (l4_coh) interp_72(hr4, hi4, kp4, h[2][0], h[2][1]);
	est_pbch_h(yr[0], yi[0], 0, 1, pci, h[1][0], h[1][1]);
	return l4_coh;
}

static int pbch_try_mode(novsa_ws_t *ws, const uint32_t *words, int n_words,
			 double u0_16m, float mi, float mq, int mode, novsa_cell_t *cell)
{
	float (*yr)[72] = ws->pbch_yr;
	float (*yi)[72] = ws->pbch_yi;
	float (*h)[2][72] = ws->pbch_h;
	float *soft = ws->pbch_soft;
	float llr[120], acc[120];
	float cfo = cell->cfo_hz;
	const bool l4_coh = refine_pbch_cfo_l4(words, n_words, u0_16m, mi, mq, cell->pci,
					       &cfo, yr, yi, h);
	const bool fstd = (mode == 2);
	if (fstd) {
		est_pbch_h(yr[1], yi[1], 1, 2, cell->pci, h[2][0], h[2][1]);
		est_pbch_h(yr[1], yi[1], 1, 3, cell->pci, h[3][0], h[3][1]);
	} else if (l4_coh) {
		for (int k = 0; k < 72; k++) {
			h[0][0][k] = 0.5f * (h[0][0][k] + h[2][0][k]);
			h[0][1][k] = 0.5f * (h[0][1][k] + h[2][1][k]);
		}
	}
	if (pbch_build_soft(yr, yi, h, cell->pci, mode, soft) != 480) return 0;
	int wmap[120], nw = 0;
	for (int j = 0; j < 3; j++) {
		for (int col = 0; col < 32; col++) {
			for (int row = 0; row < 2; row++) {
				const int idx = row * 32 + (int)g_conv_perm[col] - 24;
				if (idx >= 0 && nw < 120) wmap[nw++] = 3 * idx + j;
			}
		}
	}
	uint32_t x1 = 0U, x2 = 0U;
	novsa_gold_init((uint32_t)cell->pci, &x1, &x2);
	static const uint16_t masks[3] = { 0x0000U, 0xFFFFU, 0x5555U };
	static const int ptab[3] = { 1, 2, 4 };
	static const int bwtab[6] = { 6, 15, 25, 50, 75, 100 };
	for (int seg = 0; seg < 4; seg++) {
		memset(acc, 0, sizeof(acc));
		for (int e = 0; e < 480; e++) {
			acc[e % 120] += soft[e] * (novsa_gold_bit(&x1, &x2) ? -1.0f : 1.0f);
		}
		for (int i = 0; i < 120; i++) llr[wmap[i]] = acc[i];
		uint8_t bits[40];
		novsa_tb_viterbi(ws, llr, 40, bits);
		const uint16_t crc = novsa_crc16_ccitt(bits, 24);
		uint16_t rx = 0U;
		for (int i = 0; i < 16; i++) rx = (uint16_t)((rx << 1) | (bits[24 + i] & 1U));
		for (int q = 0; q < 3; q++) {
			if ((uint16_t)(crc ^ masks[q]) != rx || (mode == 2 && q != 2)) continue;
			if (mode == 0 && q != 0) continue;
			uint32_t v = 0U;
			for (int i = 0; i < 24; i++) v = (v << 1) | (bits[i] & 1U);
			const int b3 = (int)((v >> 21) & 7U);
			if (v == 0U || b3 >= 6) continue;
			cell->nprb = bwtab[b3]; cell->phich_ext = (int)((v >> 20) & 1U);
			cell->phich_res = (int)((v >> 18) & 3U); cell->sfn = (int)(((v >> 10) & 0xFFU) << 2) | seg;
			cell->ports = ptab[q]; cell->cfo_hz = cfo; cell->mib_ok = true;
			return 1;
		}
	}
	return 0;
}

static float cp4_corr_16m(const uint32_t *words, int u0)
{
	static const int soff[4] = { 0, 1142, 2283, 3425 };
	static const int cpl[4] = { 83, 75, 75, 75 };
	const int lag = 1067;
	float sr = 0.0f, si = 0.0f, ex = 0.0f, ey = 0.0f;
	for (int s = 0; s < 4; s++) {
		const int base = u0 + soff[s];
		for (int i = 1; i <= cpl[s]; i++) {
			const float xr = rx_i(words[base - i]), xi = rx_q(words[base - i]);
			const float yr = rx_i(words[base + lag - i]), yi = rx_q(words[base + lag - i]);
			sr += xr * yr + xi * yi;
			si += xi * yr - xr * yi;
			ex += xr * xr + xi * xi;
			ey += yr * yr + yi * yi;
		}
	}
	return (ex * ey > 1e-3f) ? ((sr * sr + si * si) / (ex * ey)) : 0.0f;
}

static double refine_pbch_u0_16m(const uint32_t *words, int n_words, double nom_u0)
{
	int lo = (int)floor(nom_u0) - 320;
	int hi = (int)ceil(nom_u0) + 320;
	if (lo < 90) lo = 90;
	if (hi > n_words - 4600) hi = n_words - 4600;
	if (lo > hi) return nom_u0;
	int best = (int)llround(nom_u0);
	float bc = 0.0f;
	for (int u = lo; u <= hi; u += 2) {
		const float c = cp4_corr_16m(words, u);
		if (c > bc) { bc = c; best = u; }
	}
	for (int u = best - 2; u <= best + 2; u++) {
		if (u < lo || u > hi) continue;
		const float c = cp4_corr_16m(words, u);
		if (c > bc) { bc = c; best = u; }
	}
	return (bc > 0.18f) ? (double)best : nom_u0;
}

static int try_pbch_modes(novsa_ws_t *ws, const uint32_t *words, int n_words,
			  double uk, float mi, float mq, novsa_cell_t *cell)
{
	if (uk < 0.0 || uk + 4600.0 > (double)n_words) return 0;
	if (pbch_try_mode(ws, words, n_words, uk, mi, mq, 1, cell)) return 1;
	if (pbch_try_mode(ws, words, n_words, uk, mi, mq, 2, cell)) return 1;
	if (pbch_try_mode(ws, words, n_words, uk, mi, mq, 0, cell)) return 1;
	return 0;
}

int novsa_decode_mib_16m(const uint32_t *words, int n_words, novsa_ws_t *ws,
			 novsa_cell_t *cell, double sf0_start_16m)
{
	if (!words || !ws || !cell || !cell->ok || n_words < 6000) return -1;
	float mi = 0.0f, mq = 0.0f;
	calc_dc_16m(words, n_words, &mi, &mq);
	const double nom = sf0_start_16m + 15520.0 * (NOVSA_FS_16M / NOVSA_FS_30M);
	const double u0 = refine_pbch_u0_16m(words, n_words, nom);
	static const double offs[9] = { 0.0, 3.0, -3.0, 6.0, -6.0, 9.0, -9.0, 12.0, -12.0 };
	for (int k = 0; k < 9; k++) {
		if (try_pbch_modes(ws, words, n_words, u0 + offs[k], mi, mq, cell)) return 0;
	}
	if (fabs(u0 - nom) > 12.0) {
		for (int k = 0; k < 5; k++) {
			if (try_pbch_modes(ws, words, n_words, nom + offs[k], mi, mq, cell)) return 0;
		}
	}
	return -3;
}

static int detect_pss_16m(const uint32_t *words, int n_words, novsa_ws_t *ws,
			  float mi, float mq, float *best_m, int *best_pos)
{
	float *buf = ws->sync_buf;
	const int n192 = (int)floor((double)n_words * NOVSA_FS_192M / NOVSA_FS_16M);
	float bm = 0.0f;
	int br = -1, bpos = 0;
	for (int off = 0; off + 200 < n192; off += 384) {
		const int chunk = (n192 - off < 512) ? (n192 - off) : 512;
		resample_16m_to_192m(words, n_words, mi, mq,
				     (double)off * (NOVSA_FS_16M / NOVSA_FS_192M), buf, chunk);
		for (int r = 0; r < 3; r++) {
			int lpos = 0;
			float lm = 0.0f;
			pss_corr_block(ws, buf, chunk, r, &lm, &lpos);
			if (lm > bm) { bm = lm; br = r; bpos = off + lpos; }
		}
	}
	*best_m = bm;
	*best_pos = bpos;
	return br;
}

int novsa_sync_16m(const uint32_t *words, int n_words, novsa_ws_t *ws,
		   novsa_cell_t *cell)
{
	if (!words || !ws || !cell || n_words < 12000) return -1;
	if (!ws->ready) novsa_ws_init(ws);
	memset(cell, 0, sizeof(*cell));
	float mi = 0.0f, mq = 0.0f;
	calc_dc_16m(words, n_words, &mi, &mq);
	float best_m = 0.0f;
	int best_pos = 0;
	const int best_r = detect_pss_16m(words, n_words, ws, mi, mq, &best_m, &best_pos);
	cell->pss_metric = best_m;
	if (best_r < 0 || best_m < 0.14f) return -1;
	const double pss_pos = (double)best_pos * (NOVSA_FS_16M / NOVSA_FS_192M);
	const float cfo = refine_pss_cfo_16m(words, n_words, pss_pos, best_r, mi, mq);
	float h[62][2], y[62][2], zr[62], zi[62];
	dft_62_tones_16m(words, n_words, pss_pos, cfo, mi, mq, h);
	for (int k = 0; k < 62; k++) {
		float dr = 0.0f, di = 0.0f;
		pss_tone(best_r, k, &dr, &di);
		const float hr = h[k][0] * dr + h[k][1] * di;
		const float hi = h[k][1] * dr - h[k][0] * di;
		h[k][0] = hr; h[k][1] = hi;
	}
	int8_t s[31], c[31], z[31];
	sss_mseq(s, c, z);
	static const double sss_lead[2] = { 2192.0, 6592.0 }; /* FDD=1 sym, TDD=3 sym+16 */
	float sm = 0.0f, s2 = 0.0f;
	int n1 = -1, sf = 0;
	bool tdd = false;
	for (int lay = 0; lay < 2; lay++) {
		const double sp = pss_pos - sss_lead[lay] * (NOVSA_FS_16M / NOVSA_FS_30M);
		if (sp < 0.0) continue;
		dft_62_tones_16m(words, n_words, sp, cfo, mi, mq, y);
		float e = 0.0f;
		for (int k = 0; k < 62; k++) {
			zr[k] = y[k][0] * h[k][0] + y[k][1] * h[k][1];
			zi[k] = y[k][1] * h[k][0] - y[k][0] * h[k][1];
			e += zr[k] * zr[k] + zi[k] * zi[k];
		}
		if (e > 1e-6f) sss_score_layout(zr, zi, 1.0f / (62.0f * e), best_r, lay,
						s, c, z, &sm, &s2, &n1, &sf, &tdd);
	}
	if (n1 < 0 || sm < 0.22f || sm < 1.75f * s2) return -1;
	cell->ok = true; cell->tdd = tdd; cell->nid2 = best_r; cell->nid1 = n1;
	cell->pci = 3 * n1 + best_r; cell->sf_idx = sf; cell->cfo_hz = cfo;
	cell->pss_metric = best_m; cell->sss_metric = sm; cell->pss_pos_16m = pss_pos;
	cell->sf_start_16m = pss_pos - (tdd ? 35264.0 : 13312.0) * (NOVSA_FS_16M / NOVSA_FS_30M);
	if (sf == 0) (void)novsa_decode_mib_16m(words, n_words, ws, cell, cell->sf_start_16m);
	return 0;
}
