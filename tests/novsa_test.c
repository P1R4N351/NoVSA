/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoVSA v1.0.0 Host Test Suite: 8 rigorous end-to-end 3GPP LTE tests. */
#include "novsa.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define T_PI      3.14159265358979323846
#define T_TWO_PI  6.28318530717958647692
#define T_SQRT1_2 0.70710678118654752440f

static const uint8_t g_perm32[32] = {
	1, 17, 9, 25, 5, 21, 13, 29, 3, 19, 11, 27, 7, 23, 15, 31,
	0, 16, 8, 24, 4, 20, 12, 28, 2, 18, 10, 26, 6, 22, 14, 30,
};
static const uint32_t g_cfi_cw[3] = { 0x6DB6DB6DU, 0xB6DB6DB6U, 0xDB6DB6DBU };

static double rand_u(uint64_t *seed)
{
	*seed = *seed * 6364136223846793005ULL + 1442695040888963407ULL;
	return (double)((*seed >> 11) & ((1ULL << 53) - 1)) / (double)(1ULL << 53);
}

static float rand_gauss(uint64_t *seed)
{
	const double u1 = fmax(rand_u(seed), 1e-12);
	const double u2 = rand_u(seed);
	return (float)(sqrt(-2.0 * log(u1)) * cos(T_TWO_PI * u2));
}

static int fft_bin(int k_log, int nprb)
{
	const int h = 6 * nprb;
	return (k_log < h) ? (NOVSA_NFFT - h + k_log) : (1 + k_log - h);
}

static void synth_crs(int sf, int l, int port, int pci, int nprb,
		      float grid_r[4][NOVSA_SYMS][NOVSA_MAX_SC],
		      float grid_i[4][NOVSA_SYMS][NOVSA_MAX_SC])
{
	const int ns = 2 * sf + (l / 7), ls = l % 7;
	const uint32_t c_init = 1024U * (uint32_t)(7 * (ns + 1) + ls + 1) *
				(uint32_t)(2 * pci + 1) + (uint32_t)(2 * pci + 1);
	uint32_t x1 = 0U, x2 = 0U;
	novsa_gold_init(c_init, &x1, &x2);
	for (int i = 0; i < 2 * (110 - nprb); i++) (void)novsa_gold_bit(&x1, &x2);
	int v = 0;
	if (port == 0) v = (ls == 0) ? 0 : 3;
	else if (port == 1) v = (ls == 0) ? 3 : 0;
	else if (port == 2) v = (ns & 1) ? 3 : 0;
	else v = (ns & 1) ? 0 : 3;
	const int sh = (v + (pci % 6)) % 6;
	for (int m = 0; m < 2 * nprb; m++) {
		const float rr = novsa_gold_bit(&x1, &x2) ? -T_SQRT1_2 : T_SQRT1_2;
		const float ri = novsa_gold_bit(&x1, &x2) ? -T_SQRT1_2 : T_SQRT1_2;
		grid_r[port][l][6 * m + sh] = rr;
		grid_i[port][l][6 * m + sh] = ri;
	}
}

static void map_sfbc_pair(int ports, bool even_pair, float x0r, float x0i, float x1r, float x1i,
			  float grid_r[4][NOVSA_SYMS][NOVSA_MAX_SC],
			  float grid_i[4][NOVSA_SYMS][NOVSA_MAX_SC],
			  int l, int ka, int kb)
{
	if (ports <= 1) {
		grid_r[0][l][ka] = x0r; grid_i[0][l][ka] = x0i;
		grid_r[0][l][kb] = x1r; grid_i[0][l][kb] = x1i;
		return;
	}
	const int ia = (ports >= 4 && !even_pair) ? 1 : 0;
	const int ib = (ports >= 4) ? (even_pair ? 2 : 3) : 1;
	grid_r[ia][l][ka] = T_SQRT1_2 * x0r; grid_i[ia][l][ka] = T_SQRT1_2 * x0i;
	grid_r[ia][l][kb] = T_SQRT1_2 * x1r; grid_i[ia][l][kb] = T_SQRT1_2 * x1i;
	grid_r[ib][l][ka] = -T_SQRT1_2 * x1r; grid_i[ib][l][ka] = T_SQRT1_2 * x1i;
	grid_r[ib][l][kb] = T_SQRT1_2 * x0r; grid_i[ib][l][kb] = -T_SQRT1_2 * x0i;
}

static void reg_scs(int kb, int l, int ports, int pci, int ok[4])
{
	if (!(l == 0 || (l == 1 && ports >= 4))) {
		for (int i = 0; i < 4; i++) ok[i] = kb + i;
		return;
	}
	const int vs3 = pci % 3;
	int n = 0;
	for (int d = 0; d < 6 && n < 4; d++) if ((d % 3) != vs3) ok[n++] = kb + d;
}

static void synth_ctrl_plane(const novsa_cell_t *cell, int sf, int cfi, int n_phich,
			     bool add_si, bool add_p,
			     float grid_r[4][NOVSA_SYMS][NOVSA_MAX_SC],
			     float grid_i[4][NOVSA_SYMS][NOVSA_MAX_SC])
{
	uint8_t used[3][300];
	memset(used, 0, sizeof(used));
	const int nprb = cell->nprb, n_sc = 12 * nprb;
	const int n_ctrl = (nprb <= 10) ? (cfi + 1) : cfi;
	/* PCFICH */
	uint32_t x1 = 0U, x2 = 0U;
	novsa_gold_init((uint32_t)(((sf + 1) * (2 * cell->pci + 1)) << 9) + (uint32_t)cell->pci, &x1, &x2);
	const int k_bar = 6 * (cell->pci % (2 * nprb));
	for (int i = 0; i < 4; i++) {
		const int ki = (k_bar + ((i * nprb) / 2) * 6) % n_sc;
		used[0][ki / 6] = 1U;
		int rk[4]; reg_scs(ki, 0, cell->ports, cell->pci, rk);
		float sr[4], si[4];
		for (int j = 0; j < 4; j++) {
			const int b0 = (int)((g_cfi_cw[cfi - 1] >> (31 - (8 * i + 2 * j))) & 1U);
			const int b1 = (int)((g_cfi_cw[cfi - 1] >> (31 - (8 * i + 2 * j + 1))) & 1U);
			const int g0 = b0 ^ (int)novsa_gold_bit(&x1, &x2);
			const int g1 = b1 ^ (int)novsa_gold_bit(&x1, &x2);
			sr[j] = g0 ? -T_SQRT1_2 : T_SQRT1_2;
			si[j] = g1 ? -T_SQRT1_2 : T_SQRT1_2;
		}
		map_sfbc_pair(cell->ports, true, sr[0], si[0], sr[1], si[1], grid_r, grid_i, 0, rk[0], rk[1]);
		map_sfbc_pair(cell->ports, false, sr[2], si[2], sr[3], si[3], grid_r, grid_i, 0, rk[2], rk[3]);
	}
	/* PHICH */
	static const int div_tab[4] = { 48, 16, 8, 4 };
	const int n_grp = (nprb + div_tab[cell->phich_res & 3] - 1) / div_tab[cell->phich_res & 3];
	const int n_l0 = 2 * nprb, n_av0 = n_l0 - 4;
	const int n_l1 = (cell->ports >= 4) ? (2 * nprb) : (3 * nprb);
	uint8_t free0[200]; int nf0 = 0;
	for (int r = 0; r < n_l0 && r < 200; r++) if (!used[0][r]) free0[nf0++] = (uint8_t)r;
	novsa_gold_init((uint32_t)(((sf + 1) * (2 * cell->pci + 1)) << 9) + (uint32_t)cell->pci, &x1, &x2);
	float sc[12]; for (int i = 0; i < 12; i++) sc[i] = novsa_gold_bit(&x1, &x2) ? -1.0f : 1.0f;
	static const float w4[4][4] = { {1,1,1,1},{1,-1,1,-1},{1,1,-1,-1},{1,-1,-1,1} };
	int injected = 0;
	for (int g = 0; g < n_grp; g++) {
		float cr[12] = {0}, ci[12] = {0};
		for (int s = 0; s < 4 && injected < n_phich; s++) {
			for (int i = 0; i < 12; i++) cr[i] += 1.0f * w4[s][i & 3] * sc[i];
			injected++;
			if (injected < n_phich) {
				for (int i = 0; i < 12; i++) ci[i] -= 1.0f * w4[s][i & 3] * sc[i];
				injected++;
			}
		}
		for (int t = 0; t < 3; t++) {
			const int l = (cell->phich_ext && t < n_ctrl) ? t : 0;
			const int n_li = (l == 0) ? n_av0 : n_l1;
			const int ni = ((cell->pci * n_li) / n_l0 + g + (t * n_li) / 3) % n_li;
			const int rg = (l == 0) ? (int)free0[ni % nf0] : ni;
			const int step = (l == 0 || (l == 1 && cell->ports >= 4)) ? 6 : 4;
			used[l][rg] = 1U;
			int rk[4]; reg_scs(rg * step, l, cell->ports, cell->pci, rk);
			map_sfbc_pair(cell->ports, true, cr[4*t], ci[4*t], cr[4*t+1], ci[4*t+1], grid_r, grid_i, l, rk[0], rk[1]);
			map_sfbc_pair(cell->ports, false, cr[4*t+2], ci[4*t+2], cr[4*t+3], ci[4*t+3], grid_r, grid_i, l, rk[2], rk[3]);
		}
	}
	/* Collect PDCCH REGs */
	uint16_t rk_all[NOVSA_MAX_REG]; uint8_t rl_all[NOVSA_MAX_REG];
	int nr = 0;
	for (int k = 0; k < n_sc; k++) {
		for (int l = 0; l < n_ctrl; l++) {
			const int step = (l == 0 || (l == 1 && cell->ports >= 4)) ? 6 : 4;
			if ((k % step) != 0) continue;
			if (used[l][k / step]) continue;
			rk_all[nr] = (uint16_t)k; rl_all[nr] = (uint8_t)l; nr++;
		}
	}
	const int n_cce = nr / 9;
	int in_i[NOVSA_MAX_REG], log_i[NOVSA_MAX_REG];
	for (int i = 0; i < nr; i++) in_i[i] = i;
	novsa_pdcch_deinterleave(in_i, nr, cell->pci, log_i);
	uint8_t pdcch_bits[NOVSA_MAX_CCE * 72];
	uint8_t pdcch_on[NOVSA_MAX_CCE];
	memset(pdcch_bits, 0, sizeof(pdcch_bits));
	memset(pdcch_on, 0, sizeof(pdcch_on));
	if (add_si) {
		const int fmt = (cell->ports >= 4) ? 1 : 0;
		const int al = (cell->ports >= 4) ? 8 : 4;
		const int a_len = novsa_dci_payload_len(nprb, cell->tdd, fmt);
		uint8_t bits[64] = {0}, d0[64], d1[64], d2[64];
		bits[0] = 1; bits[a_len - 3] = 1; bits[a_len - 1] = 1;
		const uint16_t crc = (uint16_t)(novsa_crc16_ccitt(bits, a_len) ^ 0xFFFFU);
		for (int i = 0; i < 16; i++) bits[a_len + i] = (uint8_t)((crc >> (15 - i)) & 1U);
		novsa_conv_encode_tb(bits, a_len + 16, d0, d1, d2);
		novsa_rate_match_cc(d0, d1, d2, a_len + 16, al * 72, &pdcch_bits[0]);
		for (int c = 0; c < al; c++) pdcch_on[c] = 1U;
	}
	if (add_p && n_cce >= 8) {
		const int a_len = novsa_dci_payload_len(nprb, cell->tdd, 1);
		uint8_t bits[64] = {0}, d0[64], d1[64], d2[64];
		bits[1] = 1; bits[4] = 1;
		const uint16_t crc = (uint16_t)(novsa_crc16_ccitt(bits, a_len) ^ 0xFFFEU);
		for (int i = 0; i < 16; i++) bits[a_len + i] = (uint8_t)((crc >> (15 - i)) & 1U);
		novsa_conv_encode_tb(bits, a_len + 16, d0, d1, d2);
		novsa_rate_match_cc(d0, d1, d2, a_len + 16, 4 * 72, &pdcch_bits[4 * 72]);
		for (int c = 4; c < 8; c++) pdcch_on[c] = 1U;
	}
	novsa_gold_init((uint32_t)((sf << 9) + cell->pci), &x1, &x2);
	for (int c = 0; c < n_cce; c++) {
		for (int q = 0; q < 9; q++) {
			const int gi = 9 * c + q;
			const int l = rl_all[log_i[gi]];
			int rk[4]; reg_scs(rk_all[log_i[gi]], l, cell->ports, cell->pci, rk);
			float sr[4], si[4];
			for (int j = 0; j < 4; j++) {
				const uint8_t g0 = novsa_gold_bit(&x1, &x2);
				const uint8_t g1 = novsa_gold_bit(&x1, &x2);
				const uint8_t b0 = pdcch_bits[72 * c + 8 * q + 2 * j];
				const uint8_t b1 = pdcch_bits[72 * c + 8 * q + 2 * j + 1];
				sr[j] = pdcch_on[c] ? ((b0 ^ g0) ? -T_SQRT1_2 : T_SQRT1_2) : 0.0f;
				si[j] = pdcch_on[c] ? ((b1 ^ g1) ? -T_SQRT1_2 : T_SQRT1_2) : 0.0f;
			}
			if (pdcch_on[c]) {
				map_sfbc_pair(cell->ports, true, sr[0], si[0], sr[1], si[1], grid_r, grid_i, l, rk[0], rk[1]);
				map_sfbc_pair(cell->ports, false, sr[2], si[2], sr[3], si[3], grid_r, grid_i, l, rk[2], rk[3]);
			}
		}
	}
}

static void qam_sym(uint64_t *seed, int mod, float *re, float *im)
{
	const int half = (mod == 1) ? 1 : (mod == 2) ? 2 : (mod == 3) ? 4 : 8;
	const float st = (mod == 1) ? T_SQRT1_2 : (mod == 2) ? (1.0f / sqrtf(10.0f))
			 : (mod == 3) ? (1.0f / sqrtf(42.0f)) : (1.0f / sqrtf(170.0f));
	const int ir = (int)(rand_u(seed) * (double)(2 * half)) * 2 - (2 * half - 1);
	const int ii = (int)(rand_u(seed) * (double)(2 * half)) * 2 - (2 * half - 1);
	*re = (float)ir * st;
	*im = (float)ii * st;
}

static bool is_crs_re_t(int l, int k, int ports, int pci)
{
	const int vs = pci % 6;
	if (l == 0 || l == 4 || l == 7 || l == 11) {
		return ((k - vs) % 6 + 6) % 6 == 0 || ((k - (vs + 3)) % 6 + 6) % 6 == 0;
	}
	if (ports >= 4 && (l == 1 || l == 8)) {
		return ((k - vs) % 6 + 6) % 6 == 0 || ((k - (vs + 3)) % 6 + 6) % 6 == 0;
	}
	return false;
}

static void synth_subframe_40m(const novsa_cell_t *cell, int sf, int cfi, int n_phich,
			       bool add_si, bool add_p, const uint8_t prb_mod[NOVSA_MAX_PRB],
			       const int prb_cb[NOVSA_MAX_PRB], float rho_ba_lin,
			       float snr_db, float cfo_hz, int lead_40m,
			       const float h_port[4][2], int16_t *iq40, int n_samp,
			       uint64_t *seed)
{
	static float gr[4][NOVSA_SYMS][NOVSA_MAX_SC], gi[4][NOVSA_SYMS][NOVSA_MAX_SC];
	memset(gr, 0, sizeof(gr)); memset(gi, 0, sizeof(gi));
	static const int l01[4] = { 0, 4, 7, 11 }, l23[2] = { 1, 8 };
	for (int s = 0; s < 4; s++) {
		synth_crs(sf, l01[s], 0, cell->pci, cell->nprb, gr, gi);
		if (cell->ports >= 2) synth_crs(sf, l01[s], 1, cell->pci, cell->nprb, gr, gi);
	}
	if (cell->ports >= 4) {
		for (int s = 0; s < 2; s++) {
			synth_crs(sf, l23[s], 2, cell->pci, cell->nprb, gr, gi);
			synth_crs(sf, l23[s], 3, cell->pci, cell->nprb, gr, gi);
		}
	}
	synth_ctrl_plane(cell, sf, cfi, n_phich, add_si, add_p, gr, gi);
	const int n_ctrl = (cell->nprb <= 10) ? (cfi + 1) : cfi;
	static const float wr[4] = { 1, -1, 0, 0 }, wi[4] = { 0, 0, 1, -1 };
	for (int rb = 0; rb < cell->nprb; rb++) {
		const int m = prb_mod[rb];
		if (m == 0) continue;
		const int cb = prb_cb ? prb_cb[rb] : -1;
		for (int l = n_ctrl; l < NOVSA_SYMS; l++) {
			const float amp = (l == 4 || l == 7 || l == 11) ? rho_ba_lin : 1.0f;
			int ks[12], nk = 0;
			for (int s = 0; s < 12; s++) {
				const int k = 12 * rb + s;
				if (!is_crs_re_t(l, k, cell->ports, cell->pci)) ks[nk++] = k;
			}
			if (m == 5) { /* 2x2 Rank-2 independent streams */
				for (int i = 0; i < nk; i++) {
					float x0r, x0i, x1r, x1i;
					qam_sym(seed, (rb & 1) ? 2 : 1, &x0r, &x0i);
					qam_sym(seed, (rb & 1) ? 2 : 1, &x1r, &x1i);
					gr[0][l][ks[i]] = amp * T_SQRT1_2 * x0r; gi[0][l][ks[i]] = amp * T_SQRT1_2 * x0i;
					gr[1][l][ks[i]] = amp * T_SQRT1_2 * x1r; gi[1][l][ks[i]] = amp * T_SQRT1_2 * x1i;
				}
			} else if (cb >= 0) { /* TM4 R1 codebook */
				for (int i = 0; i < nk; i++) {
					float xr, xi; qam_sym(seed, m, &xr, &xi);
					gr[0][l][ks[i]] = amp * T_SQRT1_2 * xr;
					gi[0][l][ks[i]] = amp * T_SQRT1_2 * xi;
					gr[1][l][ks[i]] = amp * T_SQRT1_2 * (wr[cb] * xr - wi[cb] * xi);
					gi[1][l][ks[i]] = amp * T_SQRT1_2 * (wr[cb] * xi + wi[cb] * xr);
				}
			} else {
				for (int i = 0; i + 1 < nk; i += 2) {
					float x0r, x0i, x1r, x1i;
					qam_sym(seed, m, &x0r, &x0i);
					qam_sym(seed, m, &x1r, &x1i);
					map_sfbc_pair(cell->ports, ((i / 2) & 1) == 0,
						      amp * x0r, amp * x0i, amp * x1r, amp * x1i,
						      gr, gi, l, ks[i], ks[i + 1]);
				}
			}
		}
	}
	/* OFDM modulate at 30.72 MS/s then linearly interpolate to 40 MS/s with CFO + AWGN. */
	static float td_r[30720], td_i[30720], fft[2 * NOVSA_NFFT];
	static const int cps[NOVSA_SYMS] = { 160,144,144,144,144,144,144,160,144,144,144,144,144,144 };
	int off = 0;
	for (int l = 0; l < NOVSA_SYMS; l++) {
		memset(fft, 0, sizeof(fft));
		for (int k = 0; k < 12 * cell->nprb; k++) {
			float sr = 0.0f, si = 0.0f;
			for (int p = 0; p < cell->ports; p++) {
				sr += gr[p][l][k] * h_port[p][0] - gi[p][l][k] * h_port[p][1];
				si += gr[p][l][k] * h_port[p][1] + gi[p][l][k] * h_port[p][0];
			}
			const int b = fft_bin(k, cell->nprb);
			fft[2 * b] = sr; fft[2 * b + 1] = si;
		}
		novsa_fft_radix2(fft, NOVSA_NFFT, 1);
		const float inv = 1.0f / sqrtf((float)NOVSA_NFFT);
		for (int i = 0; i < cps[l]; i++) {
			const int idx = NOVSA_NFFT - cps[l] + i;
			td_r[off + i] = fft[2 * idx] * inv;
			td_i[off + i] = fft[2 * idx + 1] * inv;
		}
		for (int i = 0; i < NOVSA_NFFT; i++) {
			td_r[off + cps[l] + i] = fft[2 * i] * inv;
			td_i[off + cps[l] + i] = fft[2 * i + 1] * inv;
		}
		off += cps[l] + NOVSA_NFFT;
	}
	const float noise_std = sqrtf(0.5f * ((float)(12 * cell->nprb) / (float)NOVSA_NFFT) *
				      powf(10.0f, -snr_db / 10.0f));
	const float gain = 1800.0f;
	for (int s = 0; s < n_samp; s++) {
		const double pos30 = ((double)(s - lead_40m)) * (NOVSA_FS_30M / NOVSA_FS_40M);
		float ar = 0.0f, ai = 0.0f;
		if (pos30 >= 0.0 && pos30 < 30719.0) {
			const int i0 = (int)floor(pos30);
			const float f = (float)(pos30 - (double)i0);
			ar = td_r[i0] + f * (td_r[i0 + 1] - td_r[i0]);
			ai = td_i[i0] + f * (td_i[i0 + 1] - td_i[i0]);
		}
		const double ph = T_TWO_PI * (double)cfo_hz * (double)s / NOVSA_FS_40M;
		const float cr = (float)cos(ph), ci = (float)sin(ph);
		const float rr = ar * cr - ai * ci + noise_std * rand_gauss(seed);
		const float ri = ar * ci + ai * cr + noise_std * rand_gauss(seed);
		iq40[2 * s] = (int16_t)lrintf(rr * gain);
		iq40[2 * s + 1] = (int16_t)lrintf(ri * gain);
	}
}

static uint32_t pack10(int16_t ii, int16_t qq)
{
	return (((uint32_t)ii & 0x3FFU) << 10) | ((uint32_t)qq & 0x3FFU);
}

static void synth_sync_16m(int pci, bool tdd, int nprb, int ports, int sfn,
			   int phich_ext, int phich_res, float cfo_hz,
			   uint32_t *words, int n_words)
{
	static float gr[4][NOVSA_SYMS][72], gi[4][NOVSA_SYMS][72];
	memset(gr, 0, sizeof(gr)); memset(gi, 0, sizeof(gi));
	const int nid2 = pci % 3, nid1 = pci / 3;
	static const int roots[3] = { 25, 29, 34 };
	const int l_pss = tdd ? 2 : 6, l_sss = tdd ? 13 : 5;
	/* PSS (62 tones around DC inside 72-tone central 6 PRBs -> offset 5..66). */
	for (int k = 0; k < 62; k++) {
		const int e = (k < 31) ? (k * (k + 1)) : ((k + 1) * (k + 2));
		const float a = -(float)T_PI * (float)((roots[nid2] * e) % 126) / 63.0f;
		gr[0][l_pss][5 + k] = cosf(a); gi[0][l_pss][5 + k] = sinf(a);
	}
	/* SSS sf=0 */
	uint8_t xs[31] = {0,0,0,0,1}, xc[31] = {0,0,0,0,1}, xz[31] = {0,0,0,0,1};
	for (int i = 0; i < 26; i++) {
		xs[i+5] = (uint8_t)((xs[i+2]+xs[i])&1U);
		xc[i+5] = (uint8_t)((xc[i+3]+xc[i])&1U);
		xz[i+5] = (uint8_t)((xz[i+4]+xz[i+2]+xz[i+1]+xz[i])&1U);
	}
	const int q1 = nid1 / 30, q = (nid1 + q1 * (q1 + 1) / 2) / 30;
	const int mv = nid1 + q * (q + 1) / 2, m0 = mv % 31, m1 = (m0 + mv / 31 + 1) % 31;
	for (int k = 0; k < 31; k++) {
		const int s0 = 1 - 2 * xs[(k + m0) % 31], s1 = 1 - 2 * xs[(k + m1) % 31];
		const int c0 = 1 - 2 * xc[(k + nid2) % 31], c1 = 1 - 2 * xc[(k + nid2 + 3) % 31];
		const int z0 = 1 - 2 * xz[(k + (m0 & 7)) % 31];
		gr[0][l_sss][5 + 2 * k] = (float)(s0 * c0);
		gr[0][l_sss][5 + 2 * k + 1] = (float)(s1 * c1 * z0);
	}
	/* CRS on SF0 slot 1 (l=7,8) + PBCH (l=7..10) */
	for (int p = 0; p < ports; p++) {
		const int lp = (p >= 2) ? 8 : 7;
		const uint32_t ci = 1024U * (7U * 2U + (uint32_t)(lp - 7) + 1U) * (uint32_t)(2 * pci + 1) + (uint32_t)(2 * pci + 1);
		uint32_t x1 = 0U, x2 = 0U; novsa_gold_init(ci, &x1, &x2);
		for (int i = 0; i < 208; i++) (void)novsa_gold_bit(&x1, &x2);
		const int v = (p == 0) ? 0 : (p == 1) ? 3 : (p == 2) ? 3 : 0;
		const int sh = (v + (pci % 6)) % 6;
		for (int m = 0; m < 12; m++) {
			gr[p][lp][6 * m + sh] = novsa_gold_bit(&x1, &x2) ? -T_SQRT1_2 : T_SQRT1_2;
			gi[p][lp][6 * m + sh] = novsa_gold_bit(&x1, &x2) ? -T_SQRT1_2 : T_SQRT1_2;
		}
	}
	static const int bws[6] = { 6, 15, 25, 50, 75, 100 };
	int bw3 = 5; for (int i = 0; i < 6; i++) if (bws[i] == nprb) bw3 = i;
	uint32_t mib = ((uint32_t)bw3 << 21) | ((uint32_t)phich_ext << 20) |
		       ((uint32_t)phich_res << 18) | ((uint32_t)(sfn >> 2) << 10);
	uint8_t bits[40] = {0}, d0[40], d1[40], d2[40], e480[480];
	for (int i = 0; i < 24; i++) bits[i] = (uint8_t)((mib >> (23 - i)) & 1U);
	const uint16_t mask = (ports == 1) ? 0x0000U : (ports == 2) ? 0xFFFFU : 0x5555U;
	const uint16_t crc = (uint16_t)(novsa_crc16_ccitt(bits, 24) ^ mask);
	for (int i = 0; i < 16; i++) bits[24 + i] = (uint8_t)((crc >> (15 - i)) & 1U);
	novsa_conv_encode_tb(bits, 40, d0, d1, d2);
	novsa_rate_match_cc(d0, d1, d2, 40, 480, e480);
	uint32_t x1 = 0U, x2 = 0U; novsa_gold_init((uint32_t)pci, &x1, &x2);
	for (int seg = 0; seg < (sfn & 3); seg++) for (int i = 0; i < 480; i++) (void)novsa_gold_bit(&x1, &x2);
	float sr[240], si[240];
	for (int j = 0; j < 240; j++) {
		const uint8_t b0 = (uint8_t)(e480[2 * j] ^ novsa_gold_bit(&x1, &x2));
		const uint8_t b1 = (uint8_t)(e480[2 * j + 1] ^ novsa_gold_bit(&x1, &x2));
		sr[j] = b0 ? -T_SQRT1_2 : T_SQRT1_2; si[j] = b1 ? -T_SQRT1_2 : T_SQRT1_2;
	}
	const int vs3 = (pci % 6) % 3;
	int m = 0;
	for (int l = 7; l <= 10; l++) {
		int k = 0;
		for (int pair = 0; pair < 36 && k < 72 && m + 1 < 240; pair++) {
			int ks[2], nk = 0;
			for (int g = 0; g < 6 && k < 72 && nk < 2; g++, k++) {
				if (l < 9 && (k % 3) == vs3) continue;
				ks[nk++] = k;
			}
			if (nk < 2) break;
			const int odd = (m / 2) & 1;
			const int ia = (ports >= 4 && odd) ? 1 : 0;
			const int ib = (ports >= 4) ? (odd ? 3 : 2) : 1;
			if (ports <= 1) {
				gr[0][l][ks[0]] = sr[m]; gi[0][l][ks[0]] = si[m];
				gr[0][l][ks[1]] = sr[m+1]; gi[0][l][ks[1]] = si[m+1];
			} else {
				gr[ia][l][ks[0]] = T_SQRT1_2 * sr[m]; gi[ia][l][ks[0]] = T_SQRT1_2 * si[m];
				gr[ia][l][ks[1]] = T_SQRT1_2 * sr[m+1]; gi[ia][l][ks[1]] = T_SQRT1_2 * si[m+1];
				gr[ib][l][ks[0]] = -T_SQRT1_2 * sr[m+1]; gi[ib][l][ks[0]] = T_SQRT1_2 * si[m+1];
				gr[ib][l][ks[1]] = T_SQRT1_2 * sr[m]; gi[ib][l][ks[1]] = -T_SQRT1_2 * si[m];
			}
			m += 2;
		}
	}
	/* Modulate 1.5 ms (or 2 ms for TDD) at 30.72 MS/s into 16 MS/s words with SF0 starting at 4000. */
	static float td_r[46080], td_i[46080], fft[2 * 2048];
	memset(td_r, 0, sizeof(td_r)); memset(td_i, 0, sizeof(td_i));
	static const int cps[NOVSA_SYMS] = { 160,144,144,144,144,144,144,160,144,144,144,144,144,144 };
	const int total_syms = tdd ? 17 : 14;
	int off = 0;
	for (int s = 0; s < total_syms; s++) {
		memset(fft, 0, sizeof(fft));
		const int l = (s < 14) ? s : (s - 14);
		if (s < 14 || (tdd && s == 16)) {
			const int src_l = (s == 16) ? 2 : l;
			for (int k = 0; k < 72; k++) {
				float ar = 0.0f, ai = 0.0f;
				if (s == 16) { ar = gr[0][src_l][k]; ai = gi[0][src_l][k]; }
				else if (!(tdd && l == 2)) {
					for (int p = 0; p < ports; p++) {
						const float hr = (p == 0) ? 1.0f : (p == 1) ? 0.8f : (p == 2) ? 0.6f : -0.7f;
						const float hi = (p == 0) ? 0.0f : (p == 1) ? 0.3f : (p == 2) ? -0.4f : 0.2f;
						ar += gr[p][l][k] * hr - gi[p][l][k] * hi;
						ai += gr[p][l][k] * hi + gi[p][l][k] * hr;
					}
				}
				const int b = (k < 36) ? (2048 - 36 + k) : (1 + k - 36);
				fft[2 * b] = ar; fft[2 * b + 1] = ai;
			}
		}
		novsa_fft_radix2(fft, 2048, 1);
		const float inv = 1.0f / sqrtf(2048.0f);
		const int cp = cps[l];
		for (int i = 0; i < cp; i++) {
			td_r[off + i] = fft[2 * (2048 - cp + i)] * inv;
			td_i[off + i] = fft[2 * (2048 - cp + i) + 1] * inv;
		}
		for (int i = 0; i < 2048; i++) {
			td_r[off + cp + i] = fft[2 * i] * inv;
			td_i[off + cp + i] = fft[2 * i + 1] * inv;
		}
		off += cp + 2048;
	}
	const int sf0_16m = 4000;
	for (int s = 0; s < n_words; s++) {
		const double p30 = (double)(s - sf0_16m) * (NOVSA_FS_30M / NOVSA_FS_16M);
		float ar = 0.0f, ai = 0.0f;
		if (p30 >= 0.0 && p30 < (double)(off - 2)) {
			const int i0 = (int)floor(p30);
			const float f = (float)(p30 - (double)i0);
			ar = td_r[i0] + f * (td_r[i0 + 1] - td_r[i0]);
			ai = td_i[i0] + f * (td_i[i0 + 1] - td_i[i0]);
		}
		const double ph = T_TWO_PI * (double)cfo_hz * (double)s / NOVSA_FS_16M;
		const float cr = (float)cos(ph), ci = (float)sin(ph);
		words[s] = pack10((int16_t)lrintf((ar * cr - ai * ci) * 900.0f),
				  (int16_t)lrintf((ar * ci + ai * cr) * 900.0f));
	}
}

static novsa_ws_t g_ws;
static novsa_sf_res_t g_res;
static int16_t g_iq40[2 * NOVSA_SPAN_40M];
static uint32_t g_words[46080];

static void test1_resampler_and_fft(void)
{
	novsa_ws_init(&g_ws);
	/* 2048-pt FFT round-trip */
	static float orig[2 * 2048];
	uint64_t seed = 1234ULL;
	for (int i = 0; i < 4096; i++) orig[i] = g_ws.fft_buf[i] = (float)(rand_u(&seed) - 0.5);
	novsa_fft_radix2(g_ws.fft_buf, 2048, -1);
	novsa_fft_radix2(g_ws.fft_buf, 2048, 1);
	float max_err = 0.0f;
	for (int i = 0; i < 4096; i++) {
		const float e = fabsf(g_ws.fft_buf[i] / 2048.0f - orig[i]);
		if (e > max_err) max_err = e;
	}
	assert(max_err < 1e-5f);
	/* 8-tap Kaiser 40->30.72 MS/s edge tone at +9.0 MHz */
	for (int s = 0; s < 4096; s++) {
		const double a = T_TWO_PI * 9.0e6 * (double)s / NOVSA_FS_40M;
		g_iq40[2 * s] = (int16_t)llrint(10000.0 * cos(a));
		g_iq40[2 * s + 1] = (int16_t)llrint(10000.0 * sin(a));
	}
	novsa_resample_sym_40m(g_iq40, 4096, 100.0, 0.0f, &g_ws, g_ws.fft_buf);
	float es = 0.0f, ps = 0.0f;
	for (int m = 0; m < 2048; m++) {
		const double a = T_TWO_PI * 9.0e6 * (100.0 + (double)m * (NOVSA_FS_40M / NOVSA_FS_30M)) / NOVSA_FS_40M;
		const float er = g_ws.fft_buf[2 * m] - 10000.0f * (float)cos(a);
		const float ei = g_ws.fft_buf[2 * m + 1] - 10000.0f * (float)sin(a);
		es += er * er + ei * ei;
		ps += 10000.0f * 10000.0f;
	}
	const float evm = 100.0f * sqrtf(es / ps);
	assert(evm < 0.5f);
	printf("TEST 1 PASS (resampler_and_fft): fft_err=%.2e edge9MHz_evm=%.3f%%\n", max_err, evm);
}

static void test2_full_20mhz_2port_sfbc(void)
{
	const novsa_cell_t cell = { .ok = true, .mib_ok = true, .tdd = false, .pci = 156,
				    .nprb = 100, .ports = 2, .phich_ext = 0, .phich_res = 1, .cfo_hz = 1000.0f };
	uint8_t mods[NOVSA_MAX_PRB];
	for (int rb = 0; rb < 100; rb++) mods[rb] = (uint8_t)(rb % 5); /* 20 each: IDLE,QPSK,16,64,256 */
	const float hp[4][2] = { { 1.0f, 0.0f }, { 0.6f, 0.5f }, { 0, 0 }, { 0, 0 } };
	uint64_t seed = 42ULL;
	synth_subframe_40m(&cell, 5, 2, 3, true, true, mods, NULL, 1.0f, 32.0f, 1200.0f, 1618, hp, g_iq40, NOVSA_SPAN_40M, &seed);
	assert(novsa_analyze_subframe_40m(&g_ws, g_iq40, NOVSA_SPAN_40M, &cell, 5, 1600.0, &g_res) == 0);
	int ok_prb = 0, si_ok = 0, p_ok = 0;
	for (int i = 0; i < g_res.ctrl.n_dci_hits; i++) {
		if (g_res.ctrl.dci_hits[i].rnti_kind == NOVSA_RNTI_SI) si_ok = 1;
		if (g_res.ctrl.dci_hits[i].rnti_kind == NOVSA_RNTI_PAGING) p_ok = 1;
	}
	for (int rb = 0; rb < 100; rb++) if (g_res.prb[rb].mod == mods[rb]) ok_prb++;
	printf("TEST 2 INFO: cfi=%u(ok=%d corr=%.2f) phich=%u cces=%u/%u si=%d p=%d prb=%d/100 sinr=%.1f cfo=%.0f evm=[%.2f,%.2f,%.2f,%.2f]\n",
	       g_res.ctrl.cfi, g_res.ctrl.ok, g_res.ctrl.corr, g_res.ctrl.phich_active,
	       g_res.ctrl.active_cces, g_res.ctrl.total_cces, si_ok, p_ok,
	       ok_prb, g_res.rs_sinr_db, g_res.cfo_total_hz,
	       g_res.best_evm_pct[1], g_res.best_evm_pct[2], g_res.best_evm_pct[3], g_res.best_evm_pct[4]);
	assert(g_res.ctrl.ok && g_res.ctrl.cfi == 2);
	assert(g_res.ctrl.phich_active == 3);
	assert(g_res.ctrl.active_cces == 8);
	assert(si_ok && p_ok);
	assert(ok_prb >= 95);
	printf("TEST 2 PASS (full_20mhz_2port_sfbc_vsa): %d/100 exact\n", ok_prb);
}

static void test3_fstd_4port_15mhz(void)
{
	const novsa_cell_t cell = { .ok = true, .mib_ok = true, .tdd = false, .pci = 94,
				    .nprb = 75, .ports = 4, .phich_ext = 0, .phich_res = 0, .cfo_hz = 0.0f };
	uint8_t mods[NOVSA_MAX_PRB] = {0};
	for (int rb = 0; rb < 75; rb++) mods[rb] = (uint8_t)((rb & 1) ? 3 : 2);
	const float hp[4][2] = { {1.0f,0.0f}, {0.5f,0.4f}, {0.7f,-0.3f}, {-0.4f,0.6f} };
	uint64_t seed = 99ULL;
	synth_subframe_40m(&cell, 4, 3, 2, true, false, mods, NULL, 1.0f, 30.0f, 300.0f, 1600, hp, g_iq40, NOVSA_SPAN_40M, &seed);
	assert(novsa_analyze_subframe_40m(&g_ws, g_iq40, NOVSA_SPAN_40M, &cell, 4, 1600.0, &g_res) == 0);
	int si_ok = 0, ok_prb = 0;
	for (int i = 0; i < g_res.ctrl.n_dci_hits; i++) if (g_res.ctrl.dci_hits[i].rnti_kind == NOVSA_RNTI_SI) si_ok = 1;
	for (int rb = 0; rb < 75; rb++) if (g_res.prb[rb].mod == mods[rb]) ok_prb++;
	printf("TEST 3 INFO: cfi=%u(ok=%d) si=%d prb=%d/75 sinr=%.1f\n", g_res.ctrl.cfi, g_res.ctrl.ok, si_ok, ok_prb, g_res.rs_sinr_db);
	assert(g_res.ctrl.ok && g_res.ctrl.cfi == 3 && si_ok && ok_prb >= 70);
	printf("TEST 3 PASS (fstd_4port_15mhz): %d/75 exact\n", ok_prb);
}

static void test4_tm4_codebook_and_pb(void)
{
	const novsa_cell_t cell = { .ok = true, .mib_ok = true, .tdd = false, .pci = 415,
				    .nprb = 100, .ports = 2, .phich_ext = 0, .phich_res = 1, .cfo_hz = 0.0f };
	uint8_t mods[NOVSA_MAX_PRB]; int cbs[NOVSA_MAX_PRB];
	for (int rb = 0; rb < 100; rb++) { mods[rb] = (uint8_t)((rb & 1) ? 3 : 2); cbs[rb] = rb % 4; }
	const float hp[4][2] = { {1.0f,0.0f}, {0.35f,0.55f}, {0,0}, {0,0} };
	uint64_t seed = 314ULL;
	synth_subframe_40m(&cell, 2, 1, 0, false, false, mods, cbs, sqrtf(0.75f), 30.0f, 0.0f, 1600, hp, g_iq40, NOVSA_SPAN_40M, &seed);
	assert(novsa_analyze_subframe_40m(&g_ws, g_iq40, NOVSA_SPAN_40M, &cell, 2, 1600.0, &g_res) == 0);
	int ok_m = 0, ok_cb = 0;
	for (int rb = 0; rb < 100; rb++) {
		if (g_res.prb[rb].mod == mods[rb]) ok_m++;
		if (g_res.prb[rb].tm == NOVSA_TM_TM4_R1 && g_res.prb[rb].codebook == cbs[rb]) ok_cb++;
	}
	printf("TEST 4 INFO: mod=%d/100 cb=%d/100 ba=%.2fdB\n", ok_m, ok_cb, g_res.prb[0].rho_b_over_a_db);
	assert(ok_m >= 95 && ok_cb >= 90);
	/* Frequency-selective 2-tap multipath check (0.35 * exp(-j*2*pi*f*350ns)). */
	static int16_t iq_mp[2 * NOVSA_SPAN_40M];
	const int d_mp = 14; /* 14 / 40 MHz = 350 ns */
	for (int s = 0; s < NOVSA_SPAN_40M; s++) {
		const float r0 = (float)g_iq40[2 * s], i0 = (float)g_iq40[2 * s + 1];
		const float r1 = (s >= d_mp) ? (float)g_iq40[2 * (s - d_mp)] : 0.0f;
		const float i1 = (s >= d_mp) ? (float)g_iq40[2 * (s - d_mp) + 1] : 0.0f;
		iq_mp[2 * s] = (int16_t)lrintf(r0 + 0.35f * r1);
		iq_mp[2 * s + 1] = (int16_t)lrintf(i0 + 0.35f * i1);
	}
	assert(novsa_analyze_subframe_40m(&g_ws, iq_mp, NOVSA_SPAN_40M, &cell, 2, 1600.0, &g_res) == 0);
	int mp_m = 0;
	for (int rb = 0; rb < 100; rb++) if (g_res.prb[rb].mod == mods[rb]) mp_m++;
	printf("TEST 4 MP (350ns tap): mod=%d/100 tau_rms=%.1fns sinr=%.1f\n", mp_m, g_res.tau_rms_ns, g_res.rs_sinr_db);
	assert(mp_m >= 90 && g_res.tau_rms_ns > 50.0f);
	printf("TEST 4 PASS (tm4_codebook_and_pb_offset_and_multipath)\n");
}

static void test5_anti_hallucination(void)
{
	const novsa_cell_t cell = { .ok = true, .mib_ok = true, .tdd = false, .pci = 193,
				    .nprb = 50, .ports = 2, .phich_ext = 0, .phich_res = 0, .cfo_hz = 0.0f };
	uint8_t mods[NOVSA_MAX_PRB] = {0};
	for (int rb = 0; rb < 25; rb++) mods[rb] = 5; /* Rank-2 */
	for (int rb = 25; rb < 50; rb++) mods[rb] = 0; /* AWGN/IDLE */
	const float hp[4][2] = { {1.0f,0.1f}, {0.2f,0.9f}, {0,0}, {0,0} };
	uint64_t seed = 777ULL;
	synth_subframe_40m(&cell, 3, 1, 0, false, false, mods, NULL, 1.0f, 28.0f, 0.0f, 1600, hp, g_iq40, NOVSA_SPAN_40M, &seed);
	assert(novsa_analyze_subframe_40m(&g_ws, g_iq40, NOVSA_SPAN_40M, &cell, 3, 1600.0, &g_res) == 0);
	int false_qam = 0;
	for (int rb = 0; rb < 50; rb++) {
		const uint8_t m = g_res.prb[rb].mod;
		if (m >= NOVSA_MOD_QPSK && m <= NOVSA_MOD_256QAM) false_qam++;
	}
	printf("TEST 5 INFO: false_qam=%d r2=%u idle=%u\n", false_qam,
	       g_res.mod_counts[NOVSA_MOD_MIMO_R2_UNK], g_res.mod_counts[NOVSA_MOD_IDLE]);
	assert(false_qam == 0 && g_res.mod_counts[NOVSA_MOD_IDLE] == 25);
	printf("TEST 5 PASS (anti_hallucination_mimo_r2_and_awgn)\n");
}

static void test6_sync_fdd_tdd_mib(void)
{
	novsa_cell_t c;
	synth_sync_16m(156, false, 100, 2, 128, 0, 1, 1500.0f, g_words, 26000);
	assert(novsa_sync_16m(g_words, 26000, &g_ws, &c) == 0);
	printf("TEST 6 FDD: pci=%d tdd=%d mib=%d nprb=%d ports=%d sfn=%d sf0=%.1f\n",
	       c.pci, c.tdd, c.mib_ok, c.nprb, c.ports, c.sfn, c.sf_start_16m);
	assert(c.ok && !c.tdd && c.pci == 156 && c.mib_ok && c.nprb == 100 && c.ports == 2 && c.sfn == 128);
	synth_sync_16m(415, true, 100, 4, 241, 1, 2, -1000.0f, g_words, 32000);
	assert(novsa_sync_16m(g_words, 32000, &g_ws, &c) == 0);
	printf("TEST 6 TDD: pci=%d tdd=%d mib=%d nprb=%d ports=%d sfn=%d sf0=%.1f\n",
	       c.pci, c.tdd, c.mib_ok, c.nprb, c.ports, c.sfn, c.sf_start_16m);
	assert(c.ok && c.tdd && c.pci == 415 && c.mib_ok && c.nprb == 100 && c.ports == 4 && c.sfn == 241);
	synth_sync_16m(193, false, 50, 1, 64, 0, 0, 500.0f, g_words, 26000);
	assert(novsa_sync_16m(g_words, 26000, &g_ws, &c) == 0);
	assert(c.ok && !c.tdd && c.pci == 193 && c.mib_ok && c.nprb == 50 && c.ports == 1 && c.sfn == 64);
	printf("TEST 6 PASS (sync_16m_fdd_tdd_1port_mib)\n");
}

static void test7_all_bws_and_interleaver(void)
{
	static const int bws[6] = { 6, 15, 25, 50, 75, 100 };
	for (int bi = 0; bi < 6; bi++) {
		const int m_quad = (bws[bi] * 8 < NOVSA_MAX_REG) ? (bws[bi] * 8) : 720;
		int a[NOVSA_MAX_REG], b[NOVSA_MAX_REG], c[NOVSA_MAX_REG];
		for (int i = 0; i < m_quad; i++) a[i] = i;
		novsa_pdcch_interleave(a, m_quad, 156 + bi, b);
		novsa_pdcch_deinterleave(b, m_quad, 156 + bi, c);
		for (int i = 0; i < m_quad; i++) assert(c[i] == a[i]);
	}
	/* Verify rate-match -> rate-dematch -> TB Viterbi across all 6 BWs. */
	for (int bi = 0; bi < 6; bi++) {
		const int a_len = novsa_dci_payload_len(bws[bi], false, 1);
		uint8_t bits[64] = {0}, dec[64], d0[64], d1[64], d2[64], e[288];
		float llr_e[288], llr_out[192];
		for (int i = 0; i < a_len; i++) bits[i] = (uint8_t)((i * 7 + bi) & 1);
		const uint16_t crc = novsa_crc16_ccitt(bits, a_len);
		for (int i = 0; i < 16; i++) bits[a_len + i] = (uint8_t)((crc >> (15 - i)) & 1U);
		novsa_conv_encode_tb(bits, a_len + 16, d0, d1, d2);
		novsa_rate_match_cc(d0, d1, d2, a_len + 16, 288, e);
		for (int i = 0; i < 288; i++) llr_e[i] = e[i] ? -1.0f : 1.0f;
		novsa_rate_dematch_cc(llr_e, 288, a_len + 16, llr_out);
		novsa_tb_viterbi(&g_ws, llr_out, a_len + 16, dec);
		assert(memcmp(bits, dec, (size_t)(a_len + 16)) == 0);
	}
	(void)g_perm32;
	printf("TEST 7 PASS (all_6_bandwidths_and_interleaver_bijection)\n");
}

static void test8_fault_injections(void)
{
	novsa_cell_t bad = { .ok = true, .nprb = 13, .pci = 156, .ports = 2 };
	assert(novsa_analyze_subframe_40m(NULL, g_iq40, NOVSA_SPAN_40M, &bad, 0, 1600.0, &g_res) == -1);
	assert(novsa_analyze_subframe_40m(&g_ws, g_iq40, 1000, &bad, 0, 1600.0, &g_res) == -1);
	assert(novsa_analyze_subframe_40m(&g_ws, g_iq40, NOVSA_SPAN_40M, &bad, 0, 1600.0, &g_res) == -1);
	/* Wrong PCI yields zero DCI hits and failed PCFICH. */
	const novsa_cell_t cell_tx = { .ok = true, .mib_ok = true, .tdd = false, .pci = 156,
				       .nprb = 100, .ports = 2, .phich_ext = 0, .phich_res = 1, .cfo_hz = 0.0f };
	const novsa_cell_t cell_rx = { .ok = true, .mib_ok = true, .tdd = false, .pci = 157,
				       .nprb = 100, .ports = 2, .phich_ext = 0, .phich_res = 1, .cfo_hz = 0.0f };
	uint8_t mods[NOVSA_MAX_PRB] = {0};
	const float hp[4][2] = { {1.0f,0.0f}, {0.5f,0.5f}, {0,0}, {0,0} };
	uint64_t seed = 555ULL;
	synth_subframe_40m(&cell_tx, 5, 2, 0, true, false, mods, NULL, 1.0f, 30.0f, 0.0f, 1600, hp, g_iq40, NOVSA_SPAN_40M, &seed);
	assert(novsa_analyze_subframe_40m(&g_ws, g_iq40, NOVSA_SPAN_40M, &cell_rx, 5, 1600.0, &g_res) == 0);
	assert(g_res.ctrl.n_dci_hits == 0);
	/* Wrong SF yields zero DCI hits. */
	assert(novsa_analyze_subframe_40m(&g_ws, g_iq40, NOVSA_SPAN_40M, &cell_tx, 4, 1600.0, &g_res) == 0);
	assert(g_res.ctrl.n_dci_hits == 0);
	/* Noise-only 16 MS/s yields no sync lock. */
	for (int i = 0; i < 24000; i++) g_words[i] = pack10((int16_t)(rand_gauss(&seed) * 40.0f), (int16_t)(rand_gauss(&seed) * 40.0f));
	novsa_cell_t nc;
	assert(novsa_sync_16m(g_words, 24000, &g_ws, &nc) == -1);
	printf("TEST 8 PASS (fault_injections_and_guards)\n");
}

static void t_turbo_encode_rm(const uint8_t *tb, int tbs_bits, int rv_idx, int e_len,
			      uint8_t *e_out)
{
	int k_cb = 0, f1 = 0, f2 = 0;
	assert(novsa_turbo_qpp_params(tbs_bits + 24, &k_cb, &f1, &f2) == 0);
	const int filler = k_cb - (tbs_bits + 24);
	uint8_t in[2240];
	memset(in, 0, (size_t)k_cb);
	memcpy(in + filler, tb, (size_t)tbs_bits);
	const uint32_t crc = novsa_crc24a(tb, tbs_bits);
	for (int i = 0; i < 24; i++) in[filler + tbs_bits + i] = (uint8_t)((crc >> (23 - i)) & 1U);
	uint8_t d0[2244], d1[2244], d2[2244];
	int r1[3] = {0}, r2[3] = {0};
	for (int i = 0; i < k_cb; i++) {
		const int b1 = in[i];
		const int fb1 = b1 ^ r1[2] ^ r1[1];
		d0[i] = (uint8_t)b1;
		d1[i] = (uint8_t)(r1[2] ^ r1[0] ^ fb1);
		r1[2] = r1[1]; r1[1] = r1[0]; r1[0] = fb1;
		const int pi = (int)(((long)f1 * i + (long)f2 * (long)i * i) % k_cb);
		const int b2 = in[pi];
		const int fb2 = b2 ^ r2[2] ^ r2[1];
		d2[i] = (uint8_t)(r2[2] ^ r2[0] ^ fb2);
		r2[2] = r2[1]; r2[1] = r2[0]; r2[0] = fb2;
	}
	uint8_t t1[6], t2[6];
	for (int j = 0; j < 3; j++) {
		const int b1 = r1[2] ^ r1[1];
		const int fb1 = b1 ^ r1[2] ^ r1[1];
		t1[2 * j] = (uint8_t)b1;
		t1[2 * j + 1] = (uint8_t)(r1[2] ^ r1[0] ^ fb1);
		r1[2] = r1[1]; r1[1] = r1[0]; r1[0] = fb1;
		const int b2 = r2[2] ^ r2[1];
		const int fb2 = b2 ^ r2[2] ^ r2[1];
		t2[2 * j] = (uint8_t)b2;
		t2[2 * j + 1] = (uint8_t)(r2[2] ^ r2[0] ^ fb2);
		r2[2] = r2[1]; r2[1] = r2[0]; r2[0] = fb2;
	}
	d0[k_cb] = t1[0]; d1[k_cb] = t1[1]; d2[k_cb] = t1[2];
	d0[k_cb+1] = t1[3]; d1[k_cb+1] = t1[4]; d2[k_cb+1] = t1[5];
	d0[k_cb+2] = t2[0]; d1[k_cb+2] = t2[1]; d2[k_cb+2] = t2[2];
	d0[k_cb+3] = t2[3]; d1[k_cb+3] = t2[4]; d2[k_cb+3] = t2[5];
	static const uint8_t rm_p[32] = {
		0, 16, 8, 24, 4, 20, 12, 28, 2, 18, 10, 26, 6, 22, 14, 30,
		1, 17, 9, 25, 5, 21, 13, 29, 3, 19, 11, 27, 7, 23, 15, 31,
	};
	const int d = k_cb + 4, rows = (d + 31) / 32, k_p = rows * 32, nd = k_p - d, n_cb = 3 * k_p;
	static int8_t w[3 * 2272];
	memset(w, -1, (size_t)n_cb);
	for (int k = 0; k < k_p; k++) {
		const int orig0 = (k % rows) * 32 + (int)rm_p[k / rows] - nd;
		if (orig0 >= filler && orig0 < d) { w[k] = (int8_t)d0[orig0]; w[k_p + 2*k] = (int8_t)d1[orig0]; }
		else if (orig0 >= 0 && orig0 < filler) { w[k] = -1; w[k_p + 2*k] = -1; }
		const int k2 = ((int)rm_p[k / rows] + 32 * (k % rows) + 1) % k_p - nd;
		if (k2 >= 0 && k2 < d) w[k_p + 2*k + 1] = (int8_t)d2[k2];
	}
	/* Filler in stream 0/1: note TS 36.212 sets filler=0 in turbo encoder, rate matcher drops them only if NULL. */
	for (int k = 0; k < k_p; k++) {
		const int orig0 = (k % rows) * 32 + (int)rm_p[k / rows] - nd;
		if (orig0 >= 0 && orig0 < filler) { w[k] = 0; w[k_p + 2*k] = (int8_t)d1[orig0]; }
	}
	const int k0 = rows * (2 * ((n_cb + 8 * rows - 1) / (8 * rows)) * (rv_idx & 3) + 2);
	int taken = 0, jp = k0 % n_cb;
	for (int it = 0; it < e_len * 3 + n_cb && taken < e_len; it++) {
		if (w[jp] >= 0) e_out[taken++] = (uint8_t)w[jp];
		jp = (jp + 1 == n_cb) ? 0 : (jp + 1);
	}
	assert(taken == e_len);
}

static void test9_turbo_crc24a_and_awgn(void)
{
	static const int tbs_list[8] = { 144, 208, 328, 488, 600, 1000, 1736, 2216 };
	uint64_t seed = 9001ULL;
	int ok_cnt = 0;
	for (int ti = 0; ti < 8; ti++) {
		const int tbs = tbs_list[ti];
		uint8_t tb[2216], e[6144], dec[2248];
		float llr[6144];
		for (int i = 0; i < tbs; i++) tb[i] = (uint8_t)(rand_u(&seed) >= 0.5);
		const int e_len = (tbs * 3 < 6000) ? (tbs * 3) : 6000;
		for (int rv = 0; rv < 4; rv++) {
			t_turbo_encode_rm(tb, tbs, rv, e_len, e);
			for (int i = 0; i < e_len; i++) llr[i] = (e[i] ? -2.0f : 2.0f) + rand_gauss(&seed) * 0.8f;
			int iters = 0;
			assert(novsa_turbo_decode(&g_ws, llr, e_len, tbs, rv, dec, &iters) == 0);
			assert(memcmp(tb, dec, (size_t)tbs) == 0);
			ok_cnt++;
		}
	}
	/* Corrupted CRC must be rejected. */
	uint8_t tb[208], e[1024], dec[240]; float llr[1024];
	for (int i = 0; i < 208; i++) tb[i] = (uint8_t)(i & 1);
	t_turbo_encode_rm(tb, 208, 0, 1024, e);
	e[10] ^= 1; e[50] ^= 1; e[100] ^= 1; e[200] ^= 1;
	for (int i = 0; i < 1024; i++) llr[i] = e[i] ? -0.5f : 0.5f;
	for (int i = 0; i < 400; i++) llr[i] = rand_gauss(&seed) * 2.0f;
	assert(novsa_turbo_decode(&g_ws, llr, 1024, 208, 0, dec, NULL) == -1);
	printf("TEST 9 PASS (turbo_crc24a_qpp_and_awgn): %d/32 (TBSxRV) exact + corruption rejected\n", ok_cnt);
}

static void t_pack_bits(uint8_t *dst, int *pos, uint32_t val, int len)
{
	for (int i = len - 1; i >= 0; i--) dst[(*pos)++] = (uint8_t)((val >> i) & 1U);
}

static int t_build_sib1_bits(uint8_t *tb, int tbs_bits, int band)
{
	memset(tb, 0, (size_t)tbs_bits);
	int pos = 0;
	t_pack_bits(tb, &pos, 1U, 2);   /* c1, SIB1 */
	t_pack_bits(tb, &pos, 0U, 3);   /* optionals */
	t_pack_bits(tb, &pos, 0U, 1);   /* csg=0 */
	t_pack_bits(tb, &pos, 0U, 3);   /* nplmn=1 */
	t_pack_bits(tb, &pos, 1U, 1);   /* mcc present */
	t_pack_bits(tb, &pos, 0x310U, 12); /* dummy test MCC */
	t_pack_bits(tb, &pos, 1U, 1);   /* 3-digit mnc */
	t_pack_bits(tb, &pos, 0x410U, 12); /* dummy test MNC */
	t_pack_bits(tb, &pos, 0U, 1);   /* reserved */
	t_pack_bits(tb, &pos, 0x1234U, 16); /* dummy TAC */
	t_pack_bits(tb, &pos, 0x0ABCDEFU, 28); /* dummy CellID */
	t_pack_bits(tb, &pos, 3U, 3);   /* not barred, reselect, csgInd */
	t_pack_bits(tb, &pos, 0U, 1);   /* q-RxLevMinOffset absent */
	t_pack_bits(tb, &pos, 10U, 6);  /* q-RxLevMin */
	t_pack_bits(tb, &pos, (uint32_t)(band - 1), 6); /* freqBandIndicator */
	return pos;
}

static void t_inject_dci_and_pdsch(const novsa_cell_t *cell, int sf, int cfi, int fmt,
				   int tbs_bits, int band, float gr[4][NOVSA_SYMS][NOVSA_MAX_SC],
				   float gi[4][NOVSA_SYMS][NOVSA_MAX_SC])
{
	/* Build minimal DCI 1A (localized, rb=0, len=3, mcs=5, tpc=1 -> 3PRB TBS=224) or DCI 1C (gap=0, rb=0, len=4, mcs=7 -> TBS=208). */
	const int nprb = cell->nprb, n_sc = 12 * nprb;
	uint8_t used[3][NOVSA_MAX_SC / 4]; memset(used, 0, sizeof(used));
	const int k_bar = 6 * (cell->pci % (2 * nprb));
	for (int i = 0; i < 4; i++) used[0][((k_bar + ((i * nprb) / 2) * 6) % n_sc) / 6] = 1U;
	static const int div_tab[4] = { 48, 16, 8, 4 };
	const int d_ph = div_tab[cell->phich_res & 3];
	const int n_grp = (nprb + d_ph - 1) / d_ph;
	const int n_l0 = 2 * nprb, n_av0 = n_l0 - 4;
	const int n_l1 = (cell->ports >= 4) ? (2 * nprb) : (3 * nprb);
	uint8_t free0[200]; int nf0 = 0;
	for (int r = 0; r < n_l0; r++) if (!used[0][r]) free0[nf0++] = (uint8_t)r;
	for (int g = 0; g < n_grp; g++) {
		for (int t = 0; t < 3; t++) {
			const int l = (cell->phich_ext && t < cfi) ? t : 0;
			const int n_li = (l == 0) ? n_av0 : n_l1;
			const int ni = ((cell->pci * n_li) / n_l0 + g + (t * n_li) / 3) % n_li;
			const int rg = (l == 0) ? (int)free0[ni % nf0] : ni;
			used[l][rg] = 1U;
		}
	}
	uint16_t rk_all[NOVSA_MAX_REG]; uint8_t rl_all[NOVSA_MAX_REG]; int nr = 0;
	for (int k = 0; k < n_sc; k++) {
		for (int l = 0; l < cfi; l++) {
			const int step = (l == 0 || (l == 1 && cell->ports >= 4)) ? 6 : 4;
			if ((k % step) == 0 && !used[l][k / step]) { rk_all[nr] = (uint16_t)k; rl_all[nr] = (uint8_t)l; nr++; }
		}
	}
	int in_i[NOVSA_MAX_REG], log_i[NOVSA_MAX_REG];
	for (int i = 0; i < nr; i++) in_i[i] = i;
	novsa_pdcch_deinterleave(in_i, nr, cell->pci, log_i);
	const int a_len = novsa_dci_payload_len(nprb, cell->tdd, fmt);
	uint8_t dbits[64] = {0}, d0[64], d1[64], d2[64], pd[8 * 72];
	int pos = 0;
	int prb_s0[4] = {0,1,2,3}, prb_s1[4] = {0,1,2,3}, n_alloc = 0;
	if (fmt == 1) { /* DCI 1A, localized, rb=0, len=3 (RIV = 100*(3-1)+0 = 200), mcs=4 (TBS=208, 3PRB), tpc=1 */
		const int rb_bits = a_len - 15;
		t_pack_bits(dbits, &pos, 1U, 1); /* fmt 1A */
		t_pack_bits(dbits, &pos, 0U, 1); /* localized */
		t_pack_bits(dbits, &pos, (uint32_t)(nprb * 2 + 0), rb_bits); /* len=3, rb=0 */
		t_pack_bits(dbits, &pos, 4U, 5); /* mcs=4 -> TBS=208 (3 PRB) */
		t_pack_bits(dbits, &pos, 0U, 3); /* harq */
		t_pack_bits(dbits, &pos, 0U, 1); /* ndi */
		t_pack_bits(dbits, &pos, 0U, 2); /* rv=0 */
		t_pack_bits(dbits, &pos, 1U, 2); /* tpc LSB=1 -> n_prb=3 */
		n_alloc = 3;
	} else { /* DCI 1C, gap=0, st=0, ln=1 (4 PRB), mcs=7 -> TBS=208 */
		t_pack_bits(dbits, &pos, 0U, 1); /* gap=0 */
		t_pack_bits(dbits, &pos, 0U, a_len - 6); /* RIV=0 -> st=0, len=4 VRB */
		t_pack_bits(dbits, &pos, 7U, 5); /* mcs=7 -> TBS=208 */
		n_alloc = 4;
		/* Distributed VRB 0..3 for 100 PRB, N_gap=48 -> N_vrb=96, N_row=48 (PRB 48..51 skipped in gap1) */
		prb_s0[0] = 0; prb_s0[1] = 2; prb_s0[2] = 4; prb_s0[3] = 6;
		prb_s1[0] = 52; prb_s1[1] = 54; prb_s1[2] = 56; prb_s1[3] = 58;
	}
	const uint16_t crc = (uint16_t)(novsa_crc16_ccitt(dbits, a_len) ^ 0xFFFFU);
	for (int i = 0; i < 16; i++) dbits[a_len + i] = (uint8_t)((crc >> (15 - i)) & 1U);
	novsa_conv_encode_tb(dbits, a_len + 16, d0, d1, d2);
	novsa_rate_match_cc(d0, d1, d2, a_len + 16, 4 * 72, pd);
	uint32_t x1 = 0U, x2 = 0U;
	novsa_gold_init((uint32_t)((sf << 9) + cell->pci), &x1, &x2);
	for (int c = 0; c < 4; c++) {
		for (int q = 0; q < 9; q++) {
			const int gidx = 9 * c + q, l = rl_all[log_i[gidx]];
			int rk[4]; reg_scs(rk_all[log_i[gidx]], l, cell->ports, cell->pci, rk);
			float sr[4], si[4];
			for (int j = 0; j < 4; j++) {
				const uint8_t g0 = novsa_gold_bit(&x1, &x2), g1 = novsa_gold_bit(&x1, &x2);
				sr[j] = (pd[72*c + 8*q + 2*j] ^ g0) ? -T_SQRT1_2 : T_SQRT1_2;
				si[j] = (pd[72*c + 8*q + 2*j + 1] ^ g1) ? -T_SQRT1_2 : T_SQRT1_2;
			}
			map_sfbc_pair(cell->ports, true, sr[0], si[0], sr[1], si[1], gr, gi, l, rk[0], rk[1]);
			map_sfbc_pair(cell->ports, false, sr[2], si[2], sr[3], si[3], gr, gi, l, rk[2], rk[3]);
		}
	}
	/* Build SIB1 transport block & Turbo-encode into allocated PRBs. */
	uint8_t tb[256], e_bits[8192];
	(void)t_build_sib1_bits(tb, tbs_bits, band);
	novsa_gold_init((0xFFFFU << 14) + ((uint32_t)sf << 9) + (uint32_t)cell->pci, &x1, &x2);
	int n_re = 0;
	for (int l = cfi; l < NOVSA_SYMS; l++) {
		const int *prbs = (l < 7) ? prb_s0 : prb_s1;
		for (int i = 0; i < n_alloc; i++) {
			for (int s = 0; s < 12; s++) if (!is_crs_re_t(l, 12*prbs[i]+s, cell->ports, cell->pci)) n_re++;
		}
	}
	t_turbo_encode_rm(tb, tbs_bits, 0, 2 * n_re, e_bits);
	int bi = 0;
	for (int l = cfi; l < NOVSA_SYMS; l++) {
		const int *prbs = (l < 7) ? prb_s0 : prb_s1;
		for (int i = 0; i < n_alloc; i++) {
			int ks[12], nk = 0;
			for (int s = 0; s < 12; s++) {
				const int k = 12 * prbs[i] + s;
				if (!is_crs_re_t(l, k, cell->ports, cell->pci)) ks[nk++] = k;
			}
			for (int p = 0; p + 1 < nk; p += 2) {
				float sv[4];
				for (int j = 0; j < 4; j++) {
					const uint8_t g = novsa_gold_bit(&x1, &x2);
					sv[j] = (e_bits[bi++] ^ g) ? -T_SQRT1_2 : T_SQRT1_2;
				}
				map_sfbc_pair(cell->ports, (p / 2 & 1) == 0, sv[0], sv[1], sv[2], sv[3], gr, gi, l, ks[p], ks[p+1]);
			}
		}
	}
}

static void test10_end_to_end_sib1_crc24a(void)
{
	static float gr[4][NOVSA_SYMS][NOVSA_MAX_SC], gi[4][NOVSA_SYMS][NOVSA_MAX_SC];
	const novsa_cell_t cell = { .ok = true, .mib_ok = true, .tdd = false, .pci = 156,
				    .nprb = 100, .ports = 4, .phich_ext = 0, .phich_res = 1, .cfo_hz = 0.0f };
	const float hp[4][2] = { {1.0f,0.0f}, {0.6f,0.3f}, {0.5f,-0.4f}, {-0.3f,0.5f} };
	uint64_t seed = 2026ULL;
	for (int fmt = 0; fmt <= 1; fmt++) {
		memset(gr, 0, sizeof(gr)); memset(gi, 0, sizeof(gi));
		static const int l01[4] = { 0, 4, 7, 11 }, l23[2] = { 1, 8 };
		for (int p = 0; p < 2; p++) for (int s = 0; s < 4; s++) synth_crs(5, l01[s], p, cell.pci, cell.nprb, gr, gi);
		for (int p = 2; p < 4; p++) for (int s = 0; s < 2; s++) synth_crs(5, l23[s], p, cell.pci, cell.nprb, gr, gi);
		synth_ctrl_plane(&cell, 5, 1, 0, false, false, gr, gi);
		t_inject_dci_and_pdsch(&cell, 5, 1, fmt, 208, (fmt == 1) ? 2 : 41, gr, gi);
		/* Modulate OFDM subframe with noise -> iq40 */
		static float td_r[48000], td_i[48000], fft[2 * 2048];
		static const int cps[14] = { 160,144,144,144,144,144,144,160,144,144,144,144,144,144 };
		int off = 0;
		for (int l = 0; l < 14; l++) {
			memset(fft, 0, sizeof(fft));
			for (int k = 0; k < 1200; k++) {
				float ar = 0.0f, ai = 0.0f;
				for (int p = 0; p < 4; p++) {
					ar += gr[p][l][k] * hp[p][0] - gi[p][l][k] * hp[p][1];
					ai += gr[p][l][k] * hp[p][1] + gi[p][l][k] * hp[p][0];
				}
				const int b = (k < 600) ? (2048 - 600 + k) : (1 + k - 600);
				fft[2 * b] = ar; fft[2 * b + 1] = ai;
			}
			novsa_fft_radix2(fft, 2048, 1);
			const float inv = 1.0f / sqrtf(2048.0f);
			for (int i = 0; i < cps[l]; i++) { td_r[off+i] = fft[2*(2048-cps[l]+i)]*inv; td_i[off+i] = fft[2*(2048-cps[l]+i)+1]*inv; }
			for (int i = 0; i < 2048; i++) { td_r[off+cps[l]+i] = fft[2*i]*inv; td_i[off+cps[l]+i] = fft[2*i+1]*inv; }
			off += cps[l] + 2048;
		}
		for (int s = 0; s < NOVSA_SPAN_40M; s++) {
			const double p30 = (double)(s - 1600) * (NOVSA_FS_30M / NOVSA_FS_40M);
			float ar = 0.0f, ai = 0.0f;
			if (p30 >= 0.0 && p30 < (double)(off - 2)) {
				const int i0 = (int)floor(p30); const float f = (float)(p30 - (double)i0);
				ar = td_r[i0] + f * (td_r[i0+1] - td_r[i0]); ai = td_i[i0] + f * (td_i[i0+1] - td_i[i0]);
			}
			g_iq40[2*s] = (int16_t)lrintf(ar * 900.0f + rand_gauss(&seed) * 18.0f);
			g_iq40[2*s+1] = (int16_t)lrintf(ai * 900.0f + rand_gauss(&seed) * 18.0f);
		}
		assert(novsa_analyze_subframe_40m(&g_ws, g_iq40, NOVSA_SPAN_40M, &cell, 5, 1600.0, &g_res) == 0);
		printf("TEST 10 fmt=%d: cfi_ok=%d cfi=%u dci_hits=%u (fmt0=%u al=%u) ok=%d is_sib1=%d tbs=%u band=%u iters=%u\n",
		       fmt, g_res.ctrl.ok, g_res.ctrl.cfi, g_res.ctrl.n_dci_hits,
		       g_res.ctrl.n_dci_hits ? g_res.ctrl.dci_hits[0].fmt : 99,
		       g_res.ctrl.n_dci_hits ? g_res.ctrl.dci_hits[0].al : 99,
		       g_res.sib_proof.ok, g_res.sib_proof.is_sib1,
		       g_res.sib_proof.tbs_bits, g_res.sib_proof.freq_band_ind, g_res.sib_proof.turbo_iters);
		assert(g_res.sib_proof.ok && g_res.sib_proof.is_sib1);
		assert(g_res.sib_proof.rnti_kind == NOVSA_RNTI_SI);
		assert(g_res.sib_proof.crc24_trials >= 1U &&
		       g_res.sib_proof.crc24_trials <= 4U * g_res.ctrl.n_dci_hits);
		assert(g_res.sib_proof.tbs_bits == 208);
		assert(g_res.sib_proof.freq_band_ind == (uint8_t)((fmt == 1) ? 2 : 41));
	}
	printf("TEST 10 PASS (end_to_end_sib1_dci1a_and_dci1c_4port)\n");
}

int main(void)
{
	test1_resampler_and_fft();
	test2_full_20mhz_2port_sfbc();
	test3_fstd_4port_15mhz();
	test4_tm4_codebook_and_pb();
	test5_anti_hallucination();
	test6_sync_fdd_tdd_mib();
	test7_all_bws_and_interleaver();
	test8_fault_injections();
	test9_turbo_crc24a_and_awgn();
	test10_end_to_end_sib1_crc24a();
	printf("ALL 10 NOVSA HOST TESTS PASSED\n");
	return 0;
}
