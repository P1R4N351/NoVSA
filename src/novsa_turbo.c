/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoVSA v1.1.0: Clean-room LTE Turbo (Max-Log-MAP BCJR), rate dematcher,
 * CRC-24A, and privacy-redacted broadcast PDSCH (SI-RNTI/P-RNTI) verifier
 * (3GPP TS 36.211 / 36.212 / 36.213). Zero heap, 0 B .bss. */
#include "novsa.h"

#include <math.h>
#include <string.h>

#define NV_TC_MAX_K     2240
#define NV_TC_MAX_LLR   8192
#define NV_TC_NCOLS     32
#define NV_NEG_INF      (-30000)

static const uint8_t g_rm_perm_tc[32] = {
	0, 16, 8, 24, 4, 20, 12, 28, 2, 18, 10, 26, 6, 22, 14, 30,
	1, 17, 9, 25, 5, 21, 13, 29, 3, 19, 11, 27, 7, 23, 15, 31,
};

/* 3GPP TS 36.212 Table 5.1.3-3 (K = 40..2240, 127 entries). */
static const uint16_t g_qpp_k[127] = {
	40, 48, 56, 64, 72, 80, 88, 96, 104, 112, 120, 128, 136, 144, 152, 160,
	168, 176, 184, 192, 200, 208, 216, 224, 232, 240, 248, 256, 264, 272, 280, 288,
	296, 304, 312, 320, 328, 336, 344, 352, 360, 368, 376, 384, 392, 400, 408, 416,
	424, 432, 440, 448, 456, 464, 472, 480, 488, 496, 504, 512, 528, 544, 560, 576,
	592, 608, 624, 640, 656, 672, 688, 704, 720, 736, 752, 768, 784, 800, 816, 832,
	848, 864, 880, 896, 912, 928, 944, 960, 976, 992, 1008, 1024, 1056, 1088, 1120, 1152,
	1184, 1216, 1248, 1280, 1312, 1344, 1376, 1408, 1440, 1472, 1504, 1536, 1568, 1600, 1632, 1664,
	1696, 1728, 1760, 1792, 1824, 1856, 1888, 1920, 1952, 1984, 2016, 2048, 2112, 2176, 2240,
};

static const uint16_t g_qpp_f1[127] = {
	3, 7, 19, 7, 7, 11, 5, 11, 7, 41, 103, 15, 9, 17, 9, 21,
	101, 21, 57, 23, 13, 27, 11, 27, 85, 29, 33, 15, 17, 33, 103, 19,
	19, 37, 19, 21, 21, 115, 193, 21, 133, 81, 45, 23, 243, 151, 155, 25,
	51, 47, 91, 29, 29, 247, 29, 89, 91, 157, 55, 31, 17, 35, 227, 65,
	19, 37, 41, 39, 185, 43, 21, 155, 79, 139, 23, 217, 25, 17, 127, 25,
	239, 17, 137, 215, 29, 15, 147, 29, 59, 65, 55, 31, 17, 171, 67, 35,
	19, 39, 19, 199, 21, 211, 21, 43, 149, 45, 49, 71, 13, 17, 25, 183,
	55, 127, 27, 29, 29, 57, 45, 31, 59, 185, 113, 31, 17, 171, 209,
};

static const uint16_t g_qpp_f2[127] = {
	10, 12, 42, 16, 18, 20, 22, 24, 26, 84, 90, 32, 34, 108, 38, 120,
	84, 44, 46, 48, 50, 52, 36, 56, 58, 60, 62, 32, 198, 68, 210, 36,
	74, 76, 78, 120, 82, 84, 86, 44, 90, 46, 94, 48, 98, 40, 102, 52,
	106, 72, 110, 168, 114, 58, 118, 180, 122, 62, 84, 64, 66, 68, 420, 96,
	74, 76, 234, 80, 82, 252, 86, 44, 120, 92, 94, 48, 98, 80, 102, 52,
	106, 48, 110, 112, 114, 58, 118, 60, 122, 124, 84, 64, 66, 204, 140, 72,
	74, 76, 78, 240, 82, 252, 86, 88, 60, 92, 846, 48, 28, 80, 102, 104,
	954, 96, 110, 112, 114, 116, 354, 120, 610, 124, 420, 64, 66, 136, 420,
};

/* 3GPP TS 36.213 Table 7.1.7.2.1-1, N_PRB = 2 and 3 (DCI 1A common-RNTI). */
static const uint16_t g_tbs_1a[2][27] = {
	{ 32, 56, 72, 104, 120, 144, 176, 224, 256, 296, 328, 376, 440, 488,
	  552, 600, 632, 696, 776, 840, 904, 1000, 1064, 1128, 1192, 1256, 1480 },
	{ 56, 88, 144, 176, 208, 224, 256, 328, 392, 456, 504, 584, 680, 744,
	  840, 904, 968, 1064, 1160, 1288, 1384, 1480, 1608, 1736, 1800, 1864, 2216 },
};

/* 3GPP TS 36.213 Table 7.1.7.2.2-1 (DCI 1C). */
static const uint16_t g_tbs_1c[32] = {
	40, 56, 72, 120, 136, 144, 176, 208, 224, 256, 280, 296, 328, 336, 392, 488,
	552, 600, 632, 696, 776, 840, 904, 1000, 1064, 1128, 1224, 1288, 1384, 1480, 1608, 1736,
};

uint32_t novsa_crc24a(const uint8_t *bits, int len)
{
	if (!bits || len < 0) return 1U;
	uint32_t crc = 0U;
	for (int i = 0; i < len; i++) {
		const uint32_t fb = ((crc >> 23) & 1U) ^ (uint32_t)(bits[i] & 1U);
		crc = (crc << 1) & 0xFFFFFFU;
		if (fb) crc ^= 0x864CFBU;
	}
	return crc;
}

int novsa_turbo_qpp_params(int k_bits, int *k_cb_out, int *f1_out, int *f2_out)
{
	if (k_bits <= 0 || k_bits > NV_TC_MAX_K) return -1;
	for (int i = 0; i < 127; i++) {
		if ((int)g_qpp_k[i] >= k_bits) {
			if (k_cb_out) *k_cb_out = (int)g_qpp_k[i];
			if (f1_out) *f1_out = (int)g_qpp_f1[i];
			if (f2_out) *f2_out = (int)g_qpp_f2[i];
			return 0;
		}
	}
	return -1;
}

static int rm_is_dummy(int jp, int k_p, int rows, int ndummy)
{
	if (jp < k_p || (jp % 2) == 0) {
		const int idx = (jp >= k_p) ? ((jp - k_p) / 2) : jp;
		const int di = idx / rows;
		const int dj = idx % rows;
		return (dj * NV_TC_NCOLS + (int)g_rm_perm_tc[di] < ndummy) ? 1 : 0;
	}
	const int jpp = (jp - k_p - 1) / 2;
	const int kidx = ((int)g_rm_perm_tc[jpp / rows] + NV_TC_NCOLS * (jpp % rows) + 1) % k_p;
	return (kidx < ndummy) ? 1 : 0;
}

static void rm_deinterleave_streams(novsa_ws_t *ws, int k_cb, int rows, int k_p,
				    int ndummy, float tail1[6], float tail2[6])
{
	float t0[4] = { 0 }, t1[4] = { 0 }, t2[4] = { 0 };
	for (int k = 0; k < k_p; k++) {
		const int orig0 = (k % rows) * NV_TC_NCOLS + (int)g_rm_perm_tc[k / rows] - ndummy;
		if (orig0 >= 0 && orig0 < k_cb) {
			ws->tc_sys[orig0] = ws->tc_wb[k];
			ws->tc_p1[orig0] = ws->tc_wb[k_p + 2 * k];
		} else if (orig0 >= k_cb && orig0 < k_cb + 4) {
			t0[orig0 - k_cb] = ws->tc_wb[k];
			t1[orig0 - k_cb] = ws->tc_wb[k_p + 2 * k];
		}
		const int k2 = ((int)g_rm_perm_tc[k / rows] + NV_TC_NCOLS * (k % rows) + 1) % k_p;
		const int orig2 = k2 - ndummy;
		if (orig2 >= 0 && orig2 < k_cb) {
			ws->tc_p2[orig2] = ws->tc_wb[k_p + 2 * k + 1];
		} else if (orig2 >= k_cb && orig2 < k_cb + 4) {
			t2[orig2 - k_cb] = ws->tc_wb[k_p + 2 * k + 1];
		}
	}
	tail1[0] = t0[0]; tail1[1] = t1[0]; tail1[2] = t2[0];
	tail1[3] = t0[1]; tail1[4] = t1[1]; tail1[5] = t2[1];
	tail2[0] = t0[2]; tail2[1] = t1[2]; tail2[2] = t2[2];
	tail2[3] = t0[3]; tail2[4] = t1[3]; tail2[5] = t2[3];
}

int novsa_turbo_rate_dematch(novsa_ws_t *ws, const float *llr_in, int e_len,
			     int k_cb, int rv_idx, float tail1[6], float tail2[6])
{
	if (!ws || !llr_in || !tail1 || !tail2 || e_len <= 0 || k_cb < 40 || k_cb > NV_TC_MAX_K) {
		return -1;
	}
	const int d = k_cb + 4;
	const int rows = (d + NV_TC_NCOLS - 1) / NV_TC_NCOLS;
	const int k_p = rows * NV_TC_NCOLS;
	const int ndummy = k_p - d;
	const int n_cb = 3 * k_p;
	if (n_cb > 3 * 2272) return -1;
	const int step8 = (n_cb + 8 * rows - 1) / (8 * rows);
	const int k0 = rows * (2 * step8 * (rv_idx & 3) + 2);
	memset(ws->tc_wb, 0, (size_t)n_cb * sizeof(float));
	int jp = k0 % n_cb;
	int taken = 0;
	const int max_iter = e_len * 3 + n_cb;
	for (int it = 0; it < max_iter && taken < e_len; it++) {
		if (!rm_is_dummy(jp, k_p, rows, ndummy)) {
			ws->tc_wb[jp] += llr_in[taken++];
		}
		jp++;
		if (jp == n_cb) jp = 0;
	}
	if (taken != e_len) return -1;
	rm_deinterleave_streams(ws, k_cb, rows, k_p, ndummy, tail1, tail2);
	return 0;
}

static void rsc_build_lut(uint8_t next_st[8][2], int8_t par_sgn[8][2])
{
	for (int st = 0; st < 8; st++) {
		const int r0 = (st >> 2) & 1;
		const int r1 = (st >> 1) & 1;
		const int r2 = st & 1;
		for (int b = 0; b < 2; b++) {
			const int fb = b ^ r2 ^ r1;
			const int p = r2 ^ r0 ^ fb;
			next_st[st][b] = (uint8_t)((fb << 2) | (r0 << 1) | r1);
			par_sgn[st][b] = (int8_t)(p ? -1 : 1);
		}
	}
}

static inline int16_t clamp_i16(int32_t v)
{
	if (v > 30000) return 30000;
	if (v < -30000) return -30000;
	return (int16_t)v;
}

static void rsc_forward_pass(novsa_ws_t *ws, int k_cb, const int16_t *sys_q,
			     const int16_t *par_q, const int16_t tail_q[6],
			     const uint8_t next_st[8][2], const int8_t par_sgn[8][2])
{
	ws->tc_alpha[0][0] = 0;
	for (int st = 1; st < 8; st++) ws->tc_alpha[0][st] = -16000;
	for (int k = 0; k < k_cb + 3; k++) {
		int32_t na[8];
		for (int st = 0; st < 8; st++) na[st] = -1000000;
		const int32_t s_l = (k < k_cb) ? (int32_t)sys_q[k] : (int32_t)tail_q[2 * (k - k_cb)];
		const int32_t p_l = (k < k_cb) ? (int32_t)par_q[k] : (int32_t)tail_q[2 * (k - k_cb) + 1];
		for (int st = 0; st < 8; st++) {
			const int32_t a = (int32_t)ws->tc_alpha[k][st];
			if (a <= -29000) continue;
			const int fbit = ((st >> 1) & 1) ^ (st & 1);
			for (int b = 0; b < 2; b++) {
				if (k >= k_cb && b != fbit) continue;
				const int32_t gm = ((b == 0) ? s_l : -s_l) + (int32_t)par_sgn[st][b] * p_l;
				const int ns = (int)next_st[st][b];
				if (a + gm > na[ns]) na[ns] = a + gm;
			}
		}
		int32_t m = na[0];
		for (int st = 1; st < 8; st++) if (na[st] > m) m = na[st];
		for (int st = 0; st < 8; st++) ws->tc_alpha[k + 1][st] = clamp_i16(na[st] - m);
	}
}

static void rsc_backward_ext(novsa_ws_t *ws, int k_cb, const int16_t *sys_q,
			     const int16_t *par_q, const int16_t tail_q[6], float inv_sc,
			     const uint8_t next_st[8][2], const int8_t par_sgn[8][2],
			     const float *apr, float *ext_out)
{
	int32_t beta[8], nb[8];
	beta[0] = 0;
	for (int st = 1; st < 8; st++) beta[st] = -16000;
	for (int k = k_cb + 2; k >= 0; k--) {
		const int32_t s_l = (k < k_cb) ? (int32_t)sys_q[k] : (int32_t)tail_q[2 * (k - k_cb)];
		const int32_t p_l = (k < k_cb) ? (int32_t)par_q[k] : (int32_t)tail_q[2 * (k - k_cb) + 1];
		int32_t m0 = -1000000, m1 = -1000000;
		for (int st = 0; st < 8; st++) {
			const int32_t a = (int32_t)ws->tc_alpha[k][st];
			const int fbit = ((st >> 1) & 1) ^ (st & 1);
			int32_t best_b = -1000000;
			for (int b = 0; b < 2; b++) {
				if (k >= k_cb && b != fbit) continue;
				const int32_t gm = ((b == 0) ? s_l : -s_l) + (int32_t)par_sgn[st][b] * p_l;
				const int32_t v = beta[next_st[st][b]] + gm;
				if (v > best_b) best_b = v;
				if (k < k_cb) {
					const int32_t tot = a + v;
					if (b == 0 && tot > m0) m0 = tot;
					if (b == 1 && tot > m1) m1 = tot;
				}
			}
			nb[st] = best_b;
		}
		int32_t bm = nb[0];
		for (int st = 1; st < 8; st++) if (nb[st] > bm) bm = nb[st];
		for (int st = 0; st < 8; st++) beta[st] = (int32_t)clamp_i16(nb[st] - bm);
		if (k < k_cb) {
			const float post = (float)(m0 - m1) * inv_sc;
			const float e = 0.75f * (post - (float)sys_q[k] * inv_sc);
			(void)apr;
			ext_out[k] = fmaxf(-80.0f, fminf(80.0f, e));
		}
	}
}

static void rsc_run_half(novsa_ws_t *ws, int k_cb, const float *sys_in, const float *apr_in,
			 const float *par_in, const float tail_in[6], bool interleave,
			 float *ext_out)
{
	uint8_t next_st[8][2];
	int8_t par_sgn[8][2];
	rsc_build_lut(next_st, par_sgn);
	float peak = 1.0f;
	for (int k = 0; k < k_cb; k++) {
		const float sv = fabsf(sys_in[k] + apr_in[k]);
		const float pv = fabsf(par_in[k]);
		if (sv > peak) peak = sv;
		if (pv > peak) peak = pv;
	}
	for (int j = 0; j < 6; j++) {
		const float tv = fabsf(tail_in[j]);
		if (tv > peak) peak = tv;
	}
	const float sc = 32.0f / fmaxf(peak, 1e-6f);
	const float inv_sc = 1.0f / (0.5f * sc);
	int16_t *sys_q = ws->tc_sys_q;
	int16_t *par_q = ws->tc_par_q;
	int16_t tail_q[6];
	for (int j = 0; j < 6; j++) tail_q[j] = clamp_i16((int32_t)lrintf(0.5f * tail_in[j] * sc));
	for (int k = 0; k < k_cb; k++) {
		const int si = interleave ? (int)ws->tc_pi[k] : k;
		sys_q[k] = clamp_i16((int32_t)lrintf(0.5f * (sys_in[si] + apr_in[si]) * sc));
		par_q[k] = clamp_i16((int32_t)lrintf(0.5f * par_in[k] * sc));
	}
	rsc_forward_pass(ws, k_cb, sys_q, par_q, tail_q, next_st, par_sgn);
	rsc_backward_ext(ws, k_cb, sys_q, par_q, tail_q, inv_sc, next_st, par_sgn, apr_in, ext_out);
}

static void build_qpp_table(uint16_t *pi, int k_cb, int f1, int f2)
{
	uint32_t j = 0U;
	uint32_t step = (uint32_t)((f1 + f2) % k_cb);
	const uint32_t delta = (uint32_t)((2 * f2) % k_cb);
	for (int i = 0; i < k_cb; i++) {
		pi[i] = (uint16_t)j;
		j += step;
		if (j >= (uint32_t)k_cb) j -= (uint32_t)k_cb;
		step += delta;
		if (step >= (uint32_t)k_cb) step -= (uint32_t)k_cb;
	}
}

static void turbo_pack_and_check(const float *sys, const float *ext, int k_cb, int filler,
				 int tbs_bits, uint8_t *tb_out, int *nonzero_out, uint32_t *crc_out)
{
	(void)k_cb;
	int nz = 0;
	for (int i = 0; i < tbs_bits + 24; i++) {
		const int idx = filler + i;
		const uint8_t bit = ((sys[idx] + ext[idx]) < 0.0f) ? 1U : 0U;
		tb_out[i] = bit;
		if (bit) nz++;
	}
	*nonzero_out = nz;
	*crc_out = novsa_crc24a(tb_out, tbs_bits + 24);
}

int novsa_turbo_decode(novsa_ws_t *ws, const float *llr_in, int e_len,
		       int tbs_bits, int rv_idx, uint8_t *tb_out, int *iters_out)
{
	if (!ws || !llr_in || !tb_out || tbs_bits < 16 || tbs_bits > 2216 || e_len <= 0) return -1;
	int k_cb = 0, f1 = 0, f2 = 0;
	if (novsa_turbo_qpp_params(tbs_bits + 24, &k_cb, &f1, &f2) != 0) return -1;
	float tail1[6], tail2[6];
	if (novsa_turbo_rate_dematch(ws, llr_in, e_len, k_cb, rv_idx, tail1, tail2) != 0) return -1;
	const int filler = k_cb - (tbs_bits + 24);
	for (int i = 0; i < filler; i++) ws->tc_sys[i] = 100.0f;
	build_qpp_table(ws->tc_pi, k_cb, f1, f2);
	memset(ws->tc_ext, 0, (size_t)k_cb * sizeof(float));
	float *apr = ws->tc_wb; /* borrow tc_wb after rate dematch completes */
	float *ext2 = ws->tc_wb + 2272;
	float *ext2_d = ws->tc_wb + 2 * 2272;
	memset(apr, 0, (size_t)k_cb * sizeof(float));
	for (int it = 1; it <= 6; it++) {
		rsc_run_half(ws, k_cb, ws->tc_sys, apr, ws->tc_p1, tail1, false, ws->tc_ext);
		rsc_run_half(ws, k_cb, ws->tc_sys, ws->tc_ext, ws->tc_p2, tail2, true, ext2);
		for (int k = 0; k < k_cb; k++) {
			ext2_d[ws->tc_pi[k]] = ext2[k];
			apr[ws->tc_pi[k]] = ext2[k];
		}
		int nz = 0;
		uint32_t crc = 1U;
		turbo_pack_and_check(ws->tc_sys, ext2_d, k_cb, filler, tbs_bits, tb_out, &nz, &crc);
		if (crc == 0U && nz > 0) {
			if (iters_out) *iters_out = it;
			return 0;
		}
	}
	return -1;
}

static uint32_t dci_field(const uint8_t *b, int off, int len)
{
	uint32_t v = 0U;
	for (int i = 0; i < len; i++) v = (v << 1) | (uint32_t)(b[off + i] & 1U);
	return v;
}

static int riv_bits(int nprb)
{
	const int total = (nprb * (nprb + 1)) / 2;
	int b = 0;
	for (int v = total - 1; v > 0 && b < 16; v >>= 1) b++;
	return b;
}

static bool riv_to_rb(uint32_t riv, int n, int *start_out, int *len_out)
{
	if (n <= 0) return false;
	const int s = (int)(riv % (uint32_t)n);
	const int q = (int)(riv / (uint32_t)n);
	if (q > n) return false;
	if (s + (q + 1) <= n) {
		*start_out = s;
		*len_out = q + 1;
		return true;
	}
	*start_out = n - 1 - s;
	*len_out = n - q + 1;
	return (*start_out >= 0 && *len_out >= 1 && *start_out + *len_out <= n);
}

static void dvrb_map_slot(int nprb, int n_gap, int vrb_idx, int *p0, int *p1)
{
	const int n_vrb = (n_gap > 0) ? (2 * ((nprb / 2 < n_gap) ? (nprb / 2) : n_gap)) : nprb;
	const int n_row = (n_vrb / 4) * 2;
	if (n_row <= 0 || vrb_idx < 0 || vrb_idx >= n_vrb) { *p0 = vrb_idx; *p1 = vrb_idx; return; }
	const int n_null = 4 * ((n_vrb / 2) - (n_vrb / 4) * 2);
	const int r = vrb_idx / n_row;
	const int c = vrb_idx % n_row;
	int k0 = c * 2 + r;
	if (n_null > 0 && k0 >= n_vrb / 2) k0 += n_null / 2;
	if (k0 >= n_vrb) k0 -= n_vrb;
	const int k1 = (k0 + n_vrb / 2) % n_vrb;
	*p0 = k0;
	*p1 = (n_gap > 0 && k1 >= n_gap) ? (nprb - n_vrb + k1) : k1;
	if (n_gap > 0 && k0 >= n_gap) *p0 = nprb - n_vrb + k0;
}

static int parse_dci_grant(const novsa_dci_hit_t *hit, const novsa_cell_t *cell,
			   int *tbs_out, int *rv_out, int *n_prb_out,
			   int prb_s0[16], int prb_s1[16])
{
	const uint8_t *b = hit->payload_bits;
	const int nprb = cell->nprb;
	if (hit->fmt == 1U) {
		const int rb = riv_bits(nprb);
		if (hit->a_len < 15 + rb || b[0] != 1U) return -1;
		int st = 0, ln = 0;
		if (!riv_to_rb(dci_field(b, 2, rb), nprb, &st, &ln) || ln > 16) return -1;
		const int mcs = (int)dci_field(b, 2 + rb, 5);
		const int rv = (int)dci_field(b, 11 + rb, 2);
		const int tpc = (int)dci_field(b, 13 + rb, 2);
		if (mcs > 26) return -1;
		*tbs_out = (int)g_tbs_1a[tpc & 1][mcs];
		*rv_out = rv;
		*n_prb_out = ln;
		const int n_gap = (nprb >= 50) ? ((nprb == 50) ? 27 : (nprb == 75) ? 32 : 48) : 9;
		for (int i = 0; i < ln; i++) {
			if (b[1]) dvrb_map_slot(nprb, n_gap, st + i, &prb_s0[i], &prb_s1[i]);
			else { prb_s0[i] = st + i; prb_s1[i] = st + i; }
		}
		return 0;
	}
	const bool has_gap = (nprb >= 50);
	const int n_step = has_gap ? 4 : 2;
	const int gap_val = has_gap ? (int)b[0] : 0;
	const int n_gap = (nprb == 6) ? 3 : (nprb == 15) ? 9 : (nprb == 25) ? 12 :
			  (nprb == 50) ? (gap_val ? 16 : 27) : (nprb == 75) ? (gap_val ? 16 : 32) : (gap_val ? 16 : 48);
	const int n_vrb = gap_val ? ((nprb / (2 * n_gap)) * 2 * n_gap) :
				    (2 * ((n_gap < nprb - n_gap) ? n_gap : (nprb - n_gap)));
	const int np = n_vrb / n_step;
	const int r_off = has_gap ? 1 : 0;
	const int r_len = hit->a_len - r_off - 5;
	if (r_len <= 0 || np <= 0) return -1;
	int st = 0, ln = 0;
	if (!riv_to_rb(dci_field(b, r_off, r_len), np, &st, &ln)) return -1;
	const int mcs = (int)dci_field(b, hit->a_len - 5, 5);
	const int n_alloc = ln * n_step;
	if (n_alloc <= 0 || n_alloc > 16) return -1;
	*tbs_out = (int)g_tbs_1c[mcs & 31];
	*rv_out = 0;
	*n_prb_out = n_alloc;
	for (int i = 0; i < n_alloc; i++) {
		dvrb_map_slot(nprb, n_gap, st * n_step + i, &prb_s0[i], &prb_s1[i]);
	}
	return 0;
}

static uint32_t uper_bits(const uint8_t *b, int n_bytes, int *pos, int count, bool *bad)
{
	uint32_t v = 0U;
	for (int i = 0; i < count; i++) {
		if (*pos >= 8 * n_bytes) { *bad = true; return 0U; }
		v = (v << 1) | (uint32_t)((b[*pos / 8] >> (7 - (*pos & 7))) & 1U);
		(*pos)++;
	}
	return v;
}

/* Privacy-redacted SIB1 UPER check: skips PLMN/MCC/MNC/TAC/CellID without storing them. */
static bool sib1_extract_band_only(const uint8_t *b, int n_bytes, uint8_t *band_out)
{
	int pos = 0;
	bool bad = false;
	if (uper_bits(b, n_bytes, &pos, 2, &bad) != 1U) return false;
	const uint32_t opt = uper_bits(b, n_bytes, &pos, 3, &bad);
	const bool csg = (uper_bits(b, n_bytes, &pos, 1, &bad) != 0U);
	const int n_plmn = (int)uper_bits(b, n_bytes, &pos, 3, &bad) + 1;
	if (n_plmn > 6 || bad) return false;
	for (int i = 0; i < n_plmn; i++) {
		if (uper_bits(b, n_bytes, &pos, 1, &bad)) (void)uper_bits(b, n_bytes, &pos, 12, &bad);
		const int nd = (int)uper_bits(b, n_bytes, &pos, 1, &bad) + 2;
		(void)uper_bits(b, n_bytes, &pos, 4 * nd, &bad);
		(void)uper_bits(b, n_bytes, &pos, 1, &bad);
	}
	(void)uper_bits(b, n_bytes, &pos, 16, &bad); /* skip TAC */
	(void)uper_bits(b, n_bytes, &pos, 28, &bad); /* skip CellID */
	(void)uper_bits(b, n_bytes, &pos, 3, &bad);  /* barred/reselect/csgInd */
	if (csg) (void)uper_bits(b, n_bytes, &pos, 27, &bad);
	const bool lo = (uper_bits(b, n_bytes, &pos, 1, &bad) != 0U);
	(void)uper_bits(b, n_bytes, &pos, 6, &bad);
	if (lo) (void)uper_bits(b, n_bytes, &pos, 3, &bad);
	if (opt & 4U) (void)uper_bits(b, n_bytes, &pos, 6, &bad);
	const uint32_t band = uper_bits(b, n_bytes, &pos, 6, &bad) + 1U;
	if (bad || band < 1U || band > 64U) return false;
	*band_out = (uint8_t)band;
	return true;
}

static bool re_is_reserved(const novsa_cell_t *cell, int sf, int l, int rb, int k)
{
	const int vs = cell->pci % 6;
	const bool crs = (l == 0 || l == 4 || l == 7 || l == 11) ||
			 (cell->ports >= 4 && (l == 1 || l == 8));
	if (crs && ((((k - vs) % 6 + 6) % 6) == 0 || (((k - (vs + 3)) % 6 + 6) % 6) == 0)) {
		return true;
	}
	const int lo = (cell->nprb - 6) / 2;
	if (rb >= lo && rb < lo + 6) {
		if (sf == 0 && ((cell->tdd && l >= 7 && l <= 13) || (!cell->tdd && l >= 5 && l <= 10))) return true;
		if (sf == 5 && ((cell->tdd && l == 13) || (!cell->tdd && l >= 5 && l <= 6))) return true;
	}
	return false;
}

static int extract_pdsch_qpsk_llrs(novsa_ws_t *ws, const novsa_cell_t *cell, int sf,
				   int n_ctrl, int n_alloc, const int prb_s0[16],
				   const int prb_s1[16], uint16_t rnti, float *llrs_out,
				   float *mean_abs_out)
{
	uint32_t x1 = 0U, x2 = 0U;
	novsa_gold_init(((uint32_t)rnti << 14) + ((uint32_t)sf << 9) + (uint32_t)cell->pci, &x1, &x2);
	int ne = 0;
	float msum = 0.0f;
	for (int l = n_ctrl; l < NOVSA_SYMS; l++) {
		novsa_interp_h_sym(ws, cell, l);
		const int *prbs = (l < 7) ? prb_s0 : prb_s1;
		for (int i = 0; i < n_alloc; i++) {
			const int rb = prbs[i];
			int ks[12], nk = 0;
			for (int s = 0; s < 12; s++) {
				const int k = 12 * rb + s;
				if (!re_is_reserved(cell, sf, l, rb, k)) ks[nk++] = k;
			}
			for (int p = 0; p + 1 < nk && ne + 4 <= NV_TC_MAX_LLR; p += 2) {
				const int ka = ks[p], kb = ks[p + 1];
				float r0r, r0i, r1r, r1i, s0r, s0i, s1r, s1i, h[4][2];
				novsa_grid_get(ws, l, ka, &r0r, &r0i);
				novsa_grid_get(ws, l, kb, &r1r, &r1i);
				for (int a = 0; a < 4; a++) {
					h[a][0] = 0.5f * (ws->sym_h_re[a][ka] + ws->sym_h_re[a][kb]);
					h[a][1] = 0.5f * (ws->sym_h_im[a][ka] + ws->sym_h_im[a][kb]);
				}
				novsa_sfbc_pair(cell->ports, (p / 2 & 1) == 0, r0r, r0i, r1r, r1i,
						h, &s0r, &s0i, &s1r, &s1i);
				const float v[4] = { s0r, s0i, s1r, s1i };
				for (int j = 0; j < 4; j++) {
					const float g = novsa_gold_bit(&x1, &x2) ? -1.0f : 1.0f;
					llrs_out[ne++] = v[j] * g;
					msum += fabsf(v[j]);
				}
			}
		}
	}
	*mean_abs_out = (ne > 0) ? (msum / (float)ne) : 0.0f;
	return ne;
}

void novsa_verify_broadcast_pdsch(novsa_ws_t *ws, const novsa_cell_t *cell,
				  int sf, novsa_sf_res_t *res)
{
	if (!ws || !cell || !res || !res->ctrl.ok) return;
	for (uint8_t hi = 0U; hi < res->ctrl.n_dci_hits; hi++) {
		const novsa_dci_hit_t *hit = &res->ctrl.dci_hits[hi];
		int tbs = 0, rv0 = 0, n_alloc = 0, prb_s0[16], prb_s1[16];
		if (parse_dci_grant(hit, cell, &tbs, &rv0, &n_alloc, prb_s0, prb_s1) != 0) continue;
		const uint16_t rnti = (hit->rnti_kind == NOVSA_RNTI_SI) ? 0xFFFFU : 0xFFFEU;
		float llr_mean = 0.0f;
		const int e_len = extract_pdsch_qpsk_llrs(ws, cell, sf, (int)res->ctrl.n_ctrl_syms,
							  n_alloc, prb_s0, prb_s1, rnti,
							  ws->tc_pdsch_llr, &llr_mean);
		if (e_len < tbs + 24) continue;
		const float inv = (llr_mean > 1e-6f) ? (4.0f / llr_mean) : 1.0f;
		for (int i = 0; i < e_len; i++) ws->tc_pdsch_llr[i] *= inv;
		uint8_t tb[2248];
		memset(tb, 0, sizeof(tb));
		const int rvs[4] = { rv0 & 3, (rv0 + 2) & 3, (rv0 + 3) & 3, (rv0 + 1) & 3 };
		for (int ri = 0; ri < 4; ri++) {
			int iters = 0;
			res->sib_proof.crc24_trials++;
			if (novsa_turbo_decode(ws, ws->tc_pdsch_llr, e_len, tbs, rvs[ri], tb, &iters) == 0) {
				uint8_t bytes[280];
				memset(bytes, 0, sizeof(bytes));
				for (int bi = 0; bi < tbs; bi++) {
					bytes[bi / 8] |= (uint8_t)((tb[bi] & 1U) << (7 - (bi & 7)));
				}
				uint8_t band = 0U;
				const bool is_sib1 = (hit->rnti_kind == NOVSA_RNTI_SI) &&
						     sib1_extract_band_only(bytes, (tbs + 7) / 8, &band);
				res->sib_proof.ok = true;
				res->sib_proof.is_sib1 = is_sib1;
				res->sib_proof.rnti_kind = hit->rnti_kind;
				res->sib_proof.dci_fmt = hit->fmt;
				res->sib_proof.rv_idx = (uint8_t)rvs[ri];
				res->sib_proof.turbo_iters = (uint8_t)iters;
				res->sib_proof.n_prb_alloc = (uint8_t)n_alloc;
				res->sib_proof.freq_band_ind = band;
				res->sib_proof.tbs_bits = (uint16_t)tbs;
				res->sib_proof.llr_mean = llr_mean;
				memset(bytes, 0, sizeof(bytes));
				memset(tb, 0, sizeof(tb));
				return;
			}
		}
		memset(tb, 0, sizeof(tb));
	}
}
