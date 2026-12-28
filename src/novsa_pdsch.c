/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoVSA v1.0.0: Full-grid PDSCH multi-mode equalizer (Port0, SFBC/FSTD, TM4 R1,
 * Blind R1) and Bayesian GMM QAM classifier (QPSK/16/64/256-QAM + Rank-2 guard). */
#include "novsa.h"

#include <math.h>
#include <string.h>

#define NV_PI      3.14159265358979323846f
#define NV_SQRT1_2 0.70710678118654752440f

static bool is_crs_re(int l, int k, int ports, int pci)
{
	const int vs = pci % 6;
	if (l == 0 || l == 7) return ((k - vs) % 6 + 6) % 6 == 0 || ((k - (vs + 3)) % 6 + 6) % 6 == 0;
	if (l == 4 || l == 11) return ((k - vs) % 6 + 6) % 6 == 0 || ((k - (vs + 3)) % 6 + 6) % 6 == 0;
	if (ports >= 4 && (l == 1 || l == 8)) {
		return ((k - vs) % 6 + 6) % 6 == 0 || ((k - (vs + 3)) % 6 + 6) % 6 == 0;
	}
	return false;
}

static bool is_sync_pbch_re(int sf, int l, int rb, int nprb, bool tdd)
{
	const int lo = (nprb - 6) / 2;
	if (rb < lo || rb >= lo + 6) return false;
	if (sf == 0 && ((tdd && l >= 7 && l <= 13) || (!tdd && l >= 5 && l <= 10))) return true;
	if (sf == 5 && ((tdd && l == 13) || (!tdd && l >= 5 && l <= 6))) return true;
	return false;
}

static void fill_power_grid(const novsa_ws_t *ws, const novsa_cell_t *cell, novsa_sf_res_t *res)
{
	const float ref = fmaxf(res->crs_pwr, 1e-9f);
	for (int rb = 0; rb < cell->nprb; rb++) {
		for (int l = 0; l < NOVSA_SYMS; l++) {
			float psum = 0.0f;
			for (int s = 0; s < 12; s++) {
				float re = 0.0f, im = 0.0f;
				novsa_grid_get(ws, l, 12 * rb + s, &re, &im);
				psum += re * re + im * im;
			}
			const float db = 10.0f * log10f(fmaxf(psum / (12.0f * ref), 1e-4f));
			const int q = (int)lrintf(fmaxf(-40.0f, fminf(20.0f, db)));
			res->grid_db[rb][l] = (int8_t)q;
		}
	}
}

static int collect_prb_res(const novsa_cell_t *cell,
			   int sf, int n_ctrl, int rb,
			   uint8_t out_l[168], uint16_t out_k[168])
{
	int n = 0;
	for (int l = n_ctrl; l < NOVSA_SYMS; l++) {
		if (is_sync_pbch_re(sf, l, rb, cell->nprb, cell->tdd)) continue;
		for (int s = 0; s < 12 && n < 168; s++) {
			const int k = 12 * rb + s;
			if (is_crs_re(l, k, cell->ports, cell->pci)) continue;
			out_l[n] = (uint8_t)l;
			out_k[n] = (uint16_t)k;
			n++;
		}
	}
	return n;
}

static float qam_pam_step(int order)
{
	if (order == 1) return NV_SQRT1_2;                 /* QPSK: +-1 / sqrt(2) */
	if (order == 2) return 1.0f / sqrtf(10.0f);        /* 16-QAM: +-1,3 / sqrt(10) */
	if (order == 3) return 1.0f / sqrtf(42.0f);        /* 64-QAM: +-1..7 / sqrt(42) */
	return 1.0f / sqrtf(170.0f);                       /* 256-QAM: +-1..15 / sqrt(170) */
}

static float nearest_pam(float x, int order, int *idx_out)
{
	const int half = (order == 1) ? 1 : (order == 2) ? 2 : (order == 3) ? 4 : 8;
	const float st = qam_pam_step(order);
	const int max_lv = 2 * half - 1;
	int lv = (int)floorf((x / st) * 0.5f) * 2 + 1;
	if (lv < -max_lv) lv = -max_lv;
	if (lv > max_lv) lv = max_lv;
	if (idx_out) *idx_out = (lv + max_lv) >> 1;
	return (float)lv * st;
}

static float refine_qam_gain(const float *zr, const float *zi, int n, int order)
{
	float g = 1.0f;
	for (int it = 0; it < 2; it++) {
		float num = 0.0f, den = 0.0f;
		for (int i = 0; i < n; i++) {
			const float qr = nearest_pam(zr[i] * g, order, NULL);
			const float qi = nearest_pam(zi[i] * g, order, NULL);
			num += zr[i] * qr + zi[i] * qi;
			den += zr[i] * zr[i] + zi[i] * zi[i];
		}
		if (den > 1e-6f) g = fmaxf(0.88f, fminf(1.14f, num / den));
	}
	return g;
}

static void score_qam_order(const float *zr, const float *zi, int n, int order,
			    float *evm_out, float *ll_gain_out, int *pts_hit_out)
{
	const int side = 1 << order;
	const int m_tot = side * side;
	uint8_t hit[256];
	memset(hit, 0, sizeof(hit));
	const float g = refine_qam_gain(zr, zi, n, order);
	float esum = 0.0f;
	for (int i = 0; i < n; i++) {
		int ir = 0, ii = 0;
		const float sr = zr[i] * g, si = zi[i] * g;
		const float qr = nearest_pam(sr, order, &ir);
		const float qi = nearest_pam(si, order, &ii);
		hit[ir * side + ii] = 1U;
		const float dr = sr - qr, di = si - qi;
		esum += dr * dr + di * di;
	}
	int nh = 0;
	for (int i = 0; i < m_tot; i++) nh += (int)hit[i];
	const float evm2 = esum / (float)n;
	const float s2 = fmaxf(evm2, 0.0004f);
	const float inv_s2 = 1.0f / s2;
	const float log_norm = -logf((float)m_tot * NV_PI * s2);
	float ll = 0.0f;
	for (int i = 0; i < n; i++) {
		int ir = 0, ii = 0;
		const float sr = zr[i] * g, si = zi[i] * g;
		(void)nearest_pam(sr, order, &ir);
		(void)nearest_pam(si, order, &ii);
		const float st = qam_pam_step(order);
		const int max_lv = side - 1;
		float psum = 0.0f;
		for (int dr = -1; dr <= 1; dr++) {
			const int cr = ir + dr;
			if (cr < 0 || cr > max_lv) continue;
			const float lr = (float)(2 * cr - max_lv) * st;
			for (int di = -1; di <= 1; di++) {
				const int ci = ii + di;
				if (ci < 0 || ci > max_lv) continue;
				const float li = (float)(2 * ci - max_lv) * st;
				const float d2 = (sr - lr) * (sr - lr) + (si - li) * (si - li);
				psum += expf(-d2 * inv_s2);
			}
		}
		ll += log_norm + logf(fmaxf(psum, 1e-30f));
	}
	const float ll_gauss = -(float)n * (1.0f + logf(NV_PI));
	*evm_out = 100.0f * sqrtf(evm2);
	*ll_gain_out = (ll - ll_gauss) / (float)n;
	*pts_hit_out = nh;
}

static float compute_c42(const float *zr, const float *zi, int n)
{
	float m4 = 0.0f, z2r = 0.0f, z2i = 0.0f;
	for (int i = 0; i < n; i++) {
		const float p = zr[i] * zr[i] + zi[i] * zi[i];
		m4 += p * p;
		z2r += zr[i] * zr[i] - zi[i] * zi[i];
		z2i += 2.0f * zr[i] * zi[i];
	}
	m4 /= (float)n;
	z2r /= (float)n;
	z2i /= (float)n;
	return m4 - (z2r * z2r + z2i * z2i) - 2.0f;
}

static void normalize_ab_symbols(const uint8_t *rl, float *zr, float *zi, int n, float *rho_ba_db)
{
	float pa = 0.0f, pb = 0.0f;
	int na = 0, nb = 0;
	for (int i = 0; i < n; i++) {
		const float e = zr[i] * zr[i] + zi[i] * zi[i];
		if (rl[i] == 4 || rl[i] == 7 || rl[i] == 11) { pb += e; nb++; }
		else { pa += e; na++; }
	}
	const float ra = (na > 0 && pa > 1e-9f) ? sqrtf(pa / (float)na) : 1.0f;
	const float rb = (nb > 0 && pb > 1e-9f) ? sqrtf(pb / (float)nb) : ra;
	const float ba_db = (na > 0 && nb > 0) ? (20.0f * log10f(rb / ra)) : 0.0f;
	*rho_ba_db = ba_db;
	if (fabsf(ba_db) > 0.75f && na >= 24 && nb >= 16) {
		for (int i = 0; i < n; i++) {
			const float inv = 1.0f / ((rl[i] == 4 || rl[i] == 7 || rl[i] == 11) ? rb : ra);
			zr[i] *= inv;
			zi[i] *= inv;
		}
		return;
	}
	const float rt = (n > 0 && (pa + pb) > 1e-9f) ? sqrtf((pa + pb) / (float)n) : 1.0f;
	const float inv = 1.0f / rt;
	for (int i = 0; i < n; i++) { zr[i] *= inv; zi[i] *= inv; }
}

static void apply_blind_phase4(float *zr, float *zi, int n)
{
	float sr = 0.0f, si = 0.0f;
	for (int i = 0; i < n; i++) {
		const float r2 = zr[i] * zr[i] - zi[i] * zi[i];
		const float i2 = 2.0f * zr[i] * zi[i];
		sr += r2 * r2 - i2 * i2;
		si += 2.0f * r2 * i2;
	}
	const float th = 0.25f * atan2f(-si, -sr);
	const float cr = cosf(-th), ci = sinf(-th);
	for (int i = 0; i < n; i++) {
		const float r = zr[i] * cr - zi[i] * ci;
		const float im = zr[i] * ci + zi[i] * cr;
		zr[i] = r; zi[i] = im;
	}
}

static void eval_eq_hyp(const float *zr, const float *zi, int n, float snr_db,
			uint8_t *mod_out, float *evm_out, float *ll_out,
			float *c42_out, uint16_t *pts_out)
{
	const float c42 = compute_c42(zr, zi, n);
	*c42_out = c42;
	*mod_out = NOVSA_MOD_MIMO_R2_UNK;
	*evm_out = 100.0f;
	*ll_out = -10.0f;
	*pts_out = 0U;
	static const float evm_max[5] = { 0, 30.0f, 14.5f, 8.0f, 4.0f };
	static const float c42_lo[5] = { 0, -2.0f, -0.88f, -0.85f, -0.82f };
	static const float c42_hi[5] = { 0, -0.70f, -0.42f, -0.40f, -0.38f };
	static const int pts_min[5] = { 0, 4, 10, 28, 64 };
	for (int m = 1; m <= 4; m++) {
		if (m == 4 && snr_db < 23.0f) continue;
		float evm = 100.0f, llg = -10.0f;
		int nh = 0;
		score_qam_order(zr, zi, n, m, &evm, &llg, &nh);
		if (evm > evm_max[m] || c42 < c42_lo[m] || c42 > c42_hi[m]) continue;
		if (nh < pts_min[m] || llg <= 0.08f) continue;
		if (llg > *ll_out) {
			*ll_out = llg;
			*mod_out = (uint8_t)m;
			*evm_out = evm;
			*pts_out = (uint16_t)nh;
		}
	}
}

static void cache_prb_h(novsa_ws_t *ws, const novsa_cell_t *cell, const uint8_t *rl,
			const uint16_t *rk, int n, float hr_cache[4][168], float hi_cache[4][168])
{
	int cur_l = -1;
	for (int i = 0; i < n; i++) {
		if (rl[i] != cur_l) {
			cur_l = rl[i];
			novsa_interp_h_sym(ws, cell, cur_l);
		}
		for (int a = 0; a < 4; a++) {
			hr_cache[a][i] = ws->sym_h_re[a][rk[i]];
			hi_cache[a][i] = ws->sym_h_im[a][rk[i]];
		}
	}
}

static void eq_from_cache(const novsa_ws_t *ws, int ports, const uint8_t *rl, const uint16_t *rk,
			  const float hr[4][168], const float hi[4][168], int n,
			  int mode, float *zr, float *zi)
{
	static const float wr[4] = { 1.0f, -1.0f, 0.0f, 0.0f };
	static const float wi[4] = { 0.0f, 0.0f, 1.0f, -1.0f };
	if (mode == 1) {
		int i = 0;
		for (int g = 0; g < n && i < n; g++) {
			if (i + 1 < n && rl[i] == rl[i + 1]) {
				float r0r, r0i, r1r, r1i, h[4][2];
				novsa_grid_get(ws, rl[i], rk[i], &r0r, &r0i);
				novsa_grid_get(ws, rl[i + 1], rk[i + 1], &r1r, &r1i);
				for (int a = 0; a < 4; a++) {
					h[a][0] = 0.5f * (hr[a][i] + hr[a][i + 1]);
					h[a][1] = 0.5f * (hi[a][i] + hi[a][i + 1]);
				}
				novsa_sfbc_pair(ports, ((i / 2) & 1) == 0,
						r0r, r0i, r1r, r1i, h,
						&zr[i], &zi[i], &zr[i + 1], &zi[i + 1]);
				i += 2;
			} else {
				float rr, ri;
				novsa_grid_get(ws, rl[i], rk[i], &rr, &ri);
				const float nn = hr[0][i] * hr[0][i] + hi[0][i] * hi[0][i] + 1e-9f;
				zr[i] = (hr[0][i] * rr + hi[0][i] * ri) / nn;
				zi[i] = (hr[0][i] * ri - hi[0][i] * rr) / nn;
				i++;
			}
		}
		return;
	}
	for (int i = 0; i < n; i++) {
		float rr, ri;
		novsa_grid_get(ws, rl[i], rk[i], &rr, &ri);
		float h0r = hr[0][i], h0i = hi[0][i];
		if (mode >= 2 && mode <= 5) {
			const int cb = mode - 2;
			h0r = NV_SQRT1_2 * (h0r + wr[cb] * hr[1][i] - wi[cb] * hi[1][i]);
			h0i = NV_SQRT1_2 * (h0i + wr[cb] * hi[1][i] + wi[cb] * hr[1][i]);
		}
		const float nn = h0r * h0r + h0i * h0i + 1e-9f;
		zr[i] = (h0r * rr + h0i * ri) / nn;
		zi[i] = (h0r * ri - h0i * rr) / nn;
	}
}

static void save_best_const(novsa_sf_res_t *res, uint8_t mod, float evm, float c42,
			    const float *zr, const float *zi, int n)
{
	if (mod >= NOVSA_MOD_COUNT || mod == NOVSA_MOD_IDLE) return;
	if (res->best_evm_pct[mod] > 0.0f && evm >= res->best_evm_pct[mod]) return;
	res->best_evm_pct[mod] = evm;
	res->best_c42[mod] = c42;
	const int cnt = (n < NOVSA_CONST_MAX) ? n : NOVSA_CONST_MAX;
	res->const_n[mod] = (uint16_t)cnt;
	for (int i = 0; i < cnt; i++) {
		const float cr = fmaxf(-3.9f, fminf(3.9f, zr[i]));
		const float ci = fmaxf(-3.9f, fminf(3.9f, zi[i]));
		res->const_pts[mod][i].i_q12 = (int16_t)lrintf(cr * 4096.0f);
		res->const_pts[mod][i].q_q12 = (int16_t)lrintf(ci * 4096.0f);
	}
}

static void analyze_one_prb(novsa_ws_t *ws, const novsa_cell_t *cell,
			    int sf, int rb, novsa_sf_res_t *res)
{
	uint8_t rl[168];
	uint16_t rk[168];
	const int n = collect_prb_res(cell, sf, res->ctrl.n_ctrl_syms, rb, rl, rk);
	novsa_prb_res_t *out = &res->prb[rb];
	out->n_res = (uint16_t)n;
	if (n < 24) return;
	float psum = 0.0f;
	for (int i = 0; i < n; i++) {
		float rr, ri;
		novsa_grid_get(ws, rl[i], rk[i], &rr, &ri);
		psum += rr * rr + ri * ri;
	}
	const float pavg = psum / (float)n;
	out->snr_db = 10.0f * log10f(fmaxf(pavg, 1e-9f) / fmaxf(res->crs_sigma2, 1e-9f));
	out->rho_db = 10.0f * log10f(fmaxf(pavg, 1e-9f) / fmaxf(res->crs_pwr, 1e-9f));
	if (out->snr_db < 4.0f || out->rho_db < -12.0f) {
		out->mod = NOVSA_MOD_IDLE;
		res->mod_counts[NOVSA_MOD_IDLE]++;
		return;
	}
	float (*hr)[168] = ws->prb_hr, (*hi)[168] = ws->prb_hi;
	float *zr = ws->prb_zr, *zi = ws->prb_zi, *best_zr = ws->prb_bzr, *best_zi = ws->prb_bzi;
	cache_prb_h(ws, cell, rl, rk, n, hr, hi);
	float best_ll = -10.0f, best_evm = 100.0f, best_c42 = 0.0f, best_ba = 0.0f;
	uint8_t best_mod = NOVSA_MOD_MIMO_R2_UNK, best_tm = NOVSA_TM_NONE, best_cb = 0U;
	uint16_t best_pts = 0U;
	for (int m = 0; m < 7; m++) {
		if (cell->ports < 2 && m >= 1 && m <= 5) continue;
		eq_from_cache(ws, cell->ports, rl, rk, hr, hi, n, m, zr, zi);
		float ba = 0.0f;
		normalize_ab_symbols(rl, zr, zi, n, &ba);
		if (m == 6) apply_blind_phase4(zr, zi, n);
		uint8_t cm = 0U;
		float evm = 100.0f, llg = -10.0f, c42 = 0.0f;
		uint16_t nh = 0U;
		eval_eq_hyp(zr, zi, n, out->snr_db, &cm, &evm, &llg, &c42, &nh);
		const float adj = (m == 6 && best_mod != NOVSA_MOD_MIMO_R2_UNK) ? 0.25f : 0.0f;
		if (cm != NOVSA_MOD_MIMO_R2_UNK && llg - adj > best_ll) {
			best_ll = llg; best_mod = cm; best_evm = evm; best_c42 = c42; best_ba = ba; best_pts = nh;
			best_tm = (m == 0) ? NOVSA_TM_PORT0 : (m == 1) ? NOVSA_TM_SFBC : (m == 6) ? NOVSA_TM_BLIND_R1 : NOVSA_TM_TM4_R1;
			best_cb = (m >= 2 && m <= 5) ? (uint8_t)(m - 2) : 0U;
			memcpy(best_zr, zr, (size_t)n * sizeof(float));
			memcpy(best_zi, zi, (size_t)n * sizeof(float));
		} else if (best_mod == NOVSA_MOD_MIMO_R2_UNK && m == 0) {
			best_c42 = c42; best_ba = ba;
			memcpy(best_zr, zr, (size_t)n * sizeof(float));
			memcpy(best_zi, zi, (size_t)n * sizeof(float));
		}
	}
	out->mod = best_mod; out->tm = best_tm; out->codebook = best_cb;
	out->evm_pct = best_evm; out->c42 = best_c42; out->ll_gain = best_ll;
	out->rho_b_over_a_db = best_ba; out->n_pts_hit = best_pts;
	res->mod_counts[best_mod]++;
	res->active_prbs++;
	save_best_const(res, best_mod, best_evm, best_c42, best_zr, best_zi, n);
}

void novsa_analyze_pdsch(novsa_ws_t *ws, const novsa_cell_t *cell, int sf,
			 novsa_sf_res_t *res)
{
	if (!ws || !cell || !res || !res->ok) return;
	fill_power_grid(ws, cell, res);
	for (int rb = 0; rb < cell->nprb; rb++) {
		analyze_one_prb(ws, cell, sf, rb, res);
	}
	res->prb_util_pct = 100.0f * (float)res->active_prbs / (float)cell->nprb;
}

int novsa_analyze_subframe_40m(novsa_ws_t *ws, const int16_t *iq40, int n_samp,
			       const novsa_cell_t *cell, int sf, double lead_40m,
			       novsa_sf_res_t *res)
{
	if (novsa_extract_grid_and_crs(ws, iq40, n_samp, cell, sf, lead_40m, res) != 0) {
		return -1;
	}
	novsa_analyze_ctrl(ws, cell, sf, res);
	if (res->ctrl.ok && res->ctrl.n_dci_hits > 0U) {
		novsa_verify_broadcast_pdsch(ws, cell, sf, res);
	}
	novsa_analyze_pdsch(ws, cell, sf, res);
	return 0;
}
