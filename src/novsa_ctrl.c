/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoVSA v1.0.0: Control-plane analyzer — PCFICH, PHICH, PDCCH CCE activity map,
 * and broadcast-only (SI-RNTI 0xFFFF / P-RNTI 0xFFFE) DCI 1A/1C CRC-16 verifier. */
#include "novsa.h"

#include <math.h>
#include <string.h>

#define NV_SQRT2   1.41421356237309504880f
#define NV_SQRT1_2 0.70710678118654752440f

static const uint8_t g_pdcch_perm[32] = {
	1, 17, 9, 25, 5, 21, 13, 29, 3, 19, 11, 27, 7, 23, 15, 31,
	0, 16, 8, 24, 4, 20, 12, 28, 2, 18, 10, 26, 6, 22, 14, 30,
};

static const uint32_t g_cfi_cw[3] = { 0x6DB6DB6DU, 0xB6DB6DB6U, 0xDB6DB6DBU };

static uint8_t parity7(unsigned v)
{
	v &= 0x7FU;
	v ^= v >> 4;
	v ^= v >> 2;
	v ^= v >> 1;
	return (uint8_t)(v & 1U);
}

void novsa_sfbc_pair(int ports, bool even_pair,
		     float r0r, float r0i, float r1r, float r1i,
		     const float h[4][2], float *s0r, float *s0i,
		     float *s1r, float *s1i)
{
	if (ports <= 1) {
		const float nn = h[0][0] * h[0][0] + h[0][1] * h[0][1] + 1e-9f;
		*s0r = (h[0][0] * r0r + h[0][1] * r0i) / nn;
		*s0i = (h[0][0] * r0i - h[0][1] * r0r) / nn;
		*s1r = (h[0][0] * r1r + h[0][1] * r1i) / nn;
		*s1i = (h[0][0] * r1i - h[0][1] * r1r) / nn;
		return;
	}
	const int ia = (ports >= 4 && !even_pair) ? 1 : 0;
	const int ib = (ports >= 4) ? (even_pair ? 2 : 3) : 1;
	const float har = h[ia][0], hai = h[ia][1];
	const float hbr = h[ib][0], hbi = h[ib][1];
	const float nn = har * har + hai * hai + hbr * hbr + hbi * hbi + 1e-9f;
	const float sc = NV_SQRT2 / nn;
	/* 3GPP TS 36.211 Table 6.3.4.3-1: y0=(ha*x0 - hb*x1*)/sqrt(2), y1=(ha*x1 + hb*x0*)/sqrt(2). */
	*s0r = sc * (har * r0r + hai * r0i + hbr * r1r + hbi * r1i);
	*s0i = sc * (har * r0i - hai * r0r - hbr * r1i + hbi * r1r);
	*s1r = sc * (har * r1r + hai * r1i - hbr * r0r - hbi * r0i);
	*s1i = sc * (har * r1i - hai * r1r + hbr * r0i - hbi * r0r);
}

static void reg_subcarriers(int k_base, int l, int ports, int pci, int out_k[4])
{
	const bool has_crs = (l == 0) || (l == 1 && ports >= 4);
	if (!has_crs) {
		for (int i = 0; i < 4; i++) out_k[i] = k_base + i;
		return;
	}
	const int vs3 = pci % 3;
	int n = 0;
	for (int d = 0; d < 6 && n < 4; d++) {
		if ((d % 3) != vs3) out_k[n++] = k_base + d;
	}
}

static void equalize_reg(const novsa_ws_t *ws, const novsa_cell_t *cell,
			 int k_base, int l, float sr[4], float si[4])
{
	int rk[4] = { 0 };
	reg_subcarriers(k_base, l, cell->ports, cell->pci, rk);
	for (int p = 0; p < 2; p++) {
		const int ka = rk[2 * p], kb = rk[2 * p + 1];
		float r0r = 0.0f, r0i = 0.0f, r1r = 0.0f, r1i = 0.0f;
		novsa_grid_get(ws, l, ka, &r0r, &r0i);
		novsa_grid_get(ws, l, kb, &r1r, &r1i);
		float h[4][2];
		for (int a = 0; a < 4; a++) {
			h[a][0] = 0.5f * (ws->sym_h_re[a][ka] + ws->sym_h_re[a][kb]);
			h[a][1] = 0.5f * (ws->sym_h_im[a][ka] + ws->sym_h_im[a][kb]);
		}
		novsa_sfbc_pair(cell->ports, (p & 1) == 0, r0r, r0i, r1r, r1i,
				h, &sr[2 * p], &si[2 * p], &sr[2 * p + 1], &si[2 * p + 1]);
	}
}

static void push_ctrl_const(novsa_sf_res_t *res, float re, float im)
{
	if (res->ctrl_const_n >= NOVSA_CONST_MAX) return;
	const float cr = fmaxf(-3.9f, fminf(3.9f, re));
	const float ci = fmaxf(-3.9f, fminf(3.9f, im));
	res->ctrl_const[res->ctrl_const_n].i_q12 = (int16_t)lrintf(cr * 4096.0f);
	res->ctrl_const[res->ctrl_const_n].q_q12 = (int16_t)lrintf(ci * 4096.0f);
	res->ctrl_const_n++;
}

static float qpsk_evm_pct(const float *re, const float *im, int n)
{
	if (n <= 0) return 100.0f;
	float psum = 0.0f;
	for (int i = 0; i < n; i++) psum += re[i] * re[i] + im[i] * im[i];
	const float rms = sqrtf(psum / (float)n);
	if (rms < 1e-6f) return 100.0f;
	float esum = 0.0f;
	for (int i = 0; i < n; i++) {
		const float dr = fabsf(re[i] / rms) - NV_SQRT1_2;
		const float di = fabsf(im[i] / rms) - NV_SQRT1_2;
		esum += dr * dr + di * di;
	}
	return 100.0f * sqrtf(esum / (float)n);
}

static void decode_pcfich(novsa_ws_t *ws, const novsa_cell_t *cell, int sf,
			  novsa_sf_res_t *res)
{
	novsa_interp_h_sym(ws, cell, 0);
	const int nprb = cell->nprb, n_sc = 12 * nprb;
	const int k_bar = 6 * (cell->pci % (2 * nprb));
	float sym_r[16], sym_i[16], bits[32];
	for (int i = 0; i < 4; i++) {
		const int ki = (k_bar + ((i * nprb) / 2) * 6) % n_sc;
		const int rg = ki / 6;
		if (rg < NOVSA_MAX_SC / 4) ws->ctrl_used[0][rg] = 1U;
		float sr[4], si[4];
		equalize_reg(ws, cell, ki, 0, sr, si);
		for (int j = 0; j < 4; j++) {
			sym_r[4 * i + j] = sr[j];
			sym_i[4 * i + j] = si[j];
		}
	}
	float psum = 0.0f;
	for (int j = 0; j < 16; j++) psum += sym_r[j] * sym_r[j] + sym_i[j] * sym_i[j];
	const float inv_rms = (psum > 1e-9f) ? (1.0f / sqrtf(psum / 16.0f)) : 1.0f;
	for (int j = 0; j < 16; j++) push_ctrl_const(res, sym_r[j] * inv_rms, sym_i[j] * inv_rms);
	uint32_t x1 = 0U, x2 = 0U;
	const uint32_t c_init = (uint32_t)(((sf + 1) * (2 * cell->pci + 1)) << 9) + (uint32_t)cell->pci;
	novsa_gold_init(c_init, &x1, &x2);
	for (int j = 0; j < 16; j++) {
		const float g0 = novsa_gold_bit(&x1, &x2) ? -1.0f : 1.0f;
		const float g1 = novsa_gold_bit(&x1, &x2) ? -1.0f : 1.0f;
		bits[2 * j] = sym_r[j] * g0;
		bits[2 * j + 1] = sym_i[j] * g1;
	}
	float norm = 0.0f;
	for (int j = 0; j < 32; j++) norm += bits[j] * bits[j];
	const float den = sqrtf(32.0f * fmaxf(norm, 1e-9f));
	float best = -2.0f, sec = -2.0f;
	int best_cfi = 1;
	for (int c = 0; c < 3; c++) {
		float acc = 0.0f;
		for (int j = 0; j < 32; j++) {
			acc += bits[j] * (((g_cfi_cw[c] >> (31 - j)) & 1U) ? -1.0f : 1.0f);
		}
		const float score = acc / den;
		if (score > best) { sec = best; best = score; best_cfi = c + 1; }
		else if (score > sec) { sec = score; }
	}
	res->ctrl.cfi = (uint8_t)best_cfi;
	res->ctrl.n_ctrl_syms = (uint8_t)((nprb <= 10) ? (best_cfi + 1) : best_cfi);
	res->ctrl.corr = best;
	res->ctrl.margin = best - sec;
	res->ctrl.evm_pct = qpsk_evm_pct(sym_r, sym_i, 16);
	res->ctrl.ok = (best >= 0.45f && (best - sec) >= 0.15f);
}

static void phich_eval_group(const novsa_cell_t *cell, const float chip_r[12],
			     const float chip_i[12], float noise_p, novsa_sf_res_t *res)
{
	(void)cell;
	static const float w4[4][4] = {
		{ 1, 1, 1, 1 }, { 1, -1, 1, -1 }, { 1, 1, -1, -1 }, { 1, -1, -1, 1 },
	};
	for (int s = 0; s < 4; s++) {
		float ir = 0.0f, qr = 0.0f;
		for (int t = 0; t < 3; t++) {
			for (int j = 0; j < 4; j++) {
				ir += chip_r[4 * t + j] * w4[s][j];
				qr += chip_i[4 * t + j] * w4[s][j];
			}
		}
		if ((ir * ir) / 144.0f > 5.0f * noise_p) {
			res->ctrl.phich_active++;
			if (ir >= 0.0f) res->ctrl.phich_ack++; else res->ctrl.phich_nack++;
		}
		if ((qr * qr) / 144.0f > 5.0f * noise_p) {
			res->ctrl.phich_active++;
			if (qr >= 0.0f) res->ctrl.phich_ack++; else res->ctrl.phich_nack++;
		}
	}
}

static void decode_phich(novsa_ws_t *ws, const novsa_cell_t *cell, int sf,
			 novsa_sf_res_t *res)
{
	static const int div_tab[4] = { 48, 16, 8, 4 };
	const int d = div_tab[cell->phich_res & 3];
	const int n_grp = (cell->nprb + d - 1) / d;
	res->ctrl.phich_groups = (uint16_t)n_grp;
	const int n_l0 = 2 * cell->nprb, n_avail0 = n_l0 - 4;
	const int n_l1 = (cell->ports >= 4) ? (2 * cell->nprb) : (3 * cell->nprb);
	uint8_t free0[200];
	int nf0 = 0;
	for (int r = 0; r < n_l0 && r < 200; r++) {
		if (!ws->ctrl_used[0][r]) free0[nf0++] = (uint8_t)r;
	}
	uint32_t x1 = 0U, x2 = 0U;
	novsa_gold_init((uint32_t)(((sf + 1) * (2 * cell->pci + 1)) << 9) + (uint32_t)cell->pci, &x1, &x2);
	float sc[12];
	for (int i = 0; i < 12; i++) sc[i] = novsa_gold_bit(&x1, &x2) ? -1.0f : 1.0f;
	const float noise_p = fmaxf(res->crs_sigma2, 1e-8f) / fmaxf(res->crs_pwr, 1e-8f);
	for (int g = 0; g < n_grp && nf0 > 0; g++) {
		float chip_r[12], chip_i[12];
		for (int t = 0; t < 3; t++) {
			const int l = (cell->phich_ext && t < (int)res->ctrl.n_ctrl_syms) ? t : 0;
			const int n_li = (l == 0) ? n_avail0 : n_l1;
			const int ni = ((cell->pci * n_li) / n_l0 + g + (t * n_li) / 3) % n_li;
			const int rg = (l == 0) ? (int)free0[ni % nf0] : ni;
			const int step = (l == 0 || (l == 1 && cell->ports >= 4)) ? 6 : 4;
			if (rg < NOVSA_MAX_SC / 4) ws->ctrl_used[l][rg] = 1U;
			novsa_interp_h_sym(ws, cell, l);
			float sr[4], si[4];
			equalize_reg(ws, cell, rg * step, l, sr, si);
			for (int j = 0; j < 4; j++) {
				chip_r[4 * t + j] = sr[j] * sc[4 * t + j];
				chip_i[4 * t + j] = si[j] * sc[4 * t + j];
			}
		}
		phich_eval_group(cell, chip_r, chip_i, noise_p, res);
	}
}

static void subblock_perm_idx(int m_quad, int *perm_out)
{
	const int r = (m_quad + 31) / 32;
	const int n_d = 32 * r - m_quad;
	int out = 0;
	for (int c = 0; c < 32; c++) {
		const int col = (int)g_pdcch_perm[c];
		for (int row = 0; row < r; row++) {
			const int pos = row * 32 + col;
			if (pos >= n_d && out < m_quad) perm_out[out++] = pos - n_d;
		}
	}
}

void novsa_pdcch_interleave(const int *in_idx, int m_quad, int pci, int *out_idx)
{
	if (!in_idx || !out_idx || m_quad <= 0 || m_quad > NOVSA_MAX_REG) return;
	int perm[NOVSA_MAX_REG];
	subblock_perm_idx(m_quad, perm);
	for (int i = 0; i < m_quad; i++) {
		out_idx[i] = in_idx[perm[(i + (pci % m_quad)) % m_quad]];
	}
}

void novsa_pdcch_deinterleave(const int *in_idx, int m_quad, int pci, int *out_idx)
{
	if (!in_idx || !out_idx || m_quad <= 0 || m_quad > NOVSA_MAX_REG) return;
	int perm[NOVSA_MAX_REG];
	subblock_perm_idx(m_quad, perm);
	for (int i = 0; i < m_quad; i++) {
		out_idx[perm[(i + (pci % m_quad)) % m_quad]] = in_idx[i];
	}
}

int novsa_dci_payload_len(int nprb, bool tdd, int fmt)
{
	if (fmt == 0) { /* DCI 1C */
		static const int l1c[6] = { 8, 10, 12, 13, 14, 15 };
		static const int bws[6] = { 6, 15, 25, 50, 75, 100 };
		for (int i = 0; i < 6; i++) if (bws[i] == nprb) return l1c[i];
		return 0;
	}
	static const int bws[6] = { 6, 15, 25, 50, 75, 100 };
	static const int fdd[6] = { 21, 22, 25, 27, 27, 28 };
	static const int tdd_l[6] = { 23, 25, 27, 29, 30, 31 };
	for (int i = 0; i < 6; i++) if (bws[i] == nprb) return tdd ? tdd_l[i] : fdd[i];
	return 0;
}

void novsa_conv_encode_tb(const uint8_t *bits, int len, uint8_t *d0, uint8_t *d1, uint8_t *d2)
{
	if (!bits || !d0 || !d1 || !d2 || len <= 0 || len > 64) return;
	unsigned reg = 0U;
	for (int i = 0; i < 6; i++) reg = (reg << 1) | (unsigned)(bits[len - 1 - i] & 1U);
	/* Shift-register tail-biting initialization: bits[len-6 .. len-1]. */
	reg = 0U;
	for (int i = len - 6; i < len; i++) {
		reg = ((reg << 1) | (unsigned)(bits[(i + len) % len] & 1U)) & 0x3FU;
	}
	for (int i = 0; i < len; i++) {
		reg = ((reg << 1) | (unsigned)(bits[i] & 1U)) & 0x7FU;
		/* Flip bit order so parity7 matches novsa_tb_viterbi (MSB = newest bit). */
		const unsigned r = ((reg & 0x01U) << 6) | ((reg & 0x02U) << 4) |
				   ((reg & 0x04U) << 2) | (reg & 0x08U) |
				   ((reg & 0x10U) >> 2) | ((reg & 0x20U) >> 4) |
				   ((reg & 0x40U) >> 6);
		d0[i] = parity7(r & 0133U);
		d1[i] = parity7(r & 0171U);
		d2[i] = parity7(r & 0165U);
	}
}

void novsa_rate_match_cc(const uint8_t *d0, const uint8_t *d1, const uint8_t *d2,
			 int len, int e_len, uint8_t *out)
{
	const int r = (len + 31) / 32;
	const int k_pi = 32 * r;
	const int n_d = k_pi - len;
	int8_t w[3 * 96];
	const uint8_t *src[3] = { d0, d1, d2 };
	for (int s = 0; s < 3; s++) {
		int o = 0;
		for (int c = 0; c < 32; c++) {
			const int col = (int)g_pdcch_perm[c];
			for (int row = 0; row < r; row++) {
				const int pos = row * 32 + col;
				w[s * k_pi + o++] = (pos < n_d) ? -1 : (int8_t)(src[s][pos - n_d] & 1U);
			}
		}
	}
	int k = 0, idx = 0;
	for (int g = 0; g < e_len * 4 && k < e_len; g++) {
		const int8_t v = w[idx % (3 * k_pi)];
		idx++;
		if (v >= 0) out[k++] = (uint8_t)v;
	}
}

void novsa_rate_dematch_cc(const float *llr_in, int e_len, int len, float *llr_out)
{
	const int r = (len + 31) / 32;
	const int k_pi = 32 * r;
	const int n_d = k_pi - len;
	uint8_t is_null[3 * 96];
	float acc[3 * 96];
	memset(acc, 0, sizeof(acc));
	for (int s = 0; s < 3; s++) {
		int o = 0;
		for (int c = 0; c < 32; c++) {
			const int col = (int)g_pdcch_perm[c];
			for (int row = 0; row < r; row++) {
				is_null[s * k_pi + o++] = (uint8_t)((row * 32 + col) < n_d);
			}
		}
	}
	int k = 0, idx = 0;
	for (int g = 0; g < e_len * 4 && k < e_len; g++) {
		const int m = idx % (3 * k_pi);
		idx++;
		if (!is_null[m]) acc[m] += llr_in[k++];
	}
	for (int s = 0; s < 3; s++) {
		int o = 0;
		for (int c = 0; c < 32; c++) {
			const int col = (int)g_pdcch_perm[c];
			for (int row = 0; row < r; row++) {
				const int pos = row * 32 + col;
				if (pos >= n_d) llr_out[3 * (pos - n_d) + s] = acc[s * k_pi + o];
				o++;
			}
		}
	}
}

static void check_css_dci(novsa_ws_t *ws, const novsa_cell_t *cell,
			  novsa_sf_res_t *res, int cce_start, int al, int fmt)
{
	const int a_len = novsa_dci_payload_len(cell->nprb, cell->tdd, fmt);
	if (a_len <= 0 || a_len + 16 > 64) return;
	const int l_len = a_len + 16;
	const int e_len = al * 72;
	if (cce_start * 72 + e_len > (int)res->ctrl.total_cces * 72) return;
	float llr[192];
	novsa_rate_dematch_cc(&ws->pdcch_llr[cce_start * 72], e_len, l_len, llr);
	uint8_t bits[64];
	novsa_tb_viterbi(ws, llr, l_len, bits);
	const uint16_t crc = novsa_crc16_ccitt(bits, a_len);
	uint16_t rx_crc = 0U;
	for (int i = 0; i < 16; i++) rx_crc = (uint16_t)((rx_crc << 1) | (bits[a_len + i] & 1U));
	const uint16_t mask = (uint16_t)(crc ^ rx_crc);
	if (mask != 0xFFFFU && mask != 0xFFFEU) return;
	uint8_t d0[64], d1[64], d2[64], re_e[576];
	novsa_conv_encode_tb(bits, l_len, d0, d1, d2);
	novsa_rate_match_cc(d0, d1, d2, l_len, e_len, re_e);
	float dot = 0.0f, e_in = 0.0f;
	for (int i = 0; i < e_len; i++) {
		const float x = ws->pdcch_llr[cce_start * 72 + i];
		dot += x * (re_e[i] ? -1.0f : 1.0f);
		e_in += x * x;
	}
	const float corr = dot / sqrtf((float)e_len * fmaxf(e_in, 1e-9f));
	if (corr < 0.55f || res->ctrl.n_dci_hits >= NOVSA_MAX_DCI_HITS) return;
	novsa_dci_hit_t *hit = &res->ctrl.dci_hits[res->ctrl.n_dci_hits++];
	hit->rnti_kind = (mask == 0xFFFFU) ? NOVSA_RNTI_SI : NOVSA_RNTI_PAGING;
	hit->fmt = (uint8_t)fmt;
	hit->cce_start = (uint8_t)cce_start;
	hit->al = (uint8_t)al;
	hit->mcs = (uint8_t)(fmt ? 0 : ((bits[a_len - 5] << 4) | (bits[a_len - 4] << 3) |
					(bits[a_len - 3] << 2) | (bits[a_len - 2] << 1) |
					bits[a_len - 1]));
	hit->n_prb_alloc = 0U;
	hit->a_len = (uint8_t)a_len;
	memcpy(hit->payload_bits, bits, (size_t)((a_len < 32) ? a_len : 32));
	hit->soft_corr = corr;
}

static void collect_pdcch_regs(const novsa_ws_t *ws, const novsa_cell_t *cell,
			       int n_ctrl, int *n_reg, int *n_total,
			       uint16_t reg_k[NOVSA_MAX_REG], uint8_t reg_l[NOVSA_MAX_REG])
{
	const int n_sc = 12 * cell->nprb;
	int nr = 0, tot = 0;
	for (int k = 0; k < n_sc; k++) {
		for (int l = 0; l < n_ctrl && l < 3; l++) {
			const int step = (l == 0 || (l == 1 && cell->ports >= 4)) ? 6 : 4;
			if ((k % step) != 0) continue;
			tot++;
			const int rg = k / step;
			if (rg < NOVSA_MAX_SC / 4 && ws->ctrl_used[l][rg]) continue;
			if (nr < NOVSA_MAX_REG) { reg_k[nr] = (uint16_t)k; reg_l[nr] = (uint8_t)l; nr++; }
		}
	}
	*n_reg = nr;
	*n_total = tot;
}

static void decode_pdcch(novsa_ws_t *ws, const novsa_cell_t *cell, int sf,
			 novsa_sf_res_t *res)
{
	int n_reg = 0, n_tot = 0;
	uint16_t *rk = ws->tmp_rk;
	uint8_t *rl = ws->tmp_rl;
	collect_pdcch_regs(ws, cell, res->ctrl.n_ctrl_syms, &n_reg, &n_tot, rk, rl);
	res->ctrl.n_reg_total = (uint16_t)n_tot;
	res->ctrl.n_reg_pdcch = (uint16_t)n_reg;
	const int n_cce = (n_reg / 9 < NOVSA_MAX_CCE) ? (n_reg / 9) : NOVSA_MAX_CCE;
	const int m_quad = n_cce * 9;
	res->ctrl.total_cces = (uint16_t)n_cce;
	if (n_cce <= 0) return;
	int *in_i = ws->tmp_idx[0];
	int *log_i = ws->tmp_idx[1];
	for (int i = 0; i < n_reg; i++) in_i[i] = i;
	novsa_pdcch_deinterleave(in_i, n_reg, cell->pci, log_i);
	for (int i = 0; i < m_quad; i++) {
		ws->reg_k[i] = rk[log_i[i]];
		ws->reg_l[i] = rl[log_i[i]];
	}
	uint32_t x1 = 0U, x2 = 0U;
	novsa_gold_init((uint32_t)((sf << 9) + cell->pci), &x1, &x2);
	for (int c = 0; c < n_cce; c++) {
		float cr[36], ci[36], psum = 0.0f;
		for (int q = 0; q < 9; q++) {
			const int gi = 9 * c + q;
			const int l = ws->reg_l[gi];
			novsa_interp_h_sym(ws, cell, l);
			float sr[4], si[4];
			equalize_reg(ws, cell, ws->reg_k[gi], l, sr, si);
			for (int j = 0; j < 4; j++) {
				cr[4 * q + j] = sr[j];
				ci[4 * q + j] = si[j];
				psum += sr[j] * sr[j] + si[j] * si[j];
				const float g0 = novsa_gold_bit(&x1, &x2) ? -1.0f : 1.0f;
				const float g1 = novsa_gold_bit(&x1, &x2) ? -1.0f : 1.0f;
				ws->pdcch_llr[72 * c + 8 * q + 2 * j] = sr[j] * g0;
				ws->pdcch_llr[72 * c + 8 * q + 2 * j + 1] = si[j] * g1;
			}
		}
		const float rho = 10.0f * log10f(fmaxf(psum / 36.0f, 1e-6f));
		const float evm = qpsk_evm_pct(cr, ci, 36);
		res->ctrl.cce_rho_db[c] = rho;
		res->ctrl.cce_evm_pct[c] = evm;
		if (rho > -10.0f && evm < 38.0f) {
			res->ctrl.cce_active[c] = 1U;
			res->ctrl.active_cces++;
		}
	}
	res->ctrl.cce_util_pct = 100.0f * (float)res->ctrl.active_cces / (float)n_cce;
	static const int al4[4] = { 0, 4, 8, 12 };
	static const int al8[2] = { 0, 8 };
	for (int i = 0; i < 4; i++) {
		check_css_dci(ws, cell, res, al4[i], 4, 0);
		check_css_dci(ws, cell, res, al4[i], 4, 1);
	}
	for (int i = 0; i < 2; i++) {
		check_css_dci(ws, cell, res, al8[i], 8, 0);
		check_css_dci(ws, cell, res, al8[i], 8, 1);
	}
}

void novsa_analyze_ctrl(novsa_ws_t *ws, const novsa_cell_t *cell, int sf,
			novsa_sf_res_t *res)
{
	if (!ws || !cell || !res || !res->ok) return;
	memset(ws->ctrl_used, 0, sizeof(ws->ctrl_used));
	decode_pcfich(ws, cell, sf, res);
	decode_phich(ws, cell, sf, res);
	decode_pdcch(ws, cell, sf, res);
}
