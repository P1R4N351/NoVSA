/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoVSA: Standalone ESP32-S3 receive-only 20 MHz 4G LTE Vector Signal Analyzer. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "esp_app_desc.h"
#include "esp_heap_caps.h"
#include "esp_sdr/esp_sdr.h"
#include "freertos/FreeRTOS.h"
#include "freertos/task.h"
#include "novsa.h"
#include "nvs_flash.h"
#include "sdr_os.h"

#define APP_FRAME_CYC     2400000ULL
#define APP_LEAD_US       40U
#define APP_NUM_CAPTURES  24

typedef struct {
	bool         locked;
	uint32_t     f_khz;
	int          gain_16m;
	int          gain_40m;
	int          n_cap_ok;
	int          n_cfi_ok;
	int          si_dci_ok;
	int          p_dci_ok;
	int          sib_crc24_ok;
	int          sib_tbs;
	int          sib_band;
	int          sib_iters;
	int          sib_fmt;
	int          sib_rnti_kind;
	int          sib_is_sib1;
	int          sib_rv_idx;
	int          si_crc24_ok;
	int          p_crc24_ok;
	int          crc24_trials;
	int          sib1_sf5_captures;
	int          phich_max;
	int          phich_sum;
	int          phich_ack_sum;
	int          phich_nack_sum;
	int          active_prb_sum;
	int          active_cce_sum;
	int          total_cce_max;
	int          cfi_hist[4];
	uint32_t     mod_counts[NOVSA_MOD_COUNT];
	float        sinr_sum;
	float        tau_sum;
	float        cfo_sum;
	float        cfi_corr_sum;
	float        ctrl_evm_sum;
	float        best_evm[NOVSA_MOD_COUNT];
	float        best_c42[NOVSA_MOD_COUNT];
	float        best_sinr;
	int          best_active_prbs;
	bool         has_grid;
	int8_t       grid_db[NOVSA_MAX_PRB][NOVSA_SYMS];
	float        cir_db[NOVSA_CIR_TAPS];
	uint16_t     ctrl_n;
	novsa_iq12_t ctrl_pts[NOVSA_CONST_MAX];
	uint16_t     const_n[NOVSA_MOD_COUNT];
	novsa_iq12_t const_pts[NOVSA_MOD_COUNT][NOVSA_CONST_MAX];
	novsa_cell_t cell;
	uint32_t     tm_counts[5];
} carrier_agg_t;

typedef struct {
	novsa_ws_t      *ws;
	novsa_sf_res_t  *res;
	uint32_t        *words;
	int16_t         *iq40;
} app_ctx_t;

static float safe_f(float x)
{
	return isfinite(x) ? x : 0.0f;
}

static void *psram_calloc(size_t n, size_t sz)
{
	void *p = heap_caps_calloc(n, sz, MALLOC_CAP_SPIRAM | MALLOC_CAP_8BIT);
	if (!p) p = heap_caps_calloc(n, sz, MALLOC_CAP_8BIT);
	return p;
}

static int lock_gain(uint32_t f_khz, int lpf, enum esp_sdr_rate rate)
{
	static const int gains[7] = { 52, 48, 44, 40, 36, 32, 28 };
	(void)esp_sdr_rx_set_lpf(lpf);
	(void)esp_sdr_set_freq_khz(f_khz);
	for (int i = 0; i < 7; i++) {
		if (esp_sdr_rx_set_gain(gains[i]) != 0) continue;
		struct esp_sdr_rx_burst b = { 0 };
		if (esp_sdr_rx_capture_at(rate, 2048U, &b, 0U, 0U, NULL) != 0 ||
		    !b.words || b.count < 256U) {
			continue;
		}
		float si = 0.0f, sq = 0.0f, s2 = 0.0f;
		int max_abs = 0;
		for (size_t k = 0U; k < b.count; k++) {
			const int ii = (int)esp_sdr_rx_i(b.words[k]);
			const int qq = (int)esp_sdr_rx_q(b.words[k]);
			const int ai = (ii < 0) ? -ii : ii;
			const int aq = (qq < 0) ? -qq : qq;
			if (ai > max_abs) max_abs = ai;
			if (aq > max_abs) max_abs = aq;
			si += (float)ii;
			sq += (float)qq;
			s2 += (float)(ii * ii + qq * qq);
		}
		const float cnt = (float)b.count;
		const float var = (s2 / cnt) - ((si / cnt) * (si / cnt) + (sq / cnt) * (sq / cnt));
		const float rms = (var > 0.0f) ? sqrtf(var) : 0.0f;
		if (max_abs < 200 && rms <= 32.0f) return gains[i];
	}
	(void)esp_sdr_rx_set_gain(28);
	return 28;
}

static int capture_span(enum esp_sdr_rate rate, uint64_t at_cyc, uint32_t max_wait_us,
			uint32_t *words_out, uint64_t *t0_out)
{
	if (at_cyc != 0ULL) {
		const uint64_t now = sdr_cycles64();
		if (at_cyc > now + 240000ULL) {
			const uint32_t sleep_us = (uint32_t)((at_cyc - now) / 240ULL - 1000ULL);
			if (sleep_us > 0U && sleep_us < 25000U) sdr_sleep_us(sleep_us);
		}
	}
	struct esp_sdr_rx_span sp = { 0 };
	if (esp_sdr_rx_capture_span_at(rate, ESP_SDR_RX_SPAN_MAX, at_cyc,
				       max_wait_us, NULL, NULL, &sp) != 0) {
		return -1;
	}
	if (sp.count < ESP_SDR_RX_SPAN_MAX) return -1;
	esp_sdr_rx_span_copy(&sp, 0U, ESP_SDR_RX_SPAN_MAX, words_out);
	if (t0_out) *t0_out = sp.t0;
	return 0;
}

static uint64_t advance_cyc(uint64_t base, uint64_t period, uint64_t lead_cyc)
{
	const uint64_t now = sdr_cycles64() + lead_cyc;
	if (base >= now || period == 0ULL) return base;
	const uint64_t k = (now - base + period - 1ULL) / period;
	return base + k * period;
}

static bool sync_and_mib(app_ctx_t *ctx, uint32_t f_khz, int max_tries,
			 carrier_agg_t *agg, uint64_t *sf0_cyc_out, int32_t *ppb_out)
{
	(void)esp_sdr_set_freq_corr_ppb(0);
	agg->gain_16m = lock_gain(f_khz, ESP_SDR_RX_LPF_AUTO, ESP_SDR_RATE_16MSPS);
	float max_pss = 0.0f;
	for (int t = 0; t < max_tries; t++) {
		uint64_t t0 = 0ULL;
		if (capture_span(ESP_SDR_RATE_16MSPS, 0ULL, 0U, ctx->words, &t0) != 0) continue;
		if (novsa_sync_16m(ctx->words, (int)ESP_SDR_RX_SPAN_MAX, ctx->ws, &agg->cell) != 0) {
			if (agg->cell.pss_metric > max_pss) max_pss = agg->cell.pss_metric;
			vTaskDelay(pdMS_TO_TICKS(2));
			continue;
		}
		sdr_console_printf("[NOVSA] SYNC f=%lu pci=%d tdd=%d pss=%.3f sss=%.3f cfo=%.0f\n",
				   (unsigned long)f_khz, agg->cell.pci, agg->cell.tdd ? 1 : 0,
				   agg->cell.pss_metric, agg->cell.sss_metric, agg->cell.cfo_hz);
		int64_t sf_off = llround(agg->cell.sf_start_16m * 15.0);
		if (agg->cell.sf_idx == 5) sf_off += 1200000LL;
		uint64_t sf0_cyc = (uint64_t)((int64_t)t0 + sf_off);
		const int32_t ppb = -(int32_t)lroundf(agg->cell.cfo_hz * 1e6f / (float)f_khz);
		(void)esp_sdr_set_freq_corr_ppb(ppb);
		(void)esp_sdr_set_freq_khz(f_khz);
		vTaskDelay(pdMS_TO_TICKS(2));
		const float lo_res = (float)esp_sdr_get_lo_residual_hz();
		agg->cell.cfo_hz = -lo_res;
		const uint64_t fcyc = (uint64_t)((int64_t)APP_FRAME_CYC * (1000000000LL + ppb) / 1000000000LL);
		for (int m = 0; m < 4 && !agg->cell.mib_ok; m++) {
			const uint64_t target = advance_cyc(sf0_cyc, fcyc, 480000ULL);
			uint64_t mt0 = 0ULL;
			if (capture_span(ESP_SDR_RATE_16MSPS, target - 12000ULL, 4000U, ctx->words, &mt0) == 0) {
				const double sf0_pos = (double)((int64_t)target - (int64_t)mt0) / 15.0;
				if (novsa_decode_mib_16m(ctx->words, (int)ESP_SDR_RX_SPAN_MAX, ctx->ws, &agg->cell, sf0_pos) == 0) {
					sf0_cyc = target;
					break;
				}
			}
		}
		if (agg->cell.mib_ok) {
			sdr_console_printf("[NOVSA] MIB_OK f=%lu nprb=%d ports=%d sfn=%d\n",
					   (unsigned long)f_khz, agg->cell.nprb, agg->cell.ports, agg->cell.sfn);
			*sf0_cyc_out = sf0_cyc;
			*ppb_out = ppb;
			agg->locked = true;
			return true;
		}
		(void)esp_sdr_set_freq_corr_ppb(0);
		(void)esp_sdr_set_freq_khz(f_khz);
		sdr_console_printf("[NOVSA] MIB_FAIL f=%lu\n", (unsigned long)f_khz);
	}
	sdr_console_printf("[NOVSA] NO_SYNC f=%lu max_pss=%.3f\n", (unsigned long)f_khz, max_pss);
	return false;
}

static void merge_sf_result(carrier_agg_t *agg, const novsa_sf_res_t *r)
{
	agg->n_cap_ok++;
	agg->sinr_sum += safe_f(r->rs_sinr_db);
	agg->tau_sum += safe_f(r->tau_rms_ns);
	agg->cfo_sum += safe_f(r->cfo_total_hz);
	agg->cfi_corr_sum += safe_f(r->ctrl.corr);
	if (r->ctrl.ok) {
		agg->n_cfi_ok++;
		agg->ctrl_evm_sum += safe_f(r->ctrl.evm_pct);
		if (r->ctrl.cfi >= 1U && r->ctrl.cfi <= 3U) agg->cfi_hist[r->ctrl.cfi]++;
	}
	agg->phich_sum += (int)r->ctrl.phich_active;
	agg->phich_ack_sum += (int)r->ctrl.phich_ack;
	agg->phich_nack_sum += (int)r->ctrl.phich_nack;
	if ((int)r->ctrl.phich_active > agg->phich_max) agg->phich_max = (int)r->ctrl.phich_active;
	agg->active_cce_sum += (int)r->ctrl.active_cces;
	if ((int)r->ctrl.total_cces > agg->total_cce_max) agg->total_cce_max = (int)r->ctrl.total_cces;
	for (uint8_t i = 0U; i < r->ctrl.n_dci_hits; i++) {
		if (r->ctrl.dci_hits[i].rnti_kind == NOVSA_RNTI_SI) agg->si_dci_ok++;
		if (r->ctrl.dci_hits[i].rnti_kind == NOVSA_RNTI_PAGING) agg->p_dci_ok++;
	}
	agg->crc24_trials += r->sib_proof.crc24_trials;
	if (r->sib_proof.ok) {
		agg->sib_crc24_ok++;
		if (r->sib_proof.rnti_kind == NOVSA_RNTI_SI) agg->si_crc24_ok++;
		if (r->sib_proof.rnti_kind == NOVSA_RNTI_PAGING) agg->p_crc24_ok++;
		if (agg->sib_tbs == 0 || r->sib_proof.is_sib1) {
			agg->sib_tbs = (int)r->sib_proof.tbs_bits;
			agg->sib_band = (int)r->sib_proof.freq_band_ind;
			agg->sib_iters = (int)r->sib_proof.turbo_iters;
			agg->sib_fmt = (int)r->sib_proof.dci_fmt;
			agg->sib_rnti_kind = r->sib_proof.rnti_kind;
			agg->sib_is_sib1 = r->sib_proof.is_sib1 ? 1 : 0;
			agg->sib_rv_idx = r->sib_proof.rv_idx;
		}
	}
	agg->active_prb_sum += (int)r->active_prbs;
	for (int m = 0; m < NOVSA_MOD_COUNT; m++) {
		agg->mod_counts[m] += r->mod_counts[m];
		if (r->const_n[m] > 0U &&
		    (agg->const_n[m] == 0U ||
		     (r->best_evm_pct[m] > 0.0f &&
		      (agg->best_evm[m] <= 0.0f || r->best_evm_pct[m] < agg->best_evm[m])))) {
			agg->const_n[m] = r->const_n[m];
			agg->best_evm[m] = r->best_evm_pct[m];
			agg->best_c42[m] = r->best_c42[m];
			memcpy(agg->const_pts[m], r->const_pts[m], (size_t)r->const_n[m] * sizeof(novsa_iq12_t));
		}
	}
	for (int rb = 0; rb < r->nprb; rb++) {
		if (r->prb[rb].tm < 5U) agg->tm_counts[r->prb[rb].tm]++;
	}
	if (agg->ctrl_n == 0U && r->ctrl.ok && r->ctrl_const_n > 0U) {
		agg->ctrl_n = r->ctrl_const_n;
		memcpy(agg->ctrl_pts, r->ctrl_const, (size_t)r->ctrl_const_n * sizeof(novsa_iq12_t));
	}
	if (!agg->has_grid || (int)r->active_prbs > agg->best_active_prbs ||
	    ((int)r->active_prbs == agg->best_active_prbs && r->rs_sinr_db > agg->best_sinr)) {
		agg->has_grid = true;
		agg->best_active_prbs = (int)r->active_prbs;
		agg->best_sinr = r->rs_sinr_db;
		memcpy(agg->grid_db, r->grid_db, sizeof(agg->grid_db));
		memcpy(agg->cir_db, r->cir_db, sizeof(agg->cir_db));
	}
}

static void capture_carrier(app_ctx_t *ctx, uint32_t f_khz, carrier_agg_t *agg)
{
	memset(agg, 0, sizeof(*agg));
	agg->f_khz = f_khz;
	uint64_t sf0_cyc = 0ULL;
	int32_t ppb = 0;
	if (!sync_and_mib(ctx, f_khz, 4, agg, &sf0_cyc, &ppb)) return;
	agg->gain_40m = lock_gain(f_khz, 12, ESP_SDR_RATE_40MSPS);
	const uint64_t fcyc = (uint64_t)((int64_t)APP_FRAME_CYC * (1000000000LL + ppb) / 1000000000LL);
	static const int fdd_sfs[APP_NUM_CAPTURES] = {
		5, 5, 5, 5, 5, 5, 5, 5, 0, 0, 0, 0, 1, 2, 3, 4, 6, 7, 8, 9, 1, 2, 3, 4,
	};
	static const int tdd_sfs[APP_NUM_CAPTURES] = {
		5, 5, 5, 5, 5, 5, 5, 5, 0, 0, 0, 0, 0, 4, 5, 9, 0, 4, 5, 9, 0, 4, 5, 9,
	};
	const int *sfs = agg->cell.tdd ? tdd_sfs : fdd_sfs;
	for (int i = 0; i < APP_NUM_CAPTURES; i++) {
		const int sf = sfs[i];
		const uint64_t base = sf0_cyc + ((uint64_t)sf * fcyc) / 10ULL;
		uint64_t target = advance_cyc(base, fcyc, 720000ULL);
		const bool sib1_window = i < 8 && sf == 5;
		if (sib1_window) {
			/* TS 36.331 5.2.1.2: SIB1 occupies SF5 in even radio frames.
			 * Base already includes the half-frame SF5 offset. */
			const uint64_t frame_delta = (target - base) / fcyc;
			if ((((uint64_t)agg->cell.sfn + frame_delta) & 1ULL) != 0ULL) target += fcyc;
		}
		const uint64_t cap_at = target - (uint64_t)APP_LEAD_US * 240ULL;
		uint64_t t0 = 0ULL;
		if (capture_span(ESP_SDR_RATE_40MSPS, cap_at, 4000U, ctx->words, &t0) != 0) continue;
		const double lead_40m = (double)((int64_t)target - (int64_t)t0) / 6.0;
		novsa_unpack_words(ctx->words, (int)ESP_SDR_RX_SPAN_MAX, ctx->iq40);
		if (novsa_analyze_subframe_40m(ctx->ws, ctx->iq40, (int)ESP_SDR_RX_SPAN_MAX,
					       &agg->cell, sf, lead_40m, ctx->res) != 0) {
			continue;
		}
		if (ctx->res->ctrl.ok) {
			const int64_t dcyc = llround((ctx->res->sym0_pos_40m - lead_40m) * 6.0);
			if (dcyc > -24000LL && dcyc < 24000LL) sf0_cyc = (uint64_t)((int64_t)sf0_cyc + dcyc);
		}
		if (sib1_window) agg->sib1_sf5_captures++;
		merge_sf_result(agg, ctx->res);
	}
}

static void print_iq_array(const char *key, const novsa_iq12_t *pts, uint16_t n)
{
	sdr_console_printf("\"%s\":[", key);
	for (uint16_t i = 0U; i < n; i++) {
		sdr_console_printf("%s[%d,%d]", i ? "," : "", (int)pts[i].i_q12, (int)pts[i].q_q12);
	}
	sdr_console_printf("]");
}

static void emit_carrier_json(const carrier_agg_t *a, bool comma)
{
	const float nc = (a->n_cap_ok > 0) ? (float)a->n_cap_ok : 1.0f;
	const float ncf = (a->n_cfi_ok > 0) ? (float)a->n_cfi_ok : 1.0f;
	sdr_console_printf("%s{\"f_khz\":%lu,\"locked\":%s,\"g16\":%d,\"g40\":%d",
			   comma ? "," : "", (unsigned long)a->f_khz,
			   a->locked ? "true" : "false", a->gain_16m, a->gain_40m);
	if (!a->locked) { sdr_console_printf("}"); return; }
	sdr_console_printf(",\"pci\":%d,\"tdd\":%d,\"nprb\":%d,\"ports\":%d,\"phich_ext\":%d,\"phich_res\":%d,\"sfn_first\":%d",
			   a->cell.pci, a->cell.tdd ? 1 : 0, a->cell.nprb, a->cell.ports,
			   a->cell.phich_ext, a->cell.phich_res, a->cell.sfn);
	sdr_console_printf(",\"n_cap\":%d,\"n_cfi_ok\":%d,\"cfi_hist\":[%d,%d,%d],\"cfi_corr\":%.3f,\"ctrl_evm\":%.2f",
			   a->n_cap_ok, a->n_cfi_ok, a->cfi_hist[1], a->cfi_hist[2], a->cfi_hist[3],
			   safe_f(a->cfi_corr_sum / nc), safe_f(a->ctrl_evm_sum / ncf));
	sdr_console_printf(",\"rs_sinr_db\":%.2f,\"tau_rms_ns\":%.2f,\"cfo_hz\":%.1f",
			   safe_f(a->sinr_sum / nc), safe_f(a->tau_sum / nc), safe_f(a->cfo_sum / nc));
	sdr_console_printf(",\"phich_max\":%d,\"phich_avg\":%.2f,\"phich_ack\":%d,\"phich_nack\":%d,\"cce_avg\":%.2f,\"cce_tot\":%d,\"si_dci\":%d,\"p_dci\":%d,\"sib_crc24_ok\":%d,\"sib_tbs\":%d,\"sib_band\":%d,\"sib_iters\":%d,\"sib_fmt\":%d",
			   a->phich_max, safe_f((float)a->phich_sum / nc),
			   a->phich_ack_sum, a->phich_nack_sum,
			   safe_f((float)a->active_cce_sum / nc), a->total_cce_max,
			   a->si_dci_ok, a->p_dci_ok, a->sib_crc24_ok,
			   a->sib_tbs, a->sib_band, a->sib_iters, a->sib_fmt);
	sdr_console_printf(",\"sib_rnti_kind\":%d,\"sib_is_sib1\":%d,\"sib_rv_idx\":%d,"
			   "\"si_crc24_ok\":%d,\"p_crc24_ok\":%d,\"crc24_trials\":%d,\"sib1_sf5_captures\":%d",
			   a->sib_rnti_kind, a->sib_is_sib1, a->sib_rv_idx,
			   a->si_crc24_ok, a->p_crc24_ok, a->crc24_trials, a->sib1_sf5_captures);
	sdr_console_printf(",\"prb_avg\":%.2f,\"mods\":[%lu,%lu,%lu,%lu,%lu,%lu],\"tm\":[%lu,%lu,%lu,%lu,%lu]",
			   safe_f((float)a->active_prb_sum / nc),
			   (unsigned long)a->mod_counts[0], (unsigned long)a->mod_counts[1],
			   (unsigned long)a->mod_counts[2], (unsigned long)a->mod_counts[3],
			   (unsigned long)a->mod_counts[4], (unsigned long)a->mod_counts[5],
			   (unsigned long)a->tm_counts[0], (unsigned long)a->tm_counts[1],
			   (unsigned long)a->tm_counts[2], (unsigned long)a->tm_counts[3],
			   (unsigned long)a->tm_counts[4]);
	sdr_console_printf(",\"evm\":[%.2f,%.2f,%.2f,%.2f,%.2f,%.2f],\"c42\":[%.3f,%.3f,%.3f,%.3f,%.3f,%.3f]",
			   safe_f(a->best_evm[0]), safe_f(a->best_evm[1]), safe_f(a->best_evm[2]),
			   safe_f(a->best_evm[3]), safe_f(a->best_evm[4]), safe_f(a->best_evm[5]),
			   safe_f(a->best_c42[0]), safe_f(a->best_c42[1]), safe_f(a->best_c42[2]),
			   safe_f(a->best_c42[3]), safe_f(a->best_c42[4]), safe_f(a->best_c42[5]));
	sdr_console_printf(",\"cir_db\":[");
	for (int i = 0; i < NOVSA_CIR_TAPS; i++) {
		sdr_console_printf("%s%.1f", i ? "," : "", safe_f(a->cir_db[i]));
	}
	sdr_console_printf("],");
	print_iq_array("ctrl_iq", a->ctrl_pts, a->ctrl_n);
	sdr_console_printf(",\"const_iq\":{");
	static const char *names[NOVSA_MOD_COUNT] = { "idle", "qpsk", "qam16", "qam64", "qam256", "r2_unk" };
	bool first = true;
	for (int m = 1; m < NOVSA_MOD_COUNT; m++) {
		if (a->const_n[m] == 0U) continue;
		if (!first) sdr_console_printf(",");
		print_iq_array(names[m], a->const_pts[m], a->const_n[m]);
		first = false;
	}
	sdr_console_printf("},\"grid_db\":[");
	if (a->has_grid) {
		for (int rb = 0; rb < a->cell.nprb; rb++) {
			sdr_console_printf("%s[", rb ? "," : "");
			for (int l = 0; l < NOVSA_SYMS; l++) {
				sdr_console_printf("%s%d", l ? "," : "", (int)a->grid_db[rb][l]);
			}
			sdr_console_printf("]");
		}
	}
	sdr_console_printf("]}");
}

void app_main(void)
{
	sdr_os_init();
	(void)nvs_flash_init();
	vTaskDelay(pdMS_TO_TICKS(1500));
	sdr_console_printf("[NOVSA] init...\n");
	if (esp_sdr_init() != 0) {
		sdr_console_printf("[NOVSA] esp_sdr_init FAILED\n");
		return;
	}
	app_ctx_t ctx = {
		.ws = (novsa_ws_t *)psram_calloc(1U, sizeof(novsa_ws_t)),
		.res = (novsa_sf_res_t *)psram_calloc(1U, sizeof(novsa_sf_res_t)),
		.words = (uint32_t *)psram_calloc(ESP_SDR_RX_SPAN_MAX, sizeof(uint32_t)),
		.iq40 = (int16_t *)psram_calloc(2U * ESP_SDR_RX_SPAN_MAX, sizeof(int16_t)),
	};
	carrier_agg_t *all_agg = (carrier_agg_t *)psram_calloc(4U, sizeof(carrier_agg_t));
	if (!ctx.ws || !ctx.res || !ctx.words || !ctx.iq40 || !all_agg) {
		sdr_console_printf("[NOVSA] OOM\n");
		return;
	}
	novsa_ws_init(ctx.ws);
	static const uint32_t targets[4] = { 1937500U, 2120000U, 2162500U, 2605000U };
	int b3_locks = 0;
	for (int t = 0; t < 10; t++) {
		(void)lock_gain(1845000U, ESP_SDR_RX_LPF_AUTO, ESP_SDR_RATE_16MSPS);
		if (capture_span(ESP_SDR_RATE_16MSPS, 0ULL, 0U, ctx.words, NULL) != 0) continue;
		novsa_cell_t c = { 0 };
		if (novsa_sync_16m(ctx.words, (int)ESP_SDR_RX_SPAN_MAX, ctx.ws, &c) == 0) b3_locks++;
	}
	for (int i = 0; i < 4; i++) {
		capture_carrier(&ctx, targets[i], &all_agg[i]);
	}
	sdr_console_printf("<<<NOVSA_JSON_BEGIN>>>\n{\"schema\":\"piranesi.novsa-live/v1\",\"version\":\"%s\",\"rx_only\":true,\"b3_ctrl_tries\":10,\"b3_ctrl_locks\":%d,\"carriers\":[",
			   esp_app_get_description()->version, b3_locks);
	for (int i = 0; i < 4; i++) {
		emit_carrier_json(&all_agg[i], i > 0);
	}
	sdr_console_printf("]}\n<<<NOVSA_JSON_END>>>\n");
	sdr_console_sync();
	(void)esp_sdr_rx_set_lpf(ESP_SDR_RX_LPF_AUTO);
	for (int w = 0; w < 60; w++) vTaskDelay(pdMS_TO_TICKS(1000));
}
