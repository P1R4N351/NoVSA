/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoVSA v1.0.0: Receive-only 20 MHz (100-PRB) 4G LTE Vector Signal Analyzer
 * for bare ESP32-S3 (3GPP TS 36.211 / 36.212 / 36.213). Zero heap, 0 B .bss. */
#ifndef NOVSA_H
#define NOVSA_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define NOVSA_RX_ONLY       1
#define NOVSA_MAX_PRB       100
#define NOVSA_MAX_SC        1200
#define NOVSA_SYMS          14
#define NOVSA_NFFT          2048
#define NOVSA_FS_30M        30720000.0
#define NOVSA_FS_40M        40000000.0
#define NOVSA_FS_16M        16000000.0
#define NOVSA_FS_192M       1920000.0
#define NOVSA_SPAN_40M      46080
#define NOVSA_CONST_MAX     192
#define NOVSA_MAX_REG       900
#define NOVSA_MAX_CCE       88
#define NOVSA_MAX_DCI_HITS  8
#define NOVSA_CIR_TAPS      64
#define NOVSA_SINC_PHASES   64
#define NOVSA_SINC_TAPS     8

typedef enum {
	NOVSA_MOD_IDLE        = 0,
	NOVSA_MOD_QPSK        = 1,
	NOVSA_MOD_16QAM       = 2,
	NOVSA_MOD_64QAM       = 3,
	NOVSA_MOD_256QAM      = 4,
	NOVSA_MOD_MIMO_R2_UNK = 5,
	NOVSA_MOD_COUNT       = 6
} novsa_mod_t;

typedef enum {
	NOVSA_TM_NONE     = 0,
	NOVSA_TM_PORT0    = 1,
	NOVSA_TM_SFBC     = 2,
	NOVSA_TM_TM4_R1   = 3,
	NOVSA_TM_BLIND_R1 = 4
} novsa_tm_t;

typedef enum {
	NOVSA_RNTI_SI     = 1, /* 0xFFFF SI-RNTI */
	NOVSA_RNTI_PAGING = 2  /* 0xFFFE P-RNTI */
} novsa_rnti_kind_t;

typedef struct {
	bool     ok;
	bool     mib_ok;
	bool     tdd;
	int      pci;
	int      nid1;
	int      nid2;
	int      sf_idx;         /* 0 or 5 from SSS */
	int      sfn;            /* 0..1023 from MIB */
	int      nprb;           /* 6, 15, 25, 50, 75, 100 */
	int      ports;          /* 1, 2, 4 */
	int      phich_ext;      /* 0=normal, 1=extended */
	int      phich_res;      /* 0=1/6, 1=1/2, 2=1, 3=2 */
	float    cfo_hz;
	float    pss_metric;
	float    sss_metric;
	double   pss_pos_16m;    /* PSS useful start in 16 MS/s samples */
	double   sf_start_16m;   /* SF0/5 sym 0 CP start in 16 MS/s samples */
} novsa_cell_t;

typedef struct {
	uint8_t  rnti_kind;      /* novsa_rnti_kind_t (SI or PAGING only) */
	uint8_t  fmt;            /* 0=1C, 1=1A */
	uint8_t  cce_start;
	uint8_t  al;             /* 4 or 8 */
	uint8_t  mcs;            /* DCI field (0..31) or TBS index */
	uint8_t  n_prb_alloc;    /* allocated PRBs (informational PHY metric) */
	uint8_t  a_len;          /* DCI payload length in bits (1..32) */
	uint8_t  payload_bits[32]; /* broadcast SI/P-RNTI DCI payload bits only */
	float    soft_corr;      /* re-encoded soft correlation [0..1] */
} novsa_dci_hit_t;

typedef struct {
	bool     ok;
	bool     is_sib1;
	uint8_t  rnti_kind;      /* NOVSA_RNTI_SI or NOVSA_RNTI_PAGING */
	uint8_t  dci_fmt;        /* 0=1C, 1=1A */
	uint8_t  rv_idx;
	uint8_t  turbo_iters;
	uint8_t  n_prb_alloc;
	uint8_t  freq_band_ind;  /* 1..64 if SIB1 UPER valid, else 0; PLMN/TAC/CellID skipped & never stored */
	uint16_t tbs_bits;
	uint16_t crc24_trials;  /* Turbo decode attempts across DCI candidates and RVs */
	float    llr_mean;
} novsa_sib_proof_t;

typedef struct {
	bool             ok;
	uint8_t          cfi;
	uint8_t          n_ctrl_syms;
	float            corr;
	float            margin;
	float            evm_pct;
	uint16_t         phich_groups;
	uint16_t         phich_active;
	uint16_t         phich_ack;
	uint16_t         phich_nack;
	uint16_t         n_reg_total;
	uint16_t         n_reg_pdcch;
	uint16_t         total_cces;
	uint16_t         active_cces;
	float            cce_util_pct;
	uint8_t          cce_active[NOVSA_MAX_CCE];
	float            cce_rho_db[NOVSA_MAX_CCE];
	float            cce_evm_pct[NOVSA_MAX_CCE];
	uint8_t          n_dci_hits;
	novsa_dci_hit_t  dci_hits[NOVSA_MAX_DCI_HITS];
} novsa_ctrl_res_t;

typedef struct {
	int16_t  i_q12;
	int16_t  q_q12;
} novsa_iq12_t;

typedef struct {
	uint8_t  mod;            /* novsa_mod_t */
	uint8_t  tm;             /* novsa_tm_t */
	uint8_t  codebook;       /* 0..3 for TM4_R1 */
	float    snr_db;
	float    rho_db;
	float    rho_b_over_a_db;
	float    evm_pct;
	float    c42;
	float    ll_gain;        /* (LL_win - LL_gauss) / N */
	uint16_t n_res;
	uint16_t n_pts_hit;
} novsa_prb_res_t;

typedef struct {
	bool             ok;
	int              sf;
	int              nprb;
	int              ports;
	double           sym0_pos_40m;
	float            cfo_total_hz;
	float            rs_sinr_db;
	float            crs_sigma2;
	float            crs_pwr;
	float            tau_rms_ns;
	float            cir_db[NOVSA_CIR_TAPS];
	novsa_ctrl_res_t ctrl;
	novsa_sib_proof_t sib_proof;
	uint16_t         mod_counts[NOVSA_MOD_COUNT];
	uint16_t         active_prbs;
	float            prb_util_pct;
	float            best_evm_pct[NOVSA_MOD_COUNT];
	float            best_c42[NOVSA_MOD_COUNT];
	novsa_prb_res_t  prb[NOVSA_MAX_PRB];
	int8_t           grid_db[NOVSA_MAX_PRB][NOVSA_SYMS];
	uint16_t         ctrl_const_n;
	novsa_iq12_t     ctrl_const[NOVSA_CONST_MAX];
	uint16_t         const_n[NOVSA_MOD_COUNT];
	novsa_iq12_t     const_pts[NOVSA_MOD_COUNT][NOVSA_CONST_MAX];
} novsa_sf_res_t;

typedef struct {
	bool     ready;
	float    sinc_lut[NOVSA_SINC_PHASES][NOVSA_SINC_TAPS];
	float    fft_buf[2 * NOVSA_NFFT];
	float    scratch[2 * NOVSA_NFFT];
	int16_t  grid_iq[NOVSA_SYMS][2 * NOVSA_MAX_SC];
	float    grid_scale[NOVSA_SYMS];
	float    crs_p01_re[2][4][2 * NOVSA_MAX_PRB];
	float    crs_p01_im[2][4][2 * NOVSA_MAX_PRB];
	float    crs_p23_re[2][2][2 * NOVSA_MAX_PRB];
	float    crs_p23_im[2][2][2 * NOVSA_MAX_PRB];
	float    sym_h_re[4][NOVSA_MAX_SC];
	float    sym_h_im[4][NOVSA_MAX_SC];
	uint8_t  ctrl_used[3][NOVSA_MAX_SC / 4];
	uint16_t reg_k[NOVSA_MAX_REG];
	uint8_t  reg_l[NOVSA_MAX_REG];
	float    pdcch_llr[NOVSA_MAX_CCE * 72];
	int32_t  vit_pm[2][64];
	uint64_t vit_tb[200];
	int16_t  vit_soft[200];
	float    pss_ref_192[3][2 * 128];
	float    tmp_sc[4][NOVSA_MAX_SC];
	int      tmp_idx[2][NOVSA_MAX_REG];
	uint16_t tmp_rk[NOVSA_MAX_REG];
	uint8_t  tmp_rl[NOVSA_MAX_REG];
	float    prb_hr[4][168];
	float    prb_hi[4][168];
	float    prb_zr[168];
	float    prb_zi[168];
	float    prb_bzr[168];
	float    prb_bzi[168];
	float    sync_prod[2 * 1024];
	float    sync_buf[2 * 512];
	float    pbch_yr[5][72];
	float    pbch_yi[5][72];
	float    pbch_h[4][2][72];
	float    pbch_soft[480];
	int16_t  tc_alpha[2244][8];
	float    tc_sys[2244];
	float    tc_p1[2244];
	float    tc_p2[2244];
	float    tc_ext[2244];
	float    tc_wb[3 * 2272];
	uint16_t tc_pi[2240];
	int16_t  tc_sys_q[2240];
	int16_t  tc_par_q[2240];
	float    tc_pdsch_llr[8192];
} novsa_ws_t;

/* Core initialization & DSP helpers (novsa_dsp.c). */
void     novsa_ws_init(novsa_ws_t *ws);
bool     novsa_valid_nprb(int nprb);
void     novsa_fft_radix2(float *buf, int n, int dir);
void     novsa_gold_init(uint32_t c_init, uint32_t *x1, uint32_t *x2);
uint8_t  novsa_gold_bit(uint32_t *x1, uint32_t *x2);
uint16_t novsa_crc16_ccitt(const uint8_t *bits, int len);
void     novsa_tb_viterbi(novsa_ws_t *ws, const float *llr, int len, uint8_t *out);
void     novsa_unpack_words(const uint32_t *words, int n, int16_t *iq_out);
void     novsa_resample_sym_40m(const int16_t *iq40, int n_samp, double start_40m,
				float cfo_hz, const novsa_ws_t *ws, float *out_2048);
void     novsa_grid_get(const novsa_ws_t *ws, int l, int k, float *re, float *im);
void     novsa_interp_h_sym(novsa_ws_t *ws, const novsa_cell_t *cell, int l);
int      novsa_extract_grid_and_crs(novsa_ws_t *ws, const int16_t *iq40, int n_samp,
				    const novsa_cell_t *cell, int sf, double lead_40m,
				    novsa_sf_res_t *res);

/* 16 MS/s PSS/SSS/PBCH-MIB cell synchronization (novsa_sync.c). */
int      novsa_sync_16m(const uint32_t *words, int n_words, novsa_ws_t *ws,
			novsa_cell_t *cell);
int      novsa_decode_mib_16m(const uint32_t *words, int n_words, novsa_ws_t *ws,
			      novsa_cell_t *cell, double sf0_start_16m);

/* Control plane: PCFICH, PHICH, PDCCH CCE & broadcast DCI 1A/1C (novsa_ctrl.c). */
void     novsa_sfbc_pair(int ports, bool even_pair,
			 float r0r, float r0i, float r1r, float r1i,
			 const float h[4][2], float *s0r, float *s0i,
			 float *s1r, float *s1i);
void     novsa_pdcch_deinterleave(const int *in_idx, int m_quad, int pci, int *out_idx);
void     novsa_pdcch_interleave(const int *in_idx, int m_quad, int pci, int *out_idx);
int      novsa_dci_payload_len(int nprb, bool tdd, int fmt);
void     novsa_conv_encode_tb(const uint8_t *bits, int len, uint8_t *d0, uint8_t *d1, uint8_t *d2);
void     novsa_rate_match_cc(const uint8_t *d0, const uint8_t *d1, const uint8_t *d2,
			     int len, int e_len, uint8_t *out);
void     novsa_rate_dematch_cc(const float *llr_in, int e_len, int len, float *llr_out);
void     novsa_analyze_ctrl(novsa_ws_t *ws, const novsa_cell_t *cell, int sf,
			    novsa_sf_res_t *res);

/* Full-grid PDSCH equalizer & Bayesian QAM classifier (novsa_pdsch.c). */
void     novsa_analyze_pdsch(novsa_ws_t *ws, const novsa_cell_t *cell, int sf,
			     novsa_sf_res_t *res);
int      novsa_analyze_subframe_40m(novsa_ws_t *ws, const int16_t *iq40, int n_samp,
				    const novsa_cell_t *cell, int sf, double lead_40m,
				    novsa_sf_res_t *res);

/* Broadcast PDSCH Turbo (Max-Log-MAP) & CRC-24A verifier (novsa_turbo.c). */
uint32_t novsa_crc24a(const uint8_t *bits, int len);
int      novsa_turbo_qpp_params(int k_bits, int *k_cb_out, int *f1_out, int *f2_out);
int      novsa_turbo_rate_dematch(novsa_ws_t *ws, const float *llr_in, int e_len,
				  int k_cb, int rv_idx, float tail1[6], float tail2[6]);
int      novsa_turbo_decode(novsa_ws_t *ws, const float *llr_in, int e_len,
			    int tbs_bits, int rv_idx, uint8_t *tb_out, int *iters_out);
void     novsa_verify_broadcast_pdsch(novsa_ws_t *ws, const novsa_cell_t *cell,
				      int sf, novsa_sf_res_t *res);

#ifdef __cplusplus
}
#endif

#endif /* NOVSA_H */
