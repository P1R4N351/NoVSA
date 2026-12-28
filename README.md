# NoVSA v1.1.0

Receive-only, full-bandwidth **20 MHz (100-PRB) 4G LTE Vector Signal Analyzer & Broadcast `PDSCH` Turbo `CRC-24A` (`SIB1`) Verifier** running on a bare **ESP32-S3** using `16/40 MS/s` raw 10-bit IQ samples from the internal radio front end (no external SDR, no LNA, no TX, `0 B` `.bss`, zero dynamic allocation inside `libnovsa`).

![NoVSA Live 20 MHz 4G LTE VSA](docs/figures/fig1_novsa_live_lte_vsa.png)

## Architecture

1. **16 MS/s Synchronization & MIB (`src/novsa_sync.c`)**
   - 15-tap triangular (CIC2) anti-aliasing filter (`16 -> 1.92 MS/s`), 3-shift (`+-7.5 kHz`) Zadoff-Chu PSS detector, fine CFO search, FDD+TDD SSS detector, and 1/2/4-port `PBCH/MIB` tail-biting Viterbi decoder (`CRC-16` antenna-port mask).
   - 3GPP TS 36.211 s6.10.1.2 central 6-PRB CRS Gold sequence alignment (`skip = 2 * (110 - 6) = 208` bits).
2. **40 MS/s -> 30.72 MS/s Resampling & Channel Estimation (`src/novsa_dsp.c`)**
   - Gapless `46,080`-sample (`1.152 ms`) single-subframe capture across 3 DMA banks.
   - 8-tap Kaiser-windowed (`beta=4.5, fc=0.850`, 64-phase linear-interpolated LUT) polyphase resampler (`0.135%` EVM at `+9.0 MHz` passband edge).
   - `2048`-pt iterative radix-2 FFT, 2D CRS channel estimation (ports 0-3), residual CFO tracking, `RS-SINR` estimation, and `256`-pt CRS IFFT channel impulse response (`43.40 ns/tap`, `64` taps, `-20 dB` RMS delay spread).
3. **Control Plane Analyzer (`src/novsa_ctrl.c`)**
   - `PCFICH` (`CFI 1/2/3`) correlation, margin, and QPSK EVM.
   - `PHICH` orthogonal Walsh-Hadamard ACK/NACK group activity detector.
   - `PDCCH` `(k,l)` REG mapper, 32-column sub-block de-interleaver, per-CCE occupancy/EVM map, and broadcast-only (`SI-RNTI 0xFFFF`, `P-RNTI 0xFFFE`) `DCI 1A/1C` `CRC-16` verifier (counts only; payloads discarded).
4. **Full-Grid PDSCH Equalizer & Classifier (`src/novsa_pdsch.c`)**
   - `100-PRB x 14-symbol` multi-mode 1RX equalizer (`Port-0`, `SFBC`, `SFBC-FSTD`, `TM4` Rank-1 codebook `W0..W3`, `Blind-R1`).
   - Split `A/B` symbol normalization, 2-iteration clamped scalar gain polish, Bayesian GMM log-likelihood classifier + fourth-order cumulant `C_42` (`IDLE`, `QPSK`, `16-QAM`, `64-QAM`, `256-QAM`, `MIMO-R2/Unk`).

All large scratch arrays reside in caller-supplied `novsa_ws_t` (PSRAM on ESP32-S3), yielding `0 B` `.data`/`.bss` and `< 4 KiB` stack usage per function.

## `v1.1.0` — Live Broadcast `PDSCH` Turbo `CRC-24A` & `SIB1` Verification (`src/novsa_turbo.c`)

Adds a pure-C11, zero-heap, `0 B` `.bss` 8-state `Max-Log-MAP` LTE Turbo decoder, rate dematcher, `CRC-24A` (`0x1864CFB`), and privacy-redacted broadcast `PDSCH` (`SI-RNTI 0xFFFF` / `P-RNTI 0xFFFE`, `DCI 1A/1C`) verifier, cross-checked against `srsRAN` rate matching (`20/20` `TBS×RV` exact). Only `tbs_bits`, `freq_band_ind`, `rv_idx`, `dci_fmt`, `rnti_kind`, `is_sib1`, `turbo_iters`, and `crc24_trials` are recorded; `PLMN`, `MCC`, `MNC`, `TAC`, `CellID`, and `C-RNTI` bits are skipped without being stored.

Archived `v1.1.0` live summary: [`data/novsa_v1.1.0_live.json`](data/novsa_v1.1.0_live.json) (`novsa-v1.1.0-esp32s3-app.bin`, SHA-256 `89df86bf6f86031d874f3f3ac902454eee7d6a45aa5960360c740236dbe1f3d6`, `8/8` scheduled even-SFN `SF 5` captures per locked carrier):

| Carrier (MHz) | PRB | `RS-SINR` (dB) | `CFI` OK | `SI` DCI | `SI CRC-24A` / Trials | Representative Verified `SIB1` | `P CRC-24A` | `256-QAM` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `1937.5` | `75` | `13.82` | `24/24` | `18` | **`6 / 22`** | **`band=2` (PCS), `TBS=224`, `RV=2`, `DCI 1A`, `1` iter** | `0` | `0` |
| `2120.0` | `100` | `12.75` | `24/24` | `20` | **`9 / 9`** | **`band=4` (AWS-1), `TBS=256`, `RV=0`, `DCI 1A`, `1` iter** | `0` | `0` |
| `2162.5` | `75` | `2.44` | `4/24` | `0` | `0 / 0` | — (honest null) | `0` | `0` |
| `2605.0` | `100` | `20.39` | `24/24` | `0` | `0 / 0` | — (honest null, TDD) | `0` | `0` |

Totals: **`15/31` live `SI-RNTI` Turbo `CRC-24A` passes**, `0` paging CRC passes, `0` live `256-QAM` classifications. Host suite: **`10/10 PASS`** (`P10_FN_LEN_CHECK bad=0 while=0 alloc=0`).

## Live On-Air Results (`v1.0.0`, Bare ESP32-S3, Indoor, Zero External SDR)

Archived dataset: [`data/novsa_live.json`](data/novsa_live.json) (`schema: piranesi.novsa-live/v1`, `24` timed `40 MS/s` subframes per locked carrier).

| Carrier (MHz) | Duplex | PCI | BW / PRB | Ports | Caps | PCFICH Locked (Hist) | PCFICH Corr | Ctrl EVM | RS-SINR (dB) | `tau_rms` (ns) | PHICH avg (max) | CCE avg / tot | SI / P DCI | PRB avg | Live PDSCH Modulations (EVM / `C_42`) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `1937.5` | FDD | `156` | `15 MHz` (`75`) | `2` | `24/24` | `24/24` (`[13,11,0]`) | `0.984` | `17.32%` | `14.59` | `47.09` | `6.12` (`19`) | `4.17 / 37` | `0 / 2` | `11.92` | QPSK `43` (`4.80%` / `-1.016`), 16-QAM `30` (`10.05%` / `-0.625`), 64-QAM `1` (`7.80%` / `-0.596`), R2/Unk `212` |
| `2120.0` | FDD | `156` | `20 MHz` (`100`) | `4` | `24/24` | `24/24` (`[16,6,2]`) | `0.989` | `13.22%` | `17.51` | `32.35` | `10.25` (`28`) | `5.21 / 73` | `4 / 0` | `42.21` | QPSK `147` (`8.12%` / `-1.070`), 16-QAM `112` (`6.43%` / `-0.766`), 64-QAM `12` (`5.95%` / `-0.606`), R2/Unk `742` |
| `2162.5` | FDD | — | — | — | — | — | — | — | — | — | — | — | — | — | Unlocked on final run (`max_pss=0.221`); locked `MIB_OK` (`75 PRB`, `4-port`, `PCI=193`) on preceding 180 s run |
| `2605.0` | TDD | `156` | `20 MHz` (`100`) | `4` | `24/24` | `24/24` (`[24,0,0]`) | `0.996` | `8.03%` | `23.92` | `33.93` | `4.25` (`39`) | `0.00 / 17` | `0 / 0` | `2.33` | QPSK `48` (`6.03%` / `-0.992`), 16-QAM `8` (`6.31%` / `-0.705`) |
| `1845.0` (Ctrl) | — | — | — | — | — | — | — | — | — | — | — | — | — | — | Band 3 negative control: **`0/10` locks** |

Aggregate across the 3 locked carriers: **`72/72` (`100.0%`) live `PCFICH` locks**, **`6` live broadcast `DCI` `CRC-16` hits** (`4` `SI-RNTI`, `2` `P-RNTI`), live **`QPSK` / `16-QAM` / `64-QAM`** constellations matching theoretical 3GPP `C_42` cumulants (`-1.000`, `-0.680`, `-0.619`), and **`0/10`** false locks on the Band 3 negative control.

## Live-Verified vs. Host-Synthetic-Only Matrix

| Capability | Status | Evidence |
| --- | --- | --- |
| FDD + TDD `16 MS/s` PSS/SSS/PBCH-MIB (`75/100 PRB`, `2/4` ports) | Live-verified | `1937.5`, `2120.0`, `2605.0 MHz` |
| `40 MS/s` `PCFICH` (`CFI 1/2/3`) decoding | Live-verified | `72/72` (`corr=0.984-0.996`, `ctrl_evm=8.03-17.32%`) |
| `PHICH` orthogonal ACK/NACK activity | Live-verified | `avg=4.25-10.25`, `max=19-39` |
| `PDCCH` CCE occupancy & broadcast `SI-RNTI`/`P-RNTI` `DCI` `CRC-16` | Live-verified | `4` `SI-RNTI` (`2120.0 MHz`), `2` `P-RNTI` (`1937.5 MHz`) |
| Live `PDSCH` `QPSK`, `16-QAM`, `64-QAM` + `C_42` + `MIMO-R2/Unk` guard | Live-verified | `238` QPSK, `150` 16-QAM, `13` 64-QAM PRBs; `954` R2/Unk |
| `18 MHz` 64-tap CIR & RMS delay spread (`43.40 ns/tap`) | Live-verified | `tau_rms=32.35-47.09 ns` |
| Band 3 negative control (`1845.0 MHz`) | Live-verified | `0/10` locks |
| `256-QAM` equalization & classification | Host-synthetic-only | `TEST 2` (`EVM=2.41%`); `0` live PRBs at indoor SINR |
| `1-port` PBCH/MIB decoding | Host-synthetic-only | `TEST 6` |
| `6 / 15 / 25 / 50 PRB` bandwidths & interleaver bijection | Host-synthetic-only | `TEST 7` |
| `350 ns` 2-tap frequency-selective multipath stress test | Host-synthetic-only | `TEST 4` (`97/100` exact, `tau_rms=112.7 ns`) |
| `TM4` codebook `W0..W3` with `P_B=2` split `A/B` norm | Host-synthetic-only | `TEST 4` (`99/100` mod, `92/100` codebook) |

## Scientific Disclosures

- **1RX Rank-2 limit:** A single receive chain cannot spatially separate Rank-2 MIMO streams; PRBs above noise thresholds that do not fit any Rank-1 hypothesis are labeled `MIMO-R2/Unk` rather than misclassified as higher-order QAM.
- **`tm_counts` `uint8_t` wrap on archived run:** The capture binary stored `carrier_agg_t.tm_counts[5]` as `uint8_t`, wrapping `tm[0]` (`IDLE + MIMO-R2/Unk`) modulo `256` (`1726 -> 190` on `1937.5 MHz`, `2129 -> 81` on `2120.0 MHz`, `2344 -> 40` on `2605.0 MHz`). `tm[1..4]` did not overflow. Fixed to `uint32_t` in the published `v1.0.0` binary (`novsa-sticks3-v1.0.0.bin`); archived raw measurements remain verbatim.
- **Indoor `256-QAM` observation:** Zero live `256-QAM` PRBs were scheduled/observed indoors at `14.59-23.92 dB` `RS-SINR`.
- **`2162.5 MHz` run-to-run variance:** Reported `locked=false` (`max_pss=0.221`) on the final capture; decoded `MIB_OK` (`75 PRB`, `4-port`, `FDD`, `PCI=193`) on the prior 180 s run before serial timeout.
- **CIR tap spacing:** `256`-pt CRS IFFT at `90 kHz` subcarrier spacing yields `43.40 ns/tap`.

## Privacy & Receive-Only Invariants

- Strictly receive-only: `NOVSA_RX_ONLY=1` and post-build ELF check `firmware/no_tx.cmake` PASS (no TX symbols linked).
- Broadcast-only DCI check: only `SI-RNTI (0xFFFF)` and `P-RNTI (0xFFFE)` CRC-16 masks are tested; decoded payload bits are discarded immediately and never logged.
- Zero `MCC`, `MNC`, `LAC`, `TAC`, `CellID`, `IMSI`, `TMSI`, `C-RNTI`, coordinates, or raw IQ captures are stored or published.

## Footprint & Verification

Xtensa ESP32-S3 object footprint (`xtensa-esp32s3-elf-size`, `-Os`, `0` `-Wstack-usage=4096` warnings):

| Object | `.text + .rodata` (B) | `.data` (B) | `.bss` (B) |
| --- | --- | --- | --- |
| `novsa_dsp.c.obj` | `10,876` | `0` | `0` |
| `novsa_sync.c.obj` | `12,454` | `0` | `0` |
| `novsa_ctrl.c.obj` | `7,378` | `0` | `0` |
| `novsa_pdsch.c.obj` | `5,806` | `0` | `0` |
| **Total `libnovsa`** | **`36,514`** | **`0`** | **`0`** |

- Release firmware binary (`novsa-sticks3-v1.0.0.bin`): `268,848` B (`0x41a30`, `91%` app partition free), SHA-256 `2e764314a3e05a2756114dd6fa756d5d98292394d5a88a38f4666f0c06765bc5`.
- Host test suite (`-std=c11 -O2 -Wall -Wextra -Werror -Wconversion -Wno-sign-conversion`): **`8/8 PASS`**, `P10_FN_LEN_CHECK bad=0 while=0 alloc=0`.

```text
TEST 1 PASS (resampler_and_fft): fft_err=6.20e-06 edge9MHz_evm=0.135%
TEST 2 INFO: cfi=2(ok=1 corr=1.00) phich=3 cces=8/52 si=1 p=1 prb=96/100 sinr=31.0 cfo=1200 evm=[2.57,2.74,2.66,2.41]
TEST 2 PASS (full_20mhz_2port_sfbc_vsa): 96/100 exact
TEST 3 INFO: cfi=3(ok=1) si=1 prb=75/75 sinr=33.1
TEST 3 PASS (fstd_4port_15mhz): 75/75 exact
TEST 4 INFO: mod=99/100 cb=92/100 ba=-1.64dB
TEST 4 MP (350ns tap): mod=97/100 tau_rms=112.7ns sinr=30.3
TEST 4 PASS (tm4_codebook_and_pb_offset_and_multipath)
TEST 5 INFO: false_qam=0 r2=25 idle=25
TEST 5 PASS (anti_hallucination_mimo_r2_and_awgn)
TEST 6 FDD: pci=156 tdd=0 mib=1 nprb=100 ports=2 sfn=128 sf0=4000.0
TEST 6 TDD: pci=415 tdd=1 mib=1 nprb=100 ports=4 sfn=241 sf0=4000.0
TEST 6 PASS (sync_16m_fdd_tdd_1port_mib)
TEST 7 PASS (all_6_bandwidths_and_interleaver_bijection)
TEST 8 PASS (fault_injections_and_guards)
ALL 8 NOVSA HOST TESTS PASSED
```

## Build, Flash, Capture & Plot

```bash
# 1. Host tests & NASA P10 static checks
make test

# 2. ESP32-S3 firmware build (ESP-IDF v6.1.1, enforces no_tx.cmake)
cd firmware && idf.py build

# 3. Flash ESP32-S3 (always back up your existing firmware first!)
esptool --chip esp32s3 -p /dev/ttyACM0 -b 921600 \
  --before default-reset --after hard-reset write-flash \
  --flash-mode dio --flash-size 8MB --flash-freq 80m \
  0x0 build/bootloader/bootloader.bin \
  0x8000 build/partition_table/partition-table.bin \
  0xf000 build/ota_data_initial.bin \
  0x20000 build/novsa_fw.bin

# 4. Capture JSON telemetry over USB-Serial-JTAG & render figure
python3 scripts/capture_s3.py /dev/ttyACM0 /tmp/novsa_out.txt 420
python3 scripts/plot_novsa.py data/novsa_live.json docs/figures/fig1_novsa_live_lte_vsa.png
```

## License

AGPL-3.0-or-later. See [`LICENSE`](LICENSE).
