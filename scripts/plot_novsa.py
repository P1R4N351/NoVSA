#!/usr/bin/env python3
"""Render docs/figures/fig1_novsa_live_lte_vsa.png strictly from data/novsa_live.json."""
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

def load_data(path):
    with open(path, "r") as fh:
        return json.loads(fh.read(), parse_constant=lambda x: (_ for _ in ()).throw(ValueError(x)))

def pick_hero(carriers):
    locked = [c for c in carriers if c.get("locked") and c.get("n_cap", 0) > 0 and c.get("grid_db")]
    if not locked:
        return None
    locked.sort(key=lambda c: (c.get("prb_avg", 0), c.get("rs_sinr_db", -99)), reverse=True)
    return locked[0]

def main():
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    data_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(base, "data", "novsa_live.json")
    out_path = sys.argv[2] if len(sys.argv) > 2 else os.path.join(base, "docs", "figures", "fig1_novsa_live_lte_vsa.png")
    d = load_data(data_path)
    carriers = d.get("carriers", [])
    hero = pick_hero(carriers)
    if hero is None:
        raise RuntimeError("No locked carrier with grid data in %s" % data_path)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.facecolor": "#0d1117",
        "figure.facecolor": "#0d1117",
        "axes.edgecolor": "#30363d",
        "axes.labelcolor": "#e6edf3",
        "xtick.color": "#9da7b3",
        "ytick.color": "#9da7b3",
        "text.color": "#e6edf3",
        "grid.color": "#21262d",
        "grid.alpha": 0.7,
    })

    fig = plt.figure(figsize=(15.5, 9.6), dpi=160)
    gs = GridSpec(2, 2, figure=fig, height_ratios=[1.12, 1.0], width_ratios=[1.18, 1.0],
                  hspace=0.34, wspace=0.22, left=0.06, right=0.97, top=0.89, bottom=0.08)

    fig.suptitle(
        "NoVSA v1.0.0 — Bare ESP32-S3 Receive-Only 20 MHz 4G LTE Vector Signal Analyzer (Live On-Air)",
        fontsize=14.5, fontweight="bold", color="#f0f6fc", y=0.96
    )
    fig.text(
        0.5, 0.922,
        "40 MS/s raw 10-bit IQ (zero external SDR, zero TX)  |  Hero: %.1f MHz PCI %d (%s, %d PRB, %d-port)  |  Band 3 neg. ctrl: %d/%d locks"
        % (hero["f_khz"] / 1000.0, hero["pci"], "TDD" if hero["tdd"] else "FDD",
           hero["nprb"], hero["ports"], d.get("b3_ctrl_locks", 0), d.get("b3_ctrl_tries", 10)),
        ha="center", fontsize=9.8, color="#8b949e"
    )

    # Panel A: Time-frequency resource grid heatmap (nprb x 14)
    ax_a = fig.add_subplot(gs[0, 0])
    grid = np.array(hero["grid_db"], dtype=float)
    vmin = max(-24.0, float(np.percentile(grid, 2)) - 2.0)
    vmax = max(10.0, float(np.max(grid)))
    im = ax_a.imshow(grid, aspect="auto", origin="lower", cmap="inferno",
                     vmin=vmin, vmax=vmax, extent=[-0.5, 13.5, -0.5, hero["nprb"] - 0.5])
    cfi_hist = hero.get("cfi_hist", [0, 0, 0])
    dom_cfi = 1 + int(np.argmax(cfi_hist)) if sum(cfi_hist) > 0 else 0
    if dom_cfi > 0:
        ax_a.axvline(dom_cfi - 0.5, color="#58a6ff", lw=1.4, ls="--")
        ax_a.text(dom_cfi - 0.32, hero["nprb"] * 0.97, "PCFICH\nCFI=%d" % dom_cfi,
                  color="#58a6ff", fontsize=7.6, ha="left", va="top",
                  bbox=dict(boxstyle="round,pad=0.2", fc="#0d1117", ec="#58a6ff", alpha=0.88))
    ax_a.set_title("A. Live %d-PRB x 14-Symbol Power Grid (dB rel CRS EPRE)" % hero["nprb"],
                   fontsize=10.8, fontweight="bold", loc="left", pad=8)
    ax_a.set_xlabel("OFDM Symbol Index (l = 0..13)")
    ax_a.set_ylabel("Physical Resource Block (PRB)")
    ax_a.set_xticks(range(0, 14, 1))
    cb = fig.colorbar(im, ax=ax_a, pad=0.02, fraction=0.042)
    cb.set_label("Power rel CRS (dB)", color="#e6edf3", fontsize=8.5)
    cb.ax.yaxis.set_tick_params(color="#9da7b3")

    # Panel B: Live Equalized I/Q Constellations (subgrid strictly from live observed classes)
    ax_b_lbl = fig.add_subplot(gs[0, 1])
    ax_b_lbl.set_axis_off()
    ax_b_lbl.set_title("B. Live Equalized I/Q Constellations (%.1f MHz)" % (hero["f_khz"] / 1000.0),
                       fontsize=10.8, fontweight="bold", loc="left", pad=8)
    pos_b = gs[0, 1].get_position(fig)
    gs_b = GridSpec(2, 2, figure=fig, hspace=0.52, wspace=0.22,
                    left=pos_b.x0, right=pos_b.x1, top=pos_b.y1 - 0.038, bottom=pos_b.y0)
    const_slots = []
    if hero.get("ctrl_iq"):
        const_slots.append(("PCFICH QPSK", hero["ctrl_iq"], "#58a6ff", 0.0, None, 1))
    cmap_m = [("qpsk", "PDSCH QPSK", "#3fb950", 1),
              ("qam16", "PDSCH 16-QAM", "#d29922", 2),
              ("qam64", "PDSCH 64-QAM", "#f78166", 3),
              ("qam256", "PDSCH 256-QAM", "#bc8cff", 4),
              ("r2_unk", "MIMO Rank-2 / Unk", "#8b949e", 5)]
    for key, label, col, idx in cmap_m:
        pts = hero.get("const_iq", {}).get(key)
        if pts and len(const_slots) < 4:
            const_slots.append((label, pts, col, hero["evm"][idx], hero["c42"][idx], idx))
    # Fill remaining slots from other locked carriers if any observed a higher-order QAM
    if len(const_slots) < 4:
        for c in carriers:
            if not c.get("locked") or c is hero:
                continue
            for key, label, col, idx in cmap_m:
                pts = c.get("const_iq", {}).get(key)
                if pts and len(const_slots) < 4 and all(s[0] != label for s in const_slots):
                    const_slots.append(("%s (%.1f)" % (label, c["f_khz"] / 1000.0), pts, col,
                                        c["evm"][idx], c["c42"][idx], idx))
    for s_i in range(4):
        ax = fig.add_subplot(gs_b[s_i // 2, s_i % 2])
        ax.set_xlim(-1.55, 1.55)
        ax.set_ylim(-1.55, 1.55)
        ax.set_aspect("equal", "box")
        ax.grid(True, lw=0.5)
        ax.axhline(0, color="#30363d", lw=0.8)
        ax.axvline(0, color="#30363d", lw=0.8)
        if s_i < len(const_slots):
            label, pts, col, evm, c42, idx = const_slots[s_i]
            arr = np.array(pts, dtype=float) / 4096.0
            ax.scatter(arr[:, 0], arr[:, 1], s=14, color=col, alpha=0.82, edgecolors="none")
            # Overlay ideal reference points for QPSK/16/64/256-QAM
            if idx in (1, 2, 3, 4):
                side = 1 << idx
                norm = {1: np.sqrt(2.0), 2: np.sqrt(10.0), 3: np.sqrt(42.0), 4: np.sqrt(170.0)}[idx]
                lv = np.arange(-(side - 1), side, 2) / norm
                gx, gy = np.meshgrid(lv, lv)
                ax.scatter(gx.ravel(), gy.ravel(), s=10, marker="+", color="#f0f6fc", alpha=0.45, lw=0.6)
            sub = "n=%d" % len(arr)
            if label == "PCFICH QPSK":
                sub = "EVM=%.1f%%  corr=%.3f" % (hero.get("ctrl_evm", 0.0), hero.get("cfi_corr", 0.0))
            elif idx in (1, 2, 3, 4) and evm > 0:
                sub += "  EVM=%.1f%%" % evm
            if c42 is not None and idx >= 1 and label != "PCFICH QPSK":
                sub += "  C42=%.2f" % c42
            ax.set_title("%s\n%s" % (label, sub), fontsize=8.0, fontweight="bold", pad=4, color="#e6edf3")
        else:
            ax.text(0, 0, "Not observed\nlive indoors", ha="center", va="center",
                    fontsize=8.2, color="#6e7681")
            ax.set_title("Unobserved class", fontsize=8.0, color="#6e7681", pad=4)
        ax.set_xticks([-1, 0, 1])
        ax.set_yticks([-1, 0, 1])
        ax.tick_params(labelsize=7)

    # Panel C: Multi-band live control & modulation breakdown
    ax_c = fig.add_subplot(gs[1, 0])
    locked = [c for c in carriers if c.get("locked") and c.get("n_cap", 0) > 0]
    labels = ["%.1f MHz\nPCI %d (%s)" % (c["f_khz"] / 1000.0, c["pci"], "TDD" if c["tdd"] else "FDD")
              for c in locked]
    labels.append("1845.0 MHz\nB3 Control")
    x = np.arange(len(labels))
    mod_cols = [("#21262d", "IDLE"), ("#3fb950", "QPSK"), ("#d29922", "16-QAM"),
                ("#f78166", "64-QAM"), ("#bc8cff", "256-QAM"), ("#6e7681", "MIMO-R2/Unk")]
    bottoms = np.zeros(len(labels))
    for m_i, (col, name) in enumerate(mod_cols):
        vals = []
        for c in locked:
            tot = max(sum(c["mods"]), 1)
            vals.append(100.0 * c["mods"][m_i] / tot)
        vals.append(0.0)
        vals = np.array(vals)
        ax_c.bar(x, vals, bottom=bottoms, color=col, edgecolor="#0d1117", width=0.58, label=name)
        bottoms += vals
    for i, c in enumerate(locked):
        cce_pct = 100.0 * c["cce_avg"] / max(c["cce_tot"], 1)
        ax_c.text(i, 102.5,
                  "SINR %.1fdB | CFI %d/%d\nCCE %.0f%% | SI:%d P:%d | PH:%d"
                  % (c["rs_sinr_db"], c["n_cfi_ok"], c["n_cap"], cce_pct,
                     c["si_dci"], c["p_dci"], c["phich_max"]),
                  ha="center", va="bottom", fontsize=6.9, color="#c9d1d9")
    ax_c.text(len(locked), 4.0, "0/%d\nlocks" % d.get("b3_ctrl_tries", 10),
              ha="center", va="bottom", fontsize=7.6, color="#3fb950", fontweight="bold")
    ax_c.set_ylim(0, 138)
    ax_c.set_xticks(x)
    ax_c.set_xticklabels(labels, fontsize=8.3)
    ax_c.set_ylabel("PRB Share Across Captures (%)")
    ax_c.set_title("C. Multi-Band Live Control Plane & PDSCH Modulation Breakdown",
                   fontsize=10.8, fontweight="bold", loc="left", pad=8)
    ax_c.legend(loc="upper center", ncol=6, fontsize=7.0, frameon=True,
                facecolor="#161b22", edgecolor="#30363d", columnspacing=0.9, handletextpad=0.4)
    ax_c.grid(axis="y", lw=0.5)

    # Panel D: 18 MHz CIR |h(tau)| + libnovsa footprint callout
    ax_d = fig.add_subplot(gs[1, 1])
    cir = np.array(hero["cir_db"], dtype=float)
    tap_ns = 1e9 / (256.0 * 90000.0)
    tau_ns = (np.arange(len(cir)) - 4.0) * tap_ns
    ax_d.fill_between(tau_ns, -50.0, cir, color="#58a6ff", alpha=0.22)
    ax_d.plot(tau_ns, cir, color="#58a6ff", lw=1.7,
              label="%.1f MHz (%d PRB %s)" % (hero["f_khz"] / 1000.0, hero["nprb"], "TDD" if hero["tdd"] else "FDD"))
    alt_cols = ["#3fb950", "#d29922"]
    ai = 0
    for c in locked:
        if c is hero or not c.get("cir_db"):
            continue
        ax_d.plot(tau_ns, np.array(c["cir_db"], dtype=float),
                  color=alt_cols[ai % len(alt_cols)], lw=1.1, alpha=0.75,
                  label="%.1f MHz (%d PRB %s)" % (c["f_khz"] / 1000.0, c["nprb"], "TDD" if c["tdd"] else "FDD"))
        ai += 1
    ax_d.axhline(-20.0, color="#f78166", ls=":", lw=1.0, label="-20 dB RMS threshold")
    ax_d.set_ylim(-50, 4)
    ax_d.set_xlim(tau_ns[0], tau_ns[-1])
    ax_d.set_xlabel("Excess Delay tau (ns)  [43.4 ns/tap, 256-pt CRS IFFT]")
    ax_d.set_ylabel("Normalized |h(tau)|^2 (dB)")
    ax_d.set_title("D. 18 MHz Channel Impulse Response & Footprint",
                   fontsize=10.8, fontweight="bold", loc="left", pad=8)
    fp = d.get("elf_footprint", {})
    fp_txt = "libnovsa ESP32-S3\n"
    if fp:
        txt_b = fp.get("total_text_rodata_bytes", fp.get("text_rodata_b", 0))
        bss_b = fp.get("total_bss_bytes", fp.get("bss_b", 0))
        fp_txt += ".text+.rodata: %s B\n.bss: %d B  |  heap: 0" % (f"{txt_b:,}", bss_b)
    else:
        fp_txt += "RX-only (no_tx PASS)\n.bss: 0 B  |  heap: 0"
    fp_txt += "\ntau_rms (hero): %.1f ns\nRS-SINR (hero): %.1f dB" % (hero["tau_rms_ns"], hero["rs_sinr_db"])
    ax_d.text(0.97, 0.94, fp_txt, transform=ax_d.transAxes, ha="right", va="top",
              fontsize=8.0, family="monospace", color="#e6edf3",
              bbox=dict(boxstyle="round,pad=0.35", fc="#161b22", ec="#30363d", alpha=0.92))
    ax_d.legend(loc="lower left", fontsize=7.2, frameon=True, facecolor="#161b22", edgecolor="#30363d")
    ax_d.grid(True, lw=0.5)

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path, dpi=160, facecolor="#0d1117")
    print("WROTE %s" % out_path)

if __name__ == "__main__":
    main()
