#!/usr/bin/env python3
"""
Leaf development simulator (SHR/SCR/SC/Auxin/SG):

Usage examples:
  python leafDevSimulator.py 1 1 1 1 1 --record_step 100000 --end_time 800000
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from typing import List, Dict, Any
import csv
import numpy as np


# -----------------------------
# Utilities
# -----------------------------

EPSILON = 1e-6


def clipped_noise(rng: np.random.Generator, sigma: float) -> float:
    """Multiplicative noise clipped to [-0.9, 0.9] then shifted by 1."""
    return 1.0 + float(np.clip(rng.normal(scale=sigma), -0.9, 0.9))


def sigmoid(a1: float, x: float, a2: float) -> float:
    """1 / (1 + exp(a1*x + a2))"""
    return 1.0 / (1.0 + np.exp(a1 * x + a2))


def mcl_list_from_identities(cell_types: List[str]) -> List[int]:
    """
    Compute mesophyll cell layers (MCL) between veins.
    """
    s = "".join(cell_types)
    parts = s.split("V")[1:-1]  # ignore leftmost/rightmost boundaries
    return [len(p) for p in parts]

def fmt_list(values: List[float], ndigits: int = 1) -> str:
    """Format list of floats as comma-separated string with fixed decimals."""
    fmt = f"{{:.{ndigits}f}}"
    return ",".join(fmt.format(float(v)) for v in values)

# -----------------------------
# Model container
# -----------------------------

@dataclass
class Params:
    # runtime
    end_time: int = 1_000_000
    record_step: int = 100000
    seed: int = 1
    noise_sigma: float = 0.05

    # Input multipliers
    SHR_coef: float = 1.0
    SCR_coef: float = 1.0
    auxin_coef: float = 1.0
    cond_S_coef: float = 1.0
    km_SC_C_coef: float = 1.0

    # Domain expansion (35S)
    SHR_35S: int = 0  # 1: ectopic expression; 0: restricted

    # Nutrient->vein threshold coupling
    auxin_upper0: float = 30.0
    alpha: float = -0.5
    SG_ref: float = 50.0

    # initial tissue architecture
    initial_m_cells_between_veins: int = 5


@dataclass
class CellState:
    """
    Per-cell state, stored as plain python primitives for speed.
    """
    cell_type: str  # 'V' or 'M'
    vol: float
    # concentrations: SHR, SCR, SC, auxin, SG
    shr: float
    scr: float
    sc: float
    aux: float
    sg: float
    # per-cell v_max/noise: vm_S, vm_C, vm_SC, vm_aux, vm_growth, cond_coef
    vm_S: float
    vm_C: float
    vm_SC: float
    vm_aux: float
    vm_growth: float
    cond_coef: float


# -----------------------------
# Model initialization
# -----------------------------

def build_default_rates(p: Params) -> Dict[str, Any]:
    """Compute all scalar parameters that do not vary per cell."""
    # Degradation
    k_deg_S = 4e-5
    k_deg_C = 4e-5
    k_deg_SC = 4e-5
    k_deg_aux = 4e-6

    # SHR synthesis & diffusion
    vm_syn_S_V = p.SHR_coef * 2e-2
    if p.SHR_35S < 0.5:
        vm_syn_S_M = p.SHR_coef * 4e-4
    else:
        vm_syn_S_M = vm_syn_S_V

    cond_S = p.cond_S_coef * 5e-5

    # SCR synthesis (sigmoid feedback from SC)
    vm_syn_C_V = p.SCR_coef * 8e-3
    vm_syn_C_M = p.SCR_coef * 2e-2
    c0_C_SC = 0.0
    c1_C_SC = -0.2
    c2_C_SC = 2.0
    cond_C = 0.0

    # SHR-SCR complex formation
    km_SC_S = 40.0
    km_SC_C = p.km_SC_C_coef * 40.0
    vm_syn_SC_V = 5e-3
    vm_syn_SC_M = 5e-3
    cond_SC = 0.0

    # Auxin synthesis & diffusion (sigmoid regulation by SC)
    vm_syn_aux_V = 0.0
    vm_syn_aux_M = p.auxin_coef * 5.5e-4
    b0_aux_SC = 0.25 # 0.25
    b1_aux_SC = 0.2 # 0.2
    b2_aux_SC = -1.0
    b3_aux_SC = -12.0
    cond_aux = 2e-5

    # SG diffusion
    cond_SG =2e-5

    # Growth
    km_growth_SG = 20.0
    SG2growth_coef = 1
    SG2maintain_coef = 1e-5

    # SC -> growth
    a0_g_SC = 0.0
    a1_g_SC = -0.1
    a2_g_SC = 2.0

    # Auxin --| growth (your corrected version)
    d0_g_aux = 0.25
    d1_g_aux = 0.2
    d2_g_aux = -1

    # volume growth coef
    vm_Vol_growth = 4e-5

    return {
        "k_deg_S": k_deg_S,
        "k_deg_C": k_deg_C,
        "k_deg_SC": k_deg_SC,
        "k_deg_aux": k_deg_aux,

        "vm_syn_S_V": vm_syn_S_V,
        "vm_syn_S_M": vm_syn_S_M,
        "cond_S": cond_S,

        "vm_syn_C_V": vm_syn_C_V,
        "vm_syn_C_M": vm_syn_C_M,
        "c0_C_SC": c0_C_SC,
        "c1_C_SC": c1_C_SC,
        "c2_C_SC": c2_C_SC,
        "cond_C": cond_C,

        "km_SC_S": km_SC_S,
        "km_SC_C": km_SC_C,
        "vm_syn_SC_V": vm_syn_SC_V,
        "vm_syn_SC_M": vm_syn_SC_M,
        "cond_SC": cond_SC,

        "vm_syn_aux_V": vm_syn_aux_V,
        "vm_syn_aux_M": vm_syn_aux_M,
        "b0_aux_SC": b0_aux_SC,
        "b1_aux_SC": b1_aux_SC,
        "b2_aux_SC": b2_aux_SC,
        "b3_aux_SC": b3_aux_SC,
        "cond_aux": cond_aux,

        "cond_SG": cond_SG,

        "km_growth_SG": km_growth_SG,
        "SG2growth_coef": SG2growth_coef,
        "SG2maintain_coef": SG2maintain_coef,

        "a0_g_SC": a0_g_SC,
        "a1_g_SC": a1_g_SC,
        "a2_g_SC": a2_g_SC,

        "d0_g_aux": d0_g_aux,
        "d1_g_aux": d1_g_aux,
        "d2_g_aux": d2_g_aux,

        "vm_Vol_growth": vm_Vol_growth,
    }


def init_cells(p: Params, rates: Dict[str, Any]) -> List[CellState]:
    """Initialize tissue as V + M... + V with noise per-cell."""
    rng = np.random.default_rng(p.seed)

    # initial concentrations
    c_S_V, c_C_V, c_SC_V, c_aux_V, c_SG_V = 0.0, 0.0, 0.0, 0.0, p.SG_ref
    c_S_M, c_C_M, c_SC_M, c_aux_M, c_SG_M = 0.0, 0.0, 0.0, 0.0, 20.0

    def noisy_vm(vm: float) -> float:
        return vm * clipped_noise(rng, p.noise_sigma)

    def noisy_condcoef() -> float:
        return 1.0 * clipped_noise(rng, p.noise_sigma)

    def noisy_growth(vm: float) -> float:
        return vm * clipped_noise(rng, p.noise_sigma)

    cells: List[CellState] = []

    # Left vein
    cells.append(CellState(
        cell_type="V",
        vol=1.0,
        shr=c_S_V, scr=c_C_V, sc=c_SC_V, aux=c_aux_V, sg=c_SG_V,
        vm_S=noisy_vm(rates["vm_syn_S_V"]),
        vm_C=noisy_vm(rates["vm_syn_C_V"]),
        vm_SC=noisy_vm(rates["vm_syn_SC_V"]),
        vm_aux=noisy_vm(rates["vm_syn_aux_V"]),
        vm_growth=noisy_growth(rates["vm_Vol_growth"]),
        cond_coef=noisy_condcoef(),
    ))

    # Mesophyll cells between veins
    for _ in range(p.initial_m_cells_between_veins):
        cells.append(CellState(
            cell_type="M",
            vol=1.0,
            shr=c_S_M, scr=c_C_M, sc=c_SC_M, aux=c_aux_M, sg=c_SG_M,
            vm_S=noisy_vm(rates["vm_syn_S_M"]),
            vm_C=noisy_vm(rates["vm_syn_C_M"]),
            vm_SC=noisy_vm(rates["vm_syn_SC_M"]),
            vm_aux=noisy_vm(rates["vm_syn_aux_M"]),
            vm_growth=noisy_growth(rates["vm_Vol_growth"]),
            cond_coef=noisy_condcoef(),
        ))

    # Right vein
    cells.append(CellState(
        cell_type="V",
        vol=1.0,
        shr=c_S_V, scr=c_C_V, sc=c_SC_V, aux=c_aux_V, sg=c_SG_V,
        vm_S=noisy_vm(rates["vm_syn_S_V"]),
        vm_C=noisy_vm(rates["vm_syn_C_V"]),
        vm_SC=noisy_vm(rates["vm_syn_SC_V"]),
        vm_aux=noisy_vm(rates["vm_syn_aux_V"]),
        vm_growth=noisy_growth(rates["vm_Vol_growth"]),
        cond_coef=noisy_condcoef(),
    ))

    return cells


# -----------------------------
# Recording
# -----------------------------

def snapshot_row(t: int, cells: List[CellState]) -> Dict[str, str]:
    cell_types = [c.cell_type for c in cells]
    mcl = mcl_list_from_identities(cell_types)

    row = {
        "t": str(int(t)),
        "cell_types": ",".join(cell_types),
        "MCL": ",".join(str(x) for x in mcl),
        "shr": fmt_list([c.shr for c in cells], 1),
        "scr": fmt_list([c.scr for c in cells], 1),
        "sc": fmt_list([c.sc for c in cells], 1),
        "aux": fmt_list([c.aux for c in cells], 1),
        "sg": fmt_list([c.sg for c in cells], 1),
    }
    return row

# -----------------------------
# Simulation
# -----------------------------

def simulate(p: Params, out_csv: str) -> None:
    """
    Run simulation.
    """
    rates = build_default_rates(p)
    cells = init_cells(p, rates)
    rng = np.random.default_rng(p.seed)

    # Precompute constants for speed
    k_deg_S = rates["k_deg_S"]
    k_deg_C = rates["k_deg_C"]
    k_deg_SC = rates["k_deg_SC"]
    k_deg_aux = rates["k_deg_aux"]

    km_SC_S = rates["km_SC_S"]
    km_SC_C = rates["km_SC_C"]

    cond_S0 = rates["cond_S"]
    cond_C0 = rates["cond_C"]
    cond_SC0 = rates["cond_SC"]
    cond_aux0 = rates["cond_aux"]
    cond_SG0 = rates["cond_SG"]

    km_growth_SG = rates["km_growth_SG"]
    SG2growth_coef = rates["SG2growth_coef"]
    SG2maintain_coef = rates["SG2maintain_coef"]

    c0_C_SC = rates["c0_C_SC"]
    c1_C_SC = rates["c1_C_SC"]
    c2_C_SC = rates["c2_C_SC"]

    b0_aux_SC = rates["b0_aux_SC"]
    b1_aux_SC = rates["b1_aux_SC"]
    b2_aux_SC = rates["b2_aux_SC"]
    b3_aux_SC = rates["b3_aux_SC"]

    a0_g_SC = rates["a0_g_SC"]
    a1_g_SC = rates["a1_g_SC"]
    a2_g_SC = rates["a2_g_SC"]

    d0_g_aux = rates["d0_g_aux"]
    d1_g_aux = rates["d1_g_aux"]
    d2_g_aux = rates["d2_g_aux"]

    fieldnames = ["t", "cell_types", "MCL", "shr", "scr", "sc", "aux", "sg"]

    with open(out_csv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()

        # Record initial state at t=0
        writer.writerow(snapshot_row(0, cells))
        # main loop
        for t in range(1, p.end_time + 1):
            n = len(cells)
            new_cells: List[CellState] = []

            # Track old veins (at the start of this time step) and candidate new veins
            old_is_vein = [c.cell_type == "V" for c in cells]  # anchors intervals for suppression rules
            cand_newV: List[bool] = []  # aligned to new_cells indices

            for i in range(n):
                c = cells[i]
                left = cells[i - 1]
                right = cells[0] if (i + 1 == n) else cells[i + 1]

                # Effective conductances
                cond_coef = c.cond_coef
                cond_S = min(cond_coef * cond_S0, left.cond_coef * cond_S0)
                cond_C = min(cond_coef * cond_C0, left.cond_coef * cond_C0)
                cond_SC = min(cond_coef * cond_SC0, left.cond_coef * cond_SC0)
                cond_aux = min(cond_coef * cond_aux0, left.cond_coef * cond_aux0)
                cond_SG = min(cond_coef * cond_SG0, left.cond_coef * cond_SG0)

                cond_S_r = min(cond_coef * cond_S0, right.cond_coef * cond_S0)
                cond_C_r = min(cond_coef * cond_C0, right.cond_coef * cond_C0)
                cond_SC_r = min(cond_coef * cond_SC0, right.cond_coef * cond_SC0)
                cond_aux_r = min(cond_coef * cond_aux0, right.cond_coef * cond_aux0)
                cond_SG_r = min(cond_coef * cond_SG0, right.cond_coef * cond_SG0)

                cell_type = c.cell_type
                vol = c.vol

                shr = c.shr
                scr = c.scr
                sc = c.sc
                aux = c.aux
                sg = c.sg

                # --- SHR dynamics ---
                v_SHR_deg = shr * vol * k_deg_S
                v_SHR_in_l = (left.shr - shr) * cond_S
                v_SHR_in_r = (right.shr - shr) * cond_S_r

                if (shr < EPSILON) or (scr < EPSILON):
                    v_SC_syn = 0.0
                else:
                    v_SC_syn = c.vm_SC / (1.0 + km_SC_S / shr + km_SC_C / scr)

                shr = shr + (c.vm_S - v_SHR_deg + v_SHR_in_l + v_SHR_in_r - v_SC_syn) / vol

                # --- SCR dynamics ---
                v_SCR_syn = c.vm_C * (c0_C_SC + sigmoid(c1_C_SC, sc, c2_C_SC))
                v_SCR_deg = scr * vol * k_deg_C
                v_SCR_in_l = (left.scr - scr) * cond_C
                v_SCR_in_r = (right.scr - scr) * cond_C_r
                scr = scr + (v_SCR_syn - v_SCR_deg + v_SCR_in_l + v_SCR_in_r - v_SC_syn) / vol

                # --- SC dynamics ---
                v_SC_deg = sc * vol * k_deg_SC
                v_SC_in_l = (left.sc - sc) * cond_SC
                v_SC_in_r = (right.sc - sc) * cond_SC_r
                sc = sc + (v_SC_syn - v_SC_deg + v_SC_in_l + v_SC_in_r) / vol

                # Candidate flag: "this M would become a new V" (subject to post-pass rules)
                cand_this_cell = False

                # --- Auxin & growth only in M ---
                if cell_type != "V":
                    v_aux_syn = c.vm_aux * (b0_aux_SC + sigmoid(b1_aux_SC, sc, b2_aux_SC)) * sigmoid(b1_aux_SC*3/4, sc, b3_aux_SC)
                    v_aux_deg = aux * vol * k_deg_aux
                    v_aux_in_l = (left.aux - aux) * cond_aux
                    v_aux_in_r = (right.aux - aux) * cond_aux_r
                    aux = aux + (v_aux_syn - v_aux_deg + v_aux_in_l + v_aux_in_r) / vol

                    # Nutrient->threshold coupling
                    auxin_upper_local = p.auxin_upper0 * (1.0 + p.alpha * (p.SG_ref - sg) / p.SG_ref)

                    # vein formation (candidate only)
                    if aux > auxin_upper_local:
                        cand_this_cell = True
                        # Keep M-state here; actual conversion to V happens in post-pass.
                    else:
                        # growth term
                        growth_sg_term = sg / (km_growth_SG + sg)
                        growth_sc_term = (a0_g_SC + sigmoid(a1_g_SC, sc, a2_g_SC))
                        growth_aux_term = (d0_g_aux + sigmoid(d1_g_aux, aux, d2_g_aux))
                        v_growth = growth_sg_term * growth_sc_term * growth_aux_term * c.vm_growth * vol

                        # SG use term
                        v_use = SG2growth_coef * v_growth + SG2maintain_coef * vol

                        # SG diffusion
                        v_SG_in_l = (left.sg - sg) * cond_SG
                        v_SG_in_r = (right.sg - sg) * cond_SG_r
                        sg = sg + (-v_use + v_SG_in_l + v_SG_in_r) / vol
                        if sg < 0:
                            sg = 0.0

                        # Volume update + dilution
                        old_vol = vol
                        vol = old_vol + v_growth
                        if vol > EPSILON:
                            dilute = old_vol / vol
                            shr *= dilute
                            scr *= dilute
                            sc *= dilute
                            aux *= dilute
                            sg *= dilute

                        # Division
                        if vol >= 2.0:
                            # split into two daughter M cells
                            vol = vol / 2.0

                            # Daughter 1/2: copy concentrations (after dilution), new noisy v_max
                            d1 = _spawn_daughter_M(p, rates, vol, shr, scr, sc, aux, sg, rng)
                            d2 = _spawn_daughter_M(p, rates, vol, shr, scr, sc, aux, sg, rng)

                            new_cells.append(d1)
                            cand_newV.append(False)
                            new_cells.append(d2)
                            cand_newV.append(False)
                            continue  # done with this cell

                # -----------------------------
                # Append updated cell for this i
                # -----------------------------
                if old_is_vein[i]:
                    # Old vein stays vein
                    new_cells.append(CellState(
                        cell_type="V", vol=vol,
                        shr=shr, scr=scr, sc=sc, aux=aux, sg=sg,
                        vm_S=c.vm_S, vm_C=c.vm_C, vm_SC=c.vm_SC, vm_aux=c.vm_aux,
                        vm_growth=c.vm_growth, cond_coef=c.cond_coef,
                    ))
                    cand_newV.append(False)
                else:
                    # This cell is not an old V; keep as M for now
                    # If it crossed auxin threshold, mark as candidate; may convert in post-pass
                    new_cells.append(CellState(
                        cell_type="M", vol=vol,
                        shr=shr, scr=scr, sc=sc, aux=aux, sg=sg,
                        vm_S=c.vm_S, vm_C=c.vm_C, vm_SC=c.vm_SC, vm_aux=c.vm_aux,
                        vm_growth=c.vm_growth, cond_coef=c.cond_coef,
                    ))
                    cand_newV.append(cand_this_cell)

            # -----------------------------
            # Post-pass rule:
            # If multiple candidate new Vs between two neighboring old Vs:
            #   keep only the "middle" one (for 2 candidates: choose the second).
            # -----------------------------
            oldV_idx = [i for i, isv in enumerate(old_is_vein) if isv]

            if len(oldV_idx) >= 2:
                for k in range(len(oldV_idx)):
                    leftV = oldV_idx[k]
                    rightV = oldV_idx[(k + 1) % len(oldV_idx)]

                    interval = []
                    j = (leftV + 1) % n
                    while j != rightV:
                        interval.append(j)
                        j = (j + 1) % n

                    if not interval:
                        continue

                    candidates = [j for j in interval if cand_newV[j]]
                    if not candidates:
                        continue

                    # Choose the "middle" in traversal order.
                    winner = candidates[len(candidates) // 2]

                    # Convert winner to V with reset behavior
                    w = new_cells[winner]
                    new_cells[winner] = _spawn_vein_from(p, rates, w.shr, w.scr, w.sc, rng)

                    # Reset auxin in all other M cells in this interval
                    for j in interval:
                        if j == winner:
                            continue
                        if new_cells[j].cell_type != "V":
                            new_cells[j].aux = 0.0

            cells = new_cells

            # record
            if (t % p.record_step) == 0 or t == p.end_time:
                cell_types = [c.cell_type for c in cells]
                MCL_list = mcl_list_from_identities(cell_types)
                print({
                    "MCL_list": MCL_list,
                    "MCL_mean": round(float(np.mean(MCL_list)), 2) if MCL_list else 0.0,
                    "Cell_num": sum(MCL_list) + len(MCL_list) + 1
                })
                writer.writerow(snapshot_row(t, cells))

def _spawn_daughter_M(p: Params, rates: Dict[str, Any], vol: float,
                      shr: float, scr: float, sc: float, aux: float, sg: float,
                      rng: np.random.Generator) -> CellState:
    """Create a mesophyll daughter with fresh noise on v_max and cond_coef."""
    def noisy(vm: float) -> float:
        return vm * clipped_noise(rng, p.noise_sigma)

    def noisy_cond() -> float:
        return 1.0 * clipped_noise(rng, p.noise_sigma)

    return CellState(
        cell_type="M",
        vol=vol,
        shr=shr, scr=scr, sc=sc, aux=aux, sg=sg,
        vm_S=noisy(rates["vm_syn_S_M"]),
        vm_C=noisy(rates["vm_syn_C_M"]),
        vm_SC=noisy(rates["vm_syn_SC_M"]),
        vm_aux=noisy(rates["vm_syn_aux_M"]),
        vm_growth=noisy(rates["vm_Vol_growth"]),
        cond_coef=noisy_cond(),
    )


def _spawn_vein_from(p: Params, rates: Dict[str, Any],
                     shr: float, scr: float, sc: float,
                     rng: np.random.Generator) -> CellState:
    """Create a new vein cell with vein-type v_max and default vein aux/sg."""

    def noisy(vm: float) -> float:
        return vm * clipped_noise(rng, p.noise_sigma)

    def noisy_cond() -> float:
        return 1.0 * clipped_noise(rng, p.noise_sigma)

    return CellState(
        cell_type="V",
        vol=1.0,
        shr=shr, scr=scr, sc=sc, aux=0.0, sg=p.SG_ref,
        vm_S=noisy(rates["vm_syn_S_V"]),
        vm_C=noisy(rates["vm_syn_C_V"]),
        vm_SC=noisy(rates["vm_syn_SC_V"]),
        vm_aux=noisy(rates["vm_syn_aux_V"]),
        vm_growth=noisy(rates["vm_Vol_growth"]),
        cond_coef=noisy_cond(),
    )


# -----------------------------
# CLI
# -----------------------------

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="LeafDev simulator.")
    parser.add_argument("SHR_coef", type=float)
    parser.add_argument("SCR_coef", type=float)
    parser.add_argument("auxin_coef", type=float)
    parser.add_argument("cond_S_coef", type=float)
    parser.add_argument("km_SC_C_coef", type=float)

    # Runtime controls
    parser.add_argument("--end_time", type=int, default=1_000_000)
    parser.add_argument("--record_step", type=int, default=100000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--noise_sigma", type=float, default=0.05)

    # Biology toggles
    parser.add_argument("--SHR_35S", type=int, default=0)
    parser.add_argument("--auxin_upper0", type=float, default=30.0)
    parser.add_argument("--alpha", type=float, default=-0.5)
    parser.add_argument("--SG_ref", type=float, default=50.0)
    parser.add_argument("--initial_m", type=int, default=5)

    return parser.parse_args()


def main() -> None:
    args = parse_args()

    p = Params(
        end_time=args.end_time,
        record_step=args.record_step,
        seed=args.seed,
        noise_sigma=args.noise_sigma,

        SHR_coef=args.SHR_coef,
        SCR_coef=args.SCR_coef,
        auxin_coef=args.auxin_coef,
        cond_S_coef=args.cond_S_coef,
        km_SC_C_coef=args.km_SC_C_coef,

        SHR_35S=args.SHR_35S,

        auxin_upper0=args.auxin_upper0,
        alpha=args.alpha,
        SG_ref=args.SG_ref,

        initial_m_cells_between_veins=args.initial_m,
    )

    file_str_content = [p.SHR_coef, p.SCR_coef, p.auxin_coef, p.cond_S_coef, p.km_SC_C_coef, p.end_time, p.SHR_35S]
    file_str = "_".join([str(c) for c in file_str_content])
    fn_out = "leafDevSimulator_output_" + file_str + ".csv"
    simulate(p, fn_out)
    print(f"Wrote output to: {fn_out}")


if __name__ == "__main__":
    main()
