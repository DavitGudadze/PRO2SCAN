"""Thermodynamic (ΔG) scoring functions for PRO2SCAN."""

import math
import itertools
from collections import defaultdict

from core.constants import *
from engine.spatial import compute_solvent_accessibility, build_spatial_hash, query_spatial_hash


def attach_scores(residues: list, scores: list) -> None:
    if len(residues) != len(scores):
        raise ValueError(f"[PRO2SCAN] Length mismatch: {len(residues)} residues vs {len(scores)} scores.")
    for res, sc in zip(residues, scores):
        res.score = sc


def detect_motif_bonuses(residues: list) -> list:
    n = len(residues)
    bonus = [0.0] * n
    by_chain = defaultdict(list)
    for idx, r in enumerate(residues):
        by_chain[r['chain']].append((r['resnum'], idx))

    for chain, entries in by_chain.items():
        seq_indices = [idx for _, idx in sorted(entries)]
        seq_resnames = [residues[idx]['resname'] for idx in seq_indices]
        m = len(seq_resnames)

        for _, pattern, motif_bonus in WINDOW_MOTIFS:
            wlen = len(pattern)
            for start in range(m - wlen + 1):
                if all(p is None or seq_resnames[start + i] in p for i, p in enumerate(pattern)):
                    for k in range(max(0, start - 1), min(m, start + wlen + 1)):
                        idx = seq_indices[k]
                        bonus[idx] = max(bonus[idx], motif_bonus)

    _cofactor_donors = {'HIS', 'CYS'}
    for i, j in itertools.combinations(range(n), 2):
        ri, rj = residues[i], residues[j]

        if ri['resname'] in _cofactor_donors and rj['resname'] in _cofactor_donors:
            if math.dist(ri['coord'], rj['coord']) < 6.0:
                if ri['resname'] == rj['resname'] == 'HIS':
                    bonus[i], bonus[j] = max(bonus[i], 2.5), max(bonus[j], 2.5)
                elif ri['chain'] == rj['chain']:
                    bonus[i], bonus[j] = max(bonus[i], 1.5), max(bonus[j], 1.5)

        if ri['resname'] == 'TRP' and rj['resname'] == 'TRP':
            if math.dist(ri['coord'], rj['coord']) < 10.0 and ri['chain'] == rj['chain']:
                bonus[i], bonus[j] = max(bonus[i], 1.8), max(bonus[j], 1.8)

    return bonus


def classify_zone(accessibility: float) -> str:
    return 'deep' if accessibility < ACCESS_DEEP_THRESH else ('middle' if accessibility < ACCESS_MIDDLE_THRESH else 'surface')


def compute_scores(residues: list, chain_cores: dict, chain_radii: dict, cutoff: float = 10.0, alpha: float = 1.0, beta: float = 1.0, gamma: float = 1.0, pparams: dict = None, b_weight: float = 1.0) -> list:
    coords = [r['coord'] for r in residues]
    print(f"  → Computing 26-dir solvent accessibility (6Å cutoff) ...")
    raw_access = compute_solvent_accessibility(coords, cutoff=6.0)

    pparams = pparams or {}
    _inter_threshold, _inter_floor, _motif_scale = pparams.get('inter_chain_threshold', 0.35), pparams.get('inter_chain_floor', 0.40), pparams.get('motif_bonus_scale', 1.0)
    motif_bonus = [b * _motif_scale for b in detect_motif_bonuses(residues)]

    _score_cell = max(cutoff, 8.0) / 2.0
    _score_hash = build_spatial_hash(coords, cell_size=_score_cell)
    scores, n_res = [], len(residues)

    for i, r1 in enumerate(residues):
        q1 = RESIDUE_CHARGE.get(r1['resname'], DEFAULT_CHARGE)
        _b_raw = r1.get('b_factor', 20.0)
        _b_scale = min(1.0, max(0.0, (n_res - 100) / 400.0))

        bw_base = max(0.1, 1.0 - (1.0 - _b_raw / 20.0) * 0.35 * _b_scale) if _b_raw < 20.0 else max(0.1, 1.0 - _b_raw / 100.0)
        _b_weight = 1.0 if b_weight == 0.0 else (1.0 - (1.0 - bw_base) * b_weight if b_weight != 1.0 else bw_base)

        chain = r1['chain']
        core_r, surf_r = chain_radii[chain]
        core_dist = math.dist(r1['coord'], chain_cores[chain])

        desolv = -1.0 * gamma * KYTE_DOOLITTLE.get(r1['resname'], 0.0) * (1.0 - raw_access[i])
        s_pen = ROTATABLE_BONDS.get(r1['resname'], 0) * 0.5
        vdw, elec, h_bond_count = 0.0, 0.0, 0

        _nb_scores = query_spatial_hash(_score_hash, coords[i], cutoff, _score_cell)
        for j in _nb_scores:
            if i == j: continue
            d = math.dist(coords[i], coords[j])
            if d >= cutoff: continue

            if d >= LJ_MIN_D:
                _inv6 = (LJ_SIGMA / d) ** 6
                vdw += alpha * 4.0 * LJ_EPSILON * (_inv6 * _inv6 - _inv6)

            q2 = RESIDUE_CHARGE.get(residues[j]['resname'], DEFAULT_CHARGE)
            if q1 != 0.0 and q2 != 0.0: elec += beta * (q1 * q2 * 332.0) / (4.0 * d * d)
            if 2.5 <= d <= 3.5 and r1['resname'] in POLAR_H_BONDERS and residues[j]['resname'] in POLAR_H_BONDERS:
                h_bond_count += 1

        dG_total = vdw + elec + desolv + s_pen - 1.5 * min(4, h_bond_count)
        acc_score = math.exp(-((raw_access[i] - 0.4)**2) / (2 * 0.25**2))

        _nb8 = [j for j in query_spatial_hash(_score_hash, coords[i], 8.0, _score_cell) if j != i and math.dist(coords[i], coords[j]) < 8.0]
        charged_pos = sum(1 for j in _nb8 if RESIDUE_CHARGE.get(residues[j]['resname'], 0.0) > 0.05)
        charged_neg = sum(1 for j in _nb8 if RESIDUE_CHARGE.get(residues[j]['resname'], 0.0) < -0.05)

        _nb5 = [j for j in query_spatial_hash(_score_hash, coords[i], 5.0, _score_cell) if j != i and math.dist(coords[i], coords[j]) < 5.0]
        _polar_density_bonus = min(sum(1 for j in _nb5 if residues[j]['resname'] in POLAR_RESIDUES) / 6.0, 1.0) * 1.2

        _own_cw = min(1.0, core_dist / (core_r * 0.45)) if core_r > 0 else 1.0
        _min_ow = min([1.0] + [min(1.0, math.dist(r1['coord'], _ohcore) / (chain_radii[_oc][0] * _inter_threshold))
                               for _oc, _ohcore in chain_cores.items() if _oc != chain and chain_radii[_oc][0] > 0])

        scores.append({
            'dG_total': dG_total, 'dG_vdw': vdw, 'dG_elec': elec, 'dG_desolv': desolv, 'entropy': s_pen,
            'accessibility': raw_access[i], 'core_dist': core_dist, 'core_radius': core_r, 'surface_radius': surf_r,
            'signal_deep': (-dG_total + (min(charged_pos, charged_neg) * 0.3) + motif_bonus[i] + _polar_density_bonus) * max(_inter_floor, _own_cw * _min_ow) * _b_weight,
            'signal_middle': -vdw * acc_score * _b_weight,
            'signal_surface': -vdw * raw_access[i] * _b_weight,
        })
    return scores


def _compute_pocket_quality(pocket: dict, scores: list, peak_ri: int) -> float:
    dg, vol, depth, wc = -scores[peak_ri]['dG_total']/5.0, pocket.get('volume', 0.0)/500.0, pocket.get('depth', 0.0)/12.0, pocket.get('water_count', 0)/3.0
    base = (min(1.0, max(0.0, dg)) + min(1.0, max(0.0, vol)) + min(1.0, max(0.0, depth))) / 3.0
    return round(min(1.0, base * 0.9 + min(1.0, wc) * 0.1), 3)
