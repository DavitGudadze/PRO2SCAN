"""Protein class detection, per-chain core finding, and resolution profiling for PRO2SCAN."""

import math
import itertools
from collections import defaultdict, Counter

from core.constants import *
from core.constants import _MEM_WINDOW, _MEM_KD_THRESH, _MEM_MIN_REGIONS
from utils.math_utils import centroid


def _find_chain_groups(by_chain: dict) -> list:
    profiles = {c: frozenset(Counter(seq).most_common(10)) for c, seq in by_chain.items()}
    groups, assigned = [], set()

    for c, prof_c in profiles.items():
        if c in assigned: continue
        group = [c]
        assigned.add(c)
        for other, prof_other in profiles.items():
            if other in assigned: continue
            union = len(prof_c | prof_other)
            if union > 0 and len(prof_c & prof_other) / union >= 0.90:
                group.append(other)
                assigned.add(other)
        groups.append(group)
    return groups


def classify_protein_and_get_params(residues: list) -> dict:
    params = {
        'disulfide_cutoff': 4.5, 'inter_chain_threshold': 0.35, 'inter_chain_floor': 0.40,
        'dG_gate': -1.5, 'surface_ray_weight': 0.65, 'majority_buried_frac': 1.01,
        'motif_bonus_scale': 1.0, 'ff_clash_dist': 1.9, 'ff_step': 1.0,
        'ff_max_steps': 6000, 'ff_max_radius': 12.0, 'ff_min_volume': 80.0,
        'ff_touch_dist': 3.2, 'ff_depth_deep': 10.0, 'ff_depth_medium': 5.0,
        'protein_class': 'A', 'is_membrane': False,
    }

    n_residues = len(residues)
    by_chain = defaultdict(list)
    for r in residues: by_chain[r['chain']].append(r['resname'])
    n_chains = len(by_chain)

    _large_assembly = (n_residues > 1500 or n_chains > 4)
    _mem_thresh = 2.0 if _large_assembly else _MEM_KD_THRESH

    is_membrane = False
    for chain_seq in by_chain.values():
        if len(chain_seq) < _MEM_WINDOW: continue
        hot_regions, consecutive, in_hot = 0, 0, False
        for start in range(len(chain_seq) - _MEM_WINDOW + 1):
            avg_kd = sum(KYTE_DOOLITTLE.get(aa, 0.0) for aa in chain_seq[start: start + _MEM_WINDOW]) / _MEM_WINDOW
            if avg_kd > _mem_thresh:
                consecutive += 1
                if consecutive >= 2 and not in_hot:
                    hot_regions += 1
                    in_hot = True
            else:
                consecutive, in_hot = 0, False
        if hot_regions >= _MEM_MIN_REGIONS:
            is_membrane = True
            break

    cys_res = [r for r in residues if r['resname'] == 'CYS']
    n_ss = sum(1 for ra, rb in itertools.combinations(cys_res, 2)
               if ra['chain'] == rb['chain'] and math.dist(ra['coord'], rb['coord']) < 5.5)

    walker_pattern = [{'GLY'}, None, {'GLY'}, None, None, {'GLY'}]
    walker_a_found = any(
        all(p is None or seq[s + i] in p for i, p in enumerate(walker_pattern))
        for seq in by_chain.values() for s in range(len(seq) - 5)
    )

    params['chain_groups'] = _find_chain_groups(by_chain)
    symmetric = (n_chains >= 2 and all(len(g) >= 2 for g in params['chain_groups']))

    if is_membrane:
        params.update({'protein_class': 'M', 'is_membrane': True, 'ff_clash_dist': 2.2, 'ff_max_steps': 8000, 'ff_max_radius': 15.0, 'ff_min_volume': 100.0, 'ff_depth_deep': 12.0, 'ff_depth_medium': 6.0, 'ff_touch_dist': 3.5})
    elif n_chains > 4 or n_residues > 1500:
        params.update({'protein_class': 'D', 'disulfide_cutoff': 6.5, 'inter_chain_floor': 0.50, 'majority_buried_frac': 0.70, 'ff_clash_dist': 2.2, 'ff_max_steps': 10000, 'ff_max_radius': 16.0, 'ff_touch_dist': 3.5, 'ff_min_volume': 120.0, 'ff_depth_deep': 14.0, 'ff_depth_medium': 7.0})
    elif n_ss > 2:
        params.update({'protein_class': 'B', 'disulfide_cutoff': 5.0, 'ff_clash_dist': 2.0, 'ff_max_steps': 7000, 'ff_max_radius': 14.0, 'ff_touch_dist': 2.5, 'ff_min_volume': 80.0, 'ff_depth_deep': 12.0, 'ff_depth_medium': 6.0})
    elif walker_a_found:
        params.update({'protein_class': 'E', 'majority_buried_frac': 0.65, 'motif_bonus_scale': 2.5, 'ff_clash_dist': 2.0, 'ff_max_steps': 6000, 'ff_max_radius': 12.0, 'ff_depth_deep': 11.0, 'ff_depth_medium': 5.0})
    elif n_chains >= 2 and not symmetric:
        params.update({'protein_class': 'F', 'surface_ray_weight': 0.72, 'ff_clash_dist': 1.8, 'ff_max_steps': 5000, 'ff_max_radius': 10.0, 'ff_touch_dist': 2.8, 'ff_min_volume': 60.0, 'ff_depth_deep': 10.0, 'ff_depth_medium': 4.0})
    elif n_chains >= 2 and symmetric:
        params.update({'protein_class': 'C', 'ff_clash_dist': 1.9, 'ff_max_steps': 6000, 'ff_max_radius': 12.0, 'ff_depth_deep': 10.0, 'ff_depth_medium': 5.0})
    elif n_residues < 100:
        params.update({'ff_clash_dist': 1.8, 'ff_max_steps': 3000, 'ff_max_radius': 8.0, 'ff_min_volume': 40.0, 'ff_depth_deep': 8.0, 'ff_depth_medium': 3.0})

    return params


def detect_disulfide_indices_cutoff(residues: list, cutoff: float, cross_chain: bool = False) -> set:
    disulfide_idx = set()
    cys_res = [(i, r) for i, r in enumerate(residues) if r['resname'] == 'CYS']
    for (ia, ra), (ib, rb) in itertools.combinations(cys_res, 2):
        if not cross_chain and ra['chain'] != rb['chain']: continue
        if math.dist(ra['coord'], rb['coord']) < cutoff:
            disulfide_idx.update([ia, ib])
    return disulfide_idx


def find_per_chain_cores(residues: list, is_membrane: bool = False, chain_groups: dict = None) -> tuple:
    by_chain = defaultdict(list)
    for r in residues: by_chain[r['chain']].append(r)

    chain_to_group, group_res = {}, {}
    if chain_groups and all(len(g) >= 2 for g in chain_groups):
        for gid, group in enumerate(chain_groups):
            for ch in group: chain_to_group[ch] = gid
            group_res[gid] = [r for ch in group for r in by_chain.get(ch, [])]

    def _core_from_residues(res_list):
        strong_set = MEMBRANE_POLAR_STRONG if is_membrane else HYDROPHOBIC_STRONG
        weighted = [c for r in res_list for c in ([r['coord'], r['coord']] if r['resname'] in strong_set else ([r['coord']] if is_membrane or r['resname'] in HYDROPHOBIC_WEAK else []))]
        return centroid(weighted if len(weighted) >= 3 else [r['coord'] for r in res_list])

    chain_cores, chain_radii = {}, {}
    for chain, chain_res in by_chain.items():
        gid = chain_to_group.get(chain)
        hcore = _core_from_residues(group_res[gid] if gid is not None else chain_res)
        chain_cores[chain] = hcore

        dists = [math.dist(r['coord'], hcore) for r in chain_res]
        target_set = MEMBRANE_POLAR_STRONG if is_membrane else HYDROPHOBIC_STRONG
        typed_dists = [d for r, d in zip(chain_res, dists) if r['resname'] in target_set]

        chain_radii[chain] = (sum(typed_dists) / len(typed_dists) if typed_dists else 0.0, max(dists))

    return chain_cores, chain_radii


def classify_resolution(resolution: float, exp_method: str, avg_b: float, std_b: float) -> dict:
    if exp_method == 'NMR': return {'tier': 'nmr', 'b_weight': 0.0, 'dg_gate': -1.5, 'ray_width': None, 'reason': 'NMR structure — B-factor penalties disabled'}
    if exp_method == 'CRYOEM': return {'tier': 'cryoem_highres' if resolution and resolution < 2.5 else 'cryoem', 'b_weight': 1.0, 'dg_gate': -1.5, 'ray_width': None, 'reason': f"Cryo-EM {f'{resolution:.2f} Å' if resolution else 'unknown res'} — default parameters (use --high-res if needed)"}

    if resolution is not None:
        if resolution < 1.2: return {'tier': 'ultra_high_res', 'b_weight': 1.0, 'dg_gate': -1.5, 'ray_width': None, 'reason': f'Ultra-high res ({resolution:.2f} Å) — default parameters (use --high-res if needed)'}
        if resolution < 2.0: return {'tier': 'high_res', 'b_weight': 1.0, 'dg_gate': -1.5, 'ray_width': None, 'reason': f'High res ({resolution:.2f} Å) — default parameters'}
        if resolution < 2.5: return {'tier': 'standard', 'b_weight': 1.0, 'dg_gate': -1.5, 'ray_width': None, 'reason': f'Standard res ({resolution:.2f} Å) — default parameters'}
        return {'tier': 'low_res', 'b_weight': 1.0, 'dg_gate': -1.5, 'ray_width': None, 'reason': f'Low res ({resolution:.2f} Å) — default parameters (B-factors noisier but still informative)'}

    if avg_b < 10.0 and std_b < 6.0: return {'tier': 'inferred_high_res', 'b_weight': 1.0, 'dg_gate': -1.5, 'ray_width': None, 'reason': f'No REMARK 2 found — inferred high-res from avg_B={avg_b:.1f} σ={std_b:.1f} (use --high-res if needed)'}
    return {'tier': 'standard', 'b_weight': 1.0, 'dg_gate': -1.5, 'ray_width': None, 'reason': 'No resolution record — default parameters'}
