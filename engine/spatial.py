"""Ray casting, spatial hashing, solvent accessibility, and geometry baseline for PRO2SCAN."""

import math
import itertools
from collections import defaultdict

from core.constants import *
from utils.math_utils import fibonacci_sphere, dist3d, normalise, centroid, moving_average, find_peaks
from engine.protein_classification import detect_disulfide_indices_cutoff
from engine.cavity import auto_ray_width


def compute_solvent_accessibility(coords: list, cutoff: float = 6.0) -> list:
    cell_size = cutoff / 2.0 if cutoff > 0 else 3.0
    grid = build_spatial_hash(coords, cell_size=cell_size)
    access = []

    for i, c in enumerate(coords):
        open_dirs = sum(
            1 for dx, dy, dz in DIRECTIONS_26
            if not any(
                0.000001 < (d := math.dist(coords[j], c)) <= cutoff and
                ((coords[j][0]-c[0])*dx + (coords[j][1]-c[1])*dy + (coords[j][2]-c[2])*dz) / d > 0.3
                for j in query_spatial_hash(grid, c, cutoff, cell_size) if i != j
            )
        )
        access.append(open_dirs / len(DIRECTIONS_26))
    return access


def build_spatial_hash(coords: list, cell_size: float = 3.5) -> dict:
    grid = defaultdict(list)
    for i, (x, y, z) in enumerate(coords):
        grid[(int(x / cell_size), int(y / cell_size), int(z / cell_size))].append(i)
    return grid


def query_spatial_hash(grid: dict, point: tuple, radius: float, cell_size: float = 3.5) -> list:
    c = tuple(int(p / cell_size) for p in point)
    n = int(radius / cell_size) + 1
    return [i for d in itertools.product(range(-n, n + 1), repeat=3)
            for i in grid.get((c[0]+d[0], c[1]+d[1], c[2]+d[2]), [])]


def find_hydrophobic_cluster_seeds(chain_indices: list, residues: list, min_cluster_size: int = 3, grid_size: float = 15.0) -> list:
    clusters = defaultdict(list)
    for i in [idx for idx in chain_indices if residues[idx]['resname'] in HYDROPHOBIC_STRONG]:
        c = residues[i]['coord']
        clusters[(int(c[0] / grid_size), int(c[1] / grid_size), int(c[2] / grid_size))].append(i)
    return [centroid([residues[i]['coord'] for i in cells]) for cells in clusters.values() if len(cells) >= min_cluster_size]


def scan_rays(residues: list, scores: list, chain_cores: dict, chain_radii: dict, n_rays: int = 200, ray_width: float = None, pparams: dict = None) -> list:
    from engine.scoring import classify_zone
    pparams = pparams or {}
    coords, ray_results, by_chain = [r['coord'] for r in residues], [], defaultdict(list)
    for i, r in enumerate(residues): by_chain[r['chain']].append(i)

    dirs, local_seed_dirs = fibonacci_sphere(n_rays), fibonacci_sphere(max(50, n_rays // 4))
    disulfide_idx = detect_disulfide_indices_cutoff(residues, pparams.get('disulfide_cutoff', 4.5), cross_chain=(pparams.get('protein_class') == 'D'))

    for chain, chain_indices in by_chain.items():
        hcore, (core_r, surf_r) = chain_cores[chain], chain_radii[chain]
        c_ray_width = ray_width if ray_width is not None else auto_ray_width(surf_r)

        chain_origins = [hcore] + [s for s in find_hydrophobic_cluster_seeds(chain_indices, residues) if math.dist(s, hcore) >= 8.0] if len(chain_indices) > 40 else [hcore]

        if pparams.get('protein_class') == 'E':
            w_idxs = [i for i in chain_indices if residues[i]['resname'] == 'GLY' and scores[i]['signal_deep'] > 1.0]
            if not w_idxs:
                rns = sorted(residues[i]['resnum'] for i in chain_indices)
                mid_rn = rns[len(rns) // 2] if rns else 0
                w_idxs = sorted([i for i in chain_indices if residues[i]['resnum'] >= mid_rn], key=lambda i: -scores[i]['signal_deep'])[:20]
            if w_idxs and math.dist(w_seed := centroid([coords[i] for i in w_idxs[:20]]), hcore) >= 15.0:
                chain_origins.append(w_seed)

        for origin_pos_idx, ray_origin in enumerate(chain_origins):
            is_local_seed, active_dirs = origin_pos_idx > 0, local_seed_dirs if origin_pos_idx > 0 else dirs

            for ray_idx, (dx, dy, dz) in enumerate(active_dirs):
                ray_residues = []
                for i in chain_indices:
                    if residues[i]['resname'] in EXCLUDED_RESIDUES: continue
                    rx, ry, rz = coords[i][0] - ray_origin[0], coords[i][1] - ray_origin[1], coords[i][2] - ray_origin[2]
                    proj = rx*dx + ry*dy + rz*dz
                    if proj > 0 and math.sqrt(max(0, (rx - proj*dx)**2 + (ry - proj*dy)**2 + (rz - proj*dz)**2)) <= c_ray_width:
                        ray_residues.append((proj, i))

                if len(ray_residues) < 3: continue
                ray_residues.sort(key=lambda x: x[0])

                sigs = {'deep': moving_average([scores[i]['signal_deep'] for _, i in ray_residues], 2),
                        'middle': moving_average([scores[i]['signal_middle'] for _, i in ray_residues], 2),
                        'surface': moving_average([scores[i]['signal_surface'] for _, i in ray_residues], 2)}

                for ray_zone, signal in sigs.items():
                    for peak_idx, peak_val in find_peaks(signal, 2):
                        if peak_val <= 0 or (peak_ri := ray_residues[peak_idx][1]) in disulfide_idx: continue

                        p_rns = sorted(residues[j]['resnum'] for j in by_chain[residues[peak_ri]['chain']])
                        if len(p_rns) >= 6 and (residues[peak_ri]['resnum'] <= p_rns[2] or residues[peak_ri]['resnum'] >= p_rns[-3]): continue

                        norm_proj = ray_residues[peak_idx][0] / surf_r if surf_r > 0 else 0.0
                        if (ray_zone == 'deep' and norm_proj >= 0.33) or (ray_zone == 'middle' and not (0.33 <= norm_proj < 0.67)): continue

                        p_res = [ray_residues[k][1] for k in range(max(0, peak_idx - 2), min(len(ray_residues), peak_idx + 3))
                                 if residues[ray_residues[k][1]]['resname'] not in EXCLUDED_RESIDUES and residues[ray_residues[k][1]]['chain'] == chain]
                        if len(p_res) < 2: continue

                        w_acc = [scores[wi]['accessibility'] for wi in p_res]
                        if (max(w_acc) < 1e-6 and sum(1 for wi in p_res if residues[wi]['resname'] in POLAR_RESIDUES) < 2) or \
                           (scores[peak_ri]['accessibility'] < 1e-6 and sum(1 for a in w_acc if a < 1e-6) / max(len(w_acc), 1) >= pparams.get('majority_buried_frac', 1.01)): continue

                        ray_results.append({
                            'chain': chain, 'ray_idx': ray_idx, 'direction': (dx, dy, dz), 'peak_score': peak_val, 'peak_res_idx': peak_ri,
                            'signal': signal, 'ray_residues': ray_residues, 'pocket_size': len(ray_residues), 'core_radius': core_r,
                            'surface_radius': surf_r, 'ray_zone': classify_zone(scores[peak_ri]['accessibility']),
                            'peak_residues': p_res, 'from_local_seed': is_local_seed
                        })

    return sorted(ray_results, key=lambda x: -x['peak_score'])


def scan_surface_rays(residues: list, scores: list, chain_cores: dict, chain_radii: dict, n_surface_rays: int = 50, pparams: dict = None) -> list:
    _surf_ray_weight = (pparams or {}).get('surface_ray_weight', 0.65)
    coords, ray_results, by_chain = [r['coord'] for r in residues], [], defaultdict(list)
    for i, r in enumerate(residues): by_chain[r['chain']].append(i)

    for chain, chain_indices in by_chain.items():
        hcore, (core_r, surf_r) = chain_cores[chain], chain_radii[chain]
        c_ray_width = auto_ray_width(surf_r)

        c_rns = sorted(residues[i]['resnum'] for i in chain_indices)
        term_set = {c_rns[0], c_rns[1], c_rns[2], c_rns[-1], c_rns[-2], c_rns[-3]} if len(c_rns) >= 6 else set()

        candidates = sorted([i for i in chain_indices if scores[i]['accessibility'] > 0.25
                             and residues[i]['resname'] not in EXCLUDED_RESIDUES and residues[i]['resnum'] not in term_set],
                            key=lambda i: -scores[i]['accessibility'])

        origins, acc_coords = [], []
        for i in candidates:
            if len(origins) >= n_surface_rays: break
            if not any(math.dist(coords[i], ac) < SURFACE_SEPARATION for ac in acc_coords):
                origins.append(i)
                acc_coords.append(coords[i])

        for ox, oy, oz in (coords[i] for i in origins):
            dx, dy, dz = hcore[0] - ox, hcore[1] - oy, hcore[2] - oz
            if (d_len := math.dist((0,0,0), (dx, dy, dz))) < 1e-6: continue
            dx, dy, dz = dx/d_len, dy/d_len, dz/d_len

            ray_residues = []
            for i in chain_indices:
                if residues[i]['resname'] in EXCLUDED_RESIDUES: continue
                rx, ry, rz = coords[i][0] - ox, coords[i][1] - oy, coords[i][2] - oz
                proj = rx*dx + ry*dy + rz*dz
                if proj > 0 and math.sqrt(max(0.0, (rx - proj*dx)**2 + (ry - proj*dy)**2 + (rz - proj*dz)**2)) <= c_ray_width:
                    ray_residues.append((proj, i))

            if len(ray_residues) < 3: continue
            ray_residues.sort()

            signal = moving_average([scores[i]['signal_surface'] for _, i in ray_residues], 2)
            for peak_idx, peak_val in find_peaks(signal, 2):
                if peak_val <= 0 or (norm_proj := ray_residues[peak_idx][0] / d_len if d_len > 0 else 1.0) > 0.50: continue
                if scores[peak_ri := ray_residues[peak_idx][1]]['accessibility'] < 0.10: continue

                p_res = [ray_residues[k][1] for k in range(max(0, peak_idx - 2), min(len(ray_residues), peak_idx + 3))
                         if residues[ray_residues[k][1]]['resname'] not in EXCLUDED_RESIDUES and residues[ray_residues[k][1]]['chain'] == chain]

                if len(p_res) >= 2:
                    ray_results.append({
                        'chain': chain, 'ray_idx': -1, 'direction': (dx, dy, dz), 'peak_score': peak_val * _surf_ray_weight,
                        'peak_res_idx': peak_ri, 'peak_residues': p_res, 'signal': signal, 'ray_residues': ray_residues,
                        'pocket_size': len(ray_residues), 'core_radius': core_r, 'surface_radius': surf_r,
                        'ray_zone': 'surface', 'is_surface_ray': True
                    })

    return sorted(ray_results, key=lambda x: -x['peak_score'])


def pocket_centroid(ray: dict, residues: list) -> tuple:
    coords = [residues[ri]['coord'] for ri in ray.get('peak_residues', [ray['peak_res_idx']])]
    return tuple(sum(c) / len(coords) for c in zip(*coords))


def pocket_enclosure(ray: dict, residues: list, coords: list, enc_hash: dict, cutoff: float = 5.0) -> float:
    cx, cy, cz = pocket_centroid(ray, residues)
    dirs6, blocked, c2 = [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)], 0, cutoff**2

    for dx, dy, dz in dirs6:
        for rx, ry, rz in ((coords[j][0]-cx, coords[j][1]-cy, coords[j][2]-cz) for j in query_spatial_hash(enc_hash, (cx, cy, cz), 12.0, 6.0)):
            dot = rx*dx + ry*dy + rz*dz
            if 0 < dot < cutoff and (rx-dot*dx)**2 + (ry-dot*dy)**2 + (rz-dot*dz)**2 < c2:
                blocked += 1
                break
    return blocked / 6.0


def group_rays(ray_results: list, residues: list, scores: list, top: int = 5, angular_tolerance: float = 0.7) -> list:
    grouped, used = [], set()
    for i, ray in enumerate(ray_results):
        if i in used: continue
        group, used, di, dc = [ray], used | {i}, ray['direction'], ray['chain']
        for j, other in enumerate(ray_results):
            if j not in used and other['chain'] == dc and abs(sum(a*b for a, b in zip(di, other['direction']))) > angular_tolerance:
                group.append(other)
                used.add(j)
        grouped.append(max(group, key=lambda r: r['peak_score']))

    seen_peak, seen_site, deduped = set(), set(), []
    for ray in grouped:
        r = residues[ri := ray['peak_res_idx']]
        if ri not in seen_peak and (site_key := (r['chain'], r['resnum'], r['resname'])) not in seen_site:
            seen_peak.add(ri); seen_site.add(site_key); deduped.append(ray)

    coords, enc_hash = [r['coord'] for r in residues], build_spatial_hash([r['coord'] for r in residues], 6.0)
    for ray in deduped:
        ray['centroid'], ray['enclosure'] = pocket_centroid(ray, residues), pocket_enclosure(ray, residues, coords, enc_hash)

    merged = []
    for ray in sorted(deduped, key=lambda r: -r['peak_score']):
        matched = next((a for a in merged if math.dist(ray['centroid'], a['centroid']) < MERGE_DIST_SMALL), None)
        if not matched: merged.append(ray)
        else:
            matched['peak_residues'] = list(dict.fromkeys(matched.get('peak_residues', [matched['peak_res_idx']]) + ray.get('peak_residues', [ray['peak_res_idx']])))
            if ray['peak_score'] > matched['peak_score']:
                for k in ('peak_score', 'peak_res_idx', 'signal', 'centroid', 'ray_zone', 'direction', 'chain'): matched[k] = ray[k]

    if merged:
        lo, span = min(r['peak_score'] for r in merged), max(r['peak_score'] for r in merged) - min(r['peak_score'] for r in merged)
        for r in merged: r['norm_score'] = (r['peak_score'] - lo) / span if span > 1e-9 else 1.0

    return sorted(merged, key=lambda r: -r['peak_score'])[:top]


def geometry_baseline(residues: list, cutoff: float = 10.0, top: int = 5, chain_cores: dict = None, chain_radii: dict = None) -> list:
    coords, raw_access = [r['coord'] for r in residues], compute_solvent_accessibility([r['coord'] for r in residues], 6.0)
    n, cen, grid5, grid8 = len(coords), centroid(coords), build_spatial_hash(coords, 2.5), build_spatial_hash(coords, 4.0)
    dirs6 = [(1,0,0), (-1,0,0), (0,1,0), (0,-1,0), (0,0,1), (0,0,-1)]

    enc_scores = [sum(1 for dx, dy, dz in dirs6 if any(sum(v*d for v, d in zip((coords[j][0]-c[0], coords[j][1]-c[1], coords[j][2]-c[2]), (dx, dy, dz))) > 0
                  for j in query_spatial_hash(grid5, c, 5.0, 2.5) if i != j and 1e-6 <= math.dist(coords[j], c) <= 5.0)) / 6.0 for i, c in enumerate(coords)]

    quality = []
    for i, r in enumerate(residues):
        if r['resname'] in EXCLUDED_RESIDUES or raw_access[i] < 0.05 or \
           (chain_cores and chain_radii and r['chain'] in chain_cores and math.dist(r['coord'], chain_cores[r['chain']]) < chain_radii[r['chain']][0] * CORE_EXCLUSION_FRAC):
            quality.append(0.0); continue

        diversity = min(1.0, len({residues[j]['resname'] for j in query_spatial_hash(grid8, coords[i], DIVERSITY_NEIGHBOURS, 4.0) if i != j and math.dist(coords[i], coords[j]) < DIVERSITY_NEIGHBOURS}) / DIVERSITY_NEIGHBOURS)
        quality.append(enc_scores[i] * math.exp(-((raw_access[i] - BELL_PEAK_ACCESS)**2) / (2 * BELL_SIGMA**2)) * (0.5 + 0.5 * diversity))

    baseline_hits, accepted_coords = [], []
    for ri in sorted(range(n), key=lambda i: -quality[i]):
        if quality[ri] >= 1e-6 and not any(math.dist(coords[ri], ac) < DIVERSITY_NEIGHBOURS for ac in accepted_coords):
            baseline_hits.append((ri, enc_scores[ri], math.dist(coords[ri], cen), quality[ri]))
            accepted_coords.append(coords[ri])
            if len(baseline_hits) >= top: break
    return baseline_hits


def count_pocket_waters(void_coords: list, waters: list, global_avg_b: float, radius: float = 2.5) -> int:
    if not void_coords or not waters: return 0
    ordered_w = [w for w in waters if w['b_factor'] <= global_avg_b * 1.2]
    sampled = void_coords[::4]
    return sum(1 for w in ordered_w if any(math.dist(w['coord'], v) < radius for v in sampled))
