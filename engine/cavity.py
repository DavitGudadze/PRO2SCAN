"""Flood-fill egress validation and ghost ligand probe for PRO2SCAN."""

import math
import itertools
from collections import deque

from core.constants import *
import engine.spatial as spatial


def auto_ray_width(surf_r: float) -> float:
    return round(max(3.5, min(7.0, 0.15 * surf_r)), 1)


def _ghost_find_void_seed(cb_coord: tuple, all_coords: list, grid: dict, clash_dist: float = 1.8) -> tuple:
    for radius, ti, pi in itertools.product((1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 6.0), range(0, 360, 20), range(-80, 81, 20)):
        pr, tr = math.radians(pi), math.radians(ti)
        sx, sy, sz = cb_coord[0] + radius * math.cos(pr) * math.cos(tr), cb_coord[1] + radius * math.cos(pr) * math.sin(tr), cb_coord[2] + radius * math.sin(pr)

        if not any(math.dist((sx, sy, sz), all_coords[i]) < clash_dist for i in spatial.query_spatial_hash(grid, (sx, sy, sz), clash_dist + 1.0)):
            return (sx, sy, sz)
    return None


def _ghost_roll_probe(start: tuple, all_coords: list, grid: dict, protein_cen: tuple, surf_r: float, r_probe: float = 1.4, step: float = 0.4, max_steps: int = 2000) -> tuple:
    pos, path_len, channel_r, cx, cy, cz = list(start), 0.0, 999.0, *protein_cen
    _channel_track_after = r_probe * 3  # skip tight pocket interior; measure egress channel only

    for _ in range(max_steps):
        px, py, pz = pos
        if math.dist(pos, protein_cen) > surf_r + 2.0:
            if channel_r > 100.0: channel_r = r_probe  # probe exited unconstrained — channel ≥ query_window - r_probe
            return True, round(path_len, 1), round(channel_r, 2)

        gx = gy = gz = 0.0
        if path_len >= _channel_track_after:
            candidates = [d for i in spatial.query_spatial_hash(grid, pos, r_probe + 2.0)
                          if (d := math.dist(pos, all_coords[i])) >= 0.1 and d <= r_probe + 2.0]
            if candidates:
                channel_r = min(channel_r, max(0.0, min(candidates) - r_probe))

        for i in spatial.query_spatial_hash(grid, pos, r_probe + 4.0):
            d = math.dist(pos, all_coords[i])
            if 0.1 <= d < r_probe + 2.0:
                force = 1.0 / (d**2)
                gx += force * (px - all_coords[i][0]) / d
                gy += force * (py - all_coords[i][1]) / d
                gz += force * (pz - all_coords[i][2]) / d

        bl = math.dist((px, py, pz), protein_cen)
        bx, by, bz = ((px-cx)/bl, (py-cy)/bl, (pz-cz)/bl) if bl > 0.1 else (0.0, 0.0, 0.0)

        gl = math.dist((0,0,0), (gx, gy, gz))
        if gl > 0.1: gx, gy, gz = gx/gl, gy/gl, gz/gl
        else: gx, gy, gz = bx, by, bz

        nx, ny, nz = px + step*(0.7*gx + 0.3*bx), py + step*(0.7*gy + 0.3*by), pz + step*(0.7*gz + 0.3*bz)

        moved = True
        if any(math.dist((nx, ny, nz), all_coords[i]) < r_probe for i in spatial.query_spatial_hash(grid, (nx, ny, nz), r_probe + 0.5)):
            moved = False
            for scale, (ddx, ddy, ddz) in itertools.product((1.0, 0.6, 0.3), itertools.product((-1,0,1), repeat=3)):
                if ddx == ddy == ddz == 0: continue
                l = math.dist((0,0,0), (ddx, ddy, ddz))
                tx, ty, tz = px + scale*step*ddx/l, py + scale*step*ddy/l, pz + scale*step*ddz/l
                if not any(math.dist((tx, ty, tz), all_coords[i]) < r_probe for i in spatial.query_spatial_hash(grid, (tx, ty, tz), r_probe + 0.5)):
                    if ((tx-cx)*ddx/l + (ty-cy)*ddy/l + (tz-cz)*ddz/l) > 0:
                        nx, ny, nz, moved = tx, ty, tz, True
                        break
                if moved: break

        if not moved: break
        path_len += math.dist(pos, (nx, ny, nz))
        pos = [nx, ny, nz]
        if path_len > 150.0: break

    if channel_r > 100.0: channel_r = r_probe
    return False, round(path_len, 1), round(channel_r, 2)


def run_ghost_ligand_probe(peak_coord: tuple, all_coords: list, spatial_hash: dict, chain_core: tuple, surf_r: float, r_probe: float = 1.4) -> dict:
    seed = _ghost_find_void_seed(peak_coord, all_coords, spatial_hash)
    if not seed:
        return {'egress': False, 'path_length_A': 0.0, 'channel_width_A': 0.0, 'accessible': False, 'access_label': 'cryptic'}

    egress, path_len, channel_r = _ghost_roll_probe(seed, all_coords, spatial_hash, chain_core, surf_r, r_probe=r_probe)
    accessible = egress and path_len > 1.0
    label = 'open' if (accessible and channel_r >= 0.5) else ('narrow' if accessible else 'cryptic')

    return {'egress': egress, 'path_length_A': path_len, 'channel_width_A': channel_r, 'accessible': accessible, 'access_label': label}


def is_pocket_reliable(path_residues: list, global_avg_b: float) -> bool:
    if not path_residues: return False
    pocket_avg_b = sum(res.get('b_factor', 0.0) for res in path_residues) / len(path_residues)
    return global_avg_b * 0.5 <= pocket_avg_b <= global_avg_b * 1.75


def _bfs_walk(void_seed: tuple, all_coords: list, spatial_hash: dict, pparams: dict, peak_coord: tuple = None, chain_core: tuple = None, surf_r: float = None) -> list:
    clash_dist, step, max_steps = pparams.get('ff_clash_dist', 1.9), pparams.get('ff_step', 1.0), pparams.get('ff_max_steps', 6000)
    max_r_sq, clash_sq, cell_size = pparams.get('ff_max_radius', 12.0) ** 2, clash_dist ** 2, 3.5

    _key = lambda x, y, z: (round(x / step), round(y / step), round(z / step))
    visited, void_voxels, queue, n_steps = {_key(*void_seed)}, [], deque([(void_seed, 0)]), 0

    while queue and n_steps < max_steps:
        (cx, cy, cz), hops = queue.popleft()
        n_steps += 1

        vox_nb = [(dx/vd, dy/vd, dz/vd) for ai in spatial.query_spatial_hash(spatial_hash, (cx, cy, cz), 5.0, cell_size)
                  if 0.1 < (vd := math.dist(all_coords[ai], (cx, cy, cz))) < 5.0
                  for dx, dy, dz in ((all_coords[ai][0]-cx, all_coords[ai][1]-cy, all_coords[ai][2]-cz),)]
        open_dirs = sum(1 for vdx, vdy, vdz in DIRECTIONS_26
                        if not any(nx*vdx + ny*vdy + nz*vdz > 0.3 for nx, ny, nz in vox_nb))

        void_voxels.append((cx, cy, cz, open_dirs >= 3, hops))

        for ddx, ddy, ddz in DIRECTIONS_26:
            nx, ny, nz = cx + ddx * step, cy + ddy * step, cz + ddz * step
            if peak_coord and math.dist((nx, ny, nz), peak_coord)**2 > max_r_sq: continue
            if chain_core and surf_r and math.dist((nx, ny, nz), chain_core)**2 > surf_r**2: continue

            k = _key(nx, ny, nz)
            if k in visited: continue
            visited.add(k)

            if any(math.dist(all_coords[ai], (nx, ny, nz))**2 < clash_sq for ai in spatial.query_spatial_hash(spatial_hash, (nx, ny, nz), clash_dist, cell_size)): continue
            queue.append(((nx, ny, nz), hops + 1))

    return void_voxels


def _classify_pocket_depth(void_voxels: list, peak_coord: tuple, pparams: dict) -> tuple:
    step, depth_deep, depth_med = pparams.get('ff_step', 1.0), pparams.get('ff_depth_deep', 10.0), pparams.get('ff_depth_medium', 5.0)
    egress_hops = [h for _, _, _, is_e, h in void_voxels if is_e]
    depth = min(egress_hops) * step if egress_hops else 0.0
    return depth, 'deep' if depth >= depth_deep else ('medium' if depth >= depth_med else 'surface')


def _extract_lining(enclosed_voxels: list, all_coords: list, touch_sq: float, max_reach_sq: float, peak_coord: tuple, spatial_hash: dict = None) -> list:
    touch_dist, n_res, lining = math.sqrt(touch_sq), len(all_coords), set()
    for vx, vy, vz in enclosed_voxels:
        for i in spatial.query_spatial_hash(spatial_hash, (vx, vy, vz), touch_dist, 3.5):
            if 0 <= i < n_res and i not in lining and math.dist(all_coords[i], peak_coord)**2 <= max_reach_sq and math.dist(all_coords[i], (vx, vy, vz))**2 < touch_sq:
                lining.add(i)
    return sorted(lining)


def cavity_egress_flood_fill(peak_coord: tuple, all_coords: list, spatial_hash: dict, surf_r: float = None, chain_core: tuple = None, pparams: dict = None) -> dict:
    pparams = pparams or {}
    clash_dist, step, min_vol, touch_dist = pparams.get('ff_clash_dist', 1.9), pparams.get('ff_step', 1.0), pparams.get('ff_min_volume', 80.0), pparams.get('ff_touch_dist', 3.8)
    clash_sq, touch_sq, max_reach_sq = clash_dist**2, touch_dist**2, (pparams.get('ff_max_radius', 12.0) + touch_dist)**2

    void_seed, best_d = None, 999.0
    for r, ti, pi in itertools.product((1.5, 2.0, 2.5, 3.0, 3.5, 4.0), range(0, 360, 45), range(-90, 91, 45)):
        sx, sy, sz = peak_coord[0] + r * math.cos(math.radians(pi)) * math.cos(math.radians(ti)), peak_coord[1] + r * math.cos(math.radians(pi)) * math.sin(math.radians(ti)), peak_coord[2] + r * math.sin(math.radians(pi))
        if not any(math.dist(all_coords[ai], (sx, sy, sz))**2 < clash_sq for ai in spatial.query_spatial_hash(spatial_hash, (sx, sy, sz), clash_dist, 3.5)):
            if (d := math.dist((sx, sy, sz), peak_coord)) < best_d:
                best_d, void_seed = d, (sx, sy, sz)
        if void_seed and best_d < r + 0.5: break

    if not void_seed:
        return {'egress': False, 'depth': 0.0, 'depth_label': 'surface', 'volume': 0.0, 'lining': [], 'void_voxels': 0, 'valid': False}

    void_voxels = _bfs_walk(void_seed, all_coords, spatial_hash, pparams, peak_coord, chain_core, surf_r)
    egress_reached = any(is_e for *_, is_e, _ in void_voxels)
    enclosed_voxels = [(vx, vy, vz) for vx, vy, vz, is_e, _ in void_voxels if not is_e] or sorted([(x, y, z) for x, y, z, *_ in void_voxels], key=lambda v: math.dist(v, peak_coord)**2)[:30]

    volume = len(enclosed_voxels) * (step ** 3)
    depth, depth_label = _classify_pocket_depth(void_voxels, peak_coord, pparams)
    lining = _extract_lining(enclosed_voxels, all_coords, touch_sq, max_reach_sq, peak_coord, spatial_hash)

    return {'egress': egress_reached, 'depth': round(depth, 2), 'depth_label': depth_label, 'volume': round(volume, 1), 'lining': lining,
            'void_voxels': len(void_voxels), 'void_coords': [(x, y, z) for x, y, z, *_ in void_voxels], 'valid': egress_reached and volume >= min_vol}
