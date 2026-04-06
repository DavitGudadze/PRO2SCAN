"""
pro2scan.py
===========
PRO2SCAN — PROtein binding-site and POcket SCAN

Pipeline:
  1. Parse PDB (one CB/CA per residue) → Residue objects
  2. Compute ΔG scores per residue (LJ, Coulomb, desolvation, entropy, H-bonds)
  3. Fire Fibonacci rays from hydrophobic core, local seed cluster centroids,
     and reverse rays from the surface
  4. Flood-fill egress test — validates each candidate as a real cavity;
     B-factor gate applied to pocket average, not individual residues
  5. Centroid merge at 5 Å with lining union (co-incident rays → one pocket)
  6. Lipid belt filter: membrane proteins require ≥15 % polar lining
  7. Symmetry deduplication: homomeric chain duplicates removed via residue-number
     signature overlap (>60 % Jaccard on top-10 lining residues)
  8. Dynamic volume drop-off: pockets below 45 % of best volume discarded
  9. dG_gate applied uniformly; depth taken directly from flood-fill BFS
 10. Export PyMOL / Chimera scripts with chunked selections

Usage:
  python pro2scan.py protein.pdb
  python pro2scan.py protein.pdb --top 3
  python pro2scan.py protein.pdb --interactive
  python pro2scan.py protein.pdb --no-pymol
"""

import sys
import math
import argparse
import os
import shutil
from collections import defaultdict

# Ensure the package root is on sys.path so submodules import cleanly
# regardless of the working directory the user invokes the script from.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

# --- Pro2Scan Local Modules ---
# Core
from core.constants import *
from core.constants import _MEM_WINDOW, _MEM_KD_THRESH, _MEM_MIN_REGIONS  # not exported by *
from core.models import *

# Utils
from utils.math_utils import *
from utils.io_utils import *
from utils.io_utils import _export_json  # not exported by *

# Engine
from engine.spatial import *
from engine.protein_classification import *
from engine.scoring import *
from engine.scoring import _compute_pocket_quality  # not exported by *
from engine.cavity import *


def build_pipeline(config: dict, residues: list, waters: list = None, resolution: float = None, exp_method: str = 'UNKNOWN') -> dict:
    _all_b = [r.get('b_factor', 20.0) for r in residues]
    global_avg_b = sum(_all_b) / len(_all_b) if _all_b else 20.0
    _std_b = (sum((b - global_avg_b)**2 for b in _all_b) / len(_all_b))**0.5 if _all_b else 0.0

    print(f"  → Global average B-factor: {global_avg_b:.1f} Å²  (rigid gate: <{global_avg_b*0.5:.1f}  |  floppy gate: >{global_avg_b*1.75:.1f})")
    _res_profile = classify_resolution(resolution, exp_method, global_avg_b, _std_b)
    print(f"  → Resolution tier: {_res_profile['tier']}  ({_res_profile['reason']})")

    if config.get('high_res'): print(f"  → --high-res flag active: b-weight=0.0, dg-gate=0.0, ray-width=3.5")

    for param, default_val in [('b_weight', 1.0), ('dg_gate', -1.5), ('ray_width', None)]:
        if not config.get(f'{param}_manual') and (val := _res_profile.get(param)) is not None:
            config[param] = val
            if val != default_val: print(f"  → Auto: --{param.replace('_', '-')} {val}  (override with --{param.replace('_', '-')} to change)")

    if global_avg_b < 5.0: print(f"  ⚠  WARNING: Very low global B-factor ({global_avg_b:.1f} Å²) — the egress B-factor gate window is extremely narrow. Re-run with --b-weight 0.0 if 0 pockets are returned.")

    pparams = classify_protein_and_get_params(residues)
    is_membrane = pparams.get('is_membrane', False)
    print(f"  → Protein class: {pparams['protein_class']}{'  [MEMBRANE — inverted core weighting]' if is_membrane else ''}  (residues={len(residues)}, SS_cutoff={pparams['disulfide_cutoff']}Å, dG_gate={config['dg_gate']} kcal/mol)")

    print(f"  → Computing per-chain {'polar-channel' if is_membrane else 'hydrophobic'} cores ...")
    chain_cores, chain_radii = find_per_chain_cores(residues, is_membrane=is_membrane, chain_groups=pparams.get('chain_groups'))

    for chain in sorted(chain_cores):
        hc, (cr, sr) = chain_cores[chain], chain_radii[chain]
        rw = config['ray_width'] if config['ray_width'] is not None else auto_ray_width(sr)
        print(f"     Chain {chain}: core ({hc[0]:.1f}, {hc[1]:.1f}, {hc[2]:.1f})  core_r={cr:.1f}Å  surf_r={sr:.1f}Å  ray_width={rw:.1f}Å{'  (manual)' if config['ray_width'] is not None else '  (auto)'}")

    if config['interactive']: pparams = run_interactive_tuning(pparams)
    pparams['dG_gate'] = config['dg_gate']

    if config['dg_gate'] > 0: print(f"  ⚠  WARNING: --dg-gate {config['dg_gate']} is positive — thermodynamic filter is effectively disabled (all pockets with dG_total <= {config['dg_gate']} pass). Intended only for high-res/low-B structures. Normal usage requires a negative value (default: -1.5).")

    print(f"  → Computing ΔG scores (α={config['alpha']}, β={config['beta']}, γ={config['gamma']}) ...")
    scores = compute_scores(residues, chain_cores, chain_radii, cutoff=config['cutoff'], alpha=config['alpha'], beta=config['beta'], gamma=config['gamma'], pparams=pparams, b_weight=config['b_weight'])
    assert len(scores) == len(residues), (
        f"compute_scores returned {len(scores)} scores for "
        f"{len(residues)} residues — internal consistency error"
    )
    attach_scores(residues, scores)

    width_msg = f"{config['ray_width']}Å (manual)" if config['ray_width'] is not None else "auto per chain"
    print(f"  → Scanning {config['rays']} core-origin rays per chain (width={width_msg}) ...")
    ray_results = scan_rays(residues, scores, chain_cores, chain_radii, n_rays=config['rays'], ray_width=config['ray_width'], pparams=pparams)

    n_surf_rays = min(50, max(20, config['rays'] // 4))
    print(f"  → Scanning {n_surf_rays} surface-origin reverse rays per chain ...")
    all_ray_results = sorted(ray_results + scan_surface_rays(residues, scores, chain_cores, chain_radii, n_surface_rays=n_surf_rays, pparams=pparams), key=lambda x: -x['peak_score'])

    grouped = group_rays(all_ray_results, residues, scores, top=max(config['top'] * 6, 30))
    print("  → Running flood-fill egress test (geometry-first) ...")

    coords = [r['coord'] for r in residues]
    _ff_hash = build_spatial_hash(coords, cell_size=3.5)
    _disulfide_idx_ff = detect_disulfide_indices_cutoff(residues, pparams.get('disulfide_cutoff', 4.5), cross_chain=(pparams.get('protein_class') == 'D'))

    _tm_chains = set()
    if is_membrane:
        _by_chain_seq = defaultdict(list)
        for r in residues: _by_chain_seq[r['chain']].append(r['resname'])
        _len_floor = max((len(seq) for seq in _by_chain_seq.values()), default=1) * 0.50

        for _ch, _seq in _by_chain_seq.items():
            if len(_seq) < _len_floor: continue
            _hot_regions, _consec, _in_hot = 0, 0, False
            for _start in range(len(_seq) - _MEM_WINDOW + 1):
                if sum(KYTE_DOOLITTLE.get(aa, 0.0) for aa in _seq[_start:_start + _MEM_WINDOW]) / _MEM_WINDOW > _MEM_KD_THRESH:
                    _consec += 1
                    if _consec >= 2 and not _in_hot: _hot_regions += 1; _in_hot = True
                else: _consec, _in_hot = 0, False
            if _hot_regions >= _MEM_MIN_REGIONS: _tm_chains.add(_ch)
        if not _tm_chains: _tm_chains = {ch for ch, seq in _by_chain_seq.items() if len(seq) >= _len_floor}

    _validated = []
    for _pocket in grouped:
        _peak_ri = _pocket['peak_res_idx']
        _chain = residues[_peak_ri]['chain']

        if (is_membrane and _tm_chains and _chain not in _tm_chains) or _peak_ri in _disulfide_idx_ff or (pparams.get('ban_cys_peaks') and residues[_peak_ri]['resname'] == 'CYS'): continue

        _ff = cavity_egress_flood_fill(coords[_peak_ri], coords, _ff_hash, chain_radii[_chain][1], chain_cores[_chain], pparams=pparams)
        if not _ff['valid']: continue

        _lining_residues = [residues[ri] for ri in _ff['lining'] if ri < len(residues)]
        if config['b_weight'] != 0.0 and not is_pocket_reliable(_lining_residues, global_avg_b): continue
        if is_membrane and _lining_residues and sum(1 for r in _lining_residues if r['resname'] in POLAR_RES) / len(_lining_residues) < 0.15: continue

        _peak_access = scores[_peak_ri]['accessibility']
        _depth_label = 'deep' if _peak_access < 0.10 else ('medium' if _peak_access < 0.30 else 'surface')
        _depth_fallback = (1.0 - _peak_access) * pparams.get(f"ff_depth_{_depth_label}", 10.0) if _depth_label != 'surface' else _peak_access * 3.0
        _depth_val = _ff['depth'] if _ff['depth'] > 2.0 else _depth_fallback

        if _depth_label == 'deep':
            if _depth_val < pparams.get('ff_depth_medium', 5.0) * 0.80:
                print(f"  ⚠  Depth mismatch for peak {residues[_peak_ri]['chain']}:{residues[_peak_ri]['resname']}{residues[_peak_ri]['resnum']}: accessibility says 'deep' but BFS depth={_depth_val:.1f}Å (< {pparams.get('ff_depth_medium', 5.0) * 0.80:.1f}Å) — overriding label to 'surface'")
                _depth_label = 'surface'
            elif _depth_val < pparams.get('ff_depth_deep', 10.0) * 0.90:
                print(f"  ⚠  Depth mismatch for peak {residues[_peak_ri]['chain']}:{residues[_peak_ri]['resname']}{residues[_peak_ri]['resnum']}: accessibility says 'deep' but BFS depth={_depth_val:.1f}Å (< {pparams.get('ff_depth_deep', 10.0) * 0.90:.1f}Å) — overriding label to 'medium'")
                _depth_label = 'medium'

        _pocket.update({
            'depth': round(_depth_val, 1), 'depth_label': _depth_label, 'volume': _ff['volume'], 'peak_residues': _ff['lining'],
            'pocket_size': len(_ff['lining']), 'void_coords': _ff.get('void_coords', []), 'ray_zone': _depth_label,
            'water_count': count_pocket_waters(_ff.get('void_coords', []), waters or [], global_avg_b)
        })

        _pocket['pocket_quality_score'] = _compute_pocket_quality(_pocket, scores, _peak_ri) if _depth_label in ('deep', 'medium') else None

        _ghost = run_ghost_ligand_probe(coords[_peak_ri], coords, _ff_hash, chain_cores[_chain], chain_radii[_chain][1])
        _pocket.update({'ghost_egress': _ghost['egress'], 'ghost_path_A': _ghost['path_length_A'], 'ghost_channel_A': _ghost['channel_width_A'], 'ghost_accessible': _ghost['accessible'], 'ghost_label': _ghost['access_label']})

        _validated.append(_pocket)

    print(f"  → {len(_validated)} pockets passed egress test")
    grouped = sorted([p for p in _validated if scores[p['peak_res_idx']]['dG_total'] <= config['dg_gate']], key=lambda p: p['peak_score'], reverse=True)

    _accepted_sigs, _sym_deduped = [], []
    for _p in grouped:
        _top10 = sorted([ri for ri in _p.get('peak_residues', [_p['peak_res_idx']]) if ri < len(residues)], key=lambda ri: scores[ri]['dG_total'])[:10]
        _sig = frozenset((residues[ri]['chain'], residues[ri]['resnum']) for ri in _top10)
        if not any(len(_sig & _s) / max(len(_sig | _s), 1) > 0.60 for _s in _accepted_sigs):
            _sym_deduped.append(_p)
            _accepted_sigs.append(_sig)

    if _sym_deduped:
        _max_vol = max(p.get('volume', 0) for p in _sym_deduped)
        _vol_floor = _max_vol * 0.45
        _filtered = [p for p in _sym_deduped if p.get('volume', 0) >= _vol_floor]
        grouped = _filtered if _filtered else [_sym_deduped[0]]
    else:
        grouped = []

    _top_total, _top_deep = config.get('top', 1), config.get('top_deep', config.get('top', 1))
    _deep_med, _surface = [p for p in grouped if p['depth_label'] in ('deep', 'medium')], [p for p in grouped if p['depth_label'] == 'surface']
    grouped = (_deep_med[:min(len(_deep_med), _top_deep)] + _surface[:max(0, min(len(_surface), _top_total - min(len(_deep_med), _top_deep)))])[:_top_total]

    print(f"  → Reporting {len(grouped)} valid pocket(s) out of max {_top_total} requested: {sum(1 for p in grouped if p['depth_label'] in ('deep', 'medium'))} deep/medium + {sum(1 for p in grouped if p['depth_label'] == 'surface')} surface")
    print("[SURFACE SITES] Running geometry-based surface prediction ...")

    baseline = geometry_baseline(residues, cutoff=config['cutoff'], top=3, chain_cores=chain_cores, chain_radii=chain_radii)
    _thermo_resnums = {(residues[r['peak_res_idx']]['chain'], residues[r['peak_res_idx']]['resnum']) for r in grouped[:3]}

    _geo_bonuses, _accepted_geo_cds = [], []
    for _item in baseline:
        if len(_geo_bonuses) >= 3:
            break
        _gi, _genc, _gdist = _item[0], _item[1], _item[2]
        _gqual = _item[3] if len(_item) > 3 else _genc
        if _genc >= GEO_BONUS_ENCLOSURE_MIN \
                and not any(residues[_gi]['chain'] == _ch and abs(residues[_gi]['resnum'] - _rn) <= 5
                            for _ch, _rn in _thermo_resnums) \
                and not any(math.dist(residues[_gi]['coord'], _ac) < 8.0 for _ac in _accepted_geo_cds):
            _geo_bonuses.append((_gi, _genc, _gdist, _gqual))
            _accepted_geo_cds.append(residues[_gi]['coord'])

    return {'grouped': sorted(grouped, key=lambda x: x['peak_score'], reverse=True), 'baseline': baseline, 'geo_bonuses': _geo_bonuses, 'geo_for_print': baseline[:1] if baseline else [], 'scores': scores, 'residues': residues, 'coords': coords, 'ff_hash': _ff_hash, 'pparams': pparams, 'chain_cores': chain_cores, 'chain_radii': chain_radii, 'waters': waters or []}


def parse_args() -> dict:
    parser = argparse.ArgumentParser(description='PRO2SCAN — Protein Binding Site Predictor', formatter_class=argparse.RawDescriptionHelpFormatter, epilog='Examples:\n  python pro2scan.py protein.pdb\n  python pro2scan.py protein.pdb --top 3\n  python pro2scan.py protein.pdb --interactive\n  python pro2scan.py protein.pdb --no-pymol')
    parser.add_argument('pdb', help='Input PDB file')
    parser.add_argument('--cutoff', type=float, default=10.0, help='Neighbour cutoff in Å (default: 10.0)')
    parser.add_argument('--rays', type=int, default=200, help='Number of ray directions (default: 200)')
    parser.add_argument('--ray-width', type=float, default=None, dest='ray_width', help='Ray cone width in Å (default: auto-scaled per chain)')
    parser.add_argument('--alpha', type=float, default=1.0, help='Weight for ΔG_vdw term (default: 1.0)')
    parser.add_argument('--dg-gate', type=float, default=-1.5, help="Thermodynamic cutoff (default: -1.5)")
    parser.add_argument('--b-weight', type=float, default=1.0, help="Multiplier for B-factor penalty (default: 1.0)")
    parser.add_argument('--beta', type=float, default=1.0, help='Weight for ΔG_elec term (default: 1.0)')
    parser.add_argument('--gamma', type=float, default=1.0, help='Weight for ΔG_desolv term (default: 1.0)')
    parser.add_argument('--top', type=int, default=1, help='Max pockets to report (default: 1; use --top 3 for extended report)')
    parser.add_argument('--no-pymol', action='store_true', help='Skip PyMOL script generation')
    parser.add_argument('--json', action='store_true', help='Write machine-readable JSON output (_pro2scan.json)')
    parser.add_argument('--no-chimera', action='store_true', help='Skip UCSF Chimera 1.x (.cmd) script generation')
    parser.add_argument('--interactive', action='store_true', help='Ask yes/no questions to tune parameters')
    parser.add_argument('--top-deep', type=int, default=None, dest='top_deep', help='Max deep/medium pockets to report (default: same as --top)')
    parser.add_argument('--outdir', type=str, default=None, help='Directory for output files (default: <PDB_stem>_results/). Created automatically if it does not exist.')
    parser.add_argument('--high-res', action='store_true', dest='high_res', help='Force high-res mode: b-weight=0.0, dg-gate=0.0, ray-width=3.5 (auto-detected from REMARK 2, but use this if header is missing)')

    config = vars(parser.parse_args())
    config['top_deep'] = config['top'] if config.get('top_deep') is None else config['top_deep']
    config.update({f'{k}_manual': f'--{k.replace("_", "-")}' in sys.argv for k in ('b_weight', 'dg_gate', 'ray_width')})

    if config.get('high_res'): config.update({'b_weight': 0.0, 'dg_gate': 0.0, 'ray_width': 3.5, 'b_weight_manual': True, 'dg_gate_manual': True, 'ray_width_manual': True})

    if not config.get('outdir'):
        config['outdir'] = os.path.splitext(os.path.basename(config['pdb']))[0] + '_results'
    os.makedirs(config['outdir'], exist_ok=True)
    shutil.copy2(config['pdb'], os.path.join(config['outdir'], os.path.basename(config['pdb'])))
    config['out_prefix'] = os.path.join(config['outdir'], os.path.splitext(os.path.basename(config['pdb']))[0])
    return config


def main() -> None:
    config = parse_args()
    output_file = f"{config['out_prefix']}_pro2scan.txt"
    sys.stdout = tee = Tee(output_file)

    if not os.path.exists(config['pdb']): print(f"[ERROR] File not found: {config['pdb']}"); sys.exit(1)
    print(f"\n[PRO2SCAN] Loading {config['pdb']} ...")

    residues, waters, resolution, exp_method = parse_pdb(config['pdb'])
    if len(residues) < 5: print("ERROR: too few residues."); sys.exit(1)
    config['resolution']  = resolution
    config['exp_method']  = exp_method

    pipeline = build_pipeline(config, residues, waters=waters, resolution=resolution, exp_method=exp_method)
    write_outputs(config, pipeline)

    if config.get('json'):
        _export_json(pipeline, config, _json_file := f"{config['out_prefix']}_pro2scan.json")
        print(f"  [JSON]   Results saved to: {_json_file}")

    sys.stdout = tee.terminal
    tee.close()

    print(f"\n  [OUTPUT] Results saved to: {output_file}")

if __name__ == '__main__':
    main()
