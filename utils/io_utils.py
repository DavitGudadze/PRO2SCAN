"""PDB parsing, text/PyMOL/Chimera/JSON output for PRO2SCAN."""

import sys
import os
import atexit
import json as _json

from core.models import Residue
from core.constants import EXCLUDED_RESIDUES, LINING_DISPLAY_TOP, ZONE_EMOJI, ZONE_LABEL, QUESTIONS


class Tee:
    def __init__(self, filepath):
        self.terminal = sys.stdout
        self.log = open(filepath, "w", encoding="utf-8")
        atexit.register(self.close)

    def write(self, msg):
        self.terminal.write(msg)
        if not self.log.closed:
            self.log.write(msg)

    def flush(self):
        self.terminal.flush()
        if not self.log.closed:
            self.log.flush()

    def close(self):
        if not self.log.closed:
            self.log.close()


def parse_pdb(filepath: str) -> tuple:
    residues, waters, b_factors, resolution, exp_method = {}, [], [], None, 'UNKNOWN'

    with open(filepath, 'r') as fh:
        for line in fh:
            record = line[:6].strip()

            if record == 'REMARK' and line[6:10].strip() == '2' and 'RESOLUTION.' in line:
                parts = line.split()
                if 'RESOLUTION.' in parts and parts.index('RESOLUTION.') + 1 < len(parts):
                    try: resolution = float(parts[parts.index('RESOLUTION.') + 1])
                    except ValueError: pass

            elif record == 'EXPDTA':
                content = line[10:].strip().upper()
                if 'X-RAY' in content or 'DIFFRACTION' in content: exp_method = 'XRAY'
                elif 'NMR' in content: exp_method = 'NMR'
                elif 'ELECTRON MICROSCOPY' in content or 'CRYO' in content: exp_method = 'CRYOEM'

            elif record == 'HETATM' and line[17:20].strip() in ('HOH', 'WAT', 'H2O', 'DOD'):
                try:
                    if line[12:16].strip() in ('O', 'OW'):
                        waters.append({'coord': (float(line[30:38]), float(line[38:46]), float(line[46:54])),
                                       'b_factor': float(line[60:66]) if len(line) >= 66 and line[60:66].strip() else 50.0,
                                       'chain': line[21].strip()})
                except ValueError: pass

            elif record == 'ATOM':
                atom_name, altloc = line[12:16].strip(), (line[16] if len(line) > 16 else ' ').strip()
                if altloc not in ('', 'A'): continue

                chain, resname, icode = line[21].strip(), line[17:20].strip(), line[26].strip() if len(line) > 26 else ''
                try:
                    resnum = int(line[22:26])
                    x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                    b_factor = float(line[60:66]) if len(line) >= 66 and line[60:66].strip() else 20.0
                    occ = float(line[54:60]) if len(line) >= 60 and line[54:60].strip() else 1.0
                except ValueError: continue

                b_factors.append(b_factor)
                key = (chain, resnum, icode, resname)

                if key not in residues:
                    residues[key] = Residue(chain=chain, resnum=resnum, resname=resname, coord=(x, y, z),
                                            has_cb=False, b_factor=b_factor, altloc=altloc, occupancy=occ)
                else:
                    cur = residues[key]
                    if cur['altloc'] != 'A' and altloc == 'A':
                        cur.update({'coord': (x, y, z), 'b_factor': b_factor, 'altloc': 'A', 'occupancy': occ})
                    elif altloc == cur['altloc'] and occ > cur.get('occupancy', 1.0):
                        cur.update({'coord': (x, y, z), 'b_factor': b_factor, 'occupancy': occ})

                if atom_name == 'CA' and not residues[key]['has_cb']:
                    residues[key].update({'coord': (x, y, z), 'b_factor': b_factor})
                elif atom_name == 'CB':
                    residues[key].update({'coord': (x, y, z), 'has_cb': True, 'b_factor': b_factor})

    sorted_res = sorted(residues.values(), key=lambda r: (r['chain'], r['resnum']))
    n_cb = sum(1 for r in sorted_res if r['has_cb'])
    avg_b = sum(b_factors) / len(b_factors) if b_factors else 0.0
    std_b = (sum((b - avg_b) ** 2 for b in b_factors) / len(b_factors)) ** 0.5 if b_factors else 0.0

    print(f"  → {len(sorted_res)} residues  |  {n_cb} CB (sidechain)  |  {len(sorted_res)-n_cb} CA (GLY/fallback)  |  avg B={avg_b:.1f} σ={std_b:.1f}  |  {len(waters)} waters")
    print(f"  → Method: {exp_method}  |  Resolution: {f'{resolution:.2f} Å' if resolution else 'N/A'}")
    return sorted_res, waters, resolution, exp_method


def export_pymol_script(grouped: list, residues: list, pdb_filename: str, geo_pockets: list = None, scores: list = None, all_coords: list = None, spatial_hash: dict = None, pparams: dict = None, config: dict = None) -> None:
    base = (config or {}).get('out_prefix') or os.path.splitext(os.path.basename(pdb_filename))[0]
    script, base_name_only = f"{base}_pockets.pml", os.path.basename(base)
    deep_pockets = [r for r in grouped if r.get('depth_label') in ('deep', 'medium')]
    surf_pockets = [r for r in grouped if r.get('depth_label') == 'surface']
    DEEP_COLS = [('p2s_marine', (0.0, 0.50, 1.0), 'tv_blue'), ('p2s_forest', (0.20, 0.62, 0.17), 'tv_green'), ('p2s_gold', (1.0, 0.82, 0.14), 'tv_orange')]

    with open(script, 'w') as f:
        f.write(f"# PRO2SCAN — PyMOL visualisation for {base_name_only}\n# {len(deep_pockets)} deep/medium pocket(s)  |  CGO void + polar contacts + B-factor colouring\n# Scenes: {base_name_only}_whole_protein / {base_name_only}_deep_pocket\n# Usage: @{os.path.basename(script)}\n\n")
        f.write(f"load {os.path.basename(pdb_filename)}, {base_name_only}\nbg_color white\nset antialias, 2\nset ray_shadows, 0\nset depth_cue, 0\nset ray_opaque_background, on\nhide everything, {base_name_only}\nshow cartoon, {base_name_only}\nspectrum b, blue_white_red, {base_name_only}, minimum=10, maximum=80\nshow surface, {base_name_only}\ncolor gray90, {base_name_only} and rep surface\nset transparency_mode, 1\nset transparency, 0.72, {base_name_only}\n\n")
        for col_name, (r, g, b), _ in DEEP_COLS: f.write(f"set_color {col_name}, [{r:.3f}, {g:.3f}, {b:.3f}]\n")
        f.write("\n")

        for di, pocket in enumerate(deep_pockets):
            col_name, (r_col, g_col, b_col), sphere_col = DEEP_COLS[di % len(DEEP_COLS)]
            suf, peak_ri = f"_{di+1}" if len(deep_pockets) > 1 else "", pocket['peak_res_idx']
            peak_r, ds = residues[peak_ri], pocket.get('pocket_quality_score')
            lining = list(dict.fromkeys([peak_ri] + (sorted([ri for ri in pocket.get('peak_residues', [peak_ri]) if ri < len(residues) and residues[ri].get('resname') not in ('GLY', 'PRO')], key=lambda ri: scores[ri]['dG_total']) if scores else list(pocket.get('peak_residues', [peak_ri])))[:LINING_DISPLAY_TOP]))
            valid = [ri for ri in lining if ri < len(residues)]
            lining_sel, hb_name, void_name = f"{base_name_only}_lining{suf}", f"{base_name_only}_hbonds{suf}", f"{base_name_only}_void{suf}"

            f.write(f"# Pocket {di+1}: {peak_r['chain']}:{peak_r['resname']}{peak_r['resnum']}  depth={pocket.get('depth', 0.0):.1f}A  vol={pocket.get('volume', 0.0):.0f}A3  dG={scores[peak_ri]['dG_total']:.2f} kcal/mol" + (f"  pocket_quality={ds:.2f}" if ds is not None else "") + "\n")

            if valid:
                chunk_names = []
                for ci, c_start in enumerate(range(0, len(valid), 30)):
                    c_name, c_str = f"{base_name_only}_lining{suf}_c{ci}", ' or '.join(f"(chain {residues[ri]['chain']} and resi {residues[ri]['resnum']})" for ri in valid[c_start:c_start+30])
                    f.write(f"select {c_name}, byres ({c_str})\n")
                    chunk_names.append(c_name)
                f.write(f"select {lining_sel}, ({' or '.join(chunk_names)})\n")
                for cn in chunk_names: f.write(f"delete {cn}\n")
                f.write(f"show sticks, {lining_sel}\ncolor {col_name}, {lining_sel}\nset stick_radius, 0.14, {lining_sel}\nshow surface, {lining_sel}\ncolor {col_name}, {lining_sel} and rep surface\nset transparency, 0.40, {lining_sel}\n\n")
                for ri in valid:
                    r = residues[ri]
                    f.write(f"label (chain {r['chain']} and resi {r['resnum']} and name {'CB' if r.get('has_cb') else 'CA'}), \"{r['chain']}:{r['resname']}{r['resnum']}{' *' if ri == peak_ri else ''}\"\n")
                f.write(f"set label_color, {col_name}, {lining_sel}\nset label_size, 11, {lining_sel}\nset label_font_id, 7, {lining_sel}\n\n")
                f.write(f"distance {hb_name}, {lining_sel}, {lining_sel}, 3.5, mode=2\ncolor {col_name}, {hb_name}\nhide labels, {hb_name}\nset dash_gap, 0.3, {hb_name}\nset dash_length, 0.5, {hb_name}\nset dash_radius, 0.06, {hb_name}\n\n")

            f.write(f"select {base_name_only}_peak{suf}, (chain {peak_r['chain']} and resi {peak_r['resnum']})\nshow spheres, {base_name_only}_peak{suf}\ncolor {sphere_col}, {base_name_only}_peak{suf}\nset sphere_scale, 0.45, {base_name_only}_peak{suf}\n\n")

            if vc := pocket.get('void_coords', []):
                subsample = vc[::max(1, len(vc) // 500)]
                f.write(f"# CGO pocket void ({len(subsample)} spheres) — hidden by default, enable in PyMOL object panel or type: enable {void_name}\npython\nfrom pymol.cgo import SPHERE, COLOR\n_cgo = []\n")
                for vx, vy, vz in subsample: f.write(f"_cgo += [COLOR, {r_col:.3f}, {g_col:.3f}, {b_col:.3f}, SPHERE, {vx:.2f}, {vy:.2f}, {vz:.2f}, 0.55]\n")
                f.write(f"cmd.load_cgo(_cgo, '{void_name}')\ncmd.set('cgo_transparency', 0.45, '{void_name}')\ncmd.disable('{void_name}')\npython end\n\n")

            f.write("\n")

        surf_top = []
        if geo_pockets:
            surf_top = [geo_pockets[0][0]]
            f.write(f"# Surface pocket: {residues[surf_top[0]]['chain']}:{residues[surf_top[0]]['resname']}{residues[surf_top[0]]['resnum']}  enclosure={geo_pockets[0][1]:.2f}\n")
        elif surf_pockets:
            surf_top = list(dict.fromkeys([surf_pockets[0]['peak_res_idx']] + (sorted([ri for ri in surf_pockets[0].get('peak_residues', [surf_pockets[0]['peak_res_idx']]) if ri < len(residues)], key=lambda ri: scores[ri]['dG_total']) if scores else [])[:10]))
            f.write(f"# Surface pocket: {residues[surf_top[0]]['chain']}:{residues[surf_top[0]]['resname']}{residues[surf_top[0]]['resnum']}\n")

        if surf_top:
            ssel = ' or '.join(f"(chain {residues[ri]['chain']} and resi {residues[ri]['resnum']})" for ri in surf_top if ri < len(residues))
            if ssel:
                f.write(f"select {base_name_only}_surface, byres ({ssel})\nshow sticks, {base_name_only}_surface\ncolor p2s_gold, {base_name_only}_surface\nset stick_radius, 0.12, {base_name_only}_surface\nshow surface, {base_name_only}_surface\ncolor p2s_gold, {base_name_only}_surface and rep surface\nset transparency, 0.45, {base_name_only}_surface\n")
                for ri in (ri for ri in surf_top if ri < len(residues)):
                    r = residues[ri]
                    f.write(f"label (chain {r['chain']} and resi {r['resnum']} and name {'CB' if r.get('has_cb') else 'CA'}), \"{r['chain']}:{r['resname']}{r['resnum']}\"\n")
                f.write(f"set label_color, p2s_gold, {base_name_only}_surface\n\n")

        f.write(f"deselect\norient {base_name_only}\nzoom {base_name_only}, 5\nscene {base_name_only}_whole_protein, store\n")
        if deep_pockets: f.write(f"zoom {base_name_only}_lining{'_1' if len(deep_pockets) > 1 else ''}, 6\nscene {base_name_only}_deep_pocket, store\n")
        f.write(f"scene {base_name_only}_whole_protein, recall\n# Done — {base_name_only}\n# Tip: ray 1200,900  then  png {base_name_only}_pocket.png, dpi=300\n")

    print(f"\n  [PYMOL] Script saved: {script}\n  → " + "\n  → ".join(f"Pocket {i+1}: lining + CGO void + polar contacts  ({DEEP_COLS[i%3][0]})" for i in range(len(deep_pockets))) + f"\n  → B-factor cartoon: blue (rigid) → white → red (flexible)\n  → {1 if surf_top else 0} surface pocket (gold)\n  → Scenes: {base_name_only}_whole_protein / {base_name_only}_deep_pocket\n  → Run in PyMOL: @{os.path.basename(script)}\n  → Render: ray 1200,900  then  png {base_name_only}_pocket.png, dpi=300")

def export_chimera_script(grouped: list, residues: list, pdb_filename: str, geo_pockets: list = None, scores: list = None, config: dict = None) -> None:
    base = (config.get('out_prefix') if config else None) or os.path.splitext(os.path.basename(pdb_filename))[0]
    script, pdb_basename, base_name_only = f"{base}_pockets.cmd", os.path.basename(pdb_filename), os.path.basename(base)
    deep_pockets = [r for r in grouped if r.get('depth_label') in ('deep', 'medium')]
    surf_pockets = [r for r in grouped if r.get('depth_label') == 'surface']
    COL_DEFS = [('p2s_blue', '0.00,0.50,1.00'), ('p2s_green', '0.20,0.62,0.17'), ('p2s_gold', '1.00,0.82,0.14'), ('p2s_orange', '1.00,0.55,0.00')]
    DEEP_COLS = ['p2s_blue', 'p2s_green', 'p2s_gold']
    ch1_spec = lambda ri_list: ','.join(f":{residues[ri]['resnum']}.{residues[ri]['chain']}" for ri in ri_list if ri < len(residues))

    with open(script, 'w') as f:
        f.write(f"# PRO2SCAN — UCSF Chimera 1 command script for {base_name_only}\n# Usage:  chimera --script {os.path.basename(script)}\n# Or from Chimera command line:  open {os.path.basename(script)}\n\n")
        f.write(f"open {pdb_basename}\nbackground solid white\nribbon\nribrepr rounded\nrangecolor bfactor 10 blue 40 white 80 red #0\nselect #0\n~display selected\n~select\n\n")
        for cname, cval in COL_DEFS: f.write(f"colordef {cname} {cval}\n")
        f.write("\n")

        for di, pocket in enumerate(deep_pockets):
            col, peak_ri = DEEP_COLS[di % len(DEEP_COLS)], pocket['peak_res_idx']
            peak_r, ds = residues[peak_ri], pocket.get('pocket_quality_score')
            top_lining = list(dict.fromkeys([peak_ri] + (sorted([ri for ri in pocket.get('peak_residues', [peak_ri]) if ri < len(residues) and residues[ri].get('resname') not in ('GLY', 'PRO')], key=lambda ri: scores[ri]['dG_total']) if scores else list(pocket.get('peak_residues', [peak_ri])))[:LINING_DISPLAY_TOP]))
            valid_top = [ri for ri in top_lining if ri < len(residues)]

            f.write(f"# Pocket {di+1}: {peak_r['chain']}:{peak_r['resname']}{peak_r['resnum']}  depth={pocket.get('depth', 0.0):.1f}A  vol={pocket.get('volume', 0.0):.0f}A3  dG={scores[peak_ri]['dG_total']:.2f} kcal/mol" + (f"  pocket_quality={ds:.2f}" if ds is not None else "") + "\n")
            for cstart in range(0, len(valid_top), 30):
                if spec := ch1_spec(valid_top[cstart:cstart+30]): f.write(f"display {spec}\nrepr stick {spec}\ncolor {col} {spec}\nrlabel {spec}\n")
            f.write(f"repr bs :{peak_r['resnum']}.{peak_r['chain']}\nfocus :{peak_r['resnum']}.{peak_r['chain']}\nsavepos pocket{di+1}_view\n\n")

        surf_ri, surf_lining = None, []
        if geo_pockets:
            surf_ri, surf_lining = geo_pockets[0][0], [geo_pockets[0][0]]
            f.write(f"# Surface pocket: {residues[surf_ri]['chain']}:{residues[surf_ri]['resname']}{residues[surf_ri]['resnum']}  enclosure={geo_pockets[0][1]:.2f}\n")
        elif surf_pockets:
            surf_ri = surf_pockets[0]['peak_res_idx']
            valid_sl = [ri for ri in surf_pockets[0].get('peak_residues', [surf_ri]) if ri < len(residues)]
            surf_lining = list(dict.fromkeys([surf_ri] + (sorted(valid_sl, key=lambda ri: scores[ri]['dG_total']) if scores else valid_sl)[:10]))
            f.write(f"# Surface pocket: {residues[surf_ri]['chain']}:{residues[surf_ri]['resname']}{residues[surf_ri]['resnum']}  vol={surf_pockets[0].get('volume', 0):.0f}A3\n")

        if surf_lining:
            for cstart in range(0, len(surf_lining), 30):
                if spec := ch1_spec(surf_lining[cstart:cstart+30]): f.write(f"display {spec}\nrepr stick {spec}\ncolor p2s_orange {spec}\nrlabel {spec}\n")
            if surf_ri is not None and surf_ri < len(residues): f.write(f"repr bs :{residues[surf_ri]['resnum']}.{residues[surf_ri]['chain']}\n")
            f.write("\n")

        f.write(f"focus :{residues[deep_pockets[0]['peak_res_idx']]['resnum']}.{residues[deep_pockets[0]['peak_res_idx']]['chain']}\n" if deep_pockets else "focus\n")
        f.write(f"savepos whole_protein_view\n# Done — {base_name_only}\n# Tip: File > Save Image  or  reset pocket1_view to restore pocket camera\n")

    print(f"\n  [CHIMERA] Script saved: {script}\n  → " + "\n  → ".join(f"Pocket {i+1}: lining sticks + ball-and-stick peak  ({DEEP_COLS[i%3]})" for i in range(len(deep_pockets))) + f"\n  → B-factor ribbon: blue (B≤10) → white (B=40) → red (B≥80)\n  → {1 if surf_lining else 0} surface pocket (p2s_orange)\n  → Run: chimera --script {os.path.basename(script)}")


def print_ray_results(grouped: list, residues: list, scores: list, top: int, geo_pockets: list = None) -> None:
    deep_pockets, surface_pockets = [r for r in grouped if r.get('depth_label') in ('deep','medium')], [r for r in grouped if r.get('depth_label') == 'surface']

    print(f"\n{'═'*76}\n  PRO2SCAN — LIGAND BINDING SITE PREDICTION\n  Method: Fibonacci rays (multi-seed) + flood-fill cavity egress + ΔG ranking\n  Reports: up to --top pockets with full lining (deep/medium prioritised)\n{'═'*76}")

    for rank, best in enumerate(deep_pockets[:top], 1):
        peak_ri, zone = best['peak_res_idx'], best.get('depth_label', best['ray_zone'])
        lining_valid = [ri for ri in best.get('peak_residues', []) if ri < len(residues) and residues[ri]['resname'] not in EXCLUDED_RESIDUES]
        lining_ranked = sorted(lining_valid, key=lambda ri: scores[ri]['dG_total'])
        if peak_ri not in lining_ranked[:LINING_DISPLAY_TOP] and peak_ri in lining_valid: lining_ranked = [peak_ri] + [r for r in lining_ranked if r != peak_ri]

        ds, ds_label = best.get('pocket_quality_score'), ""
        if ds is not None: ds_label = 'HIGH' if ds >= 0.65 else ('MODERATE' if ds >= 0.35 else 'LOW')

        print(f"\n  {'─'*74}\n  {ZONE_EMOJI.get(zone, '🔵')}  {'DEEP POCKET' if zone == 'deep' else 'MEDIUM POCKET' if zone == 'medium' else 'POCKET'}{' #'+str(rank) if top > 1 else ''}  |  Chain {best['chain']}  |  ΔG_peak: {scores[peak_ri]['dG_total']:.2f} kcal/mol  |  Vol: {best.get('volume', 0.0):.0f}Å³  |  Depth: {best.get('depth', 0.0):.1f}Å ({zone}){f'  |  Waters: {wc}' if (wc := best.get('water_count', 0)) > 0 else ''}")
        if ds is not None: print(f"  Pocket quality: {ds:.2f} ({ds_label})   [dG={scores[peak_ri]['dG_total']:.1f} kcal/mol  vol={best.get('volume', 0.0):.0f}Å³  depth={best.get('depth', 0.0):.1f}Å]")

        if (gl := best.get('ghost_egress')) is not None:
            _gl_lbl = best.get('ghost_label', 'unknown')
            _gl_desc = {'open': 'open channel', 'narrow': 'narrow channel', 'cryptic': 'cryptic/closed'}.get(_gl_lbl, _gl_lbl)
            _gl_icon = '✓' if best.get('ghost_accessible') else '✗'

            print(f"  Ghost ligand: {_gl_icon} {_gl_desc}  path={best.get('ghost_path_A', 0.0):.1f}Å  width={best.get('ghost_channel_A', 0.0) * 2:.1f}Å")

        print(f"  {'─'*74}\n  Peak residue (highest scoring): {residues[peak_ri]['chain']}:{residues[peak_ri]['resname']}{residues[peak_ri]['resnum']}\n\n  Pocket lining (top-25, ranked by ΔG contribution):\n  {'Rk':>4} {'Ch':<4} {'Res':<6} {'Name':<6}{'ΔG_tot':>8}  {'ΔG_vdw':>7}  {'ΔG_elec':>8}  {'ΔG_des':>7}  {'Access%':>8}  {'B':>6}  {'CB?':>4}  {''}\n  {'──':>4} {'──':<4} {'───':<6} {'────':<6}{'──────':>8}  {'──────':>7}  {'───────':>8}  {'──────':>7}  {'──────':>8}  {'───':>6}  {'───':>4}")

        shown = set()
        for rk, ri in enumerate(lining_ranked[:LINING_DISPLAY_TOP], 1):
            if ri in shown: continue
            shown.add(ri)
            r, s = residues[ri], scores[ri]
            print(f"  {rk:2}. {r['chain']:<4} {r['resnum']:<6} {r['resname']:<6}{s['dG_total']:>8.2f}  {s['dG_vdw']:>7.2f}  {s['dG_elec']:>8.2f}  {s['dG_desolv']:>7.2f}  {s['accessibility']*100:>7.1f}%  {r.get('b_factor', 0.0):>5.1f}  {'✓' if r.get('has_cb') else '–':>4}  {'⭐' if ri == peak_ri else '  '}")

        sig, step = best['signal'], max(1, len(best['signal']) // 40)
        sampled = [max(sig[i:i+step]) for i in range(0, len(sig), step)]
        print(f"\n  Ray signal (core→surface):")
        for row in range(4, -1, -1): print("  " + "".join('█' if v >= (row/4 * (max(sampled) if sampled else 1.0)) else ('─' if row == 0 else ' ') for v in sampled))

    if not deep_pockets: print(f"\n  ⚠  No deep/medium pocket found — all candidates are surface grooves")

    if not surface_pockets and geo_pockets:
        gr = residues[geo_pockets[0][0]]
        print(f"\n  {'─'*74}\n  🟡  SURFACE POCKET  (geometry baseline)  |  Chain {gr['chain']}  |  Enclosure: {geo_pockets[0][1]:.2f}\n       (PPI interface, allosteric groove, or exposed binding patch)\n  {'─'*74}\n  Peak residue: {gr['chain']}:{gr['resname']}{gr['resnum']}")
    elif surface_pockets:
        surf = surface_pockets[0]
        peak_ri_s, s_ranked = surf['peak_res_idx'], sorted([ri for ri in surf.get('peak_residues', []) if ri < len(residues) and residues[ri]['resname'] not in EXCLUDED_RESIDUES], key=lambda ri: scores[ri]['dG_total'])
        print(f"\n  {'─'*74}\n  🟡  SURFACE POCKET  |  Chain {surf['chain']}  |  ΔG_peak: {scores[peak_ri_s]['dG_total']:.2f} kcal/mol  |  Vol: {surf.get('volume', 0.0):.0f}Å³  |  Depth: {surf.get('depth', 0.0):.1f}Å (surface){f'  |  Waters: {wc}' if (wc := surf.get('water_count', 0)) > 0 else ''}\n       (PPI interface, allosteric groove, or exposed binding patch)\n  {'─'*74}\n  Peak residue: {residues[peak_ri_s]['chain']}:{residues[peak_ri_s]['resname']}{residues[peak_ri_s]['resnum']}\n  Surface lining ({len(s_ranked)} residues, ranked by ΔG):\n  {'':4} {'Ch':<4} {'Res':<6} {'Name':<6}{'ΔG_tot':>8}  {'ΔG_vdw':>7}  {'ΔG_elec':>8}  {'ΔG_des':>7}  {'Access%':>8}  {'B':>6}  {'CB?':>4}\n  {'':4} {'──':<4} {'───':<6} {'────':<6}{'──────':>8}  {'──────':>7}  {'───────':>8}  {'──────':>7}  {'──────':>8}  {'───':>6}  {'───':>4}")
        for rk, ri in enumerate(s_ranked[:10], 1):
            r, s = residues[ri], scores[ri]
            print(f"  {rk:2}. {r['chain']:<4} {r['resnum']:<6} {r['resname']:<6}{s['dG_total']:>8.2f}  {s['dG_vdw']:>7.2f}  {s['dG_elec']:>8.2f}  {s['dG_desolv']:>7.2f}  {s['accessibility']*100:>7.1f}%  {r.get('b_factor', 0.0):>5.1f}  {'✓' if r.get('has_cb') else '–':>4}  {'⭐' if ri == peak_ri_s else '  '}")

    print(f"\n{'═'*76}\n  INTERPRETATION GUIDE\n  ⭐ = peak residue (highest ray signal — entry point to pocket)\n  Lining residues ranked by ΔG_total — most negative = strongest contact\n  Access% < 10% = deeply buried  |  10-30% = semi-buried  |  >30% = exposed\n  B-factor < 20 = rigid (reliable)  |  > 50 = mobile (less reliable)\n  ΔG values in kcal/mol — lower = more thermodynamically favourable\n  Pocket quality: 0.00–1.00 (HIGH ≥0.65, MODERATE ≥0.35, LOW <0.35)\n{'═'*76}\n")


def print_surface_sites(baseline_hits: list, residues: list) -> None:
    print(f"\n{'═'*76}\n  🟡  PREDICTED SURFACE & PPI SITES  (geometry baseline)\n  Method: 6-direction enclosure at 5Å — field standard (fpocket, CASTp)\n  These are surface-exposed pockets and PPI interface patches.\n{'═'*76}\n  {'Rk':<4} {'Ch':<4} {'Res':<7} {'Name':<7}{'Enclosure':>10}  {'Dist from cen':>14}  Notes\n  {'──':<4} {'──':<4} {'───':<7} {'────':<7}{'─────────':>10}  {'─────────────':>14}")
    for rk, (ri, enc, geo_d, *_) in enumerate(baseline_hits, 1):
        note = "well-enclosed groove" if enc >= 0.83 else ("partial surface pocket" if enc >= 0.5 else "shallow / exposed patch")
        print(f"  {rk:<4} {residues[ri]['chain']:<4} {residues[ri]['resnum']:<7} {residues[ri]['resname']:<7}{enc:>10.3f}  {geo_d:>13.1f}A  {note}")
    print(f"\n  Enclosure = fraction of 6 axis-directions blocked within 5Å\n  High enclosure (≥0.83) = well-defined groove  |  Low = broad/shallow surface patch\n{'═'*76}\n")


def print_comparison(grouped: list, baseline: list, residues: list, scores: list, tolerance: int = 5) -> None:
    COL = 32
    print(f"\n{'═'*74}\n  CROSS-VALIDATION — Thermodynamic (ΔG) vs Geometric (enclosure) predictions\n{'═'*74}\n  {'─'*COL}  {'─'*COL}\n  {'PRO2SCAN (ray + ΔG)':<{COL}}  {'GEOMETRY BASELINE':<{COL}}\n  {'─'*COL}  {'─'*COL}\n  {'Rk':<3} {'Ch':<3} {'Res':<5} {'Name':<5} {'Zone':<7}   {'Rk':<3} {'Ch':<3} {'Res':<5} {'Name':<5} {'Enc':>6}")

    ZDSP = {'deep': 'deep', 'medium': 'med', 'middle': 'mid', 'surface': 'surf'}
    for i in range(max(len(grouped), len(baseline))):
        left  = f"  {i+1:<3} {residues[grouped[i]['peak_res_idx']]['chain']:<3} {residues[grouped[i]['peak_res_idx']]['resnum']:<5} {residues[grouped[i]['peak_res_idx']]['resname']:<5} {ZDSP.get(dl := grouped[i].get('depth_label', grouped[i]['ray_zone']), dl[:4]):<7}" if i < len(grouped) else f"  {' ':<27}"
        right = f"   {i+1:<3} {residues[baseline[i][0]]['chain']:<3} {residues[baseline[i][0]]['resnum']:<5} {residues[baseline[i][0]]['resname']:<5} {baseline[i][1]:>6.2f}" if i < len(baseline) else ""
        print(left + right)

    p_sites = [(residues[r['peak_res_idx']]['chain'], residues[r['peak_res_idx']]['resnum']) for r in grouped]
    b_sites = [(residues[ri]['chain'], residues[ri]['resnum']) for ri in [b[0] for b in baseline]]
    matches = sum(1 for pc, pn in p_sites if any(pc == bc and abs(pn - bn) <= tolerance for bc, bn in b_sites))
    pct = 100.0 * matches / (denom := max(len(p_sites), len(b_sites), 1))

    print(f"\n  {'─'*72}\n  OVERLAP: {matches}/{denom} within ±{tolerance} residues → {pct:.0f}%\n  {'✅ HIGH — geometry and thermodynamics agree → high confidence' if pct >= 60 else ('⚠  PARTIAL — PRO2SCAN adds value beyond geometry' if pct >= 30 else '🔴 LOW — PRO2SCAN finds pockets geometry alone would miss')}\n  {'─'*72}\n\n  High overlap → solid candidate  |  Low overlap → unique thermodynamic find\n{'═'*74}\n")


def run_interactive_tuning(pparams: dict) -> dict:
    print("\n  ┌─────────────────────────────────────────────────────────────────┐\n  │  PRO2SCAN — Protein characterisation (7 questions)              │\n  │  Answer y/n  |  Press Enter to skip                             │\n  └─────────────────────────────────────────────────────────────────┘\n")
    changes = []
    for q in QUESTIONS:
        print(f"  Q: {q['q']}\n     ({q['eg']})")
        while True:
            try: ans = input("     → [y/n/skip]: ").strip().lower()
            except (EOFError, KeyboardInterrupt): ans = ''
            if ans in ('y', 'yes', 'n', 'no'):
                for k, v in q['yes' if ans in ('y', 'yes') else 'no'].items():
                    if (old := pparams.get(k, '–')) != v: changes.append(f"{k}: {old} → {v}")
                    pparams[k] = v
                break
            elif ans in ('', 's', 'skip'): break
            else: print("     Please enter y, n, or press Enter to skip.")

    print(f"\n  → {len(changes)} parameters adjusted:\n" + "\n".join(f"       {c}" for c in changes) if changes else "\n  → No parameter changes (all defaults kept or skipped)\n")
    return pparams

def write_outputs(config: dict, pipeline: dict) -> None:
    print_ray_results(pipeline['grouped'], pipeline['residues'], pipeline['scores'], config['top_deep'], geo_pockets=pipeline['geo_for_print'])
    print_surface_sites(pipeline['baseline'], pipeline['residues'])

    if pipeline['geo_bonuses']:
        print(f"\n{'═'*76}\n  GEOMETRY-PREDICTED BINDING POCKETS  ({len(pipeline['geo_bonuses'])} found)\n  Method: quality-filtered 6-dir enclosure — core excluded, diversity-weighted\n  These are surface/interface grooves not found by thermodynamic scan\n{'═'*76}")
        for _rank, (_gi, _genc, _gdist, _gqual, *_) in enumerate(pipeline['geo_bonuses'], 1):
            _gr, _conf = pipeline['residues'][_gi], 'high' if _genc >= 0.83 else 'moderate'
            print(f"\n  {'─'*74}\n  🟡  GEO POCKET #{_rank}  |  Chain {_gr['chain']}  |  Enclosure: {_genc:.2f}  Quality: {_gqual:.2f}  [{_conf} confidence]\n       Zone: SURFACE    (geometry-validated groove — core-excluded, diversity-weighted)\n  {'─'*74}\n  {'Rk':>4} {'Ch':<4} {'Res':<6} {'Name':<8} {'Enclosure':>9}  {'Quality':>7}  {'Dist-from-cen':>13}\n  {'──':>4} {'──':<4} {'───':<6} {'────':<8} {'─────────':>9}  {'───────':>7}  {'─────────────':>13}\n   1. {_gr['chain']:<4} {_gr['resnum']:<6} {_gr['resname']:<8}{_genc:>9.3f}  {_gqual:>7.3f}  {_gdist:>12.1f}A  ⭐\n\n  Confidence: {_conf} (enclosure={_genc:.2f}, quality={_gqual:.3f})\n  Thermodynamic: not in top-3 — surface grooves have weaker ΔG by design")

    print_comparison(pipeline['grouped'][:3], pipeline['baseline'], pipeline['residues'], pipeline['scores'])

    if not config['no_pymol']: export_pymol_script(pipeline['grouped'], pipeline['residues'], config['pdb'], geo_pockets=pipeline['geo_bonuses'][:1], scores=pipeline['scores'], all_coords=pipeline['coords'], spatial_hash=pipeline['ff_hash'], pparams=pipeline['pparams'], config=config)
    if not config['no_chimera']: export_chimera_script(pipeline['grouped'], pipeline['residues'], config['pdb'], geo_pockets=pipeline['geo_bonuses'][:1], scores=pipeline['scores'], config=config)


def _export_json(pipeline: dict, config: dict, json_path: str) -> None:
    res, sc = pipeline['residues'], pipeline['scores']
    _res_dict = lambda ri: {'chain': res[ri]['chain'], 'resnum': res[ri]['resnum'], 'resname': res[ri]['resname'], 'dG_total': round(sc[ri]['dG_total'], 3), 'dG_vdw': round(sc[ri]['dG_vdw'], 3), 'dG_elec': round(sc[ri]['dG_elec'], 3), 'dG_desolv': round(sc[ri]['dG_desolv'], 3), 'accessibility': round(sc[ri]['accessibility'], 3), 'b_factor': round(res[ri].get('b_factor', 0.0), 1), 'has_cb': res[ri].get('has_cb', False)}

    def _pocket_centroid_xyz(p):
        lining = sorted([ri for ri in p.get('peak_residues', [p['peak_res_idx']]) if ri < len(res)], key=lambda ri: sc[ri]['dG_total'])[:15] or [p['peak_res_idx']]
        coords = [res[ri]['coord'] for ri in lining]
        n = len(coords)
        return {'x': round(sum(c[0] for c in coords)/n, 3), 'y': round(sum(c[1] for c in coords)/n, 3), 'z': round(sum(c[2] for c in coords)/n, 3), 'n_lining': n}

    out_pockets = [{
        'rank': rk, 'type': p.get('depth_label', 'deep'), 'chain': p['chain'],
        'peak_residue': {'chain': res[p['peak_res_idx']]['chain'], 'resnum': res[p['peak_res_idx']]['resnum'], 'resname': res[p['peak_res_idx']]['resname']},
        'pocket_centroid_xyz': _pocket_centroid_xyz(p),
        'depth_A': p.get('depth', 0.0), 'volume_A3': p.get('volume', 0.0), 'dG_peak_kcal_mol': round(sc[p['peak_res_idx']]['dG_total'], 3),
        'n_waters': p.get('water_count', 0), 'pocket_quality': round(p.get('pocket_quality_score', 0.0), 3),
        'ghost_ligand': {'egress': p.get('ghost_egress'), 'path_A': p.get('ghost_path_A'), 'channel_A': p.get('ghost_channel_A'), 'accessible': p.get('ghost_accessible'), 'label': p.get('ghost_label')},
        'lining': [_res_dict(ri) for ri in sorted([ri for ri in p.get('peak_residues', [p['peak_res_idx']]) if ri < len(res) and res[ri]['resname'] not in ('GLY','PRO')], key=lambda ri: sc[ri]['dG_total'])[:LINING_DISPLAY_TOP]]
    } for rk, p in enumerate([p for p in pipeline['grouped'] if p.get('depth_label') in ('deep','medium')], 1)]

    out_surface = [{
        'type': 'surface', 'chain': p['chain'], 'peak_residue': {'chain': res[p['peak_res_idx']]['chain'], 'resnum': res[p['peak_res_idx']]['resnum'], 'resname': res[p['peak_res_idx']]['resname']},
        'depth_A': p.get('depth', 0.0), 'volume_A3': p.get('volume', 0.0), 'dG_peak_kcal_mol': round(sc[p['peak_res_idx']]['dG_total'], 3), 'n_waters': p.get('water_count', 0)
    } for p in [p for p in pipeline['grouped'] if p.get('depth_label') == 'surface'][:1]]

    out_geo = [{'chain': res[i[0]]['chain'], 'resnum': res[i[0]]['resnum'], 'resname': res[i[0]]['resname'], 'enclosure': round(i[1], 3), 'quality': round(i[3] if len(i) > 3 else i[1], 3), 'dist_from_centroid_A': round(i[2], 2)} for i in (pipeline.get('geo_bonuses') or [])[:3]]

    os.makedirs(os.path.dirname(json_path) or '.', exist_ok=True)
    with open(json_path, 'w') as f:
        _json.dump({'pdb': os.path.basename(config['pdb']), 'protein_class': pipeline['pparams'].get('protein_class', 'A'), 'n_residues': len(res), 'resolution_A': config.get('resolution'), 'exp_method': config.get('exp_method', 'UNKNOWN'), 'pockets': out_pockets, 'surface_pockets': out_surface, 'geometry_pockets': out_geo}, f, indent=2)
