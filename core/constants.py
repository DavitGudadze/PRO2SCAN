"""Physical constants, scoring parameters, and lookup tables for PRO2SCAN."""

import math
import itertools


KYTE_DOOLITTLE = {
    'ILE': 4.5, 'VAL': 4.2, 'LEU': 3.8, 'PHE': 2.8, 'CYS': 2.5, 'MET': 1.9, 'ALA': 1.8, 'GLY': -0.4,
    'THR': -0.7, 'SER': -0.8, 'TRP': -0.9, 'TYR': -1.3, 'PRO': -1.6, 'HIS': -3.2, 'GLU': -3.5,
    'GLN': -3.5, 'ASP': -3.5, 'ASN': -3.5, 'LYS': -3.9, 'ARG': -4.5,
}

ROTATABLE_BONDS = {
    'ARG': 4, 'LYS': 4, 'MET': 3, 'GLU': 3, 'GLN': 3, 'LEU': 2, 'ILE': 2, 'ASP': 2, 'ASN': 2,
    'PHE': 2, 'TYR': 2, 'TRP': 2, 'HIS': 2, 'VAL': 1, 'THR': 1, 'SER': 1, 'CYS': 1,
    'PRO': 0, 'GLY': 0, 'ALA': 0,
}

DEFAULT_CHARGE = 0.0
RESIDUE_CHARGE = {
    'ARG': 1.0, 'LYS': 1.0, 'HIS': 0.1, 'ASP': -1.0, 'GLU': -1.0,
    'SER': 0.1, 'THR': 0.1, 'ASN': 0.1, 'GLN': 0.1, 'TYR': 0.05, 'CYS': 0.0,
    'GLY': 0.0, 'ALA': 0.0, 'PRO': 0.0, 'VAL': -0.1, 'LEU': -0.1, 'ILE': -0.1,
    'PHE': -0.2, 'TRP': -0.2, 'MET': -0.1,
}

LJ_SIGMA, LJ_EPSILON, LJ_MIN_D = 3.8, 0.15, 2.5
HYDROPHOBIC_STRONG = {'LEU', 'VAL', 'ILE', 'PHE', 'TRP', 'MET'}
HYDROPHOBIC_WEAK = {'ALA'}
EXCLUDED_RESIDUES = {'GLY', 'PRO'}
MEMBRANE_POLAR_STRONG = {'ASP', 'GLU', 'ARG', 'LYS'}
_MEM_WINDOW, _MEM_KD_THRESH, _MEM_MIN_REGIONS = 20, 1.8, 3
POLAR_RESIDUES = {'ASP', 'GLU', 'LYS', 'ARG', 'HIS', 'SER', 'THR', 'ASN', 'GLN', 'TYR', 'CYS'}
POLAR_H_BONDERS = {'SER', 'THR', 'ASN', 'GLN', 'TYR', 'HIS', 'ASP', 'GLU', 'ARG', 'LYS', 'TRP'}
POLAR_RES = {'ASP', 'GLU', 'ARG', 'LYS', 'HIS', 'SER', 'THR', 'ASN', 'GLN', 'TYR'}

MERGE_DIST_SMALL, SURFACE_SEPARATION, CORE_EXCLUSION_FRAC = 5.0, 8.0, 0.55
BELL_PEAK_ACCESS, BELL_SIGMA, DIVERSITY_NEIGHBOURS = 0.30, 0.20, 8.0
ACCESS_DEEP_THRESH, ACCESS_MIDDLE_THRESH = 0.15, 0.50
LINING_DISPLAY_TOP, GEO_BONUS_ENCLOSURE_MIN = 25, 0.67

WINDOW_MOTIFS = [
    ('Walker_A', [{'GLY'}, None, {'GLY'}, None, None, {'GLY'}], 3.0),
    ('DFG', [{'ASP'}, {'PHE'}, {'GLY'}], 2.5),
    ('ExxR', [{'GLU'}, None, None, {'ARG'}], 1.5),
    ('GGloop', [{'GLY'}, {'GLY'}, None, None, {'GLY'}], 2.0),
    ('HxxH', [{'HIS'}, None, None, {'HIS'}], 2.0),
    ('DXEG', [{'ASP'}, None, {'GLU'}, {'GLY'}], 1.5),
]


DIRECTIONS_26 = []
for _dx, _dy, _dz in itertools.product((-1, 0, 1), repeat=3):
    if _dx == _dy == _dz == 0: continue
    _l = math.dist((0, 0, 0), (_dx, _dy, _dz))
    DIRECTIONS_26.append((_dx/_l, _dy/_l, _dz/_l))


ZONE_EMOJI = {'deep': '🔵', 'middle': '🟢', 'medium': '🟢', 'surface': '🟡'}
ZONE_LABEL = {'deep': 'DEEP CORE  (buried cavity)', 'middle': 'MIDDLE     (partially buried)', 'medium': 'MEDIUM     (enzyme cleft / active site)', 'surface': 'SURFACE    (PPI groove / allosteric site)'}

QUESTIONS = [
    {'q': 'Is your protein an enzyme?', 'eg': 'e.g. protease, kinase', 'yes': {'dG_gate': -2.0, 'ff_depth_deep': 12.0, 'ff_clash_dist': 2.0, 'ff_min_volume': 100.0}, 'no': {'dG_gate': -1.5, 'ff_depth_deep': 8.0}},
    {'q': 'Does it form a complex or is it an oligomer?', 'eg': 'e.g. dimer, tetramer', 'yes': {'surface_ray_weight': 0.80, 'ff_depth_medium': 4.0, 'inter_chain_floor': 0.45}, 'no': {'surface_ray_weight': 0.65}},
    {'q': 'Is the binding site expected to be hydrophobic?', 'eg': 'e.g. binds a drug', 'yes': {'ff_min_volume': 100.0}, 'no': {'ff_min_volume': 50.0}},
    {'q': 'Does it have disulfide bonds?', 'eg': 'e.g. antibody, toxin', 'yes': {'disulfide_cutoff': 5.5, 'ban_cys_peaks': True}, 'no': {'disulfide_cutoff': 4.5}},
    {'q': 'Is it a large protein or assembly?', 'eg': 'e.g. ribosome subunit', 'yes': {'ff_max_radius': 16.0, 'ff_clash_dist': 2.2}, 'no': {'ff_max_radius': 10.0}},
    {'q': 'Is the binding site a surface groove?', 'eg': 'e.g. MDM2/p53 interface', 'yes': {'ff_depth_deep': 6.0, 'ff_depth_medium': 3.0, 'surface_ray_weight': 0.80}, 'no': {}},
    {'q': 'Does it bind a nucleotide?', 'eg': 'e.g. kinase, ATPase', 'yes': {'motif_bonus_scale': 1.5, 'majority_buried_frac': 0.65}, 'no': {'motif_bonus_scale': 1.0}}
]
